# import dependencies
from pyomo.environ import ConcreteModel, Set, Var, Objective, minimize, Constraint, Expression, log, value
import numpy as np
import warnings

from .CNLSSDFDDF import CNLSSD
from .constant import CET_ADDI, CET_MULT, FUN_COST, FUN_PROD, RTS_VRS1, RTS_VRS2, RTS_CRS, OPT_DEFAULT, OPT_LOCAL, RED_MOM
from .utils import tools
from .utils._directional_efficiency import directional_efficiency_components


class CNLSSDweak(CNLSSD):
    """Logarithmic radial CNLS with a convex weakly disposable technology.

    Select coordinates in exactly one of gx, gy or gb using zeros and ones.
    The selected coordinates share one radial multiplier for each observation.
    VRS1 uses nonpositive intercepts; VRS2 uses free intercepts. Both impose all
    cross-observation weak-disposability constraints. These restrictions are
    imposed on the fitted technology, whose multiplicative shift preserves them.
    """

    def __init__(self, data, sent, z=None, gy=[1], gx=[0], gb=[0],
                 cet=CET_MULT, fun=FUN_PROD, rts=RTS_VRS1):
        if cet != CET_MULT:
            raise ValueError("Radial CNLS requires CET_MULT.")
        if fun != FUN_PROD:
            raise ValueError("This radial technology supports FUN_PROD only.")
        if rts not in (RTS_CRS, RTS_VRS1, RTS_VRS2):
            raise ValueError("rts must be RTS_CRS, RTS_VRS1 or RTS_VRS2.")

        inputs, outputs = sent.split("=")
        outputs, bads = outputs.split(":")
        self.x = data[inputs.split()].to_numpy(dtype=float)
        self.y = data[outputs.split()].to_numpy(dtype=float)
        self.b = data[bads.split()].to_numpy(dtype=float)
        self.z = data[z.split()].to_numpy(dtype=float) if z is not None else None
        self.gx, self.gy, self.gb = [np.asarray(g, dtype=float) for g in (gx, gy, gb)]
        for name, values, direction in (("x", self.x, self.gx), ("y", self.y, self.gy),
                                        ("b", self.b, self.gb)):
            if values.ndim != 2 or len(values) == 0 or values.shape[1] != len(direction):
                raise ValueError(f"Invalid data or radial selector dimension for {name}.")
            if not np.isfinite(values).all() or np.any(values < 0):
                raise ValueError(f"{name} must contain finite nonnegative values.")
            if not np.isin(direction, [0, 1]).all():
                raise ValueError("Radial selectors must contain only zeros and ones.")
            if np.any(values[:, direction == 1] <= 0):
                raise ValueError("Selected radial coordinates must be strictly positive.")
        if sum(np.any(g > 0) for g in (self.gx, self.gy, self.gb)) != 1:
            raise ValueError("Select exactly one radial group: gx, gy or gb.")
        if self.z is not None and not np.isfinite(self.z).all():
            raise ValueError("Contextual variables must be finite.")

        self.cet, self.fun, self.rts = cet, fun, rts
        self.distance_type = "radial"
        self.radial_sign = -1 if np.any(self.gy) else 1
        active_data, active_g = next((a, g) for a, g in
                                    ((self.x, self.gx), (self.y, self.gy), (self.b, self.gb))
                                    if np.any(g))
        self.basexyb = active_data[:, np.flatnonzero(active_g)[0]]
        # Scale whole columns, not selected observations. Coefficients are
        # converted back to original units by the public accessors.
        self.x_scale = np.where(self.x.mean(axis=0) > 0, self.x.mean(axis=0), 1)
        self.y_scale = np.where(self.y.mean(axis=0) > 0, self.y.mean(axis=0), 1)
        self.b_scale = np.where(self.b.mean(axis=0) > 0, self.b.mean(axis=0), 1)

        self.__model__ = ConcreteModel()
        model = self.__model__
        model.I = Set(initialize=range(len(self.y)))
        model.J = Set(initialize=range(self.x.shape[1]))
        model.K = Set(initialize=range(self.y.shape[1]))
        model.L = Set(initialize=range(self.b.shape[1]))
        model.delta = Var(model.I, model.J, bounds=(0, None), initialize=1)
        model.gamma = Var(model.I, model.K, bounds=(0, None), initialize=1)
        model.kappa = Var(model.I, model.L, bounds=(0, None), initialize=1)
        model.epsilon = Var(model.I, initialize=0)
        # frontier is a dimensionless multiplier, not a level forced above one.
        model.frontier = Var(model.I, bounds=(1e-10, None), initialize=1)
        if rts != RTS_CRS:
            model.alpha = Var(model.I, bounds=(None, 0) if rts == RTS_VRS1 else (None, None),
                              initialize=0)
        if self.z is not None:
            model.M = Set(initialize=range(self.z.shape[1]))
            model.omega = Var(model.M, initialize=0)

        model.x_fit = Expression(model.I, model.J, rule=lambda m, i, j:
                                 self.x[i, j] / self.x_scale[j]
                                 * (m.frontier[i] if self.gx[j] else 1))
        model.y_fit = Expression(model.I, model.K, rule=lambda m, i, k:
                                 self.y[i, k] / self.y_scale[k]
                                 * (m.frontier[i] if self.gy[k] else 1))
        model.b_fit = Expression(model.I, model.L, rule=lambda m, i, l:
                                 self.b[i, l] / self.b_scale[l]
                                 * (m.frontier[i] if self.gb[l] else 1))
        model.objective = Objective(rule=self.__objective_rule(), sense=minimize)
        model.regression_rule = Constraint(model.I, rule=self.__regression_rule())
        model.log_rule = Constraint(model.I, rule=self.__log_rule())
        model.afriat_rule = Constraint(model.I, model.I, rule=self.__afriat_rule())
        model.translation_rule = Constraint(model.I, rule=self.__translation_property())
        if rts != RTS_CRS:
            model.red_factor_rule = Constraint(model.I, model.I,
                                               rule=self.__reduction_factor_rule())
        self.optimization_status, self.problem_status = 0, 0

    def __objective_rule(self):
        def objective_rule(model):
            return sum(model.epsilon[i] ** 2 for i in model.I)
        return objective_rule

    def __regression_rule(self):
        def regression_rule(model, i):
            context = sum(model.omega[m] * self.z[i, m] for m in model.M) \
                if self.z is not None else 0
            return self.radial_sign * log(model.frontier[i]) == context + model.epsilon[i]
        return regression_rule

    def __plane(self, model, i, h):
        """Evaluate plane h at the radial fitted point of observation i."""
        intercept = model.alpha[h] if self.rts != RTS_CRS else 0
        return intercept + sum(model.delta[h, j] * model.x_fit[i, j] for j in model.J) \
            - sum(model.gamma[h, k] * model.y_fit[i, k] for k in model.K) \
            + sum(model.kappa[h, l] * model.b_fit[i, l] for l in model.L)

    def __log_rule(self):
        def log_rule(model, i):
            return self.__plane(model, i, i) == 0
        return log_rule

    def __afriat_rule(self):
        def afriat_rule(model, i, h):
            if i == h:
                return Constraint.Skip
            return self.__plane(model, i, h) >= 0
        return afriat_rule

    def __reduction_factor_rule(self):
        def reduction_factor_rule(model, i, h):
            return model.alpha[h] + sum(model.delta[h, j] * model.x_fit[i, j]
                                        for j in model.J) >= 0
        return reduction_factor_rule

    def __translation_property(self):
        """Normalize plane scale; radiality comes from the fitted coordinates."""
        def translation_rule(model, i):
            return sum(model.delta[i, j] * self.gx[j] for j in model.J) \
                + sum(model.gamma[i, k] * self.gy[k] for k in model.K) \
                + sum(model.kappa[i, l] * self.gb[l] for l in model.L) == 1
        return translation_rule

    def optimize(self, email=OPT_LOCAL, solver=OPT_DEFAULT):
        """Solve the nonlinear radial fit; the solver gives a local solution."""
        self._optimize_cnls_model(email=email, solver=solver, cet=CET_MULT)

    def get_residual(self):
        """Production-oriented log residual r = v - u + E[u] in every group."""
        tools.assert_optimized(self.optimization_status)
        return np.array([value(self._single_model().epsilon[i]) for i in self._single_model().I])

    def get_frontier(self):
        """Return the fitted mean-practice level of the radial anchor."""
        tools.assert_optimized(self.optimization_status)
        model = self._single_model()
        return self.basexyb * np.array([value(model.frontier[i]) for i in model.I])

    def get_fitted_points(self):
        """Return mean-practice radial points, before the StoNED mean shift."""
        tools.assert_optimized(self.optimization_status)
        model = self._single_model()
        radial = np.array([value(model.frontier[i]) for i in model.I])[:, None]
        return (self.x * np.where(self.gx, radial, 1),
                self.y * np.where(self.gy, radial, 1),
                self.b * np.where(self.gb, radial, 1))

    def get_delta(self):
        return super().get_delta() / self.x_scale

    def get_gamma(self):
        return super().get_gamma() / self.y_scale

    def get_kappa(self):
        return super().get_kappa() / self.b_scale


class CNLSSDweakG(CNLSSDweak):
    """Sparse-G variant of :class:`CNLSSDweak`.

    This uses the same radial points and weak-disposability constraints as
    CNLSSDweak, generating omitted supporting-plane constraints as needed.
    """

    def __init__(self, data, sent, z=None, gy=[1], gx=[0], gb=[0],
                 cet=CET_MULT, fun=FUN_PROD, rts=RTS_VRS1):
        from .utils import sweet
        from .utils._g_common import cg_pairs, replace_constraint

        super().__init__(data, sent, z=z, gy=gy, gx=gx, gb=gb,
                         cet=cet, fun=fun, rts=rts)

        self.cutactive = sweet.sweet(np.column_stack((self.x, self.b)))
        self.active = np.zeros((len(self.x), len(self.x)))
        self.active2 = np.zeros((len(self.x), len(self.x)))

        replace_constraint(
            self,
            'afriat_rule',
            cg_pairs(self.cutactive),
            self._CNLSSDweak__afriat_rule(),
            'active afriat inequality'
        )

    def optimize(self, email=OPT_LOCAL, solver=OPT_DEFAULT):
        """Optimize the sparse weak CNLSSD-G model."""
        self._optimize_cnls_model(email=email, solver=solver, cet=self.cet)


class CNLSDDFweak(CNLSSD):
    """Directional CNLS with explicit weak-disposability constraints.

    alpha is the signed plane intercept: nonpositive for the legacy VRS1
    specification, free for VRS2. The former VRS1 Afriat term -alpha is now
    represented by one signed variable in both regression and Afriat rows.
    These restrictions concern the first-step function. Direct efficiency
    methods use denoised additive coordinate ratios, including joint directions.
    A single-coordinate multiplicative extension is optional.
    The default residual_scale='model' keeps the additive directional error.
    """

    def __init__(self, data, sent, z=None, gy=[1], gx=[1], gb=[1], fun=FUN_PROD, rts=RTS_VRS1,
                 deltap=None, gammap=None, kappap=None, epsilonp=None):
        """CNLS DDF model

        Args:
            # y (float): output variable.
            # x (float): input variables.
            # b (float): undesirable output variables.
            data
            sent
            z (float, optional): Contextual variable(s). Defaults to None.
            gy (list, optional): output directional vector. Defaults to [1].
            gx (list, optional): input directional vector. Defaults to [1].
            gb (list, optional): undesirable output directional vector. Defaults to [1].
            fun (String, optional): FUN_PROD (production frontier) or FUN_COST (cost frontier). Defaults to FUN_PROD.
            rts (String, optional): RTS_VRS (variable returns to scale) or RTS_CRS (constant returns to scale). Defaults to RTS_VRS.
        """
        self.y, self.x, self.b, self.z,self.gy, self.gx, self.gb, self.basexyb = tools.assert_CNLSDDFweak(data,sent,z,gy,gx,gb)
        if rts not in (RTS_CRS, RTS_VRS1, RTS_VRS2):
            raise ValueError("rts must be RTS_CRS, RTS_VRS1 or RTS_VRS2.")
        if fun not in (FUN_PROD, FUN_COST):
            raise ValueError("Undefined production/cost frontier.")
        for direction in (self.gx, self.gy, self.gb):
            if not np.isfinite(direction).all() or np.any(np.asarray(direction) < 0):
                raise ValueError("DDF directions must be finite and nonnegative.")
        self.x_original = np.asarray(self.x) - np.asarray(self.basexyb)[:, None] * self.gx
        self.fun = fun
        self.rts = rts
        self.cet = CET_ADDI
        self.distance_type = "directional"
        self.data = data

        self.__model__ = ConcreteModel()

        # Initialize the sets
        self.__model__.I = Set(initialize=range(len(self.y)))
        self.__model__.J = Set(initialize=range(len(self.x[0])))
        self.__model__.K = Set(initialize=range(len(self.y[0])))
        self.__model__.L = Set(initialize=range(len(self.b[0])))

        # Initialize the variables
        if self.rts == RTS_VRS1:
            self.__model__.alpha = Var(self.__model__.I, bounds=(None, 0.0), doc='alpha')
        elif self.rts == RTS_VRS2:
            self.__model__.alpha = Var(self.__model__.I, bounds=(None, None), doc='alpha')
        if type(deltap) != type(None):
            self.__model__.delta = Var(
                self.__model__.I, self.__model__.J, bounds=(deltap[0], deltap[1]), doc='delta')
        else:
            self.__model__.delta = Var(
                self.__model__.I, self.__model__.J, bounds=(0.0, None), doc='delta')
        if type(gammap) != type(None):
            self.__model__.gamma = Var(
                self.__model__.I, self.__model__.K, bounds=(gammap[0], gammap[1]), doc='gamma')
        else:
            self.__model__.gamma = Var(
                self.__model__.I, self.__model__.K, bounds=(0.0, None), doc='gamma')
        if type(kappap) != type(None):
            self.__model__.kappa = Var(
                self.__model__.I, self.__model__.L, bounds=(kappap[0], kappap[1]), doc='kappa')
        else:
            self.__model__.kappa = Var(
                self.__model__.I, self.__model__.L, bounds=(0.0, None), doc='kappa')


        self.__model__.epsilon = Var(self.__model__.I,
                                      bounds=epsilonp if epsilonp is not None else (None, None),
                                      doc='fitted minus anchor')

        if type(self.z) != type(None):
            # Initialize the set of z
            self.__model__.M = Set(initialize=range(len(self.z[0])))
            # Initialize the variables for z variable
            self.__model__.omega = Var(self.__model__.M, doc='z coefficient')

        # Setup the objective function and constraints
        self.__model__.objective = Objective(rule=self.__objective_rule(),
                                             sense=minimize,
                                             doc='objective function')

        self.__model__.regression_rule = Constraint(self.__model__.I,
                                                    rule=self.__regression_rule(),
                                                    doc='regression equation')
        self.__model__.afriat_rule = Constraint(self.__model__.I,
                                                self.__model__.I,
                                                rule=self.__afriat_rule(),
                                                doc='afriat inequality')
        if self.rts != RTS_CRS:
            self.__model__.red_factor_rule = Constraint(self.__model__.I, self.__model__.I,
                                                    rule=self.__reduction_factor_rule(),
                                                    doc='reduction factor inequality')

        self.__model__.translation_rule = Constraint(self.__model__.I,
                                                     rule=self.__translation_property(),
                                                     doc='translation property')

        # Optimize model
        self.optimization_status = 0
        self.problem_status = 0

    def optimize(self, email=OPT_LOCAL, solver=OPT_DEFAULT):
        """Optimize the function by requested method

        Args:
            email (string): The email address for remote optimization. It will optimize locally if OPT_LOCAL is given.
            solver (string): The solver chosen for optimization. It will optimize with default solver if OPT_DEFAULT is given.
        """
        self._optimize_cnls_model(email=email, solver=solver, cet=CET_ADDI)



    def __objective_rule(self):
        """Return the proper objective function"""
        def objective_rule(model):
            return sum(model.epsilon[i] ** 2 for i in model.I)
        return objective_rule

    def __plane(self, model, i, h):
        """The same supporting plane is used in regression and Afriat rows."""
        intercept = model.alpha[h] if self.rts != RTS_CRS else 0
        return intercept + sum(model.delta[h, j] * self.x[i][j] for j in model.J) \
            - sum(model.gamma[h, k] * self.y[i][k] for k in model.K) \
            + sum(model.kappa[h, l] * self.b[i][l] for l in model.L)

    def __regression_rule(self):
        def regression_rule(model, i):
            context = sum(model.omega[m] * self.z[i][m] for m in model.M) \
                if self.z is not None else 0
            return self.basexyb[i] + model.epsilon[i] == self.__plane(model, i, i) - context
        return regression_rule

    def __afriat_rule(self):
        def afriat_rule(model, i, h):
            if i == h:
                return Constraint.Skip
            if self.fun == FUN_PROD:
                return self.__plane(model, i, i) <= self.__plane(model, i, h)
            return self.__plane(model, i, i) >= self.__plane(model, i, h)
        return afriat_rule

    def __reduction_factor_rule(self):
        """Sufficient weak disposal for the mean-practice planes on the input hull.

        This is stronger than weak disposal of the unknown efficient frontier.
        The second step reports whether its shifted planes retain these restrictions.
        """
        def reduction_factor_rule(model, i, h):
            return model.alpha[h] + sum(model.delta[h, j] * self.x_original[i, j]
                                        for j in model.J) >= 0
        return reduction_factor_rule

    def __translation_property(self):
        def translation_rule(model, i):
            return sum(model.delta[i, j] * self.gx[j] for j in model.J) \
                + sum(model.gamma[i, k] * self.gy[k] for k in model.K) \
                + sum(model.kappa[i, l] * self.gb[l] for l in model.L) == 1
        return translation_rule

    def get_residual(self):
        """Return r = anchor - fitted, independently of the active direction."""
        tools.assert_optimized(self.optimization_status)
        model = self._single_model()
        return -np.array([value(model.epsilon[i]) for i in model.I])

    def get_frontier(self):
        """Return fitted mean-practice values at the translated coordinates."""
        tools.assert_optimized(self.optimization_status)
        return np.asarray(self.basexyb) - self.get_residual()

    def get_mean_practice_components(self):
        """Return signed coordinate ratios to the fitted mean-practice surface.

        These ratios do not separate noise from inefficiency. Use
        get_technical_efficiency() for the second-step StoNED estimate.
        """
        base = np.asarray(self.basexyb)[:, None]
        x = np.asarray(self.x) - base * self.gx
        y = np.asarray(self.y) + base * self.gy
        b = np.asarray(self.b) - base * self.gb
        result = directional_efficiency_components(
            -self.get_residual(), x, y, b, self.gx, self.gy, self.gb,
        )
        # Explicit names keep first-step ratios distinct from stochastic TE.
        return result.rename(columns={
            name: name.replace("TE", "mean_practice_ratio", 1)
            for name in result if name.startswith("TE")
        })

    def get_mean_practice_efficiency_components(self):
        """Deprecated name for mean-practice diagnostics, not technical efficiency."""
        warnings.warn("Use get_mean_practice_components(): these fitted-surface ratios "
                      "are not technical efficiencies.", DeprecationWarning, stacklevel=2)
        return self.get_mean_practice_components()

    def get_technical_efficiency_components(self, method=RED_MOM,
                                             distribution="half_normal", kde_bandwidth=None,
                                             residual_location="estimate", residual_scale="model"):
        """Return denoised coordinate ratios under the additive DDF model.

        Joint directions use scalar noise along (-gx, +gy, -gb). The optional
        residual_scale='log_ratio' is a separate, single-coordinate model.
        Shifted technology restrictions and infeasible coordinates are diagnosed.
        """
        from .StoNED import StoNED
        self.stoned = StoNED(self, distribution=distribution, kde_bandwidth=kde_bandwidth,
                             residual_location=residual_location, residual_scale=residual_scale)
        result = self.stoned.get_technical_efficiency_components(method)
        if residual_scale == "log_ratio":
            scale = self.stoned.diagnostics["frontier_scale"]
            coordinate = self.stoned.efficiency_coordinate
            self.stoned.diagnostics.update(self.get_scaled_frontier_diagnostics(scale, coordinate))
            return result
        shift = self.stoned.frontier_shift
        self.stoned.diagnostics.update(self.get_shifted_frontier_diagnostics(shift))
        if not self.stoned.diagnostics["rts_preserved"]:
            warnings.warn("The additive frontier shift changes the first-step intercept "
                          "restriction; its RTS label does not describe the shifted frontier.",
                          RuntimeWarning, stacklevel=2)
        if not self.stoned.diagnostics["weak_disposability_preserved"]:
            warnings.warn("The shifted planes violate weak disposability on the observed "
                          "input hull; inspect the frontier diagnostics.",
                          RuntimeWarning, stacklevel=2)
        return result

    def get_scaled_frontier_diagnostics(self, scale, coordinate):
        """Check the planes after rescaling one coordinate by a positive factor.

        Multiply all coefficients except the active one by scale. This keeps
        its DDF normalization and maps each fitted point to the new frontier.
        """
        tools.assert_optimized(self.optimization_status)
        if not np.isfinite(scale) or scale <= 0:
            raise ValueError("The frontier scale must be positive and finite.")
        alpha = np.zeros(len(self.x)) if self.rts == RTS_CRS else self.get_alpha()
        shifted_alpha = alpha * scale
        delta = self.get_delta() * scale
        name, j = coordinate.split("_")
        if name == "x":
            delta[:, int(j)] = self.get_delta()[:, int(j)]
        margin = shifted_alpha + self.x_original @ delta.T
        tolerance = 1e-7 * max(1.0, float(np.max(np.abs(margin))))
        return {
            "first_stage_rts": self.rts, "rts_preserved": True,
            "weak_disposability_preserved": bool(margin.min() >= -tolerance),
            "minimum_disposal_margin": float(margin.min()),
            "minimum_shifted_intercept": float(shifted_alpha.min()),
            "maximum_shifted_intercept": float(shifted_alpha.max()),
            "disposal_scope": "technology_component_on_observed_input_hull",
        }

    def get_shifted_frontier_diagnostics(self, shift):
        """Check intercept and weak-disposal restrictions after an additive shift."""
        tools.assert_optimized(self.optimization_status)
        alpha = np.zeros(len(self.x)) if self.rts == RTS_CRS else self.get_alpha()
        shifted_alpha = alpha + shift
        tolerance = 1e-7 * max(1.0, float(np.std(self.get_residual())), abs(shift))
        if self.rts == RTS_CRS:
            rts_preserved = np.all(np.abs(shifted_alpha) <= tolerance)
        elif self.rts == RTS_VRS1:
            rts_preserved = np.all(shifted_alpha <= tolerance)
        else:
            rts_preserved = True
        disposal_margin = shifted_alpha + self.x_original @ self.get_delta().T
        return {
            "first_stage_rts": self.rts,
            "rts_preserved": bool(rts_preserved),
            "weak_disposability_preserved": bool(disposal_margin.min() >= -tolerance),
            "minimum_disposal_margin": float(disposal_margin.min()),
            "minimum_shifted_intercept": float(shifted_alpha.min()),
            "maximum_shifted_intercept": float(shifted_alpha.max()),
            "disposal_scope": "technology_component_on_observed_input_hull",
        }

    def get_technical_efficiency(self, method=RED_MOM, distribution="half_normal",
                                 kde_bandwidth=None, residual_location="estimate",
                                 residual_scale="model"):
        """Return the minimum denoised active-coordinate ratio by default."""
        result = self.get_technical_efficiency_components(
            method, distribution=distribution, kde_bandwidth=kde_bandwidth,
            residual_location=residual_location, residual_scale=residual_scale,
        )
        self.TE = result["TE"].to_numpy(dtype=float)
        return self.TE

# -----------------------------------------------------------------------------
# Constraint-generation counterpart
# -----------------------------------------------------------------------------

class CNLSDDFweakG(CNLSDDFweak):
    """Weak-disposability CNLSDDF with sparse / generated constraints.

    This class preserves the public ``CNLSDDFweak(data, sent, ...)`` interface,
    keeps the same regression, translation and weak-disposability logic as
    ``CNLSDDFweak``, and replaces the full pairwise Afriat block by the
    Sweet-spot sparse constraint set used by the G computational method.
    """

    def __init__(self, data, sent, z=None, gy=[1], gx=[1], gb=[1], fun=FUN_PROD,
                rts=RTS_VRS1, deltap=None, gammap=None, kappap=None,
                evalindex=None, refindex=None):
        from .utils import sweet
        from .utils._g_common import cg_pairs, replace_constraint
        super().__init__(data, sent, z=z, gy=gy, gx=gx, gb=gb, fun=fun,
                         rts=rts, deltap=deltap, gammap=gammap, kappap=kappap)
        self.evalindex = evalindex
        self.refindex = refindex
        self.cutactive = sweet.sweet(np.column_stack((self.x, self.b)))
        self.active = np.zeros((len(self.x), len(self.x)))
        self.activeweak = np.zeros((len(self.x), len(self.x)))
        replace_constraint(self, 'afriat_rule', cg_pairs(self.cutactive),
                           self._CNLSDDFweak__afriat_rule(),
                           'active afriat inequality')
        # Keep all cross-observation weak-disposability constraints.

    def optimize(self, email=OPT_LOCAL, solver=OPT_DEFAULT):
        self._optimize_cnls_model(email=email, solver=solver, cet=CET_ADDI)

