"""Main module."""
# import dependencies

from pyomo.environ import ConcreteModel, Set, Var, Objective, minimize, maximize, Constraint, Reals, value
import numpy as np
import pandas as pd
from .constant import RTS_CRS, RTS_VRS, RTS_VRS1, OPT_DEFAULT
from .utils import tools,MB_
from .utils.MB_extensions import FractionalMB
from .core import SolverConfig, select_rows, solve_pyomo_model, validate_rts
import ast
from numbers import Real


class MB():
    def __init__(self, data,sent = "inputvar_np + inputvar_p =outputvar_np + outputvar_p:unoutputvar",  \
                 sx=[[1,1,1],[1,1,1]], sy=[[1],[1]], level=5 ,rts=RTS_VRS1, evalindex=None,refindex=None,
                 output_floor=0.0, *, objective="emission", abatement=None,
                 ratio_output=None, ratio_bad=None, ratio_stage="A"):
        """Material-balance emission, mixed-direction and ratio efficiency.

        Args:
            data (pandas.DataFrame): input pandas.
            sent (str): inputvars=outputvars[: unoutputvars]. e.g.: "K L+ E = Y : CO2" 使用“+”区分非污染和污染投入（或产出）
            sx (list): Input material coefficients. Entries may be constants or
                data column names, e.g. [[0, 0, 's_CO2']] for DMU-specific fuel
                factors. Each evaluated DMU uses its own coefficients; reference
                emissions remain observed. Column-based coefficients require
                observed material balance before optimization. Coefficients for
                variables declared non-polluting must be zero.
            sy (list, optional): Output material coefficients, with the same
                constant/column convention as sx.
            level(int, optional): 返回求的层级。1：只变量化b；2：再变量化x_p；3：再变量化x_np；\
                                                4：再变量化y_p（没有则变量化y_np）；5：再变量化y_np
            rts (String): RTS_VRS or RTS_VRS1 (variable returns to scale),
                or RTS_CRS (constant returns to scale).
            evalindex (String, optional): estimate index. Defaults to None. e.g.: "Year=[2010]"
            refindex (String, optional): reference index. Defaults to None. e.g.: "Year=[2010]"
            output_floor (float): Minimum fraction of each observed non-polluting
                output when that output becomes variable. Use 1.0 to maintain
                production; 0.0 retains the historical shutdown diagnostic.
            objective (str): "emission" (legacy stages), "mixed" (Chapter 9
                mixed-direction efficiency), or "ratio" (Hampf-Rodseth).
                Fractional objectives require common material coefficients;
                level is used only by the emission objective.
            abatement (dict): Map controllable emission names to observed
                removal columns, e.g. {"SO2": "SO2_removed"}. Other emissions
                have zero removal. Material balance includes gross generation.
            ratio_output, ratio_bad (str): Numerator output and denominator
                emission; required when the respective group has multiple items.
            ratio_stage (str): "F" fixes inputs and prohibits output reduction;
                "O" fixes inputs and allows output adjustment; "A" also allows
                input adjustment. Other outputs and emissions stay observed.
        """
        # Initialize DEA model
        tools.assert_unique_index(data)
        self.data=data
        # self.year = year
        self.sent = sent
        # self.tlt=pd.Series(self.year).drop_duplicates().sort_values()
        self.rts = validate_rts(rts, {RTS_CRS, RTS_VRS, RTS_VRS1})
        self.evalindex = evalindex
        self.refindex = refindex
        if objective not in ("emission", "mixed", "ratio"):
            raise ValueError("objective must be 'emission', 'mixed', or 'ratio'")
        if ratio_stage not in ("F", "O", "A"):
            raise ValueError("ratio_stage must be 'F', 'O', or 'A'")
        if objective != "ratio" and (ratio_output is not None or ratio_bad is not None
                                      or ratio_stage != "A"):
            raise ValueError("ratio options require objective='ratio'")
        self.objective = objective
        self.ratio_output, self.ratio_bad = ratio_output, ratio_bad
        self.ratio_stage = ratio_stage

        # The parser checks the variable layout; column values are resolved by row.
        sx_layout = [[1.0 if isinstance(v, str) else v for v in row] for row in sx]
        sy_layout = [[1.0 if isinstance(v, str) else v for v in row] for row in sy]
        self.inputvars_np, self.inputvars_p,self.outputvars_np,\
            self.outputvars_p,self.unoutputvars, _, _,self.level = tools.split_MB(
                self.sent, sx_layout, sy_layout, level if objective == "emission" else 1)
        self.abatement = MB_.validate_abatement(abatement, self.unoutputvars)
        self.sx, self.sy = sx, sy
        self._column_coefficients = any(isinstance(v, str) for spec in (sx, sy)
                                       for row in spec for v in row)
        if (isinstance(output_floor, bool) or not isinstance(output_floor, Real)
                or not np.isfinite(output_floor) or not 0 <= output_floor <= 1):
            raise ValueError("output_floor must be a finite number between 0 and 1")
        if output_floor > 0 and self.outputvars_np is None:
            raise ValueError("output_floor requires a non-polluting desirable output")
        self.output_floor = float(output_floor)
        if objective != "emission" and output_floor != 0:
            raise ValueError("output_floor applies only to objective='emission'")

    def check_balance(self, *, strict=True, rtol=1e-6, atol=1e-8):
        """Return observed minus implied emissions for evaluation/reference rows.

        Column-based coefficients are resolved at each observed row, including
        reference rows. They are not replaced by the evaluated DMU's coefficients.
        A successful check establishes accounting compatibility, not independent
        validation of factors that were inferred from the same emissions data.
        """
        if not np.isfinite([rtol, atol]).all() or min(rtol, atol) < 0:
            raise ValueError("Balance tolerances must be finite and nonnegative")
        frames = [select_rows(self.data, selector, name) for selector, name in
                  [(self.evalindex, "evalindex"), (self.refindex, "refindex")]]
        frame = pd.concat(frames)
        frame = frame.loc[~frame.index.duplicated()]
        inputs = self.inputvars_np + self.inputvars_p
        outputs = (self.outputvars_np or []) + (self.outputvars_p or [])
        sx = MB_.coefficient_values(self.sx, frame, len(self.unoutputvars), len(inputs), "sx",
                                    nonpolluting=len(self.inputvars_np))
        implied = np.einsum("nmk,nk->nm", sx, frame[inputs].to_numpy(float))
        if outputs:
            sy = MB_.coefficient_values(self.sy, frame, len(self.unoutputvars), len(outputs), "sy",
                                        nonpolluting=len(self.outputvars_np or []))
            implied -= np.einsum("nml,nl->nm", sy, frame[outputs].to_numpy(float))
        observed = frame[self.unoutputvars].to_numpy(float)
        implied -= MB_.abatement_values(self.abatement, frame, self.unoutputvars)
        if not np.isfinite(implied).all() or not np.isfinite(observed).all():
            raise ValueError("Material balance requires finite data and coefficients")
        compatible = np.isclose(observed, implied, rtol=rtol, atol=atol).all(axis=1)
        if strict and not compatible.all():
            raise ValueError(
                f"Material balance is incompatible in {int((~compatible).sum())} "
                f"of {len(frame)} evaluation/reference observations; inspect "
                "check_balance(strict=False) before using an approximate scenario"
            )
        return pd.DataFrame(observed - implied, index=frame.index, columns=self.unoutputvars)

    def _backend_spec(self):
        """Return the legacy MB backend class and its variable-group arguments."""
        shared_args = [self.unoutputvars, self.sx, self.sy, self.rts,
                       self.level, self.evalindex, self.refindex]
        if self.outputvars_np is not None and self.outputvars_p is not None:
            return MB_.MB1111, [
                self.inputvars_np, self.inputvars_p,
                self.outputvars_np, self.outputvars_p, *shared_args
            ]
        if self.outputvars_np is not None:
            return MB_.MB1110, [
                self.inputvars_np, self.inputvars_p,
                self.outputvars_np, *shared_args
            ]
        if self.outputvars_p is not None:
            return MB_.MB1101, [
                self.inputvars_np, self.inputvars_p,
                self.outputvars_p, *shared_args
            ]
        return MB_.MB1100, [self.inputvars_np, self.inputvars_p, *shared_args]

    def _make_backend(self):
        if self.objective != "emission":
            return FractionalMB(self)
        backend_class, args = self._backend_spec()
        backend = backend_class(self.data, *args, abatement=self.abatement)
        if self.output_floor > 0:
            for index, model in backend._models.items():
                if not hasattr(model, "objy_np"):
                    continue
                for lnp in model.Lnp:
                    observed = float(backend.y_np.loc[index, backend.ycol_np[lnp]])
                    if not np.isfinite(observed) or observed < 0:
                        raise ValueError("output_floor requires finite nonnegative outputs")
                    model.objy_np[lnp].setlb(self.output_floor * observed)
        return backend

    def optimize(self, solver=OPT_DEFAULT, dmu="1"):
        self._solved_backend = None
        if self._column_coefficients or self.abatement or self.objective != "emission":
            self.check_balance()
        backend = self._make_backend()
        result = backend.optimize(solver=solver)
        if result.optimization_status.eq("ok").all():
            self._solved_backend = backend
        return result, backend.info(dmu=dmu)

    def projection_balance(self, *, rtol=1e-6, atol=1e-8):
        """Audit solved targets and weighted reference material flows.

        Emission-model FI effective inputs exclude technical slacks; later stages
        use optimized input targets. Fractional models use recovered targets.
        Removal activities are deducted from gross material generation.
        Reference activities retain their own factors.
        A prior successful optimize() call and compatible observed data are required.
        """
        backend = getattr(self, "_solved_backend", None)
        if backend is None:
            raise RuntimeError("projection_balance requires successful optimization")
        self.check_balance(rtol=rtol, atol=atol)
        if self.objective != "emission":
            return backend.projection_balance(rtol=rtol, atol=atol)
        ref = select_rows(self.data, self.refindex, "refindex")
        inputs = self.inputvars_np + self.inputvars_p
        outputs = (self.outputvars_np or []) + (self.outputvars_p or [])
        sx_ref = MB_.coefficient_values(self.sx, ref, len(self.unoutputvars), len(inputs), "sx",
                                        nonpolluting=len(self.inputvars_np))
        ref_implied = np.einsum("nmk,nk->nm", sx_ref, ref[inputs].to_numpy(float))
        if outputs:
            sy_ref = MB_.coefficient_values(self.sy, ref, len(self.unoutputvars), len(outputs), "sy",
                                            nonpolluting=len(self.outputvars_np or []))
            ref_implied -= np.einsum("nml,nl->nm", sy_ref, ref[outputs].to_numpy(float))
        ref_abatement = MB_.abatement_values(self.abatement, ref, self.unoutputvars)
        ref_implied -= ref_abatement
        records = []
        for index, model in backend._models.items():
            weights = np.array([value(model.lamda[j]) for j in ref.index])
            xp = np.array([value(model.objx_p[k]) if self.level >= 2 else
                           float(backend.x_p.loc[index].iloc[k]) - value(model.thetax_p[k])
                           for k in model.Kp])
            sx = backend._sx_by_dmu[index][:, len(self.inputvars_np):]
            implied = sx @ xp
            if self.outputvars_p:
                yp = np.array([value(model.objy_p[l]) if self.level >= 4 else
                               float(backend.y_p.loc[index].iloc[l]) + value(model.thetay_p[l])
                               for l in model.Lp])
                sy = backend._sy_by_dmu[index][:, len(self.outputvars_np or []):]
                implied -= sy @ yp
            target = np.array([value(model.objb[m]) for m in model.B])
            if self.abatement:
                effective_abatement = backend._abatement_by_dmu[index] + np.array(
                    [value(model.thetaa[m]) for m in model.B])
                implied -= effective_abatement
            observed_reference = weights @ ref[self.unoutputvars].to_numpy(float)
            implied_reference = weights @ ref_implied
            if (not np.isclose(target, implied, rtol=rtol, atol=atol).all()
                    or not np.isclose(observed_reference, implied_reference, rtol=rtol, atol=atol).all()):
                raise ValueError(f"Projected material balance is incompatible for DMU {index!r}")
            for m, pollutant in enumerate(self.unoutputvars):
                record = {"dmu": index, "pollutant": pollutant,
                          "target_emission": target[m], "implied_emission": implied[m],
                          "target_residual": target[m] - implied[m],
                          "reference_emission": observed_reference[m],
                          "reference_implied_emission": implied_reference[m],
                          "reference_residual": observed_reference[m] - implied_reference[m]}
                record.update({f"effective_input_{name}": xp[k]
                               for k, name in enumerate(self.inputvars_p)})
                if self.abatement:
                    record.update(effective_abatement=effective_abatement[m],
                                  reference_abatement=float(weights @ ref_abatement[:, m]))
                if self.outputvars_np:
                    record.update({f"reference_output_{name}": float(weights @ ref[name].to_numpy(float))
                                   for name in self.outputvars_np})
                records.append(record)
        return pd.DataFrame(records).set_index(["dmu", "pollutant"])

    def ratio_decomposition(self, solver=OPT_DEFAULT):
        """Solve F/O/A and return REM = WRE * ARE * IRE, plus output targets.

        All stages use identical reference rows, coefficients and scale. Failed
        stages retain their status and undefined ratios remain NaN. Targets are
        one optimal solution; CRS stage A need not identify a unique scale.
        """
        if self.objective != "ratio":
            raise ValueError("ratio_decomposition requires objective='ratio'")
        result = pd.DataFrame()
        for stage in ("F", "O", "A"):
            model = MB(self.data, sent=self.sent, sx=self.sx, sy=self.sy, rts=self.rts,
                       evalindex=self.evalindex, refindex=self.refindex,
                       objective="ratio", abatement=self.abatement,
                       ratio_output=self.ratio_output, ratio_bad=self.ratio_bad,
                       ratio_stage=stage)
            frame, _ = model.optimize(solver=solver)
            if frame.optimization_status.eq("ok").all():
                model.projection_balance()
            result[f"status_{stage}"] = frame.optimization_status
            result[f"rho_{stage}"] = frame["ratio"]
            for column in frame.columns:
                if column.startswith("target_") or column == "output_ratio":
                    result[f"{column}_{stage}"] = frame[column]
            result["rho_0"] = frame["observed_ratio"]
        result["WRE"] = result.rho_F / result.rho_0
        result["ARE"] = result.rho_O / result.rho_F.where(result.rho_F > 0)
        result["IRE"] = result.rho_A / result.rho_O.where(result.rho_O > 0)
        result["REM"] = result.rho_A / result.rho_0
        return result

    def info(self, dmu="all"):
        return self._make_backend().info(dmu=dmu)



class _PanelMBBase(MB):
    """Shared object-oriented base for panel material-balance models."""

    _has_objx = False
    _has_objy = False
    _has_theta = False
    _objective_sense = minimize
    _objective_component = "thetab"
    _include_var_undesirable = False
    _print_all_info = True

    def __init__(self, data, year, sent="inputvar=outputvar", sx=[[1, 1, 1], [1, 1, 1]],
                 sy=[[1], [1]], rts=RTS_VRS1, evalindex=None, refindex=None):
        tools.assert_unique_index(data)
        self.data = data
        self.year = year
        self.sent = sent
        self.tlt = pd.Series(self.year).drop_duplicates().sort_values().reset_index(drop=True)
        self.inputvars, self.outputvars, self.unoutputvars = self._parse_sent(sent)
        self.sx, self.sy = sx, sy
        self.rts = rts
        self.evalindex = evalindex
        self.refindex = refindex
        self.y, self.x, self.b = self._select_data(evalindex)
        self.yref, self.xref, self.bref = self._select_data(refindex)
        self.xcol = self.x.columns
        self.ycol = self.y.columns
        self.bcol = self.b.columns if self.b is not None else None
        self.I = self.x.index
        self._models = {}
        self.__modeldict = self._models
        for i in self.I:
            self.I0 = i
            self._models[i] = self._build_model()

    @staticmethod
    def _parse_sent(sent):
        left, right = sent.split('=', 1)
        inputvars = [item for item in left.strip().split() if item]
        if ':' in right:
            output_part, unoutput_part = right.split(':', 1)
            outputvars = [item for item in output_part.strip().split() if item]
            unoutputvars = [item for item in unoutput_part.strip().split() if item]
        else:
            outputvars = [item for item in right.strip().split() if item]
            unoutputvars = None
        return inputvars, outputvars, unoutputvars or None

    def _select_data(self, selector):
        if selector is not None:
            varname, raw_values = selector.split('=', 1)
            values = ast.literal_eval(raw_values)
            if not isinstance(values, (list, tuple, set, pd.Index, np.ndarray)):
                values = [values]
            frame = self.data.loc[self.data[varname.strip()].isin(values)]
        else:
            frame = self.data
        y = frame.loc[:, self.outputvars]
        x = frame.loc[:, self.inputvars]
        b = frame.loc[:, self.unoutputvars] if self.unoutputvars is not None else None
        return y, x, b

    def _build_model(self):
        model = ConcreteModel()
        model.I2 = Set(initialize=self.xref.index)
        model.K = Set(initialize=range(len(self.x.iloc[0])))
        model.L = Set(initialize=range(len(self.y.iloc[0])))
        if self.b is not None:
            model.B = Set(initialize=range(len(self.b.iloc[0])))
        self._add_variables(model)
        model.objective = Objective(rule=self._objective_rule(), sense=self._objective_sense,
                                    doc='objective function')
        model.input = Constraint(model.K, rule=self._input_rule(), doc='input constraint')
        model.output = Constraint(model.L, rule=self._output_rule(), doc='output constraint')
        if self.b is not None:
            model.undesirable_output = Constraint(
                model.B, rule=self._undesirable_output_rule(), doc='undesirable output constraint'
            )
            model.mb = Constraint(model.B, rule=self._mb_rule(), doc='material balance constraint')
        if self.rts == RTS_VRS1:
            model.vrs = Constraint(rule=self._vrs_rule(), doc='various return to scale rule')
        return model

    def _add_variables(self, model):
        if self._has_objx:
            model.objx = Var(model.K, bounds=(0.0, None), within=Reals, doc='object x')
        if self._has_objy:
            model.objy = Var(model.L, bounds=(0.0, None), within=Reals, doc='object y')
        model.thetax = Var(model.K, bounds=(0.0, None), doc='slack x')
        model.thetay = Var(model.L, bounds=(0.0, None), doc='slack y')
        if self.b is not None:
            model.thetab = Var(model.B, bounds=(0.0, None), doc='slack b')
            if self._has_theta:
                model.theta = Var(model.B, bounds=(0.0, None), within=Reals, doc='object b')
        model.lamda = Var(model.I2, bounds=(0.0, None), within=Reals, doc='intensity variables')

    def _objective_rule(self):
        def objective_rule(model):
            component = getattr(model, self._objective_component)
            return sum(component[b] for b in model.B)
        return objective_rule

    def _input_rhs(self, model, k):
        return model.objx[k] if self._has_objx else self.x.loc[self.I0, self.xcol[k]]

    def _output_rhs(self, model, l):
        return model.objy[l] if self._has_objy else self.y.loc[self.I0, self.ycol[l]]

    def _undesirable_rhs(self, model, b):
        return model.theta[b] if self._has_theta else self.b.loc[self.I0, self.bcol[b]]

    def _input_rule(self):
        def input_rule(model, k):
            return sum(model.lamda[i2] * self.xref.loc[i2, self.xcol[k]] for i2 in model.I2) \
                + model.thetax[k] == self._input_rhs(model, k)
        return input_rule

    def _output_rule(self):
        def output_rule(model, l):
            return sum(model.lamda[i2] * self.yref.loc[i2, self.ycol[l]] for i2 in model.I2) \
                - model.thetay[l] == self._output_rhs(model, l)
        return output_rule

    def _undesirable_output_rule(self):
        def undesirable_output_rule(model, b):
            return sum(model.lamda[i2] * self.bref.loc[i2, self.bcol[b]] for i2 in model.I2) \
                + model.thetab[b] == self._undesirable_rhs(model, b)
        return undesirable_output_rule

    def _x_gap(self, model, k):
        if self._has_objx:
            return model.thetax[k] + self.x.loc[self.I0, self.xcol[k]] - model.objx[k]
        return model.thetax[k]

    def _y_gap(self, model, l):
        if self._has_objy:
            return model.thetay[l] + model.objy[l] - self.y.loc[self.I0, self.ycol[l]]
        return model.thetay[l]

    def _mb_rhs(self, model, b):
        return model.thetab[b]

    def _mb_rule(self):
        def mb_rule(model, b):
            return sum(self.sx[b][k] * self._x_gap(model, k) for k in model.K) \
                + sum(self.sy[b][l] * self._y_gap(model, l) for l in model.L) == self._mb_rhs(model, b)
        return mb_rule

    def _vrs_rule(self):
        def vrs_rule(model):
            return sum(model.lamda[i2] for i2 in model.I2) == 1
        return vrs_rule

    def optimize(self, solver=OPT_DEFAULT):
        data2 = pd.DataFrame()
        obj, theta, thetax, thetay, thetab, lamda = {}, {}, {}, {}, {}, {}
        config = SolverConfig(solver=solver)
        for ind, problem in self._models.items():
            outcome = solve_pyomo_model(problem, config=config, strict=False)
            data2.loc[ind, "optimization_status"] = outcome.legacy_status
            if outcome.ok:
                obj[ind] = problem.objective()
                if self._include_var_undesirable:
                    theta[ind] = np.asarray(list(problem.theta[:].value))
                thetax[ind] = np.asarray(list(problem.thetax[:].value))
                thetay[ind] = np.asarray(list(problem.thetay[:].value))
                if self.b is not None:
                    thetab[ind] = np.asarray(list(problem.thetab[:].value))
                lamda[ind] = np.asarray(list(problem.lamda[:].value))
            else:
                obj[ind] = np.nan
                if self._include_var_undesirable:
                    theta[ind] = np.full(len(list(problem.B)), np.nan)
                thetax[ind] = np.full(len(list(problem.K)), np.nan)
                thetay[ind] = np.full(len(list(problem.L)), np.nan)
                if self.b is not None:
                    thetab[ind] = np.full(len(list(problem.B)), np.nan)
                lamda[ind] = np.full(len(list(problem.I2)), np.nan)

        obj_df = pd.DataFrame(obj, index=["obj"]).T
        pieces = []
        if self._include_var_undesirable:
            theta_df = pd.DataFrame(theta).T
            theta_df.columns = theta_df.columns.map(lambda b: "var Undesirable" if len(theta_df.columns) == 1 else "var Undesirable" + str(b))
            if len(theta_df.columns) == 1:
                theta_df.columns = ["var Undesirable"]
            pieces.append(theta_df)
        thetax_df = pd.DataFrame(thetax).T
        thetax_df.columns = thetax_df.columns.map(lambda x: "Input" + str(x) + "'s slack")
        thetay_df = pd.DataFrame(thetay).T
        thetay_df.columns = thetay_df.columns.map(lambda y: "Output" + str(y) + "'s slack")
        pieces.extend([thetax_df, thetay_df])
        if self.b is not None:
            thetab_df = pd.DataFrame(thetab).T
            thetab_df.columns = thetab_df.columns.map(lambda b: "Undesirable Output" + str(b) + "'s slack")
            pieces.append(thetab_df)
        theta_all = pd.concat(pieces, axis=1)
        lamda_df = pd.DataFrame(lamda).T
        lamda_df.columns = lamda_df.columns.map(lambda x: "lamda" + str(x))
        data3 = pd.concat([data2, obj_df], axis=1)
        data3 = pd.concat([data3, theta_all], axis=1)
        return data3

    def info(self, dmu="all"):
        if dmu == "all":
            if self._print_all_info:
                for ind, problem in self._models.items():
                    print(ind, "\n", problem.pprint())
            return None
        key = dmu
        if key not in self._models:
            try:
                key = int(dmu)
            except (TypeError, ValueError):
                pass
        if key in self._models:
            print(self._models[key].pprint())
        else:
            print(f"DMU '{dmu}' not found in the evaluated set.")
        return None


class _MBThetaMixin:
    _has_theta = True
    _objective_sense = minimize
    _objective_component = "theta"
    _include_var_undesirable = True

    def _undesirable_rhs(self, model, b):
        return model.theta[b]

    def _mb_rhs(self, model, b):
        return self.b.loc[self.I0, self.bcol[b]] - model.theta[b]


class MBx(_MBThetaMixin, _PanelMBBase):
    """Input-side material-balance panel model."""
    _has_objx = True
    _has_objy = False
    _print_all_info = False


class MBx2(MBx):
    """Backward-compatible alias of :class:`MBx`."""
    _print_all_info = True


class MBxy(_MBThetaMixin, _PanelMBBase):
    """Input-output material-balance panel model with variable bad output target."""
    _has_objx = True
    _has_objy = True

    def _mb_rhs(self, model, b):
        return model.thetab[b] + self.b.loc[self.I0, self.bcol[b]] - model.theta[b]


class MBxy2(_PanelMBBase):
    """Input-output material-balance panel model with fixed bad output."""
    _has_objx = True
    _has_objy = True
    _objective_sense = maximize
    _objective_component = "thetab"


class MB2(_PanelMBBase):
    """Simplified material-balance panel model with observed input/output targets."""
    _has_objx = False
    _has_objy = False
    _objective_sense = maximize
    _objective_component = "thetab"

