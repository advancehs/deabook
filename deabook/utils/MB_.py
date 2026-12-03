"""Object-oriented backend for the basic material-balance DEA model.

The public :class:`deabook.DEAmb.MB` entry point historically dispatches to four
internal classes named by whether non-polluting and polluting desirable outputs
are present: ``MB1111``, ``MB1110``, ``MB1101`` and ``MB1100``.  The old file
implemented those four cases by copy-pasting almost the same Pyomo model.  This
module keeps the old class names, constructor signatures and result columns, but
moves the shared model lifecycle into ``_BasicMBBase``.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
from collections.abc import Mapping
from pyomo.environ import ConcreteModel, Constraint, Objective, Reals, Set, Var, minimize, value

from ..constant import OPT_DEFAULT, RTS_CRS, RTS_VRS, RTS_VRS1
from ..core import SolverConfig, select_rows, solve_pyomo_model, validate_rts


def validate_abatement(spec, pollutants):
    """Map each controllable pollutant to its own observed removal column."""
    if spec is None:
        return {}
    if not isinstance(spec, Mapping):
        raise ValueError("abatement must map emission names to removal column names")
    if any(name not in pollutants for name in spec):
        raise ValueError("abatement keys must be emission names declared in sent")
    if any(not isinstance(column, str) or not column for column in spec.values()):
        raise ValueError("abatement values must be nonempty column names")
    if len(set(spec.values())) != len(spec):
        raise ValueError("Each pollutant requires a separate abatement column")
    return dict(spec)


def abatement_values(spec, frame, pollutants):
    values = np.zeros((len(frame), len(pollutants)))
    for m, name in enumerate(pollutants):
        if name in spec:
            column = spec[name]
            if column not in frame.columns:
                raise ValueError(f"Abatement column {column!r} not found")
            values[:, m] = frame[column].to_numpy(float)
    if not np.isfinite(values).all() or (values < 0).any():
        raise ValueError("Abatement data must be finite and nonnegative")
    return values


def coefficient_values(spec, frame, pollutants, variables, name, *, nonpolluting=0):
    """Resolve constant or column-based coefficients, preserving frame order."""
    matrix = np.asarray(spec, dtype=object)
    if matrix.shape != (pollutants, variables):
        raise ValueError(f"{name} must have shape ({pollutants}, {variables})")
    values = np.empty((len(frame), pollutants, variables), dtype=float)
    for m in range(pollutants):
        for k in range(variables):
            entry = matrix[m, k]
            if isinstance(entry, str):
                if entry not in frame.columns:
                    raise ValueError(f"{name} coefficient column {entry!r} not found")
                entry = frame[entry].to_numpy(dtype=float)
            values[:, m, k] = entry
    if not np.isfinite(values).all() or (values < 0).any():
        raise ValueError(f"{name} coefficients must be finite and nonnegative")
    if np.any(values[:, :, :nonpolluting] != 0):
        raise ValueError(
            f"{name} coefficients for non-polluting variables must be zero; "
            "declare material-carrying variables in the polluting group in sent"
        )
    return values


class _BasicMBBase:
    """Shared implementation for ``MB1111``/``MB1110``/``MB1101``/``MB1100``.

    Subclasses only normalize their historical positional arguments into the
    four optional variable groups.  The base class preserves the old Pyomo
    component names (``Knp``, ``Kp``, ``Lp``, ``Lnp``, ``objb`` and so on), the
    ``level``-controlled variable targets, and the compact result table returned
    by ``optimize``.
    """

    def _init_basic_mb(
        self,
        data,
        inputvars_np,
        inputvars_p,
        outputvars_np,
        outputvars_p,
        unoutputvars,
        sx,
        sy,
        rts,
        level,
        evalindex,
        refindex,
        abatement=None,
    ):
        self.data = data
        self.inputvars_np = list(inputvars_np)
        self.inputvars_p = list(inputvars_p)
        self.outputvars_np = None if outputvars_np is None else list(outputvars_np)
        self.outputvars_p = None if outputvars_p is None else list(outputvars_p)
        self.unoutputvars = list(unoutputvars)
        self.sx = sx
        self.sy = sy
        self.rts = validate_rts(rts, {RTS_CRS, RTS_VRS, RTS_VRS1})
        self.level = level
        self.evalindex = evalindex
        self.refindex = refindex
        self.abatement = validate_abatement(abatement, self.unoutputvars)

        self.sx_np = np.asarray(self.sx, dtype=object)[:, : len(self.inputvars_np)]
        self.sx_p = np.asarray(self.sx, dtype=object)[:, len(self.inputvars_np) :]
        if self.outputvars_np is None:
            self.sy_np = None
            self.sy_p = np.asarray(self.sy, dtype=object) if self.outputvars_p is not None else None
        else:
            split_at = len(self.outputvars_np)
            self.sy_np = np.asarray(self.sy, dtype=object)[:, :split_at]
            self.sy_p = np.asarray(self.sy, dtype=object)[:, split_at:] if self.outputvars_p is not None else None

        eval_df = select_rows(self.data, self.evalindex, "evalindex")
        ref_df = select_rows(self.data, self.refindex, "refindex")
        self._abatement_by_dmu = dict(zip(eval_df.index, abatement_values(
            self.abatement, eval_df, self.unoutputvars)))
        self._abatement_ref = pd.DataFrame(
            abatement_values(self.abatement, ref_df, self.unoutputvars), index=ref_df.index)
        sx_values = coefficient_values(self.sx, eval_df, len(self.unoutputvars),
                                       len(self.inputvars_np) + len(self.inputvars_p), "sx",
                                       nonpolluting=len(self.inputvars_np))
        self._sx_by_dmu = dict(zip(eval_df.index, sx_values))
        if self._has_y_np or self._has_y_p:
            sy_values = coefficient_values(self.sy, eval_df, len(self.unoutputvars),
                                           len(self.outputvars_np or []) + len(self.outputvars_p or []), "sy",
                                           nonpolluting=len(self.outputvars_np or []))
            self._sy_by_dmu = dict(zip(eval_df.index, sy_values))
        self._assign_frames(eval_df, ref_df)
        self._build_all_models()

    @property
    def _has_y_np(self):
        return self.outputvars_np is not None

    @property
    def _has_y_p(self):
        return self.outputvars_p is not None

    @property
    def _output_np_variable_level(self):
        return 5 if self._has_y_p else 4

    def _assign_frames(self, eval_df, ref_df):
        self.x_p = eval_df.loc[:, self.inputvars_p]
        self.x_np = eval_df.loc[:, self.inputvars_np]
        self.b = eval_df.loc[:, self.unoutputvars]
        self.xref_p = ref_df.loc[:, self.inputvars_p]
        self.xref_np = ref_df.loc[:, self.inputvars_np]
        self.bref = ref_df.loc[:, self.unoutputvars]

        if self._has_y_np:
            self.y_np = eval_df.loc[:, self.outputvars_np]
            self.yref_np = ref_df.loc[:, self.outputvars_np]
            self.ycol_np = self.y_np.columns
        else:
            self.y_np = None
            self.yref_np = None
            self.ycol_np = None

        if self._has_y_p:
            self.y_p = eval_df.loc[:, self.outputvars_p]
            self.yref_p = ref_df.loc[:, self.outputvars_p]
            self.ycol_p = self.y_p.columns
        else:
            self.y_p = None
            self.yref_p = None
            self.ycol_p = None

        self.xcol_p = self.x_p.columns
        self.xcol_np = self.x_np.columns
        self.bcol = self.b.columns
        self.I = self.x_p.index

    def _build_all_models(self):
        self.__modeldict = {}
        self._models = self.__modeldict
        for i in self.I:
            self.I0 = i
            self.__modeldict[i] = self._build_model()

    def _build_model(self):
        model = ConcreteModel()
        model.I2 = Set(initialize=self.xref_p.index)
        model.Knp = Set(initialize=range(len(self.xcol_np)))
        model.Kp = Set(initialize=range(len(self.xcol_p)))
        if self._has_y_np:
            model.Lnp = Set(initialize=range(len(self.ycol_np)))
        if self._has_y_p:
            model.Lp = Set(initialize=range(len(self.ycol_p)))
        model.B = Set(initialize=range(len(self.bcol)))

        model.thetax_p = Var(model.Kp, bounds=(0.0, None), doc="slack x_p")
        model.thetax_np = Var(model.Knp, bounds=(0.0, None), doc="slack x_np")
        if self._has_y_p:
            model.thetay_p = Var(model.Lp, bounds=(0.0, None), doc="slack y_p")
        if self._has_y_np:
            model.thetay_np = Var(model.Lnp, bounds=(0.0, None), doc="slack y_np")
        model.thetab = Var(model.B, bounds=(0.0, None), doc="slack b")
        model.objb = Var(model.B, bounds=(0.0, None), within=Reals, doc="object b")

        if self.level >= 2:
            model.objx_p = Var(model.Kp, bounds=(0.0, None), within=Reals, doc="object x_p")
        if self.level >= 3:
            model.objx_np = Var(model.Knp, bounds=(0.0, None), within=Reals, doc="object x_np")
        if self._has_y_p and self.level >= 4:
            model.objy_p = Var(model.Lp, bounds=(0.0, None), within=Reals, doc="object y_p")
        if self._has_y_np and self.level >= self._output_np_variable_level:
            model.objy_np = Var(model.Lnp, bounds=(0.0, None), within=Reals, doc="object y_np")

        model.lamda = Var(model.I2, bounds=(0.0, None), within=Reals, doc="intensity variables")
        if self.abatement:
            model.thetaa = Var(model.B, bounds=(0.0, None), doc="reference removal gain")
            model.abatement = Constraint(model.B, rule=lambda model, m:
                sum(model.lamda[j] * self._abatement_ref.loc[j, m] for j in model.I2)
                - model.thetaa[m] == self._abatement_by_dmu[self.I0][m])
        model.objective = Objective(rule=self._objective_rule(), sense=minimize, doc="objective function")
        model.input_np = Constraint(model.Knp, rule=self._input_np_rule(), doc="input_np constraint")
        model.input_p = Constraint(model.Kp, rule=self._input_p_rule(), doc="input_p constraint")
        if self._has_y_np:
            model.output_np = Constraint(model.Lnp, rule=self._output_np_rule(), doc="output_np constraint")
        if self._has_y_p:
            model.output_p = Constraint(model.Lp, rule=self._output_p_rule(), doc="output_p constraint")
        model.undesirable_output = Constraint(model.B, rule=self._undesirable_output_rule(), doc="undesirable output constraint")
        model.mb = Constraint(model.B, rule=self._mb_rule(), doc="material balance constraint")
        if self.rts in (RTS_VRS, RTS_VRS1):
            model.vrs = Constraint(rule=self._vrs_rule(), doc="various return to scale rule")
        return model

    def _objective_rule(self):
        def objective_rule(model):
            return sum(model.objb[b] for b in model.B)

        return objective_rule

    def _input_p_rhs(self, model, kp):
        if self.level >= 2:
            return model.objx_p[kp]
        return self.x_p.loc[self.I0, self.xcol_p[kp]]

    def _input_np_rhs(self, model, knp):
        if self.level >= 3:
            return model.objx_np[knp]
        return self.x_np.loc[self.I0, self.xcol_np[knp]]

    def _output_p_rhs(self, model, lp):
        if self.level >= 4:
            return model.objy_p[lp]
        return self.y_p.loc[self.I0, self.ycol_p[lp]]

    def _output_np_rhs(self, model, lnp):
        if self.level >= self._output_np_variable_level:
            return model.objy_np[lnp]
        return self.y_np.loc[self.I0, self.ycol_np[lnp]]

    def _input_p_rule(self):
        def input_p_rule(model, kp):
            return sum(model.lamda[i2] * self.xref_p.loc[i2, self.xcol_p[kp]] for i2 in model.I2) + model.thetax_p[kp] == self._input_p_rhs(model, kp)

        return input_p_rule

    def _input_np_rule(self):
        def input_np_rule(model, knp):
            return sum(model.lamda[i2] * self.xref_np.loc[i2, self.xcol_np[knp]] for i2 in model.I2) + model.thetax_np[knp] == self._input_np_rhs(model, knp)

        return input_np_rule

    def _output_p_rule(self):
        def output_p_rule(model, lp):
            return sum(model.lamda[i2] * self.yref_p.loc[i2, self.ycol_p[lp]] for i2 in model.I2) - model.thetay_p[lp] == self._output_p_rhs(model, lp)

        return output_p_rule

    def _output_np_rule(self):
        def output_np_rule(model, lnp):
            return sum(model.lamda[i2] * self.yref_np.loc[i2, self.ycol_np[lnp]] for i2 in model.I2) - model.thetay_np[lnp] == self._output_np_rhs(model, lnp)

        return output_np_rule

    def _undesirable_output_rule(self):
        def undesirable_output_rule(model, b):
            return sum(model.lamda[i2] * self.bref.loc[i2, self.bcol[b]] for i2 in model.I2) + model.thetab[b] == model.objb[b]

        return undesirable_output_rule

    def _input_pollution_gap(self, model, kp):
        if self.level >= 2:
            return self.x_p.loc[self.I0, self.xcol_p[kp]] - model.objx_p[kp]
        return model.thetax_p[kp]

    def _output_pollution_gap(self, model, lp):
        if self.level >= 4:
            return model.objy_p[lp] - self.y_p.loc[self.I0, self.ycol_p[lp]]
        return model.thetay_p[lp]

    def _mb_lhs(self, model, b):
        sx = self._sx_by_dmu[self.I0][b, len(self.inputvars_np):]
        input_term = sum(sx[kp] * self._input_pollution_gap(model, kp) for kp in model.Kp)
        if self._has_y_p:
            sy = self._sy_by_dmu[self.I0][b, len(self.outputvars_np or []):]
            output_term = sum(sy[lp] * self._output_pollution_gap(model, lp) for lp in model.Lp)
        else:
            output_term = 0
        return input_term + output_term

    def _mb_rule(self):
        def mb_rule(model, b):
            removal_gain = model.thetaa[b] if self.abatement else 0
            return self._mb_lhs(model, b) == self.b.loc[self.I0, self.bcol[b]] - model.objb[b] - removal_gain

        return mb_rule

    def _vrs_rule(self):
        def vrs_rule(model):
            return sum(model.lamda[i2] for i2 in model.I2) == 1

        return vrs_rule

    def optimize(self, solver=OPT_DEFAULT):
        data2 = pd.DataFrame()
        obj = {}
        objb = {}
        config = SolverConfig(solver=solver)
        for ind, problem in self.__modeldict.items():
            outcome = solve_pyomo_model(problem, config=config, strict=False)
            data2.loc[ind, "optimization_status"] = outcome.legacy_status
            if outcome.ok:
                obj[ind] = value(problem.objective)
                objb[ind] = [value(problem.objb[b]) for b in problem.B]
            else:
                obj[ind] = np.nan
                objb[ind] = [np.nan for _ in problem.B]
            if self.abatement:
                for m, name in enumerate(self.unoutputvars):
                    gain = value(problem.thetaa[m]) if outcome.ok else np.nan
                    observed = self._abatement_by_dmu[ind][m]
                    effective = observed + gain
                    data2.loc[ind, f"abatement_gain_{name}"] = gain
                    data2.loc[ind, f"effective_abatement_{name}"] = effective
                    data2.loc[ind, f"abatement_efficiency_{name}"] = (
                        observed / effective if effective > 0 else np.nan)

        obj_df = pd.DataFrame(obj, index=["obj"]).T
        objb_df = pd.DataFrame(objb).T
        if len(objb_df.columns) == 1:
            objb_df.columns = ["best of Undesirable"]
        else:
            objb_df.columns = [f"best of Undesirable{b}" for b in objb_df.columns]
        return pd.concat([data2, obj_df, objb_df], axis=1)

    def info(self, dmu="all"):
        """Keep the historical quiet ``info`` behaviour for these internals."""
        return None


class MB1111(_BasicMBBase):
    """Basic MB model with ``x_np + x_p = y_np + y_p : b``."""

    def __init__(self, data, inputvars_np, inputvars_p, outputvars_np, outputvars_p, unoutputvars, sx, sy, rts, level, evalindex, refindex, abatement=None):
        self._init_basic_mb(data, inputvars_np, inputvars_p, outputvars_np, outputvars_p, unoutputvars, sx, sy, rts, level, evalindex, refindex, abatement)


class MB1110(_BasicMBBase):
    """Basic MB model with ``x_np + x_p = y_np : b``."""

    def __init__(self, data, inputvars_np, inputvars_p, outputvars_np, unoutputvars, sx, sy, rts, level, evalindex, refindex, abatement=None):
        self._init_basic_mb(data, inputvars_np, inputvars_p, outputvars_np, None, unoutputvars, sx, sy, rts, level, evalindex, refindex, abatement)


class MB1101(_BasicMBBase):
    """Basic MB model with ``x_np + x_p = y_p : b``."""

    def __init__(self, data, inputvars_np, inputvars_p, outputvars_p, unoutputvars, sx, sy, rts, level, evalindex, refindex, abatement=None):
        self._init_basic_mb(data, inputvars_np, inputvars_p, None, outputvars_p, unoutputvars, sx, sy, rts, level, evalindex, refindex, abatement)


class MB1100(_BasicMBBase):
    """Basic MB model with ``x_np + x_p = : b``."""

    def __init__(self, data, inputvars_np, inputvars_p, unoutputvars, sx, sy, rts, level, evalindex, refindex, abatement=None):
        self._init_basic_mb(data, inputvars_np, inputvars_p, None, None, unoutputvars, sx, sy, rts, level, evalindex, refindex, abatement)


__all__ = ["MB1111", "MB1110", "MB1101", "MB1100"]
