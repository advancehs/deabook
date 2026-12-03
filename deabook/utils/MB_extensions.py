"""Linear-fractional material-balance models with recoverable physical targets."""

import numpy as np
import pandas as pd
from pyomo.environ import (
    ConcreteModel, Constraint, Objective, Set, Var, maximize, minimize, value,
)

from ..constant import OPT_DEFAULT, RTS_CRS
from ..core import SolverConfig, select_rows, solve_pyomo_model
from .MB_ import abatement_values, coefficient_values


class FractionalMB:
    """Charnes-Cooper LPs for the chapter's mixed and Hampf-Rodseth measures."""

    def __init__(self, owner):
        self.owner = owner
        self.inputs = owner.inputvars_np + owner.inputvars_p
        self.outputs = (owner.outputvars_np or []) + (owner.outputvars_p or [])
        self.pollutants = owner.unoutputvars
        if not self.outputs:
            raise ValueError("Fractional MB objectives require a desirable output")
        self.evaluation = select_rows(owner.data, owner.evalindex, "evalindex")
        self.reference = select_rows(owner.data, owner.refindex, "refindex")
        frame = pd.concat([self.evaluation, self.reference])
        frame = frame.loc[~frame.index.duplicated()]
        values = frame[self.inputs + self.outputs + self.pollutants].to_numpy(float)
        if not np.isfinite(values).all() or (values < 0).any():
            raise ValueError("Fractional MB data must be finite and nonnegative")
        sx = coefficient_values(owner.sx, frame, len(self.pollutants), len(self.inputs),
                                "sx", nonpolluting=len(owner.inputvars_np))
        sy = coefficient_values(owner.sy, frame, len(self.pollutants), len(self.outputs),
                                "sy", nonpolluting=len(owner.outputvars_np or []))
        if not (np.allclose(sx, sx[:1], rtol=1e-10, atol=1e-12)
                and np.allclose(sy, sy[:1], rtol=1e-10, atol=1e-12)):
            raise ValueError("Mixed and ratio technologies require common material coefficients")
        self.sx, self.sy = sx[0], sy[0]
        self.X = self.reference[self.inputs].to_numpy(float)
        self.Y = self.reference[self.outputs].to_numpy(float)
        self.B = self.reference[self.pollutants].to_numpy(float)
        self.A = abatement_values(owner.abatement, self.reference, self.pollutants)
        if ((self.X.sum(axis=1) == 0) & (self.Y.sum(axis=1) > 0)).any():
            raise ValueError("Positive reference output requires a positive input")
        if owner.objective == "mixed":
            if (self.evaluation[self.inputs + self.outputs + self.pollutants]
                    .to_numpy(float) <= 0).any():
                raise ValueError("Mixed normalization requires strictly positive observed inputs, outputs and emissions")
        else:
            self.o = self._select_ratio_variable(owner.ratio_output, self.outputs, "ratio_output")
            self.p = self._select_ratio_variable(owner.ratio_bad, self.pollutants, "ratio_bad")
            if (self.evaluation[[self.outputs[self.o], self.pollutants[self.p]]]
                    .to_numpy(float) <= 0).any():
                raise ValueError("Ratio normalization requires strictly positive observed numerator and denominator")
        self._models = {index: self._build_model(row) for index, row in self.evaluation.iterrows()}
        self._targets = {}

    @staticmethod
    def _select_ratio_variable(name, names, option):
        if name is None and len(names) == 1:
            return 0
        if name not in names:
            raise ValueError(f"{option} must name one of {names!r}")
        return names.index(name)

    def _build_model(self, row):
        model = ConcreteModel()
        model.J = Set(initialize=range(len(self.reference)))
        model.K = Set(initialize=range(len(self.inputs)))
        model.L = Set(initialize=range(len(self.outputs)))
        model.M = Set(initialize=range(len(self.pollutants)))
        model.t = Var(bounds=(0, None))
        model.lamda = Var(model.J, bounds=(0, None))
        model.x = Var(model.K, bounds=(0, None))
        model.y = Var(model.L, bounds=(0, None))
        model.b = Var(model.M, bounds=(0, None))
        model.a = Var(model.M, bounds=(0, None))
        model.slack_x = Var(model.K, bounds=(0, None))
        model.slack_y = Var(model.L, bounds=(0, None))
        model.slack_b = Var(model.M, bounds=(0, None))
        model.slack_a = Var(model.M, bounds=(0, None))
        model.input = Constraint(model.K, rule=lambda m, k:
            m.x[k] == sum(self.X[j, k] * m.lamda[j] for j in m.J) + m.slack_x[k])
        model.output = Constraint(model.L, rule=lambda m, l:
            m.y[l] == sum(self.Y[j, l] * m.lamda[j] for j in m.J) - m.slack_y[l])
        model.emission = Constraint(model.M, rule=lambda m, p:
            m.b[p] == sum(self.B[j, p] * m.lamda[j] for j in m.J) + m.slack_b[p])
        model.abatement = Constraint(model.M, rule=lambda m, p:
            m.a[p] == sum(self.A[j, p] * m.lamda[j] for j in m.J) - m.slack_a[p])
        model.balance = Constraint(model.M, rule=lambda m, p:
            sum(self.sx[p, k] * m.x[k] for k in m.K)
            - sum(self.sy[p, l] * m.y[l] for l in m.L) == m.b[p] + m.a[p])
        if self.owner.rts != RTS_CRS:
            model.vrs = Constraint(expr=sum(model.lamda[j] for j in model.J) == model.t)
        x0 = row[self.inputs].to_numpy(float)
        y0 = row[self.outputs].to_numpy(float)
        b0 = row[self.pollutants].to_numpy(float)
        if self.owner.objective == "mixed":
            model.normalization = Constraint(expr=sum(model.y[l] / y0[l] for l in model.L)
                                              / len(y0) == 1)
            model.input_bound = Constraint(model.K, rule=lambda m, k: m.x[k] <= x0[k] * m.t)
            model.output_bound = Constraint(model.L, rule=lambda m, l: m.y[l] >= y0[l] * m.t)
            model.emission_bound = Constraint(model.M, rule=lambda m, p: m.b[p] <= b0[p] * m.t)
            model.objective = Objective(expr=(sum(model.x[k] / x0[k] for k in model.K)
                                              + sum(model.b[p] / b0[p] for p in model.M))
                                        / (len(x0) + len(b0)), sense=minimize)
        else:
            model.normalization = Constraint(expr=model.b[self.p] == 1)
            model.objective = Objective(expr=model.y[self.o], sense=maximize)
            if self.owner.ratio_stage in ("F", "O"):
                model.fixed_inputs = Constraint(model.K, rule=lambda m, k: m.x[k] == x0[k] * m.t)
            if self.owner.ratio_stage == "F":
                model.output_floor = Constraint(expr=model.y[self.o] >= y0[self.o] * model.t)
            model.other_outputs = Constraint(model.L, rule=lambda m, l:
                m.y[l] == y0[l] * m.t if l != self.o else Constraint.Skip)
            model.other_emissions = Constraint(model.M, rule=lambda m, p:
                m.b[p] == b0[p] * m.t if p != self.p else Constraint.Skip)
        return model

    def _recover_positive_scale(self, model, score, row, config):
        # A CRS ratio can have a finite optimum with the auxiliary t left at zero.
        # Find a positive t on the optimal face, without imposing an epsilon floor.
        model.optimal_face = Constraint(expr=model.objective.expr == score)
        model.objective.deactivate()
        model.positive_scale = Var(bounds=(0, 1 / float(row[self.pollutants[self.p]])))
        model.scale_bound = Constraint(expr=model.positive_scale <= model.t)
        model.recover_scale = Objective(expr=model.positive_scale, sense=maximize)
        outcome = solve_pyomo_model(model, config=config, strict=False)
        if not outcome.ok:
            return outcome.legacy_status
        t = value(model.t, exception=False)
        return "ok" if t is not None and np.isfinite(t) and t > 0 else "unattained_ratio"

    def optimize(self, solver=OPT_DEFAULT):
        records = {}
        self._targets = {}
        config = SolverConfig(solver=solver)
        for index, model in self._models.items():
            row = self.evaluation.loc[index]
            outcome = solve_pyomo_model(model, config=config, strict=False)
            status = outcome.legacy_status
            score = value(model.objective) if outcome.ok else np.nan
            if outcome.ok:
                t = value(model.t, exception=False)
                if t is None or not np.isfinite(t) or t <= 0:
                    status = (self._recover_positive_scale(model, score, row, config)
                              if self.owner.objective == "ratio" else "invalid_scale")
            record = {"optimization_status": status, "obj": np.nan}
            for names, kind in [(self.inputs, "input"), (self.outputs, "output"),
                                (self.pollutants, "emission"), (self.pollutants, "abatement")]:
                record.update({f"target_{kind}_{name}": np.nan for name in names})
            if self.owner.objective == "mixed":
                record["rho"] = np.nan
            else:
                record.update(ratio=np.nan, output_ratio=np.nan, emission_ratio=np.nan,
                              observed_ratio=float(row[self.outputs[self.o]] / row[self.pollutants[self.p]]),
                              ratio_gain=np.nan)
                if self.owner.ratio_stage == "A":
                    record["REM"] = np.nan
            if status == "ok":
                t = value(model.t)
                targets = {name: np.array([value(v) / t for v in getattr(model, name).values()])
                           for name in ("x", "y", "b", "a", "lamda")}
                if (not all(np.isfinite(v).all() for v in targets.values())
                        or (self.owner.objective == "ratio"
                            and (targets["b"][self.p] <= 0 or targets["y"][self.o] <= 0))):
                    record["optimization_status"] = "invalid_ratio_domain"
                else:
                    self._targets[index] = targets
                    record["obj"] = score
                    for names, kind, component in [(self.inputs, "input", "x"),
                                                   (self.outputs, "output", "y"),
                                                   (self.pollutants, "emission", "b"),
                                                   (self.pollutants, "abatement", "a")]:
                        record.update({f"target_{kind}_{name}": targets[component][k]
                                       for k, name in enumerate(names)})
                    if self.owner.objective == "mixed":
                        record["rho"] = score
                    else:
                        record.update(ratio=score, ratio_gain=score / record["observed_ratio"],
                                      output_ratio=targets["y"][self.o] / float(row[self.outputs[self.o]]),
                                      emission_ratio=targets["b"][self.p] / float(row[self.pollutants[self.p]]))
                        if self.owner.ratio_stage == "A":
                            record["REM"] = record["ratio_gain"]
            records[index] = record
        return pd.DataFrame.from_dict(records, orient="index")

    def projection_balance(self, *, rtol=1e-6, atol=1e-8):
        records = []
        ref_implied = self.X @ self.sx.T - self.Y @ self.sy.T - self.A
        for index, target in self._targets.items():
            implied = self.sx @ target["x"] - self.sy @ target["y"] - target["a"]
            reference = target["lamda"] @ self.B
            reference_implied = target["lamda"] @ ref_implied
            if (not np.allclose(target["b"], implied, rtol=rtol, atol=atol)
                    or not np.allclose(reference, reference_implied, rtol=rtol, atol=atol)):
                raise ValueError(f"Projected material balance is incompatible for DMU {index!r}")
            for p, pollutant in enumerate(self.pollutants):
                record = dict(dmu=index, pollutant=pollutant, target_emission=target["b"][p],
                              implied_emission=implied[p], target_residual=target["b"][p] - implied[p],
                              reference_emission=reference[p], reference_implied_emission=reference_implied[p],
                              reference_residual=reference[p] - reference_implied[p],
                              effective_abatement=target["a"][p],
                              reference_abatement=float(target["lamda"] @ self.A[:, p]))
                record.update({f"effective_input_{name}": target["x"][k] for k, name in enumerate(self.inputs)})
                record.update({f"target_output_{name}": target["y"][l] for l, name in enumerate(self.outputs)})
                records.append(record)
        return pd.DataFrame(records).set_index(["dmu", "pollutant"])

    def info(self, dmu="all"):
        return None
