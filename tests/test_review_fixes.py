"""Numerical and lifecycle regressions from the September 2026 review."""
import numpy as np
import pandas as pd
import pytest
from pyomo.environ import ConcreteModel, Constraint, Objective, Var, value

from deabook import DEA, DEAweak, DEAmb, PANEL, core, data_path
from deabook.CNLSSDFDDF import CNLSSD, CNLSDDF, CNLSDDFG
from deabook.CNLSSDFDDFweak import CNLSDDFweak, CNLSDDFweakG
from deabook.CQERDFDDFweak import CQRweak, CQRDDFweak
from deabook.constant import GLOBAL, RTS_CRS, RTS_VRS1, RTS_VRS2


def panel():
    return pd.DataFrame({"id": ["a", "a"], "year": [2018, 2019],
                         "x": [1., 1.], "y": [1., 2.], "b": [2., 1.]})


@pytest.mark.parametrize("factory", [DEAweak.ushephard, DEAweak.ddf,
                                    DEAweak.nddf, DEAmb.MB, DEAmb.MBx])
def test_duplicate_index_rejected_in_legacy_models(factory):
    data = panel().set_axis([0, 0])
    with pytest.raises(ValueError, match="index must be unique"):
        factory(data, "x=y:b")


@pytest.mark.parametrize("bad", ["id", "year", "empty"])
def test_missing_panel_keys_rejected(bad):
    data = panel()
    if bad == "empty":
        data = data.iloc[:0]
    else:
        data.loc[0, bad] = None
    with pytest.raises(ValueError, match="empty|missing"):
        DEA.mq(data, "id", "year", "x=y")


@pytest.mark.parametrize("factory", [DEAweak.dep, DEAweak.depddf, DEAweak.mlddf,
                                    DEAweak.lddf, DEAweak.lnddf])
@pytest.mark.parametrize("width", [2.5, "3", True])
def test_weak_factory_does_not_coerce_invalid_window(factory, width):
    with pytest.raises(ValueError, match="positive integer"):
        factory(panel(), "id", "year", "x=y:b", window=width)


def test_weak_cross_period_signed_distance():
    data = panel()
    data["y"] = 1.
    kwargs = dict(evalindex="year=[2019]", refindex="year=[2018]", rts=RTS_CRS)
    radial = DEAweak.ushephard(data, "x=y:b", **kwargs).optimize(solver="highs")
    directional = DEAweak.ddf(data, "x=y:b", gx=[0], gy=[0], gb=[1],
                              **kwargs).optimize(solver="highs")
    assert radial.loc[1, "rho"] == pytest.approx(2.)
    assert directional.loc[1, "rho"] == pytest.approx(-1.)


@pytest.mark.parametrize("factory,sent,columns", [
    (DEA.mqddf, "x=y", ["MQ", "EC", "BPC"]),
    (DEA.ep, "x=y", ["EPI", "EPI_EFF", "EPI_TECH"]),
    (DEA.epddf, "x=y", ["EPI", "EPI_EFF", "EPI_TECH"]),
    (DEAweak.dep, "x=y:b", ["DEPI", "DEPI_EFF", "DEPI_TECH"]),
    (DEAweak.depddf, "x=y:b", ["DEPI", "DEPI_EFF", "DEPI_TECH"]),
    (DEAweak.mlddf, "x=y:b", ["ML", "MLEC", "MLBPC"]),
])
def test_global_decomposition_masks_missing_periods(factory, sent, columns):
    data = pd.DataFrame({"id": ["a", "b", "b", "a", "b"],
                         "year": [2016, 2016, 2017, 2018, 2018],
                         "x": [1.] * 5, "y": [1.] * 5, "b": [1.] * 5})
    kwargs = dict(gx=[1], gy=[0]) if factory is DEA.epddf else {}
    result = factory(data, "id", "year", sent, tech=GLOBAL, **kwargs).optimize(solver="highs")
    assert result.loc[3, columns].isna().all()
    np.testing.assert_allclose(result.loc[4, columns].astype(float), 1.)


def violation(constraint):
    lo, body, hi = constraint.to_bounded_expression(evaluate_bounds=True)
    current = value(body)
    return max(0., 0. if lo is None else lo - current,
               0. if hi is None else current - hi)


@pytest.mark.parametrize("rts", [RTS_CRS, RTS_VRS1])
def test_shephard_identical_observations_are_feasible(rts):
    obj = CNLSSD(pd.DataFrame({"x": [1., 1.], "y": [1., 1.]}),
                 "x=y", gx=[0], gy=[1], rts=rts)
    model = obj.__model__
    for i in model.I:
        model.delta[i, 0].set_value(2.)
        model.gamma[i, 0].set_value(1.)
        model.frontier[i].set_value(0.)
        model.epsilon[i].set_value(0.)
        if hasattr(model, "alpha"):
            model.alpha[i].set_value(0.)
    assert max(violation(c) for c in model.component_data_objects(Constraint)) < 1e-10
    # The linear subsystem used to be infeasible even without the log equation.
    model.regression_rule.deactivate()
    model.objective.deactivate()
    model.feasibility = Objective(expr=0.)
    assert core.solve_pyomo_model(model, core.SolverConfig(solver="highs")).ok


@pytest.mark.parametrize("weak,rts", [(False, RTS_VRS1), (True, RTS_VRS1),
                                     (True, RTS_VRS2)])
def test_sparse_cnls_matches_full_model(weak, rts):
    rng = np.random.default_rng(18)
    data = pd.DataFrame({"x": rng.uniform(1, 10, 12), "y": rng.uniform(1, 10, 12)})
    classes = (CNLSDDF, CNLSDDFG)
    kwargs = dict(gx=[0], gy=[1], rts=rts)
    sent = "x=y"
    if weak:
        classes = (CNLSDDFweak, CNLSDDFweakG)
        data["b"] = rng.uniform(1, 10, 12)
        data = data / data.mean()
        sent = "x=y:b"
        kwargs["gb"] = [0]
    full, sparse = [cls(data, sent, **kwargs) for cls in classes]
    initial = len(sparse.__model__.afriat_rule)
    assert initial > 0
    for obj in (full, sparse):
        obj.optimize(solver="highs")
    assert value(sparse.__model__.objective) == pytest.approx(
        value(full.__model__.objective), rel=1e-5, abs=1e-6)
    np.testing.assert_allclose(sparse.get_residual(), full.get_residual(), atol=2e-4)
    # Check every original inequality, including those omitted from the solve.
    rule = sparse._sparse_rules["afriat_rule"]
    for i in sparse.__model__.I:
        for h in sparse.__model__.I:
            expr = rule(sparse.__model__, i, h)
            if expr is Constraint.Skip:
                continue
            candidate = Constraint(expr=expr)
            candidate.construct()
            assert violation(candidate) <= 1e-6
    if not weak:
        assert sparse.constraint_generation_iterations > 1
        assert len(sparse.__model__.afriat_rule) > initial
        assert value(full.__model__.objective) == pytest.approx(74.8940666, abs=1e-5)
    if rts == RTS_VRS2:
        assert len(sparse.__model__.red_factor_rule) == len(full.__model__.red_factor_rule)


@pytest.mark.parametrize("cls", [CNLSDDF, CNLSDDFG, CQRweak, CQRDDFweak])
def test_failed_resolve_invalidates_previous_success(cls):
    data = panel()
    if cls in (CQRweak, CQRDDFweak):
        obj = cls(data, "x=y:b", tau=.5)
    else:
        obj = cls(data, "x=y", gx=[0], gy=[1])
    obj.optimize(solver="highs")
    assert np.isfinite(obj.get_residual()).all()
    model = obj.__model__
    v = model.epsilon_plus[0] if hasattr(model, "epsilon_plus") else model.epsilon[0]
    model.failure_lower = Constraint(expr=v >= 1.)
    model.failure_upper = Constraint(expr=v <= -1.)
    with pytest.raises(RuntimeError, match="infeasible"):
        obj.optimize(solver="highs")
    assert obj.optimization_status == 0
    with pytest.raises(Exception, match="isn't optimized"):
        obj.get_residual()


@pytest.mark.parametrize("kind", ["panel", "malmquist"])
def test_cache_snapshot_configuration_and_force(kind, monkeypatch):
    data = panel()
    if kind == "panel":
        obj = PANEL.tech(data, "id", "year", "x=y", DEA.ccr, solver="highs")
        solve, method = obj.solve, "_solve_period"
    else:
        obj = DEA.mq(data, "id", "year", "x=y")
        solve, method = obj.optimize, "_build"
    original = getattr(obj, method)
    calls = []

    def counted(*args, **kwargs):
        calls.append(1)
        return original(*args, **kwargs)

    monkeypatch.setattr(obj, method, counted)
    data["y"] = 99.
    assert obj.data.loc[0, "y"] == 1.
    result = solve(solver="highs")
    expected = result.copy(deep=True)
    count = len(calls)
    result.iloc[0, -1] = -999.
    pd.testing.assert_frame_equal(solve(solver="highs"), expected)
    assert len(calls) == count
    solve(solver="appsi_highs")
    assert len(calls) > count
    count = len(calls)
    obj.data.loc[1, "year"] = 2020
    solve(solver="appsi_highs", force=True)
    assert len(calls) > count and obj.years == [2018, 2020]


def test_unknown_or_escaping_data_file_rejected():
    with pytest.raises(FileNotFoundError):
        data_path("not-a-dataset.csv")
    for name in ("../README.md", "..\\README.md"):
        with pytest.raises(ValueError):
            data_path(name)


def test_unbounded_solver_result_not_mislabeled_infeasible():
    model = ConcreteModel()
    model.x = Var()
    model.obj = Objective(expr=model.x)
    config = core.SolverConfig(solver="highs")
    result = core.solve_pyomo_model(model, config, strict=False)
    assert not result.ok
    assert result.termination_condition == "unbounded"
    with pytest.raises(RuntimeError, match="unbounded"):
        core.solve_pyomo_model(model, config, strict=True)


def test_unsupported_model_does_not_disable_solver(monkeypatch):
    monkeypatch.setattr(core, "_SOLVER_OK", {})
    model = ConcreteModel()
    model.x = Var(bounds=(1., None))
    model.obj = Objective(expr=model.x ** 3)
    config = core.SolverConfig(solver="highs")
    with pytest.raises(RuntimeError):
        core.solve_pyomo_model(model, config, strict=True)
    model.obj.set_value(model.x)
    assert core.solve_pyomo_model(model, config, strict=True).ok
    assert model.x.value == pytest.approx(1.)

