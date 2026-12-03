"""Regression tests for readable weak-model efficiency results."""

import numpy as np
import pandas as pd
import pytest
from pyomo.environ import SolverFactory, value, check_optimal_termination

from deabook.CNLSSDFDDFweak import CNLSDDFweak
from deabook.CQERDFDDFweak import CQRweak, CQRDDFweak
from deabook.constant import RTS_CRS, RTS_VRS, RTS_VRS1, RTS_VRS2, RED_QLE
from deabook.utils._directional_efficiency import directional_efficiency_components


@pytest.mark.parametrize("cls", [CQRweak, CQRDDFweak])
@pytest.mark.parametrize("rts", [RTS_CRS, RTS_VRS])
def test_quantile_context_and_raw_ratios(cls, rts):
    data = pd.DataFrame({"x": [1., 2., 3.], "y": [2., 3., 4.],
                         "b": [1., 2., 4.], "z": [1., 2., 3.]})
    options = dict(gx=[0], gy=[0], gb=[1]) if cls is CQRDDFweak else {}
    obj = cls(data, "x=y:b", tau=.5, z="z", rts=rts, **options)
    model = obj.__model__
    # A feasible surface is y = x + b - z/2. CRS alpha is deliberately unset.
    model.lamda[0].set_value(.5)
    for i in model.I:
        if rts != RTS_CRS:
            model.alpha[i].set_value(0)
        model.beta[i, 0].set_value(1)
        model.delta[i, 0].set_value(1)
        if cls is CQRDDFweak:
            model.gamma[i, 0].set_value(1)
        residual = data.y[i] - (data.x[i] + data.b[i] - .5 * data.z[i])
        model.epsilon_plus[i].set_value(max(residual, 0))
        model.epsilon_minus[i].set_value(max(-residual, 0))
        assert abs(value(model.regression_rule[i].body - model.regression_rule[i].lower)) < 1e-12
    obj.optimization_status = 1
    raw = obj.get_quantile_components()
    if cls is CQRweak:
        expected = data.y / (data.x + data.b - .5 * data.z)
        np.testing.assert_allclose(raw.frontier, data.y - obj.get_residual())
    else:
        expected = 1 + obj.get_residual() / data.b
        np.testing.assert_allclose(raw.raw_directional_distance, -obj.get_residual())
        np.testing.assert_allclose(raw.adjusted_b_0, data.b + obj.get_residual())
    np.testing.assert_allclose(raw.quantile_ratio, expected)
    np.testing.assert_allclose(obj.get_quantile_ratio(), expected)
    assert raw.quantile_ratio.iloc[0] > 1
    # Weak disposal must also hold for each observation's own plane.
    assert len(model.disposability_rule) == len(data) ** 2


def test_directional_components_retain_negative_targets_and_binding_coordinate():
    result = directional_efficiency_components(
        [2., -1.], [[1.], [2.]], [[2.], [2.]], [[3.], [2.]],
        [1.], [1.], [1.],
    )
    np.testing.assert_allclose(result.adjusted_x_0, [-1., 3.])
    np.testing.assert_allclose(result.TE_raw, [-1., 1.5])
    np.testing.assert_allclose(result.TE, [-1., 1.5])
    assert result.negative_adjustment.tolist() == [True, False]
    np.testing.assert_allclose(result.directional_distance, [2., -1.])
    invalid = directional_efficiency_components(
        [-3.], [[1.]], [[2.]], [[1.]], [0.], [1.], [0.],
    )
    assert np.isnan(invalid.TE.iloc[0])
    assert invalid.negative_adjustment.iloc[0]


@pytest.mark.parametrize("gx,gy,gb", [(1, 0, 0), (0, 1, 0), (0, 0, 1), (.2, .3, .4)])
def test_cnls_mean_practice_uses_original_coordinates(gx, gy, gb):
    data = pd.DataFrame({"x": [2., 3., 4.], "y": [2., 3., 4.], "b": [2., 3., 4.]})
    obj = CNLSDDFweak(data, "x=y:b", gx=[gx], gy=[gy], gb=[gb], rts=RTS_VRS2)
    for i, distance in enumerate([.5, -1., 6.]):
        obj.__model__.epsilon[i].set_value(distance)
    obj.optimization_status = 1
    result = obj.get_mean_practice_efficiency_components()
    assert "TE" not in result
    np.testing.assert_allclose(result.raw_directional_distance, [.5, -1., 6.])
    for name, direction, sign in [("x", gx, -1), ("y", gy, 1), ("b", gb, -1)]:
        if direction:
            np.testing.assert_allclose(result[f"adjusted_{name}_0"],
                                       data[name] + sign * np.array([.5, -1., 6.]) * direction)


@pytest.mark.parametrize("rts", [RTS_CRS, RTS_VRS1, RTS_VRS2])
def test_solved_cnls_ddf_can_return_stochastic_efficiency(rts):
    solver = next((name for name in ("highs", "mosek")
                   if SolverFactory(name).available(exception_flag=False)), None)
    if solver is None:
        pytest.skip("A QP solver is required")
    rng = np.random.default_rng(87)
    residual = rng.normal(0, .35, 40) - np.abs(rng.normal(0, .8, 40))
    residual -= residual.mean()
    data = pd.DataFrame({"x": np.ones(40), "y": np.full(40, 10.), "b": 10 - residual})
    obj = CNLSDDFweak(data, "x=y:b", gx=[0], gy=[0], gb=[1], rts=rts)
    optimizer = SolverFactory(solver)
    if solver == "mosek":
        optimizer.options["dparam.intpnt_tol_rel_gap"] = 1e-12
        optimizer.options["dparam.intpnt_tol_pfeas"] = 1e-10
        optimizer.options["dparam.intpnt_tol_dfeas"] = 1e-10
        optimizer.options["dparam.intpnt_co_tol_rel_gap"] = 1e-12
        optimizer.options["dparam.intpnt_co_tol_pfeas"] = 1e-10
        optimizer.options["dparam.intpnt_co_tol_dfeas"] = 1e-10
    result = optimizer.solve(obj.__model__)
    assert check_optimal_termination(result)
    obj.optimization_status = 1
    np.testing.assert_allclose(obj.get_residual(), residual, atol=1e-5)
    efficiency = obj.get_technical_efficiency(RED_QLE)
    assert np.isfinite(efficiency).all()
    assert np.all((efficiency > 0) & (efficiency < 1))
    assert obj.stoned.diagnostics["success"]
    # The deterministic ratio remains distinct from the noise-separated result.
    relative = obj.get_mean_practice_efficiency_components().mean_practice_ratio
    assert np.any(relative > 1)
    assert not np.allclose(relative, efficiency)
