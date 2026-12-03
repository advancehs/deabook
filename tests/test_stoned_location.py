"""Check residual location, frontier shifts and notebook module refresh."""

from pathlib import Path
import subprocess
import sys
from types import SimpleNamespace
import warnings

import numpy as np
import pandas as pd
import pytest

from deabook.CNLSSDFDDFweak import CNLSDDFweak
from deabook.StoNED import StoNED
from deabook.constant import CET_ADDI, FUN_PROD, FUN_COST
from deabook.constant import RTS_CRS, RTS_VRS1, RTS_VRS2, RED_MOM, RED_QLE, RED_KDE


def sample_residuals():
    rng = np.random.default_rng(87)
    residual = rng.normal(0, .35, 600) - np.abs(rng.normal(0, .8, 600))
    return residual - residual.mean()


def make_model(residual, fun=FUN_PROD):
    return SimpleNamespace(optimization_status=1, fun=fun, cet=CET_ADDI,
                           y=np.full(len(residual), 20.), get_residual=lambda: residual)


@pytest.mark.parametrize("method", [RED_MOM, RED_QLE, RED_KDE])
@pytest.mark.parametrize("distribution", ["half_normal", "truncated_normal"])
def test_location_shift_preserves_inefficiency_and_moves_frontier(method, distribution):
    residual = sample_residuals()
    base = StoNED(make_model(residual), distribution=distribution)
    shifted = StoNED(make_model(residual + 2.), distribution=distribution,
                     residual_location="estimate")
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        reference = base.get_technical_efficiency_components(method)
        result = shifted.get_technical_efficiency_components(method)
    np.testing.assert_allclose(result.u_hat, reference.u_hat, rtol=2e-4, atol=2e-5)
    np.testing.assert_allclose(result.centered_production_residual, residual, atol=1e-12)
    np.testing.assert_allclose(result.composite_error, residual - shifted.mu, atol=1e-12)
    assert shifted.location_correction == pytest.approx(2.)
    assert shifted.frontier_shift == pytest.approx(2. + shifted.mu)
    assert shifted.diagnostics["location_estimator"] == "sample_mean"


def test_cost_location_has_opposite_frontier_shift():
    residual = sample_residuals() - 1.5
    production = StoNED(make_model(residual), residual_location="estimate")
    cost = StoNED(make_model(-residual, FUN_COST), residual_location="estimate")
    np.testing.assert_allclose(production.get_technical_inefficiency(RED_QLE),
                               cost.get_technical_inefficiency(RED_QLE))
    assert production.frontier_shift == pytest.approx(-cost.frontier_shift)


@pytest.mark.parametrize("rts,shift,rts_ok,disposal_ok", [
    (RTS_CRS, 1., False, True),
    (RTS_VRS1, 1., False, True),
    (RTS_VRS2, -2., True, False),
])
def test_shifted_planes_are_checked_in_original_coordinates(rts, shift, rts_ok, disposal_ok):
    data = pd.DataFrame({"x": [1., 2., 3.], "y": [2., 3., 4.], "b": [3., 4., 5.]})
    obj = CNLSDDFweak(data, "x=y:b", gx=[1], gy=[1], gb=[1], rts=rts)
    for i in obj.__model__.I:
        obj.__model__.epsilon[i].set_value(0)
        obj.__model__.delta[i, 0].set_value(1)
        if rts != RTS_CRS:
            obj.__model__.alpha[i].set_value(-.5 if rts == RTS_VRS1 else 0)
    obj.optimization_status = 1
    diagnostics = obj.get_shifted_frontier_diagnostics(shift)
    assert diagnostics["rts_preserved"] == rts_ok
    assert diagnostics["weak_disposability_preserved"] == disposal_ok
    assert diagnostics["minimum_disposal_margin"] == pytest.approx(
        1 + shift - (.5 if rts == RTS_VRS1 else 0))


def test_bad_output_frontier_uses_location_as_well_as_mean_inefficiency():
    rng = np.random.default_rng(87)
    residual = rng.normal(0, .35, 40) - np.abs(rng.normal(0, .8, 40))
    residual += .25 - residual.mean()
    data = pd.DataFrame({"x": np.ones(40), "y": np.full(40, 15.), "b": 15 - residual})
    obj = CNLSDDFweak(data, "x=y:b", gx=[0], gy=[0], gb=[1], rts=RTS_CRS)
    for i in obj.__model__.I:
        obj.__model__.epsilon[i].set_value(-residual[i])
        obj.__model__.delta[i, 0].set_value(0)
        obj.__model__.gamma[i, 0].set_value(1)
        obj.__model__.kappa[i, 0].set_value(1)
    obj.optimization_status = 1
    with pytest.warns(RuntimeWarning, match="RTS"):
        result = obj.get_technical_efficiency_components(RED_QLE, residual_scale="model")
    shift = .25 + obj.stoned.mu
    np.testing.assert_allclose(result.frontier_b_0, 15 - shift)
    np.testing.assert_allclose(result.frontier_distance, -result.composite_error)
    np.testing.assert_allclose(result.noise_free_b_0, result.frontier_b_0 + result.u_hat)
    np.testing.assert_allclose(result.TE, result.frontier_b_0 / result.noise_free_b_0)
    np.testing.assert_allclose(result.conditional_noise_b_0, data.b - result.noise_free_b_0)
    with pytest.raises(ValueError, match="not centered"):
        obj.get_technical_efficiency(RED_QLE, residual_location="strict", residual_scale="model")


def test_location_policy_and_constant_residual_checks():
    with pytest.raises(ValueError, match="residual_location"):
        StoNED(make_model(sample_residuals()), residual_location="unknown")
    with pytest.raises(ValueError, match="constant"):
        StoNED(make_model(np.ones(10)), residual_location="estimate").get_mean_of_inefficiency()


def test_notebook_refreshes_a_cached_class_missing_the_new_method():
    root = Path(__file__).resolve().parents[1]
    code = '''
import json
from pathlib import Path
from deabook import CNLSSDFDDFweak
old_class = CNLSSDFDDFweak.CNLSDDFweak
delattr(old_class, "get_mean_practice_efficiency_components")
notebook = json.loads(Path("deabook/example/chap10/chap 10.ipynb").read_text(encoding="utf-8"))
source = next(cell["source"] for cell in notebook["cells"] if cell["id"] == "ch10-imports")
exec("".join(source))
assert CNLSSDFDDFweak.CNLSDDFweak is not old_class
assert hasattr(CNLSSDFDDFweak.CNLSDDFweak, "get_mean_practice_efficiency_components")
'''
    result = subprocess.run([sys.executable, "-c", code], cwd=root,
                            capture_output=True, timeout=60)
    assert result.returncode == 0, result.stderr.decode(errors="replace")
