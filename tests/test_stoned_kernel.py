"""Check the kernel minimum-distance extension independently of MOM/QLE."""

from types import SimpleNamespace
import warnings

import numpy as np
import pandas as pd
import pytest
from scipy import stats

from deabook.StoNED import StoNED
from deabook.CNLSSDFDDF import CNLSDDF
from deabook.CNLSSDFDDFweak import CNLSDDFweak, CNLSSDweak
from deabook.constant import CET_MULT, FUN_PROD, FUN_COST, RED_KDE
from deabook.constant import RTS_CRS, RTS_VRS1, RTS_VRS2


def make_model(residual, fun=FUN_PROD):
    return SimpleNamespace(fun=fun, cet=CET_MULT, optimization_status=1,
                           y=np.full(len(residual), 10.0), get_residual=lambda: residual)


def sample_residuals(size=1200):
    rng = np.random.default_rng(414)
    residual = rng.normal(0, 0.3, size) - abs(rng.normal(0, 0.8, size))
    return residual - residual.mean()


@pytest.mark.parametrize("distribution", ["half_normal", "truncated_normal"])
def test_kernel_path_does_not_substitute_mom_or_qle(monkeypatch, distribution):
    def forbidden(*args):
        pytest.fail("KDE must not silently call MOM or QLE")
    monkeypatch.setattr(StoNED, "_StoNED__method_of_moment", forbidden)
    monkeypatch.setattr(StoNED, "_StoNED__quassi_likelihood", forbidden)
    rd = StoNED(make_model(sample_residuals()), distribution=distribution)
    efficiency = rd.get_technical_efficiency(RED_KDE, kind="conditional")
    assert np.all((efficiency > 0) & (efficiency <= 1))
    assert rd.diagnostics["estimator"] == "kernel_minimum_distance"
    assert rd.diagnostics["distribution_free"] is False
    assert rd.diagnostics["fitted_mass_on_grid"] == pytest.approx(1, abs=0.02)
    assert rd.diagnostics["standardized_kernel_objective"] < 0.01


def test_bandwidth_is_not_counted_as_economic_noise():
    residual = stats.norm.ppf((np.arange(1600) + 0.5) / 1600)
    scales = []
    for bandwidth in [0.15, 0.6]:
        rd = StoNED(make_model(residual), kde_bandwidth=bandwidth)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", RuntimeWarning)
            rd.get_mean_of_inefficiency(RED_KDE)
        assert rd.mu < 0.03
        assert rd.sigma_v == pytest.approx(1.0, abs=0.01)
        assert rd.diagnostics["bandwidth"] == pytest.approx(bandwidth)
        scales.append(rd.sigma_v)
    assert abs(scales[0] - scales[1]) < 0.01


def test_user_bandwidth_and_mean_are_unit_equivariant():
    residual = sample_residuals()
    ordinary = StoNED(make_model(residual), kde_bandwidth=0.2)
    rescaled = StoNED(make_model(100 * residual), kde_bandwidth=20)
    assert rescaled.get_mean_of_inefficiency(RED_KDE) == pytest.approx(
        100 * ordinary.get_mean_of_inefficiency(RED_KDE), rel=1e-5,
    )
    assert rescaled.sigma_v == pytest.approx(100 * ordinary.sigma_v, rel=1e-5)


@pytest.mark.parametrize("bandwidth", [0, -1, np.nan, np.inf])
def test_invalid_bandwidth_is_rejected(bandwidth):
    with pytest.raises(ValueError, match="bandwidth"):
        StoNED(make_model(sample_residuals(20)), kde_bandwidth=bandwidth)


def test_kernel_keeps_residual_identification_guards():
    with pytest.raises(ValueError, match="not centered"):
        StoNED(make_model(sample_residuals(100) + 1)).get_mean_of_inefficiency(RED_KDE)
    with pytest.raises(ValueError, match="constant"):
        StoNED(make_model(np.zeros(10))).get_mean_of_inefficiency(RED_KDE)
    with pytest.raises(ValueError, match="too small"):
        StoNED(make_model(sample_residuals(100)), kde_bandwidth=1e-10).get_mean_of_inefficiency(RED_KDE)


@pytest.mark.parametrize("family,rts", [
    (family, rts) for family in ["radial", "weak_ddf", "ddf"]
    for rts in [RTS_CRS, RTS_VRS1, RTS_VRS2]
    if family != "ddf" or rts != RTS_VRS2
])
def test_kernel_reads_each_model_family_and_scale_setting(rts, family):
    # Isolate second-step dispatch from solver accuracy using known residuals.
    residual = sample_residuals(80)
    data = pd.DataFrame({"x": np.linspace(10, 20, 80),
                         "y": np.linspace(20, 30, 80), "b": np.linspace(5, 15, 80)})
    if family == "radial":
        model = CNLSSDweak(data, "x=y:b", gx=[0], gy=[0], gb=[1], rts=rts)
    elif family == "weak_ddf":
        model = CNLSDDFweak(data, "x=y:b", gx=[0], gy=[0], gb=[1], rts=rts)
    else:
        model = CNLSDDF(data, "x=y", gx=[0], gy=[1], rts=rts)
    model.optimization_status = 1
    model.get_residual = lambda: residual
    rd = StoNED(model)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        result = rd.get_technical_efficiency_components(RED_KDE)
    assert len(result) == len(data)
    assert np.isfinite(result.TE).all()
    assert (result.u_hat >= 0).all()
    if family != "radial":
        assert "directional_distance" in result


def test_kernel_cost_and_production_conditional_efficiency_agree():
    residual = sample_residuals()
    production = StoNED(make_model(residual))
    cost = StoNED(make_model(-residual, fun=FUN_COST))
    np.testing.assert_allclose(
        production.get_technical_efficiency(RED_KDE, kind="conditional"),
        cost.get_technical_efficiency(RED_KDE, kind="conditional"), rtol=1e-10,
    )
