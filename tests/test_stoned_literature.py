"""Statistical and technology checks for the Chapter 10 implementations."""

from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest
from pyomo.environ import value
from scipy import integrate, stats

from deabook.StoNED import StoNED
from deabook.CNLSSDFDDF import CNLSDDF
from deabook.CNLSSDFDDFweak import CNLSSDweak, CNLSDDFweak
from deabook.constant import CET_ADDI, CET_MULT, FUN_PROD, FUN_COST
from deabook.constant import RED_MOM, RED_QLE, RED_KDE, RTS_VRS2


def residual_model(residual, cet=CET_MULT, fun=FUN_PROD, y=None):
    residual = np.asarray(residual)
    return SimpleNamespace(cet=cet, fun=fun, optimization_status=1,
                           y=np.full(len(residual), 10.0) if y is None else y,
                           get_residual=lambda: residual)


def sample_residuals(n=4000):
    rng = np.random.default_rng(87)
    residual = rng.normal(0, .35, n) - np.abs(rng.normal(0, .8, n))
    return residual - residual.mean()


@pytest.mark.parametrize("method", [RED_MOM, RED_QLE, RED_KDE])
def test_half_normal_recovers_scales_and_cost_sign(method):
    r = sample_residuals()
    production = StoNED(residual_model(r))
    cost = StoNED(residual_model(-r, fun=FUN_COST))
    u = production.get_technical_inefficiency(method)
    np.testing.assert_allclose(cost.get_technical_inefficiency(method), u, atol=1e-10)
    assert production.sigma_u == pytest.approx(.8, abs=.07)
    assert production.sigma_v == pytest.approx(.35, abs=.07)
    assert production.mu_latent == 0
    assert np.isfinite(u).all() and np.all(u >= 0)


@pytest.mark.parametrize("method", [RED_MOM, RED_QLE, RED_KDE])
@pytest.mark.parametrize("fun", [FUN_PROD, FUN_COST])
def test_additive_efficiency_is_unit_invariant(method, fun):
    r = sample_residuals(1500)
    if fun == FUN_COST:
        r = -r
    base = StoNED(residual_model(r, cet=CET_ADDI, fun=fun))
    scaled = StoNED(residual_model(100 * r, cet=CET_ADDI, fun=fun,
                                  y=np.full(len(r), 1000.0)))
    np.testing.assert_allclose(base.get_technical_efficiency(method),
                               scaled.get_technical_efficiency(method), rtol=1e-7)


@pytest.mark.parametrize("mu0", [-.5, 0, .7])
def test_conditional_efficiency_and_jlms_match_integration(mu0):
    su, sv = .8, .4
    prior = stats.truncnorm(-mu0 / su, np.inf, loc=mu0, scale=su)
    errors = np.array([-.8, .1, .9])
    rd = StoNED(residual_model(errors), distribution="truncated_normal")
    rd.sigma_u, rd.sigma_v, rd.mu_latent = su, sv, mu0
    rd.residual_minus = errors
    rd.get_mean_of_inefficiency = lambda method: prior.mean()
    conditional = rd.get_technical_efficiency(RED_QLE, kind="conditional")
    plugin = rd.get_technical_efficiency(RED_QLE)
    for i, error in enumerate(errors):
        def moment(function):
            return integrate.quad(lambda u: function(u) * prior.pdf(u)
                                  * stats.norm.pdf(error + u, scale=sv), 0, np.inf,
                                  epsabs=1e-13)[0]
        den = moment(lambda u: 1)
        assert rd.uhat[i] == pytest.approx(moment(lambda u: u) / den, abs=1e-10)
        assert conditional[i] == pytest.approx(moment(lambda u: np.exp(-u)) / den, abs=1e-10)
    assert np.all(plugin < conditional)


def test_invalid_decomposition_is_explicit():
    rd = StoNED(residual_model(sample_residuals(100)))
    with pytest.raises(ValueError, match="not centered"):
        StoNED(residual_model(sample_residuals(100) + 1)).get_mean_of_inefficiency(RED_QLE)
    with pytest.raises(ValueError, match="constant"):
        StoNED(residual_model(np.zeros(5))).get_mean_of_inefficiency(RED_QLE)
    with pytest.raises(ValueError, match="multiplicative"):
        StoNED(residual_model(sample_residuals(100), cet=CET_ADDI)).get_technical_efficiency(
            RED_QLE, kind="conditional")


@pytest.mark.parametrize("method", [RED_MOM, RED_QLE, RED_KDE])
def test_truncated_normal_extension_reports_fit_and_scales(method):
    r = sample_residuals(600)
    rd = StoNED(residual_model(r), distribution="truncated_normal")
    efficiency = rd.get_technical_efficiency(method)
    assert rd.diagnostics["success"]
    assert rd.diagnostics["distribution"] == "truncated_normal"
    assert np.isfinite([rd.mu_latent, rd.sigma_u, rd.sigma_v, rd.mu]).all()
    assert rd.sigma_u > 0 and rd.sigma_v > 0 and rd.mu > 0
    assert np.all((efficiency > 0) & (efficiency <= 1))


def test_wrong_skewness_is_reported_as_a_boundary():
    r = np.array([-1., -1., -1., 3.])
    rd = StoNED(residual_model(r))
    with pytest.warns(RuntimeWarning, match="skewness"):
        efficiency = rd.get_technical_efficiency(RED_MOM)
    np.testing.assert_array_equal(efficiency, np.ones(4))
    assert rd.diagnostics["boundary"]


@pytest.mark.parametrize("gx,gy,gb", [(0, 1, 0), (1, 0, 0), (0, 0, 1), (.2, .3, .4)])
def test_ddf_residual_uses_the_same_regression_sign(gx, gy, gb):
    data = pd.DataFrame({"x": [1., 2., 3.], "y": [2., 3., 4.], "b": [3., 4., 5.]})
    weak = CNLSDDFweak(data, "x=y:b", gx=[gx], gy=[gy], gb=[gb], rts=RTS_VRS2)
    models = [weak]
    if gx or gy:
        models.append(CNLSDDF(data, "x=y", gx=[gx], gy=[gy]))
    for obj in models:
        for i in obj.__model__.I:
            obj.__model__.epsilon[i].set_value(.1 * (i + 1))
        obj.optimization_status = 1
        np.testing.assert_allclose(obj.get_residual(), [-.1, -.2, -.3])
        base = getattr(obj, "basexyb", getattr(obj, "basexy", None))
        np.testing.assert_allclose(obj.get_frontier(), np.asarray(base) - obj.get_residual())


def test_weak_cross_constraints_use_original_inputs():
    data = pd.DataFrame({"x": [.5, 2., 3.], "y": [2., 3., 4.], "b": [3., 4., 5.]})
    obj = CNLSDDFweak(data, "x=y:b", gx=[2], gy=[1], gb=[0], rts=RTS_VRS2)
    model = obj.__model__
    assert len(model.red_factor_rule) == len(data) ** 2
    model.alpha[1].set_value(-1)
    model.delta[1, 0].set_value(1)
    assert value(model.red_factor_rule[0, 1].body) == pytest.approx(-.5)


def test_ddf_negative_frontier_is_not_clipped_into_efficiency():
    data = pd.DataFrame({"x": [1., 2., 3.], "y": [2., 3., 4.], "b": [1., 2., 4.]})
    obj = CNLSDDFweak(data, "x=y:b", gx=[0], gy=[0], gb=[1], rts=RTS_VRS2)
    for i in obj.__model__.I:
        obj.__model__.epsilon[i].set_value(0)
    obj.optimization_status = 1
    rd = StoNED(obj)
    rd.residual_minus = np.full(3, -2.)
    rd.frontier_shift = rd.mu = 2.
    rd.get_technical_inefficiency = lambda method: np.array([2., 1., 1.])
    with pytest.warns(RuntimeWarning, match="Infeasible"):
        result = rd.get_technical_efficiency_components(RED_QLE)
    np.testing.assert_allclose(result.frontier_b_0, [-1., 0., 2.])
    np.testing.assert_allclose(result.noise_free_b_0, [1., 1., 3.])
    np.testing.assert_allclose(result.TE, [np.nan, 0., 2/3], equal_nan=True)
    assert result.negative_frontier.tolist() == [True, False, False]


def test_radial_multiple_bad_outputs_and_invalid_selectors():
    data = pd.DataFrame({"x": [1., 2., 3.], "y": [2., 3., 4.],
                         "b": [3., 4., 5.], "c": [6., 8., 10.]})
    obj = CNLSSDweak(data, "x=y:b c", gx=[0], gy=[0], gb=[1, 1])
    assert len(obj.__model__.kappa) == 6
    assert obj.__model__.frontier[0].lb < 1
    with pytest.raises(ValueError, match="one radial group"):
        CNLSSDweak(data, "x=y:b", gx=[1], gy=[1], gb=[0])
    with pytest.raises(ValueError, match="zeros and ones"):
        CNLSSDweak(data, "x=y:b", gx=[0], gy=[0], gb=[.5])
