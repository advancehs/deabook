"""Physical ratios, posterior integration and units for multiplicative extensions."""

import warnings

import numpy as np
import pandas as pd
import pytest
from scipy.integrate import quad
from scipy.stats import norm

from deabook.CNLSSDFDDFweak import CNLSDDFweak
from deabook.CQERDFDDFweak import CQRweak, CQRDDFweak
from deabook.StoNED import StoNED
from deabook.constant import RTS_CRS, RED_MOM, RED_QLE, RED_KDE


def fitted_model(cls, units=1.0, direction=1.0):
    rng = np.random.default_rng(87)
    u = np.abs(rng.normal(0, .5, 180))
    v = rng.normal(0, .18, 180)
    data = pd.DataFrame({"x": np.ones(len(u)), "y": np.full(len(u), 10.),
                         "b": units * 8 * np.exp(u + v)})
    if cls is CQRweak:
        data["y"] = units * 12 * np.exp(-u + v)
        obj = cls(data, "x=y:b", tau=.5, rts=RTS_CRS)
        residual = data.y.to_numpy() - 10 * units
    else:
        options = {"tau": .5} if cls is CQRDDFweak else {}
        obj = cls(data, "x=y:b", gx=[0], gy=[0], gb=[direction * units],
                  rts=RTS_CRS, **options)
        residual = (10 * units - data.b.to_numpy()) / (direction * units)
    model = obj.__model__
    for i in model.I:
        if cls is CNLSDDFweak:
            model.delta[i, 0].set_value(0)
            model.gamma[i, 0].set_value(1 / direction)
            model.kappa[i, 0].set_value(1 / (direction * units))
            model.epsilon[i].set_value(-residual[i])
        else:
            model.beta[i, 0].set_value(10 * units if cls is CQRweak else 0)
            model.delta[i, 0].set_value(0 if cls is CQRweak else 1 / (direction * units))
            if cls is CQRDDFweak:
                model.gamma[i, 0].set_value(1 / direction)
            model.epsilon_plus[i].set_value(max(residual[i], 0))
            model.epsilon_minus[i].set_value(max(-residual[i], 0))
    obj.optimization_status = 1
    return obj


@pytest.mark.parametrize("cls", [CNLSDDFweak, CQRweak, CQRDDFweak])
@pytest.mark.parametrize("distribution", ["half_normal", "truncated_normal"])
@pytest.mark.parametrize("method", [RED_MOM, RED_QLE, RED_KDE])
def test_efficiency_is_a_noise_free_coordinate_ratio(cls, distribution, method):
    obj = fitted_model(cls)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        result = obj.get_technical_efficiency_components(method, distribution=distribution, residual_scale="log_ratio")
    name = "y_0" if cls is CQRweak else "b_0"
    sign = 1 if cls is CQRweak else -1
    observed = result[f"observed_{name}"]
    frontier = result[f"frontier_{name}"]
    noise_free = result[f"noise_free_{name}"]
    assert ((result.TE > 0) & (result.TE <= 1)).all()
    assert ((result.TE_conditional > 0) & (result.TE_conditional <= 1)).all()
    assert (result.TE_conditional >= result.TE - 1e-10).all()
    assert (frontier > 0).all()
    np.testing.assert_allclose(result.TE, (noise_free / frontier) ** sign)
    np.testing.assert_allclose(noise_free, observed * np.exp(-result.conditional_log_noise))
    np.testing.assert_allclose(result.composite_error, sign * np.log(observed / frontier))
    assert obj.stoned.diagnostics["no_clipping"]
    if cls is CNLSDDFweak:
        # Evaluate every scaled supporting plane at each returned frontier point.
        scale = result.frontier_scale.iloc[0]
        y = np.asarray(obj.y) + np.asarray(obj.basexyb)[:, None] * obj.gy
        planes = (scale * obj.x_original @ obj.get_delta().T
                  - scale * y @ obj.get_gamma().T
                  + frontier.to_numpy()[:, None] * obj.get_kappa().T)
        np.testing.assert_allclose(planes.min(axis=1), 0, atol=1e-10)
        assert obj.stoned.diagnostics["rts_preserved"]
        assert obj.stoned.diagnostics["weak_disposability_preserved"]


@pytest.mark.parametrize("cls", [CNLSDDFweak, CQRweak, CQRDDFweak])
def test_units_and_direction_normalization_do_not_change_efficiency(cls):
    reference = fitted_model(cls).get_technical_efficiency_components(RED_QLE, residual_scale="log_ratio")
    scaled = fitted_model(cls, units=1000., direction=7.).get_technical_efficiency_components(RED_QLE, residual_scale="log_ratio")
    name = "y_0" if cls is CQRweak else "b_0"
    np.testing.assert_allclose(reference.TE, scaled.TE, rtol=1e-7)
    np.testing.assert_allclose(reference[f"frontier_{name}"] * 1000,
                               scaled[f"frontier_{name}"], rtol=1e-7)


@pytest.mark.parametrize("distribution", ["half_normal", "truncated_normal"])
def test_conditional_efficiency_matches_independent_bayes_integral(distribution):
    obj = fitted_model(CNLSDDFweak)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        result = obj.get_technical_efficiency_components(RED_QLE, distribution=distribution, residual_scale="log_ratio")
    rd = obj.stoned
    for i in [0, 30, 90]:
        e = result.composite_error.iloc[i]
        # Resolve a near-zero-noise posterior in its own scale, not a unit grid.
        center, width = max(0., rd.mu_star[i]), rd.sigma_star
        log_reference = (norm.logpdf(center, loc=rd.mu_latent, scale=rd.sigma_u)
                         + norm.logpdf(e + center, scale=rd.sigma_v))
        def density(z):
            u = center + width * z
            return np.exp(norm.logpdf(u, loc=rd.mu_latent, scale=rd.sigma_u)
                          + norm.logpdf(e + u, scale=rd.sigma_v) - log_reference)
        lower, upper = max(-12., -center / width), 12.
        mass = quad(density, lower, upper, epsabs=1e-11)[0]
        conditional = quad(lambda z: np.exp(-center - width * z) * density(z),
                           lower, upper, epsabs=1e-11)[0] / mass
        np.testing.assert_allclose(result.TE_conditional.iloc[i], conditional, rtol=1e-7)


def test_invalid_fitted_coordinate_is_rejected_instead_of_clipped():
    obj = fitted_model(CNLSDDFweak)
    obj.__model__.epsilon[0].set_value(1000.)
    with pytest.raises(ValueError, match="positive finite"):
        obj.get_technical_efficiency(RED_QLE, residual_scale="log_ratio")


def test_joint_direction_is_not_silently_converted_to_exponential_efficiency():
    obj = fitted_model(CNLSDDFweak)
    obj.gx = [1]
    with pytest.raises(NotImplementedError, match="exactly one active"):
        obj.get_technical_efficiency(RED_QLE, residual_scale="log_ratio")


def test_quantile_positions_remain_available_and_distinct_from_efficiency():
    obj = fitted_model(CQRDDFweak)
    raw = obj.get_quantile_components()
    bounded = obj.get_technical_efficiency_components(residual_scale="log_ratio")
    assert (raw.quantile_ratio > 1).any()
    assert (bounded.TE < 1).all()
    np.testing.assert_allclose(raw.adjusted_b_0, 10.)


@pytest.mark.parametrize("coordinate", ["x", "y", "b"])
def test_directional_coordinate_restoration_and_orientation(coordinate):
    rng = np.random.default_rng(87)
    log_inefficiency = np.abs(rng.normal(0, .5, 100)) - rng.normal(0, .2, 100)
    sign = 1 if coordinate == "y" else -1
    observed = 10 * np.exp(-sign * log_inefficiency)
    data = pd.DataFrame({"x": np.full(100, 10.), "y": np.full(100, 10.),
                         "b": np.full(100, 10.)})
    data[coordinate] = observed
    obj = CNLSDDFweak(data, "x=y:b", gx=[int(coordinate == "x")], gy=[int(coordinate == "y")],
                      gb=[int(coordinate == "b")], rts=RTS_CRS)
    for i in obj.__model__.I:
        obj.__model__.epsilon[i].set_value(-sign * (observed[i] - 10))
        obj.__model__.delta[i, 0].set_value(0 if coordinate == "b" else 1)
        obj.__model__.gamma[i, 0].set_value(1)
        obj.__model__.kappa[i, 0].set_value(1 if coordinate == "b" else 0)
    obj.optimization_status = 1
    result = obj.get_technical_efficiency_components(RED_QLE, residual_scale="log_ratio")
    np.testing.assert_allclose(result[f"observed_{coordinate}_0"], observed)
    np.testing.assert_allclose(result[f"fitted_{coordinate}_0"], 10.)
    np.testing.assert_allclose(result.log_ratio_residual, -log_inefficiency)
    np.testing.assert_allclose(result.TE, (
        result[f"noise_free_{coordinate}_0"] / result[f"frontier_{coordinate}_0"]
    ) ** sign)


def test_radial_log_residual_is_not_replaced_by_an_unrelated_output_ratio():
    obj = fitted_model(CNLSDDFweak)
    obj.distance_type = "radial"
    with pytest.raises(ValueError, match="already supply log residuals"):
        StoNED(obj, residual_scale="log_ratio").get_technical_efficiency(RED_QLE)
