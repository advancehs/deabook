"""Check the explicit deterministic alternative to unidentified random effects."""

import numpy as np
import pandas as pd
import pytest

from deabook.CQERDFDDFweak import CQRweak
from deabook.constant import FUN_PROD, FUN_COST, RTS_CRS, RTS_VRS


def fitted_quantile(fun=FUN_PROD, rts=RTS_CRS, units=1.):
    data = pd.DataFrame({"x": np.ones(5), "b": np.ones(5),
                         "y": units * np.array([8., 12., 20., 30., 45.])})
    obj = CQRweak(data, "x=y:b", tau=.5, fun=fun, rts=rts)
    # For identical inputs and emissions, 20 is the fitted sample median.
    model = obj.__model__
    for i in model.I:
        if rts == RTS_VRS:
            model.alpha[i].set_value(0)
        model.beta[i, 0].set_value(0)
        model.delta[i, 0].set_value(20 * units)
        residual = data.y[i] - 20 * units
        model.epsilon_plus[i].set_value(max(0, residual))
        model.epsilon_minus[i].set_value(max(0, -residual))
    obj.optimization_status = 1
    return obj


@pytest.mark.parametrize("fun", [FUN_PROD, FUN_COST])
@pytest.mark.parametrize("rts", [RTS_CRS, RTS_VRS])
def test_common_frontier_envelops_every_observation(fun, rts):
    obj = fitted_quantile(fun, rts)
    result = obj.get_deterministic_efficiency_components()
    if fun == FUN_PROD:
        np.testing.assert_allclose(result.frontier_y_0, 45.)
        expected = obj.y[:, 0] / 45
        assert np.all(result.frontier_y_0 >= obj.y[:, 0] - 1e-12)
    else:
        np.testing.assert_allclose(result.frontier_y_0, 8.)
        expected = 8 / obj.y[:, 0]
        assert np.all(result.frontier_y_0 <= obj.y[:, 0] + 1e-12)
    np.testing.assert_allclose(result.TE, expected)
    np.testing.assert_allclose(obj.get_deterministic_efficiency(), expected)
    assert result.TE.between(0, 1).all()
    assert result.TE.eq(1).sum() == 1
    # A common scale moves every plane, rather than clipping individual ratios.
    scale = result.frontier_y_0 / result.fitted_y_0
    np.testing.assert_allclose(scale, scale.iloc[0])
    assert not np.allclose(result.TE, np.clip(obj.get_quantile_ratio(), 0, 1))
    scaled = fitted_quantile(fun, rts, units=1000).get_deterministic_efficiency_components()
    np.testing.assert_allclose(scaled.TE, result.TE, rtol=1e-12)
    np.testing.assert_allclose(scaled.frontier_y_0, result.frontier_y_0 * 1000)


def test_nonpositive_quantile_is_rejected_without_manufacturing_efficiency():
    obj = fitted_quantile()
    for i in obj.__model__.I:
        obj.__model__.delta[i, 0].set_value(0)
    with pytest.raises(ValueError, match="positive finite"):
        obj.get_deterministic_efficiency()


def test_failed_moment_decomposition_retains_the_reason():
    obj = fitted_quantile()
    # A single extreme positive production residual violates the MOM sign.
    obj.y = obj.y.copy()  # pandas 3 may expose a read-only NumPy view.
    obj.y[-1, 0] = 2000
    with pytest.raises(ValueError, match="skewness"):
        obj.get_technical_efficiency(distribution="truncated_normal", method="MOM")
    assert not obj.stoned.diagnostics["success"]
    assert obj.stoned.diagnostics["failure_reason"] == "wrong_skewness"
    assert obj.stoned.diagnostics["residual_skewness"] > 0
