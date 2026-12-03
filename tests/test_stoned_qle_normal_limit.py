"""Do not identify a truncated-normal mean on a numerically flat likelihood."""

from types import SimpleNamespace
import json
import warnings

import numpy as np
from scipy import stats

from deabook.StoNED import StoNED
from deabook.constant import CET_MULT, FUN_PROD, RED_QLE


def model_from_residual(residual):
    residual = np.asarray(residual)
    return SimpleNamespace(
        cet=CET_MULT, fun=FUN_PROD, optimization_status=1,
        y=np.ones(len(residual)), get_residual=lambda: residual,
    )


def test_numerically_equal_normal_limit_does_not_identify_low_efficiency(monkeypatch):
    residual = stats.norm.ppf((np.arange(120) + 0.5) / 120)
    residual -= residual.mean()
    standardized = residual / residual.std()
    null_objective = -stats.norm.logpdf(standardized).sum()

    def near_normal_fit(*args, **kwargs):
        # eta=6 is interior to the optimization box but almost removes
        # truncation. A large latent mean then disappears on centering.
        return SimpleNamespace(success=True, fun=null_objective - 1.2e-7,
                               x=np.array([-0.1, -1.0, 6.0]))

    monkeypatch.setattr("deabook.StoNED.opt.minimize", near_normal_fit)
    decomposition = StoNED(model_from_residual(residual), distribution="truncated_normal")
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        efficiency = decomposition.get_technical_efficiency(RED_QLE)
    assert decomposition.diagnostics["zero_inefficiency"]
    assert decomposition.diagnostics["boundary"]
    assert decomposition.diagnostics["boundary_reason"] == "numerical_likelihood_tie"
    assert decomposition.diagnostics["log_likelihood_gain"] < decomposition.diagnostics["log_likelihood_tolerance"]
    np.testing.assert_array_equal(efficiency, np.ones(len(residual)))


def test_resolved_likelihood_gain_keeps_nonzero_inefficiency():
    rng = np.random.default_rng(20260919)
    residual = rng.normal(0, 0.2, 1000) - abs(rng.normal(0, 0.8, 1000))
    residual -= residual.mean()
    decomposition = StoNED(model_from_residual(residual), distribution="truncated_normal")
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        efficiency = decomposition.get_technical_efficiency(RED_QLE)
    assert decomposition.sigma_u > 0
    assert not decomposition.diagnostics["zero_inefficiency"]
    assert decomposition.diagnostics["log_likelihood_gain"] > 1.0
    assert np.ptp(efficiency) > 0.1
    # Notebook diagnostics are persisted as JSON, including NumPy-estimated scales.
    json.dumps(decomposition.diagnostics)
