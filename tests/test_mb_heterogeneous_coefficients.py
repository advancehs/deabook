"""DMU-specific material factors must follow row labels and reference flows."""
import numpy as np
import pandas as pd
import pytest

from deabook import DEAmb, PANEL
from deabook.constant import GLOBAL, RTS_CRS
from tests.book_cases.models import material_balance


def sample():
    return pd.DataFrame({
        "id": ["a", "b", "c"], "year": [2015, 2016, 2017],
        "K": [4., 2., 1.], "L": [4., 2., 1.], "F": [4., 2., 1.],
        "E": [1., 1., 1.], "CO2": [8., 2., 3.], "s_CO2": [2., 1., 3.],
    }, index=["row-c", "row-a", "row-b"])


def model(data=None, **kwargs):
    return DEAmb.MB(sample() if data is None else data, sent="K L+F=E:CO2",
                    sx=[[0, 0, "s_CO2"]], sy=[[0]], rts=RTS_CRS, **kwargs)


@pytest.mark.parametrize("level", [1, 2, 3])
def test_local_factors_match_independent_lp_and_projected_flows(level):
    data = sample()
    unchanged = data.copy(deep=True)
    mb = model(data, level=level)
    np.testing.assert_allclose(mb.check_balance(), 0, atol=1e-12)
    result, _ = mb.optimize(solver="highs")
    X = data[["K", "L", "F"]].to_numpy()
    Y, B = data[["E"]].to_numpy(), data[["CO2"]].to_numpy()
    expected = [material_balance(X, Y, B, x, y, b, coefficient, level)
                for x, y, b, coefficient in zip(X, Y, B, data.s_CO2)]
    np.testing.assert_allclose(result["best of Undesirable"], expected)
    audit = mb.projection_balance().xs("CO2", level="pollutant")
    np.testing.assert_allclose(audit.target_emission,
                               data.s_CO2.loc[audit.index] * audit.effective_input_F)
    np.testing.assert_allclose(audit[["target_residual", "reference_residual"]], 0, atol=1e-10)
    assert (audit.reference_output_E >= data.E - 1e-8).all()
    assert (audit.target_emission > 0).all()
    pd.testing.assert_frame_equal(data, unchanged)


def test_reference_rows_use_their_own_coefficients_and_are_validated():
    data = sample()
    mb = model(data, level=3, evalindex="year=[2015]", refindex="year=[2016,2017]")
    assert set(mb.check_balance().index) == set(data.index)
    data.loc["row-a", "s_CO2"] = 0.5
    with pytest.raises(ValueError, match="incompatible in 1 of 3"):
        mb.optimize(solver="highs")


def test_row_reordering_and_unit_scaling_preserve_efficiency():
    data = sample()
    base, _ = model(data, level=3).optimize(solver="highs")
    scaled = data.iloc[::-1].copy()
    scaled.F *= 100
    scaled.CO2 *= 0.01
    scaled.s_CO2 *= 0.01 / 100
    actual, _ = model(scaled, level=3).optimize(solver="highs")
    np.testing.assert_allclose(actual.loc[data.index, "best of Undesirable"] / 0.01,
                               base["best of Undesirable"])


def test_column_coefficients_forward_through_panel():
    data = sample()
    panel = PANEL.tech(data, id="id", year="year", sent="K L+F=E:CO2",
                       method=DEAmb.MB, sx=[[0, 0, "s_CO2"]], sy=[[0]],
                       rts=RTS_CRS, level=3, tech=GLOBAL)
    result = panel.solve(solver="highs").sort_values("id")
    expected, _ = model(data, level=3).optimize(solver="highs")
    np.testing.assert_allclose(result["best of Undesirable"], expected["best of Undesirable"])


@pytest.mark.parametrize("bad", [np.nan, np.inf, -1])
def test_invalid_coefficient_values_rejected(bad):
    data = sample()
    data.loc["row-a", "s_CO2"] = bad
    with pytest.raises(ValueError, match="finite and nonnegative"):
        model(data, level=3).optimize(solver="highs")


def test_missing_coefficient_column_rejected():
    with pytest.raises(ValueError, match="coefficient column 's_CO2' not found"):
        model(sample().drop(columns="s_CO2"), level=3).check_balance()


def test_projection_audit_requires_a_solved_model():
    with pytest.raises(RuntimeError, match="successful optimization"):
        model(level=3).projection_balance()


def test_polluting_output_coefficients_and_multiple_emissions():
    data = pd.DataFrame({"K": [1., 1.], "F": [4., 2.], "E": [1., 1.],
                         "P": [1., 0.5], "CO2": [7., 5.], "SO2": [3., 1.5],
                         "carbon": [2., 3.], "retention": [1., 2.]})
    mb = DEAmb.MB(data, sent="K+F=E+P:CO2 SO2", sx=[[0, "carbon"], [0, 1]],
                   sy=[[0, "retention"], [0, 1]], rts=RTS_CRS, level=3)
    np.testing.assert_allclose(mb.check_balance(), 0)
    result, _ = mb.optimize(solver="highs")
    assert result.optimization_status.eq("ok").all()
    np.testing.assert_allclose(mb.projection_balance()[["target_residual", "reference_residual"]],
                               0, atol=1e-8)
