"""The MB solver must enforce the scale and material groups requested by callers."""

import numpy as np
import pandas as pd
import pytest

from deabook import DEAmb, PANEL
from deabook.constant import GLOBAL, RTS_CRS, RTS_VRS, RTS_VRS1, RTS_VRS2


def production():
    return pd.DataFrame({"id": ["a", "b"], "year": [2015, 2016],
                         "K": [1., 2.], "F": [1., 3.], "E": [1., 2.], "B": [1., 3.]})


def model(data=None, **kwargs):
    return DEAmb.MB(production() if data is None else data, sent="K+F=E:B",
                    sx=[[0, 1]], sy=[[0]], **kwargs)


@pytest.mark.parametrize("level", [1, 2, 3])
def test_vrs_alias_has_convexity_constraint_and_differs_from_crs(level):
    solved = {}
    for rts in (RTS_CRS, RTS_VRS, RTS_VRS1):
        result, _ = model(level=level, rts=rts).optimize(solver="highs")
        assert result.optimization_status.eq("ok").all()
        solved[rts] = result["best of Undesirable"].to_numpy()
    # Under CRS activity a can be doubled. VRS must use activity b to deliver E=2.
    np.testing.assert_allclose(solved[RTS_CRS], [1, 2])
    np.testing.assert_allclose(solved[RTS_VRS], [1, 3])
    np.testing.assert_allclose(solved[RTS_VRS1], solved[RTS_VRS])


def test_vrs_alias_is_forwarded_through_panel():
    data = production()
    panel = PANEL.tech(data, id="id", year="year", sent="K+F=E:B", method=DEAmb.MB,
                       sx=[[0, 1]], sy=[[0]], level=3, rts=RTS_VRS, tech=GLOBAL)
    result = panel.solve(solver="highs").sort_values("id")
    np.testing.assert_allclose(result["best of Undesirable"], [1, 3])


@pytest.mark.parametrize("rts", ["typo", RTS_VRS2, None])
def test_invalid_scale_cannot_silently_become_crs(rts):
    with pytest.raises(ValueError, match="rts must be one of"):
        model(level=3, rts=rts).optimize(solver="highs")


@pytest.mark.parametrize("entry", [1., "factor"])
@pytest.mark.parametrize("group", ["input", "output"])
@pytest.mark.parametrize("operation", ["check_balance", "optimize"])
def test_nonpolluting_groups_cannot_hide_positive_material_coefficients(entry, group, operation):
    data = pd.DataFrame({"K": [1.], "F": [2.], "E": [1.], "factor": [1.]})
    data["B"] = 3. if group == "input" else 1.
    sx = [[entry, 1]] if group == "input" else [[0, 1]]
    sy = [[0]] if group == "input" else [[entry]]
    mb = DEAmb.MB(data, sent="K+F=E:B", sx=sx, sy=sy, level=3, rts=RTS_CRS)
    with pytest.raises(ValueError, match="non-polluting variables must be zero"):
        if operation == "optimize":
            mb.optimize(solver="highs")
        else:
            mb.check_balance(strict=False)


def test_nonpolluting_coefficient_in_reference_only_row_is_checked():
    data = production()
    data["factor"] = [0., 1.]
    data["B"] = data.F + data.factor * data.K
    mb = DEAmb.MB(data, sent="K+F=E:B", sx=[["factor", 1]], sy=[[0]],
                   level=3, rts=RTS_CRS, evalindex="year=[2015]", refindex="year=[2016]")
    with pytest.raises(ValueError, match="non-polluting variables must be zero"):
        mb.optimize(solver="highs")


def test_reclassifying_material_output_allows_balanced_projection():
    data = pd.DataFrame({"K": [1.], "F": [2.], "E": [1.], "B": [1.]})
    mb = DEAmb.MB(data, sent="K+F=+E:B", sx=[[0, 1]], sy=[[1]], level=3, rts=RTS_CRS)
    np.testing.assert_allclose(mb.check_balance(), 0)
    result, _ = mb.optimize(solver="highs")
    assert result.optimization_status.eq("ok").all()
    np.testing.assert_allclose(mb.projection_balance().target_residual, 0)


def test_zero_nonpolluting_coefficient_columns_remain_valid():
    data = production()
    data["zero"] = 0.
    mb = DEAmb.MB(data, sent="K+F=E:B", sx=[["zero", 1]], sy=[["zero"]],
                   level=3, rts=RTS_CRS)
    result, _ = mb.optimize(solver="highs")
    np.testing.assert_allclose(result["best of Undesirable"], [1, 2])
    np.testing.assert_allclose(mb.projection_balance().target_residual, 0)
