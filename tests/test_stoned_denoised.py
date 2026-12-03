"""Independent coordinate identities for additive noise removal and efficiency."""

from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest

from deabook.StoNED import StoNED
from deabook.CNLSSDFDDFweak import CNLSDDFweak
from deabook.CQERDFDDFweak import CQRDDFweak
from deabook.constant import CET_ADDI, FUN_PROD, FUN_COST, RTS_VRS, RTS_VRS2, RED_QLE


def known_decomposition(model, e, u, shift):
    rd = StoNED(model)
    rd.residual_minus = np.asarray(e, dtype=float)
    rd.mu = 2.
    rd.frontier_shift = shift
    rd.get_technical_inefficiency = lambda method: np.asarray(u, dtype=float)
    return rd


@pytest.mark.parametrize("fun", [FUN_PROD, FUN_COST])
def test_known_frontier_separates_noise_from_inefficiency(fun):
    # In the production example: y=7, F=6, u=1, v=2, so TE=5/6, not 7/8.
    sign = 1 if fun == FUN_PROD else -1
    frontier = np.full(3, 6.)
    u, v = np.ones(3), np.array([2., 0., -2.])
    observed = frontier - sign * u + v
    shift = sign * 2.
    raw_residual = observed - (frontier - shift)
    model = SimpleNamespace(fun=fun, cet=CET_ADDI, optimization_status=1,
                            y=observed, get_residual=lambda: raw_residual)
    e = sign * (observed - frontier)
    result = known_decomposition(model, e, u, shift).get_technical_efficiency_components()
    np.testing.assert_allclose(result.frontier_y_0, frontier)
    np.testing.assert_allclose(result.conditional_noise_y_0, v)
    np.testing.assert_allclose(result.noise_free_y_0, frontier - sign * u)
    np.testing.assert_allclose(result.TE, 5 / 6 if sign == 1 else 6 / 7)
    assert 'TE_conditional' not in result
    assert result.efficiency_valid.all()


@pytest.mark.parametrize("cls", [CNLSDDFweak, CQRDDFweak])
@pytest.mark.parametrize("direction", [(0, 1, 0), (1, 0, 0), (0, 0, 1), (1, 2, .5), (3, 6, 1.5)])
def test_joint_ddf_denoising_restores_original_units(cls, direction):
    gx, gy, gb = direction
    scale = max(gx, gy, gb)
    e = np.array([1., -2., .5]) / scale
    u = np.array([.4, .7, .3]) / scale
    shift = 2. / scale
    data = pd.DataFrame({'x': 10 - e * gx, 'y': 6 + e * gy, 'b': 3 - e * gb})
    options = dict(rts=RTS_VRS2) if cls is CNLSDDFweak else dict(tau=.5, rts=RTS_VRS)
    model = cls(data, 'x=y:b', gx=[gx], gy=[gy], gb=[gb], **options)
    raw = e + shift
    for i in model.__model__.I:
        if cls is CNLSDDFweak:
            model.__model__.epsilon[i].set_value(-raw[i])
        else:
            model.__model__.epsilon_plus[i].set_value(max(raw[i], 0))
            model.__model__.epsilon_minus[i].set_value(max(-raw[i], 0))
    model.optimization_status = 1
    result = known_decomposition(model, e, u, shift).get_technical_efficiency_components()
    ratios = []
    for name, g, f, sign in [('x', gx, 10, -1), ('y', gy, 6, 1), ('b', gb, 3, -1)]:
        if not g:
            continue
        nf = f - sign * u * g
        expected = nf / f if sign == 1 else f / nf
        np.testing.assert_allclose(result[f'observed_{name}_0'], data[name])
        np.testing.assert_allclose(result[f'frontier_{name}_0'], f)
        np.testing.assert_allclose(result[f'noise_free_{name}_0'], nf)
        np.testing.assert_allclose(result[f'conditional_noise_{name}_0'], sign * (e + u) * g)
        np.testing.assert_allclose(result[f'TE_{name}_0'], expected)
        ratios.append(expected)
    np.testing.assert_allclose(result.TE, np.min(ratios, axis=0))
    np.testing.assert_allclose(result.frontier_distance, -e)


def test_nonphysical_coordinates_are_visible_but_not_reported_as_efficiency():
    y = np.array([7., 7., 7.])
    f = np.array([6., -1., 0.])
    u = np.array([8., 1., 1.])
    model = SimpleNamespace(fun=FUN_PROD, cet=CET_ADDI, optimization_status=1,
                            y=y, get_residual=lambda: y - f + 2)
    rd = known_decomposition(model, y - f, u, 2.)
    with pytest.warns(RuntimeWarning, match='Infeasible'):
        result = rd.get_technical_efficiency_components()
    assert result.TE.isna().all()
    np.testing.assert_allclose(result.frontier_y_0, f)
    np.testing.assert_allclose(result.noise_free_y_0, f - u)
    assert result.TE_raw_y_0.iloc[0] == pytest.approx(-1 / 3)
    assert result.TE_raw_y_0.iloc[1] == 2
    assert rd.diagnostics['invalid_efficiency_count'] == 3


def test_zero_noise_free_output_is_valid_zero_efficiency():
    model = SimpleNamespace(fun=FUN_PROD, cet=CET_ADDI, optimization_status=1,
                            y=np.array([7.]), get_residual=lambda: np.array([3.]))
    result = known_decomposition(model, [1.], [6.], 2.).get_technical_efficiency_components()
    assert result.TE.iloc[0] == 0 and result.efficiency_valid.iloc[0]
