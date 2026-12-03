"""Frontier envelopment and denoised radial evaluation have separate directions."""

from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest

from deabook.CNLSSDFDDF import CNLSDDF
from deabook.DDFfrontier import DDFfrontier
from deabook.StoNED import StoNED
from deabook.constant import CET_ADDI, FUN_PROD, RTS_VRS1


def technology():
    return DDFfrontier([[1.], [2.], [3.]], [[2.], [3.], [3.5]])


def test_radial_evaluation_reprojects_joint_direction_to_fixed_inputs_or_outputs():
    frontier = technology()
    # (2,3) is the estimated frontier point; u=.5 in direction (1,1)
    # gives the denoised point (2.5,2.5). Its radial output target is
    # (2.5,3.25), while its radial input target is (1.5,2.5).
    distance = frontier.get_directional_distance([[2.5]], [[2.5]], [1.], [1.])
    assert distance.distance.iloc[0] == pytest.approx(.5)
    output = frontier.get_radial_efficiency([[2.5]], [[2.5]], "output")
    inputs = frontier.get_radial_efficiency([[2.5]], [[2.5]], "input")
    assert output.TE.iloc[0] == pytest.approx(2.5 / 3.25)
    assert output.radial_target_y_0.iloc[0] == pytest.approx(3.25)
    assert output.radial_target_x_0.iloc[0] == pytest.approx(2.5)
    assert inputs.TE.iloc[0] == pytest.approx(1.5 / 2.5)
    assert inputs.radial_target_x_0.iloc[0] == pytest.approx(1.5)
    assert inputs.radial_target_y_0.iloc[0] == pytest.approx(2.5)
    assert output.TE.iloc[0] != pytest.approx(min(2 / 2.5, 2.5 / 3))


def test_multiple_outputs_have_one_common_radial_ratio():
    frontier = DDFfrontier([[2.], [2.]], [[4., 1.], [1., 4.]])
    result = frontier.get_radial_efficiency([[2.]], [[1., 1.]])
    assert result.radial_factor.iloc[0] == pytest.approx(2.5)
    assert result.TE.iloc[0] == pytest.approx(.4)
    for j in range(2):
        assert result[f'noise_free_y_{j}'].iloc[0] / result[f'radial_target_y_{j}'].iloc[0] == pytest.approx(.4)


def test_distance_scales_but_radial_efficiency_is_unit_invariant():
    frontier = technology()
    a = frontier.get_directional_distance([[2.5]], [[2.5]], [1.], [1.])
    b = frontier.get_directional_distance([[2.5]], [[2.5]], [7.], [7.])
    np.testing.assert_allclose(a.distance, 7 * b.distance)
    scaled = DDFfrontier(frontier.x * 1000, frontier.y * .01)
    a = frontier.get_radial_efficiency([[2.5]], [[2.5]])
    b = scaled.get_radial_efficiency([[2500.]], [[.025]])
    np.testing.assert_allclose(a.TE, b.TE)


def test_noisy_frontier_distance_is_signed_and_not_inefficiency():
    result = technology().get_directional_distance([[2.]], [[4.]], [0.], [1.])
    assert result.distance.iloc[0] == pytest.approx(-1.)


def test_infeasible_and_zero_rows_are_retained_without_clipping():
    result = technology().get_radial_efficiency([[2.], [.5], [2.], [2.]],
                                               [[4.], [1.], [0.], [-1.]])
    assert len(result) == 4 and result.TE.isna().all()
    assert result.status.tolist() == ['failed', 'failed', 'undefined_direction', 'invalid_coordinates']
    with pytest.raises(ValueError, match='All recovered'):
        DDFfrontier([[1.], [-1.]], [[2.], [3.]])


@pytest.mark.parametrize('gx,gy', [(0., 1.), (1., 0.), (1., 1.), (4., 4.)])
def test_stoned_restores_translated_coordinates_and_distinguishes_targets(gx, gy):
    fx = np.array([1., 2., 3.])
    fy = np.array([2., 3., 3.5])
    scale = max(gx, gy)
    e = np.array([.2, -.2, .1]) / scale
    u = np.array([.1, .5, .2]) / scale
    shift = .7 / scale
    data = pd.DataFrame({'x': fx - e * gx, 'y': fy + e * gy})
    model = CNLSDDF(data, 'x=y', gx=[gx], gy=[gy], rts=RTS_VRS1)
    for i in model.__model__.I:
        model.__model__.epsilon[i].set_value(-(e[i] + shift))
    model.optimization_status = 1
    rd = StoNED(model)
    rd.residual_minus = e
    rd.frontier_shift = shift
    rd.get_technical_inefficiency = lambda method: u
    result = rd.get_ddf_radial_efficiency_components()
    np.testing.assert_allclose(result.frontier_x_0, fx)
    np.testing.assert_allclose(result.frontier_y_0, fy)
    np.testing.assert_allclose(result.noise_free_x_0, fx + u * gx)
    np.testing.assert_allclose(result.noise_free_y_0, fy - u * gy)
    assert (result.status == 'ok').all()
    assert result.TE.between(0, 1).all()
    frontier_distance = rd.ddf_frontier.get_directional_distance(fx, fy, [gx], [gy])
    clean_distance = rd.ddf_frontier.get_directional_distance(fx + u * gx, fy - u * gy, [gx], [gy])
    np.testing.assert_allclose(frontier_distance.distance, 0, atol=1e-9)
    np.testing.assert_allclose(clean_distance.distance, u, atol=1e-9)


def test_weak_disposal_allows_joint_abatement_but_not_free_emission_reduction():
    frontier = DDFfrontier([[2.]], [[4.]], [[2.]])
    # Half the good and bad outputs at unchanged inputs is feasible.
    joint = frontier.get_directional_distance([[2.]], [[2.]], [0.], [1.], b=[[1.]], gb=[1.])
    assert joint.distance.iloc[0] == pytest.approx(0.)
    # Cutting emissions alone puts the point outside the technology.
    outside = frontier.get_directional_distance([[2.]], [[4.]], [0.], [0.], b=[[1.]], gb=[1.])
    assert outside.distance.iloc[0] == pytest.approx(-1.)
    output = frontier.get_radial_efficiency([[2.]], [[2.]], b=[[1.]])
    assert output.TE.iloc[0] == pytest.approx(1.)
    bad = frontier.get_radial_efficiency([[2.]], [[2.]], 'bad', b=[[2.]])
    assert bad.TE.iloc[0] == pytest.approx(.5)
    assert bad.radial_target_b_0.iloc[0] == pytest.approx(1.)
    assert bad.radial_target_y_0.iloc[0] == pytest.approx(2.)


@pytest.mark.parametrize('gx,gy,gb', [(0., 1., 0.), (1., 0., 0.), (0., 0., 1.),
                                     (1., 1., 0.), (1., 2., .5)])
def test_stoned_weak_ddf_supports_all_direction_groups(gx, gy, gb):
    from deabook.CNLSSDFDDFweak import CNLSDDFweak
    from deabook.CQERDFDDFweak import CQRDDFweak
    from deabook.constant import RTS_VRS, RTS_VRS2

    e = np.array([.1, -.2, .3])
    u = np.array([.1, .2, .3])
    data = pd.DataFrame({'x': 2 - e * gx, 'y': 4 + e * gy, 'b': 2 - e * gb})
    for cls, rts in [(CNLSDDFweak, RTS_VRS2), (CQRDDFweak, RTS_VRS)]:
        options = {'tau': .5} if cls is CQRDDFweak else {}
        model = cls(data, 'x=y:b', gx=[gx], gy=[gy], gb=[gb], rts=rts, **options)
        for i in model.__model__.I:
            if cls is CNLSDDFweak:
                model.__model__.epsilon[i].set_value(-(e[i] + .5))
            else:
                model.__model__.epsilon_plus[i].set_value(e[i] + .5)
                model.__model__.epsilon_minus[i].set_value(0.)
        model.optimization_status = 1
        rd = StoNED(model)
        rd.residual_minus = e
        rd.get_technical_inefficiency = lambda method: u
        for orientation in ['output', 'input', 'bad']:
            result = rd.get_ddf_radial_efficiency_components(orientation=orientation)
            assert result.status.eq('ok').all()
            assert result.TE.between(0, 1).all()
            np.testing.assert_allclose(result.frontier_b_0, 2.)
            np.testing.assert_allclose(result.noise_free_b_0, 2 + u * gb)
            expected = {'output': (4 - u * gy) / 4,
                        'input': 2 / (2 + u * gx),
                        'bad': (4 - u * gy) / (2 * (2 + u * gb))}
            np.testing.assert_allclose(result.TE, expected[orientation])
            clean = rd.ddf_frontier.get_directional_distance(
                result[['noise_free_x_0']], result[['noise_free_y_0']], [gx], [gy],
                b=result[['noise_free_b_0']], gb=[gb],
            )
            np.testing.assert_allclose(clean.distance, u)


def test_weak_envelope_matches_the_books_multiplier_constraints():
    from scipy.optimize import linprog

    x, y, b = np.array([2., 3.]), np.array([4., 5.]), np.array([2., 3.])
    frontier = DDFfrontier(x, y, b)
    result = frontier.get_directional_distance([3.], [2.], [.2], [1.], b=[3.], gb=[.5])
    # Independent multiplier LP: alpha + beta*x - gamma*y + kappa*b.
    planes = np.column_stack((np.ones(2), x, -y, b))
    shutdown = np.column_stack((np.ones(2), x, np.zeros((2, 2))))
    fit = linprog([1., 3., -2., 3.], A_ub=-np.vstack((planes, shutdown)),
                  b_ub=np.zeros(4), A_eq=[[0., .2, 1., .5]], b_eq=[1.],
                  bounds=[(None, None), (0, None), (0, None), (0, None)], method='highs')
    assert fit.success
    assert result.distance.iloc[0] == pytest.approx(fit.fun)


def test_context_is_not_silently_pooled_into_one_frontier():
    model = SimpleNamespace(optimization_status=1, fun=FUN_PROD, cet=CET_ADDI,
                            distance_type='directional', z=np.ones((3, 1)),
                            get_residual=lambda: np.array([-1., 0., 1.]))
    with pytest.raises(NotImplementedError, match='environmental reference'):
        StoNED(model).get_ddf_radial_efficiency_components()


def test_lp_roundoff_is_resolved_on_a_feasible_exact_bound(monkeypatch):
    from deabook import DDFfrontier as module
    from scipy.optimize import linprog

    calls = []

    def solver(**kwargs):
        fit = linprog(**kwargs)
        calls.append(kwargs['bounds'][-1])
        if len(calls) == 1:
            fit.x[-1] = -1e-14
        return fit

    monkeypatch.setattr(module, 'linprog', solver)
    result = technology().get_radial_efficiency([[2.]], [[3.]])
    assert calls == [(0, None), (0, 0)]
    assert result.TE.iloc[0] == 1
    assert result.boundary_resolved.iloc[0]
    assert result.radial_distance_raw.iloc[0] == -1e-14


def test_material_bound_violation_is_not_converted_to_efficiency(monkeypatch):
    from deabook import DDFfrontier as module
    from scipy.optimize import linprog

    def solver(**kwargs):
        fit = linprog(**kwargs)
        fit.x[-1] = -.1
        return fit

    monkeypatch.setattr(module, 'linprog', solver)
    result = technology().get_radial_efficiency([[2.]], [[3.]])
    assert result.status.iloc[0] == 'failed'
    assert np.isnan(result.TE.iloc[0])
    assert result.radial_distance_raw.iloc[0] == -.1
    assert not result.boundary_resolved.iloc[0]


def test_fitted_multiple_output_model_recovers_frontier_before_radial_evaluation():
    import pyomo.environ as pyo
    from deabook.constant import RED_QLE

    solver = pyo.SolverFactory('mosek')
    if not solver.available(exception_flag=False) or not solver.license_is_valid():
        pytest.skip('A valid MOSEK license is required for the fitted CNLS check.')
    rng = np.random.default_rng(38)
    x = np.linspace(5., 20., 20)
    mix = rng.uniform(.3, .7, len(x))
    total = 6 + 2 * np.sqrt(x)
    epsilon = np.abs(rng.normal(0, .7, len(x))) + rng.normal(0, .15, len(x))
    gx, gy = [.2], [1., .5]
    data = pd.DataFrame({'x': x + epsilon * gx[0],
                         'y1': mix * total - epsilon * gy[0],
                         'y2': (1 - mix) * total - epsilon * gy[1]})
    model = CNLSDDF(data, 'x=y1 y2', gx=gx, gy=gy, rts=RTS_VRS1)
    solver.solve(model.__model__)
    model.optimization_status = 1
    rd = StoNED(model, residual_location='estimate')
    result = rd.get_ddf_radial_efficiency_components(RED_QLE)
    assert result.status.eq('ok').all()
    assert result.TE.between(0, 1).all()
    np.testing.assert_allclose(result.frontier_envelopment_distance, 0, atol=2e-6)
    fx = result[['frontier_x_0']].to_numpy()
    fy = result[['frontier_y_0', 'frontier_y_1']].to_numpy()
    # Check the actual fitted support planes, independently of the envelope LP.
    planes = (model.get_alpha() + rd.frontier_shift + fx @ model.get_delta().T
              - fy @ model.get_gamma().T)
    np.testing.assert_allclose(planes.min(axis=1), 0, atol=2e-6)
    clean_distance = rd.ddf_frontier.get_directional_distance(
        result[['noise_free_x_0']], result[['noise_free_y_0', 'noise_free_y_1']], gx, gy,
    )
    np.testing.assert_allclose(clean_distance.distance, result.u_hat, atol=2e-6)
