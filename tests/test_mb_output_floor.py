"""Material balance must distinguish production from shutdown diagnostics."""
import numpy as np
import pandas as pd
import pytest
from pyomo.environ import value

from deabook import DEAmb, PANEL
from deabook.constant import GLOBAL, RTS_CRS
from deabook.core import SolverConfig, solve_pyomo_model
from tests.book_cases.models import material_balance


def production():
    return pd.DataFrame({'id': ['a', 'b'], 'year': [2015, 2016],
                         'K': [1., 1.], 'L': [1., 1.], 'F': [2., 1.],
                         'E': [1., 1.], 'CO2': [2., 1.]}, index=[8, 3])


def mb(data=None, **kwargs):
    return DEAmb.MB(production() if data is None else data,
                    sent='K L+F=E:CO2', sx=[[0, 0, 1]], sy=[[0]],
                    rts=RTS_CRS, **kwargs)


@pytest.mark.parametrize('floor', [0., 0.8, 1.])
def test_consistent_data_shutdown_and_output_floor(floor):
    model = mb(level=4, output_floor=floor)
    np.testing.assert_allclose(model.check_balance(), 0)
    result, _ = model.optimize(solver='highs')
    assert result.optimization_status.eq('ok').all()
    np.testing.assert_allclose(result['best of Undesirable'], floor)


def test_inconsistent_data_is_detected_even_when_output_floor_prevents_zero():
    data = production()
    data['CO2'] = [1., 0.5]
    model = mb(data, level=4, output_floor=1)
    with pytest.raises(ValueError, match='incompatible in 2 of 2'):
        model.check_balance()
    np.testing.assert_allclose(model.check_balance(strict=False).CO2, [-1., -0.5])
    for problem in model._make_backend()._models.values():
        assert solve_pyomo_model(problem, SolverConfig(solver='highs')).ok
        assert value(problem.objy_np[0]) >= 1 - 1e-8
        assert value(problem.objb[0]) > 0


def test_balance_check_includes_reference_observations():
    data = production()
    data.loc[3, 'CO2'] = 0.5
    with pytest.raises(ValueError, match='incompatible in 1 of 2'):
        mb(data, level=4, evalindex='year=[2015]', refindex='year=[2016]').check_balance()
    assert len(mb(data, level=4, evalindex='year=[2015]',
                  refindex='year=[2015]').check_balance()) == 1


def test_floor_is_forwarded_through_panel():
    data = production()
    model = PANEL.tech(data, id='id', year='year', sent='K L+F=E:CO2',
                       method=DEAmb.MB, sx=[[0, 0, 1]], sy=[[0]],
                       rts=RTS_CRS, level=4, output_floor=1, tech=GLOBAL)
    result = model.solve(solver='highs')
    assert result.optimization_status.eq('ok').all()
    np.testing.assert_allclose(result['best of Undesirable'], 1.)


def test_floor_handles_multiple_nonpolluting_outputs_at_level_five():
    data = pd.DataFrame({'K': [1.], 'L': [1.], 'F': [3.],
                         'E': [2.], 'H': [4.], 'P': [1.], 'CO2': [2.]})
    model = DEAmb.MB(data, sent='K L+F=E H+P:CO2', sx=[[0, 0, 1]],
                    sy=[[0, 0, 1]], rts=RTS_CRS, level=5, output_floor=0.8)
    np.testing.assert_allclose(model.check_balance(), 0.)
    problem = model._make_backend()._models[0]
    assert solve_pyomo_model(problem, SolverConfig(solver='highs')).ok
    assert value(problem.objy_np[0]) >= 1.6 - 1e-8
    assert value(problem.objy_np[1]) >= 3.2 - 1e-8
    assert value(problem.objb[0]) == pytest.approx(1.6)


@pytest.mark.parametrize('floor', [-0.1, 1.1, np.nan, np.inf, True, '1'])
def test_invalid_floor_rejected(floor):
    with pytest.raises(ValueError, match='output_floor'):
        mb(level=4, output_floor=floor)


def test_independent_lp_matches_public_interface_with_floor():
    data = production()
    X, Y, B = data[['K', 'L', 'F']].to_numpy(), data[['E']].to_numpy(), data[['CO2']].to_numpy()
    independent = [material_balance(X, Y, B, x, y, b, 1., 4, output_floor=0.8)
                   for x, y, b in zip(X, Y, B)]
    actual, _ = mb(level=4, output_floor=0.8).optimize(solver='highs')
    np.testing.assert_allclose(actual['best of Undesirable'], independent)
