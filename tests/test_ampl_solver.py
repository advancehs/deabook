"""Optional AMPL module discovery must preserve solver result checks."""
import sys
from types import SimpleNamespace
from unittest.mock import Mock

import pytest
from pyomo.environ import ConcreteModel, Objective, Var
from pyomo.opt import SolverResults, SolverStatus, TerminationCondition

from deabook import core


@pytest.mark.parametrize("name", ["knitro", "knitroampl"])
def test_ampl_module_executable_used_when_native_missing(monkeypatch, name):
    monkeypatch.setattr(core, "_SOLVER_OK", {})
    modules = SimpleNamespace(load=Mock(), find=Mock(return_value="/ampl/bin/knitro"))
    monkeypatch.setitem(sys.modules, "amplpy", SimpleNamespace(modules=modules))
    native = Mock()
    native.available.return_value = False
    bridge = Mock()
    bridge.available.return_value = True
    result = SolverResults()
    result.solver.status = SolverStatus.ok
    result.solver.termination_condition = TerminationCondition.optimal
    bridge.solve.return_value = result
    factory = Mock(side_effect=[native, bridge])
    monkeypatch.setattr(core, "SolverFactory", factory)
    model = Mock()
    outcome = core.solve_pyomo_model(model, core.SolverConfig(solver=name))
    assert outcome.ok
    modules.load.assert_called_once_with(["knitro"])
    factory.assert_called_with("knitroampl", executable="/ampl/bin/knitro")
    bridge.solve.assert_called_once_with(model, tee=False, load_solutions=False)
    model.solutions.load_from.assert_called_once_with(result)


def test_native_solver_does_not_load_optional_ampl(monkeypatch):
    monkeypatch.setattr(core, "_SOLVER_OK", {})
    modules = SimpleNamespace(load=Mock(side_effect=AssertionError("Unexpected AMPL import")))
    monkeypatch.setitem(sys.modules, "amplpy", SimpleNamespace(modules=modules))
    result = SolverResults()
    result.solver.status = SolverStatus.warning
    result.solver.termination_condition = TerminationCondition.infeasible
    native = Mock()
    native.available.return_value = True
    native.solve.return_value = result
    monkeypatch.setattr(core, "SolverFactory", Mock(return_value=native))
    with pytest.raises(RuntimeError, match="infeasible"):
        core.solve_pyomo_model(Mock(), core.SolverConfig(solver="knitro"))
    modules.load.assert_not_called()


def test_missing_ampl_module_keeps_unavailable_contract(monkeypatch):
    monkeypatch.setattr(core, "_SOLVER_OK", {})
    monkeypatch.setitem(sys.modules, "amplpy", None)
    native = Mock()
    native.available.return_value = False
    monkeypatch.setattr(core, "SolverFactory", Mock(return_value=native))
    model = ConcreteModel()
    model.x = Var()
    model.obj = Objective(expr=model.x)
    outcome = core.solve_pyomo_model(model, core.SolverConfig(solver="knitro"), strict=False)
    assert not outcome.ok and outcome.status == "unavailable"
