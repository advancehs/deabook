"""Fractional objectives and removal activities must retain physical meaning."""

import numpy as np
import pandas as pd
import pytest
from scipy.optimize import linprog

from deabook import DEAmb, PANEL
from deabook.constant import GLOBAL, RTS_CRS, RTS_VRS, RTS_VRS1


def production():
    return pd.DataFrame({"id": ["c", "a"], "year": [2015, 2016],
                         "K": [4., 2.], "F": [4., 2.], "E": [1., 1.], "B": [4., 2.]},
                        index=["row-c", "row-a"])


def model(data=None, **kwargs):
    return DEAmb.MB(production() if data is None else data, sent="K+F=E:B",
                    sx=[[0, 1]], sy=[[0]], **kwargs)


@pytest.mark.parametrize("rts", [RTS_CRS, RTS_VRS, RTS_VRS1])
def test_mixed_known_optimum_and_recovered_targets(rts):
    data = production()
    mb = model(objective="mixed", rts=rts)
    result, _ = mb.optimize(solver="highs")
    assert result.optimization_status.eq("ok").all()
    np.testing.assert_allclose(result.rho, [.5, 1])
    numerator = (result.target_input_K / data.K + result.target_input_F / data.F
                 + result.target_emission_B / data.B) / 3
    np.testing.assert_allclose(result.rho, numerator / (result.target_output_E / data.E))
    assert (result.target_output_E >= data.E - 1e-8).all()
    assert (result.target_input_F <= data.F + 1e-8).all()
    np.testing.assert_allclose(mb.projection_balance().target_residual, 0, atol=1e-8)


@pytest.mark.parametrize("rts", [RTS_CRS, RTS_VRS])
def test_mixed_multiple_outputs_matches_independent_lp(rts):
    data = pd.DataFrame({"K": [5., 3., 2.], "F": [8., 5., 4.],
                         "E": [3., 4., 2.], "P": [2., 1., 1.],
                         "B": [6., 4., 3.], "C": [14., 9., 7.]})
    mb = DEAmb.MB(data, sent="K+F=E+P:B C", sx=[[0, 1], [0, 2]],
                   sy=[[0, 1], [0, 1]], objective="mixed", rts=rts)
    result, _ = mb.optimize(solver="highs")
    # Eliminate slacks: x >= X lambda, y <= Y lambda, b >= B lambda,
    # with b = Sx*x - Sy*y. Variables are (lambda[3], x[2], y[2], b[2], t).
    for i, row in data.iterrows():
        c = np.zeros(10)
        c[3:5] = 1 / row[["K", "F"]].to_numpy() / 4
        c[7:9] = 1 / row[["B", "C"]].to_numpy() / 4
        aub, bub, aeq, beq = [], [], [], []
        for variable, offset, sign in [("K", 3, 1), ("F", 4, 1),
                                       ("E", 5, -1), ("P", 6, -1),
                                       ("B", 7, 1), ("C", 8, 1)]:
            constraint = np.zeros(10)
            constraint[:3] = sign * data[variable]
            constraint[offset] = -sign
            aub.append(constraint)
            bub.append(0)
            constraint = np.zeros(10)
            constraint[offset], constraint[9] = sign, -sign * row[variable]
            aub.append(constraint)
            bub.append(0)
        for sx, b in [(1, 7), (2, 8)]:
            constraint = np.zeros(10)
            constraint[4], constraint[6], constraint[b] = sx, -1, -1
            aeq.append(constraint)
            beq.append(0)
        constraint = np.zeros(10)
        constraint[5:7] = 1 / row[["E", "P"]].to_numpy() / 2
        aeq.append(constraint)
        beq.append(1)
        if rts == RTS_VRS:
            constraint = np.zeros(10)
            constraint[:3], constraint[9] = 1, -1
            aeq.append(constraint)
            beq.append(0)
        oracle = linprog(c, A_ub=aub, b_ub=bub, A_eq=aeq, b_eq=beq, bounds=(0, None))
        assert oracle.success
        assert result.loc[i, "rho"] == pytest.approx(oracle.fun)
    np.testing.assert_allclose(mb.projection_balance().target_residual, 0, atol=1e-8)


@pytest.mark.parametrize("rts", [RTS_CRS, RTS_VRS])
def test_ratio_decomposition_and_scale_recovery(rts):
    mb = model(objective="ratio", rts=rts)
    result, _ = mb.optimize(solver="highs")
    assert result.optimization_status.eq("ok").all()
    np.testing.assert_allclose(result.REM, [2, 1])
    np.testing.assert_allclose(result.ratio, result.target_output_E / result.target_emission_B)
    np.testing.assert_allclose(mb.projection_balance().target_residual, 0, atol=1e-8)
    decomposition = mb.ratio_decomposition(solver="highs")
    expected = [[.5, .5], [.5, .5]] if rts == RTS_CRS else [[.25, .25], [.5, .5]]
    np.testing.assert_allclose(decomposition[["rho_F", "rho_O"]], expected)
    np.testing.assert_allclose(decomposition.REM,
                               decomposition.WRE * decomposition.ARE * decomposition.IRE)
    np.testing.assert_allclose(decomposition.ARE, 1)


def removals():
    return pd.DataFrame({"K": [4., 4., 6.], "F": [10., 10., 4.], "E": [8., 4., 6.],
                         "B": [8., 2., 1.], "A": [2., 8., 3.]}, index=["c", "q", "p"])


def test_ratio_removal_can_distinguish_output_sacrifice_and_input_adjustment():
    mb = model(removals(), objective="ratio", abatement={"B": "A"}, rts=RTS_VRS)
    decomposition = mb.ratio_decomposition(solver="highs")
    np.testing.assert_allclose(decomposition.loc["c", ["rho_F", "rho_O", "rho_A"]].to_numpy(float),
                               [1, 2, 6])
    np.testing.assert_allclose(decomposition.loc["c", ["WRE", "ARE", "IRE", "REM"]].to_numpy(float),
                               [1, 2, 3, 6])
    assert decomposition.loc["c", "target_output_E_F"] == pytest.approx(8)
    assert decomposition.loc["c", "target_output_E_O"] == pytest.approx(4)


@pytest.mark.parametrize("stage", ["F", "O", "A"])
@pytest.mark.parametrize("rts", [RTS_CRS, RTS_VRS])
def test_ratio_matches_independent_reduced_lp(stage, rts):
    data = removals()
    mb = model(data, objective="ratio", ratio_stage=stage, rts=rts, abatement={"B": "A"})
    result, _ = mb.optimize(solver="highs")
    # Variables: reference weights, transformed K/F/E/A, and t. Set B_hat=1.
    for index, row in data.iterrows():
        c = np.zeros(8)
        c[5] = -1
        aub, bub, aeq, beq = [], [], [], []
        for variable, offset, sign in [("K", 3, 1), ("F", 4, 1),
                                       ("E", 5, -1), ("A", 6, -1)]:
            constraint = np.zeros(8)
            constraint[:3], constraint[offset] = sign * data[variable], -sign
            aub.append(constraint)
            bub.append(0)
        constraint = np.zeros(8)
        constraint[:3] = data.B
        aub.append(constraint)
        bub.append(1)
        constraint = np.zeros(8)
        constraint[4], constraint[6] = 1, -1
        aeq.append(constraint)
        beq.append(1)
        if stage in ("F", "O"):
            for variable, offset in [("K", 3), ("F", 4)]:
                constraint = np.zeros(8)
                constraint[offset], constraint[7] = 1, -row[variable]
                aeq.append(constraint)
                beq.append(0)
        if stage == "F":
            constraint = np.zeros(8)
            constraint[5], constraint[7] = -1, row.E
            aub.append(constraint)
            bub.append(0)
        if rts == RTS_VRS:
            constraint = np.zeros(8)
            constraint[:3], constraint[7] = 1, -1
            aeq.append(constraint)
            beq.append(0)
        oracle = linprog(c, A_ub=aub, b_ub=bub, A_eq=aeq, b_eq=beq, bounds=(0, None))
        assert oracle.success
        assert result.loc[index, "ratio"] == pytest.approx(-oracle.fun)
    np.testing.assert_allclose(mb.projection_balance().target_residual, 0, atol=1e-8)


def test_fractional_material_outputs_and_removal_mix():
    data = pd.DataFrame({"K": [4., 2.], "F": [8., 4.], "E": [1., 1.],
                         "P": [1., 1.], "B": [6., 2.], "A": [1., 1.]})
    for objective in ("mixed", "ratio"):
        mb = DEAmb.MB(data, sent="K+F=E+P:B", sx=[[0, 1]], sy=[[0, 1]],
                       objective=objective, abatement={"B": "A"}, rts=RTS_VRS,
                       **({"ratio_output": "P"} if objective == "ratio" else {}))
        result, _ = mb.optimize(solver="highs")
        assert result.optimization_status.eq("ok").all()
        np.testing.assert_allclose(result.target_input_F - result.target_output_P,
                                   result.target_emission_B + result.target_abatement_B)
        np.testing.assert_allclose(mb.projection_balance().target_residual, 0, atol=1e-8)


def test_finite_supremum_without_positive_scale_is_not_a_finite_target():
    data = pd.DataFrame({"year": [2015, 2016], "K": [1., 1.], "F": [2., 1.],
                         "G": [1., 0.], "E": [1., 1.], "B": [3., 1.], "C": [1., 0.]})
    mb = DEAmb.MB(data, sent="K+F G=E:B C", sx=[[0, 1, 1], [0, 0, 1]], sy=[[0], [0]],
                   objective="ratio", ratio_bad="B", rts=RTS_CRS, evalindex="year=[2015]")
    result, _ = mb.optimize(solver="highs")
    # C stays at one. Every finite target has B >= E + 1, so E/B < 1.
    assert result.optimization_status.eq("unattained_ratio").all()
    assert result.ratio.isna().all()


@pytest.mark.parametrize("level", [1, 2, 3])
@pytest.mark.parametrize("rts", [RTS_CRS, RTS_VRS])
def test_removal_stages_conserve_gross_material_and_reduce_emissions(level, rts):
    data = pd.DataFrame({"K": [2., 2.], "F": [4., 4.], "E": [1., 1.],
                         "B": [3., 1.], "A": [1., 3.]})
    mb = model(data, level=level, rts=rts, abatement={"B": "A"})
    np.testing.assert_allclose(mb.check_balance(), 0)
    result, _ = mb.optimize(solver="highs")
    np.testing.assert_allclose(result["best of Undesirable"], 1)
    np.testing.assert_allclose(result.abatement_gain_B, [2, 0])
    np.testing.assert_allclose(result.abatement_efficiency_B, [1 / 3, 1])
    audit = mb.projection_balance()
    np.testing.assert_allclose(audit.target_emission + audit.effective_abatement, audit.effective_input_F)
    np.testing.assert_allclose(audit[["target_residual", "reference_residual"]], 0, atol=1e-8)


@pytest.mark.parametrize("level", [1, 2, 3, 4])
def test_zero_removal_recovers_existing_emission_model(level):
    data = production().assign(A=0.)
    old, _ = model(data, level=level, rts=RTS_CRS).optimize(solver="highs")
    new, _ = model(data, level=level, rts=RTS_CRS, abatement={"B": "A"}).optimize(solver="highs")
    np.testing.assert_allclose(old["best of Undesirable"], new["best of Undesirable"])
    assert new.abatement_efficiency_B.isna().all()


def test_heterogeneous_gross_coefficients_and_uncontrolled_pollutant():
    data = pd.DataFrame({"K": [2., 2.], "F": [4., 4.], "E": [1., 1.],
                         "B": [3., 5.], "A": [1., 3.], "C": [4., 4.], "factor": [1., 2.]})
    mb = DEAmb.MB(data, sent="K+F=E:B C", sx=[[0, "factor"], [0, 1]], sy=[[0], [0]],
                   level=3, rts=RTS_CRS, abatement={"B": "A"})
    result, _ = mb.optimize(solver="highs")
    assert result.optimization_status.eq("ok").all()
    np.testing.assert_allclose(mb.projection_balance().target_residual, 0, atol=1e-8)
    np.testing.assert_allclose(result.effective_abatement_C, 0)
    data.factor = data.B / data.F
    with pytest.raises(ValueError, match="incompatible"):
        mb.optimize(solver="highs")


def test_ratio_other_outputs_and_emissions_remain_fixed():
    data = production().assign(H=[2., 1.], C=[4., 2.])
    mb = DEAmb.MB(data, sent="K+F=E H:B C", sx=[[0, 1], [0, 1]], sy=[[0, 0], [0, 0]],
                   objective="ratio", ratio_output="E", ratio_bad="B", rts=RTS_CRS)
    result, _ = mb.optimize(solver="highs")
    np.testing.assert_allclose(result.target_output_H, data.H)
    np.testing.assert_allclose(result.target_emission_C, data.C)
    np.testing.assert_allclose(mb.projection_balance().target_residual, 0, atol=1e-8)


@pytest.mark.parametrize("objective", ["mixed", "ratio"])
def test_fractional_common_coefficients_and_balance_are_required(objective):
    data = production().assign(factor=[2., 1.])
    data.B = data.F * data.factor
    mb = DEAmb.MB(data, sent="K+F=E:B", sx=[[0, "factor"]], sy=[[0]], objective=objective)
    with pytest.raises(ValueError, match="common material coefficients"):
        mb.optimize(solver="highs")
    data.factor = 1.
    with pytest.raises(ValueError, match="incompatible"):
        mb.optimize(solver="highs")


@pytest.mark.parametrize("objective", ["mixed", "ratio"])
def test_zero_normalization_rejected(objective):
    data = production()
    data.loc["row-c", "E"] = 0
    with pytest.raises(ValueError, match="strictly positive"):
        model(data, objective=objective).optimize(solver="highs")


@pytest.mark.parametrize("objective", ["mixed", "ratio"])
def test_fractional_selectors_scaling_and_panel_forwarding(objective):
    data = production()
    base, _ = model(data, objective=objective, rts=RTS_CRS).optimize(solver="highs")
    panel = PANEL.tech(data, id="id", year="year", sent="K+F=E:B", method=DEAmb.MB,
                       sx=[[0, 1]], sy=[[0]], objective=objective, rts=RTS_CRS, tech=GLOBAL)
    result = panel.solve(solver="highs").sort_values("id", ascending=False)
    np.testing.assert_allclose(result.obj, base.obj)
    data = data.iloc[::-1].copy()
    data.F *= 100
    data.B *= .01
    mb = DEAmb.MB(data, sent="K+F=E:B", sx=[[0, .0001]], sy=[[0]],
                   objective=objective, rts=RTS_CRS, evalindex="year=[2015]", refindex="year=[2016]")
    result, _ = mb.optimize(solver="highs")
    score = "rho" if objective == "mixed" else "REM"
    assert result.loc["row-c", score] == pytest.approx(base.loc["row-c", score])


def test_infeasible_and_unbounded_ratios_are_not_reported_as_efficiency():
    data = production().assign(A=[0., 2.])
    data.B = data.F - data.A
    mb = model(data, objective="ratio", abatement={"B": "A"}, evalindex="year=[2015]", rts=RTS_CRS)
    result, _ = mb.optimize(solver="highs")
    assert not result.optimization_status.eq("ok").any()
    assert result.REM.isna().all()
    with pytest.raises(RuntimeError, match="successful optimization"):
        mb.projection_balance()
    data = production()
    mb = model(data, objective="mixed", rts=RTS_VRS, evalindex="year=[2016]", refindex="year=[2015]")
    result, _ = mb.optimize(solver="highs")
    assert not result.optimization_status.eq("ok").any()
    assert result.rho.isna().all()


@pytest.mark.parametrize("spec", [{"wrong": "A"}, {"B": 2}, ["A"]])
def test_invalid_removal_declaration(spec):
    with pytest.raises(ValueError, match="abatement"):
        model(level=1, abatement=spec)


@pytest.mark.parametrize("bad", [-1., np.nan, np.inf])
def test_invalid_removal_data(bad):
    data = production().assign(A=bad)
    with pytest.raises(ValueError, match="finite and nonnegative"):
        model(data, level=1, abatement={"B": "A"}).optimize(solver="highs")
