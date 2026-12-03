"""Exercise the notebook's actual direction builders and original-unit fits."""

from pathlib import Path
import json
import warnings
from types import SimpleNamespace

import numpy as np
import pandas as pd
import pyomo.environ as pyo
import pytest

from deabook import CNLSSDFDDFweak
from deabook.CQERDFDDFweak import CQRweak, CQRDDFweak
from deabook.constant import CET_ADDI, CET_MULT, FUN_PROD, RTS_CRS, RTS_VRS, RTS_VRS1, RTS_VRS2
from deabook.constant import RED_MOM, RED_QLE, RED_KDE

NOTEBOOK = Path(__file__).resolve().parents[1] / "deabook/example/chap10/chap 10.ipynb"


@pytest.fixture
def example(tmp_path):
    rng = np.random.default_rng(49)
    data = pd.DataFrame({"K": rng.uniform(10, 20, 9), "L": rng.uniform(2, 8, 9),
                         "E": rng.uniform(4, 10, 9), "Y": rng.uniform(4, 8, 9),
                         "CO2": rng.uniform(1, 4, 9)})
    namespace = dict(globals(), data=data, output_dir=tmp_path, display=lambda *args: None)
    cells = json.loads(NOTEBOOK.read_text(encoding="utf-8"))["cells"]
    for index in [8, 10]:
        exec(compile("".join(cells[index]["source"]), f"cell-{index}", "exec"), namespace)
    return SimpleNamespace(**namespace)


def test_manifest_covers_joint_and_nonunit_directions_without_duplicating_cqr(example):
    manifest = example.model_manifest
    assert len(manifest) == 98 and manifest.model_id.is_unique
    assert len(manifest[manifest.model.eq("CQRweak")]) == 2
    assert set(example.direction_manifest.direction_id) == {
        "b", "x", "y", "xy", "xb", "yb", "xyb", "x_E", "y_half", "y_two", "xy_y2", "xy_two",
    }
    for setting in example.model_settings:
        reason = example.radial_support_reason(setting)
        if setting["model"] == "CNLSSDweak":
            assert bool(reason) == (setting["direction_id"] not in ("b", "x", "y", "x_E"))
        else:
            assert not reason


@pytest.mark.parametrize("model_name", ["CNLSDDFweak", "CQRDDFweak"])
@pytest.mark.parametrize("direction_id", ["b", "x", "y", "xy", "xb", "yb", "xyb", "x_E", "y_half", "y_two", "xy_y2", "xy_two"])
def test_solved_directions_restore_original_coordinates_and_supporting_planes(example, model_name, direction_id):
    if not pyo.SolverFactory("highs").available(exception_flag=False):
        pytest.skip("HiGHS required")
    rts = RTS_VRS2 if model_name == "CNLSDDFweak" else RTS_VRS
    setting = next(s for s in example.model_settings
                   if s["model"] == model_name and s["direction_id"] == direction_id and s["rts"] == rts)
    setting = dict(setting, solver="highs")
    obj = example.build_model(setting)
    example.solve_ddf_model(obj, setting)
    _, violation = example.constraint_violation(obj.__model__)
    assert violation < 1e-6
    fitted = example.fitted_coordinate_components(obj, setting)
    distance = fitted.fitted_distance.to_numpy()
    points = {}
    for name, columns in example.coordinate_columns.items():
        observed = example.data[columns].to_numpy()
        sign = 1 if name == "y" else -1
        points[name] = observed + sign * distance[:, None] * np.asarray(setting["g" + name])
        for j in np.flatnonzero(setting["g" + name]):
            np.testing.assert_allclose(fitted[f"fitted_{name}_{j}"], points[name][:, j], atol=1e-8)
    beta = obj.get_delta() if model_name == "CNLSDDFweak" else obj.get_beta()
    delta = obj.get_kappa() if model_name == "CNLSDDFweak" else obj.get_delta()
    # Each fitted point is on its own support and below every production plane.
    planes = obj.get_alpha() + points["x"] @ beta.T - points["y"] @ obj.get_gamma().T + points["b"] @ delta.T
    np.testing.assert_allclose(np.diag(planes), 0, atol=1e-6)
    assert planes.min() > -1e-6

    # The default second step keeps additive errors, including joint directions.
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        result = obj.get_technical_efficiency_components(RED_QLE)
    assert obj.stoned.residual_scale == "model"
    frontier_points = {}
    clean_points = {}
    for name, columns in example.coordinate_columns.items():
        sign = 1 if name == "y" else -1
        g = np.asarray(setting["g" + name])
        frontier_points[name] = (example.data[columns].to_numpy()
                                 - sign * result.composite_error.to_numpy()[:, None] * g)
        clean_points[name] = frontier_points[name] - sign * result.u_hat.to_numpy()[:, None] * g
        for j in np.flatnonzero(g):
            np.testing.assert_allclose(result[f"frontier_{name}_{j}"], frontier_points[name][:, j])
            np.testing.assert_allclose(result[f"noise_free_{name}_{j}"], clean_points[name][:, j])
    shifted_alpha = obj.get_alpha() + obj.stoned.frontier_shift
    frontiers = (shifted_alpha + frontier_points["x"] @ beta.T
                 - frontier_points["y"] @ obj.get_gamma().T + frontier_points["b"] @ delta.T)
    clean = (shifted_alpha + clean_points["x"] @ beta.T
             - clean_points["y"] @ obj.get_gamma().T + clean_points["b"] @ delta.T)
    np.testing.assert_allclose(frontiers.min(axis=1), 0, atol=2e-6)
    np.testing.assert_allclose(clean.min(axis=1), result.u_hat, atol=2e-6)


def test_radial_efficiency_coordinate_selection_includes_every_active_input(example):
    setting = next(s for s in example.model_settings if s["model"] == "CNLSSDweak"
                   and s["direction_id"] == "x" and s["rts"] == RTS_CRS)
    assert example.active_coordinates(setting) == [("x", 0), ("x", 1), ("x", 2)]
    obj = example.build_model(setting)
    for i in obj.__model__.I:
        obj.__model__.frontier[i].set_value(.8)
    obj.optimization_status = 1
    fitted = example.fitted_coordinate_components(obj, setting)
    for j, column in enumerate(["K", "L", "E"]):
        np.testing.assert_allclose(fitted[f"fitted_x_{j}"], .8 * example.data[column])
    assert not any(column.startswith("fitted_b") for column in fitted)
