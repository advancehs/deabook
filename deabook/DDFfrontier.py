"""Recovered DDF frontier evaluation, with an explicit weak-disposal extension."""

import numpy as np
import pandas as pd
from scipy.optimize import linprog


class DDFfrontier:
    """Convex VRS technology constructed from recovered frontier coordinates.

    x and y are recovered frontier coordinates, not the noisy observations.
    With b, include shutdown points (x, 0, 0) for joint weak disposal of y/b.
    Bad outputs can worsen freely, as in the nonnegative bad-output slope
    restriction of CNLSDDFweak. They cannot be reduced freely at fixed y.
    Every reference point is retained; invalid reference coordinates are rejected.
    """

    def __init__(self, x, y, b=None):
        self.x = self._matrix(x, "frontier inputs")
        self.y = self._matrix(y, "frontier outputs")
        self.b = self._matrix(b, "frontier bad outputs") if b is not None else None
        coordinates = [self.x, self.y] + ([self.b] if self.b is not None else [])
        if any(len(values) != len(self.x) for values in coordinates):
            raise ValueError("Frontier coordinates must have the same number of rows.")
        if any(not np.isfinite(values).all() or np.any(values < 0) for values in coordinates):
            raise ValueError("All recovered frontier coordinates must be finite and nonnegative.")

    @staticmethod
    def _matrix(values, name):
        values = np.asarray(values, dtype=float)
        if values.ndim == 1:
            values = values[:, None]
        if values.ndim != 2 or min(values.shape) == 0:
            raise ValueError(f"{name} must be a nonempty two-dimensional array.")
        return values

    def _points(self, x, y, b):
        x, y = self._matrix(x, "evaluation inputs"), self._matrix(y, "evaluation outputs")
        if len(x) != len(y) or x.shape[1] != self.x.shape[1] or y.shape[1] != self.y.shape[1]:
            raise ValueError("Evaluation coordinates must match the reference dimensions.")
        if (b is None) != (self.b is None):
            raise ValueError("Bad-output coordinates must be supplied for a weak-disposal technology only.")
        if b is None:
            b = np.empty((len(x), 0))
        else:
            b = self._matrix(b, "evaluation bad outputs")
            if len(b) != len(x) or b.shape[1] != self.b.shape[1]:
                raise ValueError("Evaluation bad outputs must match the reference dimensions.")
        return x, y, b

    def _solve(self, x, y, b, gx, gy, gb, distance_bounds):
        # Maximize delta with X'lambda <= x-delta*gx,
        # Y'lambda >= y+delta*gy, lambda >= 0 and sum(lambda)=1.
        reference_x, reference_y = self.x, self.y
        if self.b is not None:
            # Including (x_i,0,0) enforces alpha + beta'x_i >= 0 in the
            # multiplier dual. Convex mixtures allow joint y/b abatement.
            reference_x = np.vstack((self.x, self.x))
            reference_y = np.vstack((self.y, np.zeros_like(self.y)))
            reference_b = np.vstack((self.b, np.zeros_like(self.b)))
        count = len(reference_x)
        objective = np.zeros(count + 1)
        objective[-1] = -1
        constraints = np.vstack((
            np.column_stack((reference_x.T, gx)),
            np.column_stack((-reference_y.T, gy)),
            np.column_stack((np.zeros((len(x), count)), gx)),
            np.column_stack((np.zeros((len(y), count)), -gy)),
        ))
        limits = np.concatenate((x, -y, x, y))
        if self.b is not None:
            constraints = np.vstack((constraints, np.column_stack((reference_b.T, gb))))
            limits = np.concatenate((limits, b))
        # Output bounds keep the projected coordinates nonnegative even when
        # evaluating a noisy point outside the technology (negative distance).
        scale = np.maximum(np.max(np.abs(constraints), axis=1), np.abs(limits))
        scale[scale == 0] = 1
        equality = np.ones((1, count + 1))
        equality[0, -1] = 0
        problem = dict(c=objective, A_ub=constraints / scale[:, None], b_ub=limits / scale,
                       A_eq=equality, b_eq=[1.], bounds=[(0, None)] * count + [distance_bounds])
        options = dict(primal_feasibility_tolerance=1e-9, dual_feasibility_tolerance=1e-9)
        fit = linprog(**problem, method="highs", options=options)
        if not fit.success:
            fit = linprog(**problem, method="highs-ipm", options=dict(options, presolve=False))
        fit.raw_distance = float(fit.x[-1]) if fit.success else np.nan
        fit.boundary_resolved = False
        if not fit.success:
            return fit

        lower, upper = distance_bounds
        boundary = (lower if lower is not None and fit.raw_distance < lower else
                    upper if upper is not None and fit.raw_distance > upper else None)
        if boundary is not None:
            if abs(fit.raw_distance - boundary) > 1e-8:
                fit.success = False
                fit.message = "The LP solution violates its distance bounds beyond numerical tolerance."
                return fit
            # Re-solve on the exact bound instead of clipping a returned score.
            # Only solver roundoff is eligible; invalid physical coordinates
            # have already been rejected before constructing this LP.
            problem["bounds"][-1] = (boundary, boundary)
            refined = linprog(**problem, method="highs", options=options)
            if not refined.success:
                refined = linprog(**problem, method="highs-ipm", options=dict(options, presolve=False))
            refined.raw_distance = fit.raw_distance
            refined.boundary_resolved = refined.success
            return refined
        return fit

    def get_directional_distance(self, x, y, gx, gy, b=None, gb=None):
        """Evaluate one common direction; retain infeasible or unbounded rows."""
        x, y, b = self._points(x, y, b)
        gx, gy = np.asarray(gx, dtype=float), np.asarray(gy, dtype=float)
        gb = np.zeros(b.shape[1]) if gb is None else np.asarray(gb, dtype=float)
        if gx.shape != (x.shape[1],) or gy.shape != (y.shape[1],) or gb.shape != (b.shape[1],):
            raise ValueError("Directions must match the input and output dimensions.")
        direction = np.concatenate((gx, gy, gb))
        if (not np.isfinite(direction).all() or np.any(direction < 0)
                or not np.any(direction > 0)):
            raise ValueError("The direction must be finite, nonnegative and nonzero.")
        records = []
        for xi, yi, bi in zip(x, y, b):
            row = {"distance": np.nan, "status": "invalid_coordinates", "message": ""}
            point = np.concatenate((xi, yi, bi))
            if np.isfinite(point).all() and np.all(point >= 0):
                fit = self._solve(xi, yi, bi, gx, gy, gb, (None, None))
                row.update(status="ok" if fit.success else "failed", message=fit.message)
                if fit.success:
                    row["distance"] = float(fit.x[-1])
            else:
                row["message"] = "Evaluation coordinates must be finite and nonnegative."
            records.append(row)
        return pd.DataFrame(records)

    def get_radial_efficiency(self, x, y, orientation="output", b=None):
        """Evaluate denoised coordinates, holding the other variable group fixed.

        Output: h=(0,y,0), TE=1/(1+delta). Input: h=(x,0,0), TE=1-delta.
        Bad output: h=(0,0,b), TE=1-delta. Other groups remain fixed.
        These are efficiencies of the supplied coordinates, not conditional
        expectations of nonlinear efficiency functions. No scores are clipped.
        """
        if orientation not in ("output", "input", "bad"):
            raise ValueError("orientation must be 'output', 'input' or 'bad'.")
        if orientation == "bad" and self.b is None:
            raise ValueError("Bad-output efficiency requires a weak-disposal technology.")
        x, y, b = self._points(x, y, b)
        records = []
        for xi, yi, bi in zip(x, y, b):
            row = {"TE": np.nan, "radial_distance": np.nan, "radial_factor": np.nan,
                   "radial_distance_raw": np.nan, "boundary_resolved": False,
                   "orientation": orientation, "status": "invalid_coordinates", "message": ""}
            for name, point in (("x", xi), ("y", yi), ("b", bi)):
                for j, value in enumerate(point):
                    row[f"noise_free_{name}_{j}"] = value
                    row[f"radial_target_{name}_{j}"] = np.nan
            point = np.concatenate((xi, yi, bi))
            if not np.isfinite(point).all() or np.any(point < 0):
                row["message"] = "Denoised coordinates must be finite and nonnegative."
                records.append(row)
                continue
            gx = xi if orientation == "input" else np.zeros_like(xi)
            gy = yi if orientation == "output" else np.zeros_like(yi)
            gb = bi if orientation == "bad" else np.zeros_like(bi)
            if not np.any(np.concatenate((gx, gy, gb)) > 0):
                row["status"] = "undefined_direction"
                row["message"] = "The evaluated variable group is zero; its radial ratio is undefined."
                records.append(row)
                continue
            bounds = (0, None) if orientation == "output" else (0, 1)
            fit = self._solve(xi, yi, bi, gx, gy, gb, bounds)
            row.update(status="ok" if fit.success else "failed", message=fit.message)
            row.update(radial_distance_raw=fit.raw_distance, boundary_resolved=fit.boundary_resolved)
            if fit.success:
                distance = float(fit.x[-1])
                if distance < bounds[0] or (bounds[1] is not None and distance > bounds[1]):
                    row.update(status="failed", message="The refined distance still violates its bounds.")
                    records.append(row)
                    continue
                factor = 1 + distance if orientation == "output" else 1 - distance
                row.update(radial_distance=distance, radial_factor=factor,
                           TE=1 / factor if orientation == "output" else factor)
                for name, target in (("x", xi - distance * gx), ("y", yi + distance * gy),
                                     ("b", bi - distance * gb)):
                    for j, value in enumerate(target):
                        row[f"radial_target_{name}_{j}"] = value
            records.append(row)
        return pd.DataFrame(records)
