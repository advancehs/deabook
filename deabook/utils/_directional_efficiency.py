"""Coordinate ratios relative to a fitted directional surface."""

import numpy as np
import pandas as pd


def directional_efficiency_components(distance, x, y, b, gx, gy, gb):
    """Keep signed distances, raw targets and coordinate ratios without clipping.

    These are ratios to the supplied surface, not a noise decomposition.
    With several active coordinates, TE is the smallest coordinate ratio.
    """
    distance = np.asarray(distance, dtype=float).reshape(-1)
    columns = {
        "raw_directional_distance": distance,
        "directional_distance": distance,
    }
    scores = []
    negative = np.zeros(len(distance), dtype=bool)
    for name, data, direction, sign in (("x", x, gx, -1),
                                      ("y", y, gy, 1), ("b", b, gb, -1)):
        if direction is None:
            continue
        direction = np.asarray(direction, dtype=float).reshape(-1)
        if not np.isfinite(direction).all() or np.any(direction < 0):
            raise ValueError("DDF directions must be finite and nonnegative.")
        if not np.any(direction > 0):
            continue
        observed = np.asarray(data, dtype=float).reshape(len(distance), -1)
        if observed.shape[1] != len(direction):
            raise ValueError("DDF coordinates and directions have different sizes.")
        for j in np.flatnonzero(direction > 0):
            original = observed[:, j]
            if not np.isfinite(original).all() or np.any(original <= 0):
                raise ValueError("DDF ratios require positive observed active coordinates.")
            target = original + sign * distance * direction[j]
            if name == "y":
                ratio = np.divide(original, target, out=np.full_like(target, np.nan),
                                  where=np.isfinite(target) & (target > 0))
            else:
                ratio = target / original
            columns[f"adjusted_{name}_{j}"] = target
            columns[f"directional_adjustment_{name}_{j}"] = distance * direction[j]
            columns[f"TE_raw_{name}_{j}"] = ratio
            columns[f"TE_{name}_{j}"] = ratio
            negative |= target < 0
            scores.append(ratio)
    if not scores:
        raise ValueError("A DDF ratio requires at least one active direction.")
    columns["TE_raw"] = np.min(np.column_stack(scores), axis=1)
    columns["TE"] = columns["TE_raw"]
    columns["negative_adjustment"] = negative
    return pd.DataFrame(columns)
