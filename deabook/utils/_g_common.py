
import numpy as np
import pandas as pd
from pyomo.environ import Constraint, Set, value


def cg_pairs(*matrices):
    """Return (i, h) pairs selected by one or more active matrices."""
    if not matrices:
        return []
    shape = None
    selected = None
    for matrix in matrices:
        if matrix is None:
            continue
        arr = np.asarray(matrix)
        if arr.size == 0:
            continue
        if shape is None:
            shape = arr.shape
            selected = np.zeros(shape, dtype=bool)
        selected |= arr.astype(float) != 0
    if selected is None:
        return []
    return [(int(i), int(h)) for i, h in zip(*np.where(selected)) if int(i) != int(h)]


def replace_constraint(obj, name, pairs, rule, doc=None):
    """Replace a full pairwise Pyomo constraint with a sparse pair set."""
    model = obj.__model__
    if hasattr(model, name):
        model.del_component(getattr(model, name))
    set_name = '_' + name + '_pairs'
    if hasattr(model, set_name):
        model.del_component(getattr(model, set_name))
    setattr(model, set_name, Set(dimen=2, initialize=list(pairs)))
    pair_set = getattr(model, set_name)
    setattr(model, name, Constraint(pair_set, rule=rule, doc=doc or name))
    if not hasattr(obj, '_sparse_rules'):
        obj._sparse_rules = {}
    obj._sparse_rules[name] = rule


def optimize_sparse_model(obj, email, cet, solver, tolerance=1e-6, max_iterations=100):
    """Generate omitted pairwise constraints until the full model is feasible."""
    from . import tools

    model = obj.__model__
    for iteration in range(1, max_iterations + 1):
        result = tools.optimize_model(model, email, cet, solver)
        added = 0
        max_violation = 0.0
        for name, rule in obj._sparse_rules.items():
            block = getattr(model, name)
            pair_set = getattr(model, '_' + name + '_pairs')
            for i in model.I:
                for h in model.I:
                    if (i, h) in block:
                        continue
                    expression = rule(model, i, h)
                    if expression is Constraint.Skip:
                        continue
                    candidate = Constraint(expr=expression)
                    candidate.construct()
                    lower, body, upper = candidate.to_bounded_expression(evaluate_bounds=True)
                    body_value = float(value(body))
                    if not np.isfinite(body_value):
                        raise RuntimeError("Non-finite value during constraint generation.")
                    violation = max(0.0,
                                    0.0 if lower is None else lower - body_value,
                                    0.0 if upper is None else body_value - upper)
                    max_violation = max(max_violation, violation)
                    if violation > tolerance:
                        pair_set.add((i, h))
                        block[i, h] = expression
                        added += 1
        obj.constraint_generation_iterations = iteration
        obj.max_omitted_constraint_violation = max_violation
        if not added:
            return result
    raise RuntimeError(f"Constraint generation did not converge in {max_iterations} iterations.")


def make_wp_dataframe(y, x, b, z=None):
    y_arr = np.asarray(y, dtype=float).reshape(-1)
    x_arr = np.asarray(x, dtype=float)
    b_arr = np.asarray(b, dtype=float)
    if x_arr.ndim == 1:
        x_arr = x_arr.reshape(-1, 1)
    if b_arr.ndim == 1:
        b_arr = b_arr.reshape(-1, 1)
    data = pd.DataFrame({f'x{j}': x_arr[:, j] for j in range(x_arr.shape[1])})
    data['y0'] = y_arr
    for j in range(b_arr.shape[1]):
        data[f'b{j}'] = b_arr[:, j]
    z_name = None
    if z is not None:
        z_arr = np.asarray(z, dtype=float)
        if z_arr.ndim == 1:
            z_arr = z_arr.reshape(-1, 1)
        z_cols = []
        for j in range(z_arr.shape[1]):
            col = f'z{j}'
            data[col] = z_arr[:, j]
            z_cols.append(col)
        z_name = ' '.join(z_cols)
    sent = ' '.join(f'x{j}' for j in range(x_arr.shape[1])) + '=y0:' + ' '.join(f'b{j}' for j in range(b_arr.shape[1]))
    return data, sent, z_name
