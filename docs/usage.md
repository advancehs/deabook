# Usage

deabook is built around **factory functions** plus an optional **panel** wrapper.
Every efficiency factory takes your data and a `sent` declaration, returns an
*unsolved* model, and is solved with `.optimize(email, solver)`.

```python
import deabook                       # top-level package
from deabook import DEA, DEAweak, PANEL
from deabook.constant import RTS_VRS1, OPT_LOCAL
```

## The `sent` declaration

`sent` is a small string that names your variables:

| Family | form | example |
| --- | --- | --- |
| Standard | `"inputs=outputs"` | `"K L E=Y"` |
| Bad outputs | `"inputs=outputs:undesirable"` | `"K L E=Y:CO2"` |

## 1. A standard (radial) efficiency model

```python
import pandas as pd
from deabook import DEA
from deabook.constant import OPT_LOCAL

data = pd.read_excel("oecd data.xlsx")   # columns: K, L, E, Y, ...

m = DEA.ccr(data, sent="K L E=Y", orient="oo")   # CRS, output-oriented
res = m.optimize(OPT_LOCAL, "highs")
print(res[["te"]])                                # te in (0, 1]
```

`DEA.bcc` is the VRS analogue; `DEA.hyperbolic`, `DEA.ite`, `DEA.ddf`,
`DEA.sbm`, `DEA.sddf` cover other static measures.

## 2. Undesirable outputs (strong disposability)

```python
from deabook import DEA

# Slack-based directional distance with CO2 treated as an input-like bad
m = DEA.sddf(data, sent="K L E=Y:CO2", rts=RTS_VRS1)
res = m.optimize(OPT_LOCAL, "highs")
print(res[["objective_value", "slack_x_K", "slack_y_Y", "slack_b_CO2"]])
```

`DEA.sbm` also accepts bad outputs under strong disposability. For joint weak
disposability, use `DEAweak.ushephard`, `hyper`, `ddf`, or `nddf`.

## 3. Panel data

```python
from deabook import PANEL

p = PANEL.tech(
    data,
    id="country",                       # DMU identifier column
    year="year",                        # time column
    sent="K L E=Y",
    method=DEA.ccr,                    # any static factory
    orient="oo",                       # forwarded to DEA.ccr
    tech="contemporary",               # or sequential / window / global
)
long_df = p.solve()                    # one row per DMU-period
wide_df = p.pivot()                   # rows=DMU, cols=year, cells=efficiency
```

The same `Panel` drives every static interface in the package
(`DEA.*`, `DEAweak.*`, `DEAmb.MB` / `MBx` / `MBxy` / `MB2`).

Panel and Malmquist objects keep a snapshot of the input data and return copies
of cached results. Changing the solver triggers a new solve. After editing an
object's own `data` or method arguments, use `p.solve(force=True)` or
`m.optimize(force=True)` to recompute.

## Solvers

deabook builds LP/NLP models with [Pyomo](https://pyomo.readthedocs.io) and
needs a solver installed in your environment. The free
[HiGHS](https://highs.dev) solver (`pip install highspy`, use `solver="highs"`)
is recommended and used throughout the test suite. GLPK/CBC and commercial
solvers (Gurobi, CPLEX, Mosek) are supported wherever Pyomo can find them.

Additive CNLS models need a QP solver such as native `highs` or MOSEK;
`appsi_highs` only supports the LP path. Scale production quantities to
comparable magnitudes when a QP solver reports a numerical error. Multiplicative
CNLS models need a nonlinear solver. A failed solve raises an error and does not
make earlier fitted results available as a new successful estimate.
