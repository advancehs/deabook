# Installation

## Stable release

To install deabook, run this command in your terminal:

```
pip install deabook
```

This is the preferred method to install deabook, as it will always install the
most recent stable release.

If you don't have [pip](https://pip.pip.io) installed, this
[Python installation guide](http://docs.python-guide.org/en/latest/starting/installation/)
can guide you through the process.

## From sources

To install deabook from sources, run this command in your terminal:

```
pip install git+https://github.com/advancehs/deabook
```

## Solver dependency

deabook builds its optimisation models with
[Pyomo](https://pyomo.readthedocs.io) and therefore needs a mathematical
programming solver. Install one of the following:

- **HiGHS** (recommended, free): `pip install highspy==1.10.0` — then pass
  `solver="highs"` to `.optimize()`. The book, test, and examples extras select this release-tested version.
  Recent HiGHS releases can fail on the degenerate CNLS quadratic programs;
  the model equations and solver tolerances remain unchanged.
- **GLPK / CBC** (free): install `glpk` / `cbc` and use `solver="glpk"` /
  `solver="cbc"`.
- **Commercial** (Gurobi, CPLEX, Mosek): install the solver and its Python
  bindings; deabook picks them up through Pyomo automatically.

No solver is bundled with deabook — `.optimize()` will raise a clear error until
one is available.

### KNITRO from AMPL modules

If your AMPL license includes KNITRO, install the module in the same Python
environment as deabook:

```text
python -m pip install amplpy
python -m amplpy.modules install knitro
python -m amplpy.modules activate YOUR_LICENSE_UUID
```

Restart Python or the notebook kernel after activation. Then use:

```python
model.optimize(solver="knitro")
```

When a native KNITRO executable is unavailable, deabook locates the installed
AMPL module and calls it through Pyomo's AMPL interface. This supports nonlinear
models such as multiplicative CNLSSD. The AMPL license must be valid for KNITRO;
installing the module alone does not grant a license.

## Book examples

Python 3.9 or newer is required. From the merged source checkout, install `pip install -e ".[examples,test]"`.

Each chapter's code entry point is the main notebook in that chapter's directory (`deabook/example/chapN/`): open it, select the `demo` kernel (the default `python3` kernel points to a system Python without pyomo and deabook), restart the kernel and run all cells. Results and the cell-by-cell verification records are written to that chapter directory. Chapter 10 additionally requires the commercial solvers described above; see `deabook/example/README.md` for the chapter-to-notebook map.

The `book_cases` Python modules and the `deabook[book]` extra described in earlier versions are no longer part of the installed package: their chapter runners and stored outputs have been removed, and the pieces that the regression suite still needs now live in `tests/book_cases/`. Use the per-chapter notebooks listed above.
