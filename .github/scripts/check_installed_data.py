"""Check wheel data from outside the checkout, using the installed package."""
import json
from pathlib import Path

import pandas as pd

import deabook

# Inlined on purpose: this runs against the installed wheel in CI, where no
# source-only module is importable.
DATA_FILES = {
    'plants': 'us_electric_plants.csv',
    'china': 'china data.xlsx',
    'oecd': 'oecd data.xlsx',
    'power': 'power plant data.xlsx',
    'firms': 'electricityFirms.csv',
}


def read_raw(name):
    """Read a fresh copy of one official dataset through the package locator."""
    filename = DATA_FILES[name]
    path = deabook.data_path(filename)
    return pd.read_csv(path) if filename.endswith('.csv') else pd.read_excel(path)


def main():
    # .github/scripts/<this file> -> parents[2] is the checkout root
    checkout = Path(__file__).resolve().parents[2]
    package = Path(deabook.__file__).resolve()
    if checkout in package.parents:
        raise RuntimeError("Run outside the checkout with the wheel installed.")
    datasets = {}
    for name, filename in DATA_FILES.items():
        path = Path(deabook.data_path(filename)).resolve()
        assert package.parent in path.parents, path
        frame = read_raw(name)
        assert not frame.empty, filename
        datasets[name] = {"filename": filename, "rows": len(frame),
                          "columns": len(frame.columns)}
    print(json.dumps({"package": str(package), "datasets": datasets}, indent=2))


if __name__ == "__main__":
    main()
