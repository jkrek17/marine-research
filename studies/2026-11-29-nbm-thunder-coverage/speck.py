"""Does folding small thunder-coverage patches into their surroundings cost catch?

Applies the NBM_Wx default rule (either-window chance, 5-cell max, 15/25/40/55) to every saved
window map, then NBM_Wx.despeck_codes with several minimum patch sizes, and scores each against
the GLM coverage categories (same truth as analyze.py). Writes speck.csv.

NBM_Wx is imported from a sibling clone of jkrek17/awips-tools (or AWIPS_TOOLS=<path>).
Held-out windows were already scored for the rule itself, so the held-out rows here are a
check, not a blind test.
"""

from __future__ import annotations

import datetime as dt
import importlib.util
import os
import sys
import types
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import ndimage

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]))
sys.path.insert(0, str(HERE))
from rk import cases  # noqa: E402
import pull  # noqa: E402

AWIPS = Path(os.environ.get("AWIPS_TOOLS", HERE.parents[2] / "awips-tools"))


def load_nbm_wx():
    try:
        import tkinter  # noqa: F401
    except ImportError:
        sys.modules["tkinter"] = types.ModuleType("tkinter")
    spec = importlib.util.spec_from_file_location("NBM_Wx", AWIPS / "GFE" / "procedures" / "NBM_Wx.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


N = load_nbm_wx()
TH = N.TSTM_PRESETS[N.TSTM_EITHER3][0]
SIZES = [0, 4, 9, 16, 25, 49]


def main():
    rows = []
    for p in sorted(pull.OUT.glob("map_*.npz")):
        t0 = dt.datetime.strptime(p.stem[4:], "%Y%m%d%H")
        z = np.load(p)
        valid = z["valid"]
        a, b = z["a"].astype(float), z["b"].astype(float)
        p6, _ = N.combine_thunder(a, b, None, N.TSTM_EITHER3)
        p6 = N.spread_thunder(p6, N.SPREAD_NMAX, 5)
        fc = np.digitize(p6, TH)
        fc[~valid] = -1
        ob = np.digitize(z["cov"].astype(float), pull.EDGES)
        reg = pull.region_index()
        for n in SIZES:
            f = N.despeck_codes(fc, n, valid) if n else fc
            for basin, rs in (("Atlantic", (0, 1, 2, 3)), ("Pacific", (4, 5, 6))):
                m = valid & np.isin(reg, rs)
                row = {"window": p.stem[4:], "split": cases.split(t0), "min_cells": n, "basin": basin}
                for k in range(1, 5):
                    row[f"fc{k}"] = int(((f == k) & m).sum())
                    row[f"ob{k}"] = int(((ob == k) & m).sum())
                    row[f"hit{k}"] = int(((f == k) & (ob == k) & m).sum())
                # thunder anywhere (Iso+) caught, and patches drawn
                row["fc_any"] = int(((f >= 1) & m).sum())
                row["ob_any"] = int(((ob >= 1) & m).sum())
                row["hit_any"] = int(((f >= 1) & (ob >= 1) & m).sum())
                patches = 0
                for k in range(1, 5):
                    patches += ndimage.label((f == k) & m, structure=np.ones((3, 3)))[1]
                row["patches"] = patches
                rows.append(row)
        print(p.stem, flush=True)
    df = pd.DataFrame(rows)
    df.to_csv(HERE / "speck_windows.csv", index=False)
    g = df.groupby(["split", "basin", "min_cells"]).sum(numeric_only=True).reset_index()
    out = g[["split", "basin", "min_cells"]].copy()
    names = {1: "Iso", 2: "Sct", 3: "Num", 4: "Wide"}
    for k, nm in names.items():
        out[f"bias_{nm}"] = g[f"fc{k}"] / g[f"ob{k}"]
        out[f"hit_{nm}"] = g[f"hit{k}"] / g[f"ob{k}"]
    out["thunder_catch"] = g["hit_any"] / g["ob_any"]
    out["thunder_area"] = g["fc_any"] / g["ob_any"]
    nw = df.groupby(["split", "basin", "min_cells"])["window"].nunique().values
    out["patches_per_window"] = g["patches"] / nw
    out.to_csv(HERE / "speck.csv", index=False)
    with pd.option_context("display.width", 220, "display.precision", 3):
        print(out.to_string(index=False))


if __name__ == "__main__":
    main()
