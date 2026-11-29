"""How much the fitted thunder thresholds depend on the truth definition.

Rebuilds the observed coverage from the saved per-window maps (GLM flash counts on the NBM grid)
with other definitions, refits the NBM 6-h thresholds on training weeks, and writes
sensitivity.csv. Definitions:
  base      >= 1 flash, event within 1 cell (3x3, ~10 km), 15-cell box   (the study's truth)
  2flash    >= 2 flashes in the 3x3 neighbourhood
  r20       event within 2 cells (5x5, ~20 km)
  box9      9-cell box (~90 km) for coverage
"""

from __future__ import annotations

import datetime as dt
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import ndimage

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]))
sys.path.insert(0, str(HERE))
from rk import cases  # noqa: E402
import analyze  # noqa: E402
import pull  # noqa: E402

DEFS = {"base": (1, 3, 15), "2flash": (2, 3, 15), "r20": (1, 5, 15), "box9": (1, 3, 9)}


def hist(z, nmin, size, box, reg):
    valid = z["valid"]
    c = ndimage.uniform_filter(z["flashes"].astype(np.float32), size=size, mode="constant") * size * size
    event = (c >= nmin - 0.01) & valid if nmin > 1 else ndimage.maximum_filter(z["flashes"] > 0, size=size) & valid
    num = ndimage.uniform_filter(event.astype(np.float32), box, mode="constant")
    den = ndimage.uniform_filter(valid.astype(np.float32), box, mode="constant")
    cov = np.where(den > 0, 100 * num / np.maximum(den, 1e-6), 0)
    ocat = np.digitize(cov, pull.EDGES)
    v = z["p6"].astype(np.int64)
    pop = (z["pop"] >= 70).astype(np.int64)
    shape = (101, 2, 5, 2, pull.NR)
    flat = np.ravel_multi_index((v[valid], pop[valid], ocat[valid], event[valid].astype(np.int64),
                                 reg[valid].astype(np.int64)), shape)
    return np.bincount(flat, minlength=int(np.prod(shape))).reshape(shape)


def main():
    reg = pull.region_index()
    tot = {k: {"tune": 0, "held_out": 0} for k in DEFS}
    for p in sorted(pull.OUT.glob("map_*.npz")):
        t0 = dt.datetime.strptime(p.stem[4:], "%Y%m%d%H")
        sp = cases.split(t0)
        z = np.load(p)
        for k, (nmin, size, box) in DEFS.items():
            tot[k][sp] = tot[k][sp] + hist(z, nmin, size, box, reg)
    rows = []
    for k in DEFS:
        th, how = analyze.fit(tot[k]["tune"], False)
        for basin, r in (("Atlantic", analyze.ATL), ("Pacific", analyze.PAC)):
            m = analyze.metrics(analyze.confusion(tot[k]["tune"], th, False, r))
            ob = analyze.confusion(tot[k]["tune"], th, False, r).sum(axis=0)
            rows.append({"truth": k, "basin": basin, "fitted_p6": "/".join(map(str, th)), "how": how,
                         "obs_share_Iso": ob[1] / ob[1:].sum(), "obs_share_Sct": ob[2] / ob[1:].sum(),
                         "obs_share_Num": ob[3] / ob[1:].sum(), "obs_share_Wide": ob[4] / ob[1:].sum(),
                         "gerrity": m["gerrity"]})
    df = pd.DataFrame(rows)
    df.to_csv(HERE / "sensitivity.csv", index=False)
    with pd.option_context("display.width", 200, "display.precision", 3):
        print(df.to_string(index=False))


if __name__ == "__main__":
    main()
