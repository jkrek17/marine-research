"""Does NBM's own thunderstorm coverage (THUNC) give the desk's coverage words?

THUNC is a 1-h category (WMO code table 4.204: 0 none, 1 isolated, 2 few, 3 scattered,
4 numerous; there is no widespread). NBM Oceanic posts it every 3 h, so a 6-h window
(18-24 h lead) has two: 18-19 h and 21-22 h. The higher of the two is scored against the
same GLM coverage truth as analyze.py, under two mappings to the desk words:
  as_named: 1-2 Iso, 3 Sct, 4 Num (never Wide)
  one_up:   1-2 Iso, 3 Num, 4 Wide
next to the NBM_Wx default rule. Pulls two small records per window (cache: thunc_*.npy).
Writes thunc.csv.
"""

from __future__ import annotations

import datetime as dt
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]))
sys.path.insert(0, str(HERE))
from rk import cases, nbm  # noqa: E402
import pull  # noqa: E402
import speck  # noqa: E402  (loads NBM_Wx)

N = speck.N
TH = speck.TH
MAPS = {
    "as_named": np.array([0, 1, 1, 2, 3]),
    "one_up": np.array([0, 1, 1, 3, 4]),
}


def thunc_max(cyc: dt.datetime) -> np.ndarray | None:
    p = pull.OUT / f"thunc_{cyc:%Y%m%d%H}.npy"
    if p.exists():
        return np.load(p)
    recs = [pull.crop(nbm.record(cyc, s, f"THUNC:entire atmosphere:{s}-{s + 1} hour")) for s in (18, 21)]
    if any(r is None for r in recs):
        return None
    m = np.maximum(*recs).astype(np.int8)
    np.save(p, m)
    return m


def main():
    rows = []
    reg = pull.region_index()
    for t0, cyc, dn in pull.windows():
        mp = pull.OUT / f"map_{t0:%Y%m%d%H}.npz"
        if not mp.exists():
            continue
        th = thunc_max(cyc)
        if th is None:
            print(f"{t0:%Y%m%d%H} THUNC missing", flush=True)
            continue
        z = np.load(mp)
        valid = z["valid"]
        ob = np.digitize(z["cov"].astype(float), pull.EDGES)
        p6, _ = N.combine_thunder(z["a"].astype(float), z["b"].astype(float), None, N.TSTM_EITHER3)
        rule = np.digitize(N.spread_thunder(p6, N.SPREAD_NMAX, 5), TH)
        fcs = {"default_rule": rule}
        th = np.clip(np.nan_to_num(th, nan=0), 0, 4).astype(int)
        for name, lut in MAPS.items():
            fcs[f"thunc_{name}"] = lut[th]
        for basin, rs in (("Atlantic", (0, 1, 2, 3)), ("Pacific", (4, 5, 6))):
            m = valid & np.isin(reg, rs)
            for name, f in fcs.items():
                row = {"window": f"{t0:%Y%m%d%H}", "daynight": dn, "split": cases.split(t0), "basin": basin,
                       "rule": name}
                for k in range(1, 5):
                    row[f"fc{k}"] = int(((f == k) & m).sum())
                    row[f"ob{k}"] = int(((ob == k) & m).sum())
                    row[f"hit{k}"] = int(((f == k) & (ob == k) & m).sum())
                row["fc_any"] = int(((f >= 1) & m).sum())
                row["ob_any"] = int(((ob >= 1) & m).sum())
                row["hit_any"] = int(((f >= 1) & (ob >= 1) & m).sum())
                row["fa_any"] = int(((f >= 1) & (ob == 0) & m).sum())
                rows.append(row)
        print(f"{t0:%Y%m%d%H} ok", flush=True)
    df = pd.DataFrame(rows)
    df.to_csv(HERE / "thunc_windows.csv", index=False)
    g = df.groupby(["split", "basin", "rule"]).sum(numeric_only=True).reset_index()
    out = g[["split", "basin", "rule"]].copy()
    for k, nm in {1: "Iso", 2: "Sct", 3: "Num", 4: "Wide"}.items():
        out[f"area_{nm}"] = g[f"fc{k}"] / g[f"ob{k}"]
        out[f"hit_{nm}"] = g[f"hit{k}"] / g[f"ob{k}"]
    out["thunder_area"] = g["fc_any"] / g["ob_any"]
    out["thunder_catch"] = g["hit_any"] / g["ob_any"]
    out["drawn_no_lightning"] = g["fa_any"] / g["fc_any"]
    out.to_csv(HERE / "thunc.csv", index=False)
    with pd.option_context("display.width", 250, "display.precision", 2):
        print(out.to_string(index=False))


if __name__ == "__main__":
    main()
