"""Score and tune thunder coverage rules from the per-window histograms written by pull.py.

Rule = (variant, thresholds t_iso < t_sct < t_num < t_wide, pop_bump). Forecast category at a
point: 0 below t_iso, 1 Iso, 2 Sct, 3 Num, 4 Wide; pop_bump raises Sct/Num one step where
PoP6 >= 70. Observed category: GLM coverage in a ~150 km box (pull.EDGES).

Tune on rk.cases split "tune"; score held-out weeks once with --final.
Writes results CSVs next to this file.
"""

from __future__ import annotations

import argparse
import datetime as dt
import itertools
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]))
from rk import cases  # noqa: E402

sys.path.insert(0, str(HERE))
import pull  # noqa: E402

ATL = [0, 1, 2, 3]
PAC = [4, 5, 6]
CATS = ["none", "Iso", "Sct", "Num", "Wide"]


def load(split=None):
    """Sum histograms over windows -> {(variant, daynight): array[101,2,5,2,R]}, n windows."""
    tot, n = {}, 0
    for p in sorted(pull.OUT.glob("hist_*.npz")):
        t0 = dt.datetime.strptime(p.stem[5:], "%Y%m%d%H")
        if split and cases.split(t0) != split:
            continue
        z = np.load(p)
        dn = str(z["daynight"])
        for v in pull.VARIANTS:
            for key in ((v, dn), (v, "all")):
                tot[key] = tot.get(key, 0) + z[v].astype(np.int64)
        n += 1
    return tot, n


def confusion(h, th, bump=False, regions=None):
    """h [101,2,5,2,R] -> 5x5 counts (forecast row, observed col)."""
    if regions is not None:
        h = h[..., regions]
    h = h.sum(axis=(3, 4))  # value, pop, obs
    v = np.arange(101)
    fc = np.digitize(v, th)  # 0..4
    out = np.zeros((5, 5), np.int64)
    for pop in (0, 1):
        f = fc.copy()
        if bump and pop == 1:
            f = np.where((f == 2) | (f == 3), f + 1, f)
        for k in range(5):
            out[k] += h[f == k, pop, :].sum(axis=0)
    return out


def gerrity(c):
    """Gerrity skill score of a KxK contingency table (forecast rows, observed cols)."""
    k = c.shape[0]
    n = c.sum()
    p = c.sum(axis=0) / n  # observed climatology
    cum = np.cumsum(p)[:-1]
    a = (1 - cum) / np.maximum(cum, 1e-12)
    s = np.zeros((k, k))
    for i in range(k):
        for j in range(i, k):
            val = (np.sum(1 / a[:i]) if i > 0 else 0) - (j - i) + (np.sum(a[j:]) if j < k - 1 else 0)
            s[i, j] = s[j, i] = val / (k - 1)
    for i in range(k):
        s[i, i] = ((np.sum(1 / a[:i]) if i > 0 else 0) + (np.sum(a[i:]) if i < k - 1 else 0)) / (k - 1)
    return float((c / n * s).sum())


def metrics(c):
    fc, ob = c.sum(axis=1), c.sum(axis=0)
    out = {"gerrity": gerrity(c)}
    for k in range(1, 5):
        out[f"bias_{CATS[k]}"] = fc[k] / ob[k] if ob[k] else np.nan
        out[f"pod_{CATS[k]}"] = c[k, k] / ob[k] if ob[k] else np.nan
    t = c[1:, 1:].sum()
    out["exact_in_thunder"] = np.trace(c[1:, 1:]) / t if t else np.nan
    out["sct_share_fcst"] = fc[2] / fc[1:].sum() if fc[1:].sum() else np.nan
    out["sct_share_obs"] = ob[2] / ob[1:].sum() if ob[1:].sum() else np.nan
    out["num_wide_share_fcst"] = fc[3:].sum() / fc[1:].sum() if fc[1:].sum() else np.nan
    out["num_wide_share_obs"] = ob[3:].sum() / ob[1:].sum() if ob[1:].sum() else np.nan
    return out


def fit(h, bump):
    """Grid search thresholds (multiples of 5) -> best by Gerrity among sets with every category
    bias within 0.8-1.25; else the set with the smallest worst log-bias."""
    best_ok, best_any = None, None
    for t in itertools.combinations(range(5, 100, 5), 4):
        if t[0] > 25:
            break
        m = metrics(confusion(h, t, bump))
        b = [m[f"bias_{c}"] for c in CATS[1:]]
        if any(np.isnan(b)):
            continue
        worst = max(abs(np.log(x)) if x > 0 else 9 for x in b)
        if worst <= np.log(1.25):
            if best_ok is None or m["gerrity"] > best_ok[1]["gerrity"]:
                best_ok = (t, m)
        if best_any is None or worst < best_any[2]:
            best_any = (t, m, worst)
    return (best_ok[0], "bias-ok") if best_ok else (best_any[0], "closest-bias")


BASELINES = {
    "today (GUI 5/15/35/55, smoothed 3 h)": ("today", (5, 15, 35, 55), False),
    "today code defaults (5/6/35/50)": ("today", (5, 6, 35, 50), False),
    "chance = coverage, native 6 h (5/25/55/75)": ("p6", (5, 25, 55, 75), False),
    "chance = coverage, max of 3 h (5/25/55/75)": ("max3", (5, 25, 55, 75), False),
}


def reliability(h, regions=None):
    """Point probability vs point lightning frequency."""
    if regions is not None:
        h = h[..., regions]
    h = h.sum(axis=(1, 2, 4))  # value, event
    bins = [0, 1, 5, 10, 15, 20, 30, 40, 50, 60, 70, 101]
    rows = []
    for lo, hi in zip(bins[:-1], bins[1:]):
        s = h[lo:hi].sum(axis=0)
        n = s.sum()
        if n:
            w = (np.arange(lo, hi)[:, None] * h[lo:hi]).sum() / n
            rows.append({"bin": f"{lo}-{hi - 1}", "mean_fcst": w, "obs_freq": 100 * s[1] / n, "n": int(n)})
    return rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--final", action="store_true", help="also score held-out weeks (once)")
    args = ap.parse_args()
    tune, n_t = load("tune")
    print(f"tune windows: {n_t}")

    rel = []
    for v in ("p6", "max3", "ind3"):
        for name, reg in (("Atlantic", ATL), ("Pacific", PAC)):
            for dn in ("day", "night", "all"):
                for r in reliability(tune[(v, dn)], reg):
                    rel.append({"variant": v, "basin": name, "daynight": dn, **r})
    pd.DataFrame(rel).to_csv(HERE / "reliability_tune.csv", index=False)

    rules = dict(BASELINES)
    fitted = []
    for v in pull.VARIANTS:
        if v == "today":
            continue
        for bump in (False, True):
            th, how = fit(tune[(v, "all")], bump)
            name = f"fit {v}{' +PoP bump' if bump else ''} {'/'.join(map(str, th))}"
            rules[name] = (v, th, bump)
            fitted.append({"rule": name, "variant": v, "bump": bump, "thresholds": th, "how": how})
    pd.DataFrame(fitted).to_csv(HERE / "fitted_thresholds.csv", index=False)

    def score(data, label):
        rows = []
        for name, (v, th, bump) in rules.items():
            for basin, reg in (("Atlantic", ATL), ("Pacific", PAC), ("Both", None)):
                for dn in ("day", "night", "all"):
                    c = confusion(data[(v, dn)], th, bump, reg)
                    rows.append({"split": label, "rule": name, "basin": basin, "daynight": dn,
                                 **metrics(c), "n_points": int(c.sum())})
        return rows

    rows = score(tune, "tune")
    if args.final:
        held, n_h = load("held_out")
        print(f"held-out windows: {n_h}")
        rows += score(held, "held_out")
        # confusion tables for the headline rules
        conf = []
        for name in rules:
            v, th, bump = rules[name]
            for basin, reg in (("Atlantic", ATL), ("Pacific", PAC)):
                c = confusion(held[(v, "all")], th, bump, reg)
                for i in range(5):
                    conf.append({"rule": name, "basin": basin, "forecast": CATS[i],
                                 **{f"obs_{CATS[j]}": int(c[i, j]) for j in range(5)}})
        pd.DataFrame(conf).to_csv(HERE / "confusion_held_out.csv", index=False)
    pd.DataFrame(rows).to_csv(HERE / "scores.csv", index=False)
    df = pd.DataFrame(rows)
    show = df[(df.basin != "Both") & (df.daynight == "all")]
    cols = ["split", "rule", "basin", "gerrity", "bias_Iso", "bias_Sct", "bias_Num", "bias_Wide",
            "sct_share_fcst", "sct_share_obs", "num_wide_share_fcst", "num_wide_share_obs"]
    with pd.option_context("display.width", 250, "display.max_rows", 500, "display.precision", 3):
        print(show[cols].to_string(index=False))


if __name__ == "__main__":
    main()
