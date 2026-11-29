"""NBM Oceanic 6 h thunder coverage vs GLM lightning: pull and reduce one window per call.

For each sample day (every 4th day, 2025-12-01 .. 2026-11-28) one 6 h window, alternating day
(18-24Z, NBM 00Z cycle f018-f024) and night (06-12Z, previous day's 12Z cycle f018-f024), for both
GOES-East (lon >= 105W) and GOES-West (lon < 105W). Lead 18-24 h throughout.

Writes per window, under rk.paths.cache("extra", "nbm-thunder"):
  hist_{YYYYMMDDHH}.npz  joint counts value x pop70 x observed-category x point-event x region,
                         one array per forecast variant (see VARIANTS)
  map_{YYYYMMDDHH}.npz   cropped uint8 fields for worked-case maps
Usage: python3 pull.py [--workers 3] [--limit N]
"""

from __future__ import annotations

import argparse
import datetime as dt
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
from scipy import ndimage

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from rk import fetch, glm, nbm, paths  # noqa: E402

OUT = paths.cache("extra", "nbm-thunder")
OUT.mkdir(parents=True, exist_ok=True)
LAT_S, LAT_N, LON_W, LON_E = 0.0, 55.0, 180.0, 350.0
SPLIT = 255.0  # west of 105W -> GOES-West
COV_BOX = 15   # cells (~150 km at the equator, ~105 km at 45N)
EDGES = (5, 25, 55, 75)  # observed coverage % -> 0 none, 1 Iso, 2 Sct, 3 Num, 4 Wide
SIGMA = 2.5    # the tool's default smoothing (slider 5 x 0.5)
REGIONS = ["Gulf of Mexico", "Gulf Stream / W Atlantic", "N + Central Atlantic", "Tropical Atlantic",
           "Tropical E Pacific", "NE Pacific", "Central Pacific tropics"]

ii = np.where((nbm.lat() >= LAT_S) & (nbm.lat() <= LAT_N))[0]
LATS = nbm.lat()[ii]
jj = np.where((nbm.lon360() >= LON_W) & (nbm.lon360() <= LON_E))[0]
LONS = nbm.lon360()[jj]
LA, LO = np.meshgrid(LATS, LONS, indexing="ij")


def region_index() -> np.ndarray:
    r = np.full(LA.shape, -1, np.int8)
    gom = (LA >= 18) & (LA <= 31) & (LO >= 262) & (LO <= 279)
    r[(LA >= 0) & (LA < 30) & (LO >= 180) & (LO < 200)] = 6
    r[(LA >= 30) & (LO >= 180) & (LO < 245)] = 5
    r[(LA >= 0) & (LA < 30) & (LO >= 200) & (LO < 277) & ~gom] = 4
    r[(LA >= 0) & (LA < 25) & (LO >= 277) & ~gom] = 3
    r[(LA >= 25) & (LO >= 280)] = 2
    r[(LA >= 25) & (LA < 45) & (LO >= 280) & (LO < 305)] = 1
    r[gom] = 0
    return r


def land_mask() -> np.ndarray:
    """GFS LAND (>= 0.5) nearest-neighbour on the crop; cached."""
    p = OUT / "land.npy"
    if p.exists():
        return np.load(p)
    g = fetch.gfs_global(dt.datetime(2026, 1, 1, 0), 0, {"LAND:surface": "land"})["land"]
    iy = np.clip(np.rint((90 - LA) / 0.25).astype(int), 0, 720)
    ix = np.rint((LO % 360) / 0.25).astype(int) % 1440
    m = g[iy, ix] >= 0.5
    m = ndimage.binary_dilation(m, iterations=1)  # keep a coastal buffer out
    np.save(p, m)
    return m


def windows():
    out = []
    d = dt.datetime(2025, 12, 1)
    k = 0
    while d <= dt.datetime(2026, 11, 28):
        if k % 2 == 0:
            out.append((d.replace(hour=18), d.replace(hour=0), "day"))
        else:
            out.append((d.replace(hour=6), d - dt.timedelta(hours=12), "night"))
        d += dt.timedelta(days=4)
        k += 1
    return out


def grid_counts(lat, lon) -> np.ndarray:
    lon = np.where(lon < 0, lon + 360, lon)
    iy = np.searchsorted(LATS, lat)
    iy = np.clip(iy, 1, len(LATS) - 1)
    iy = np.where(np.abs(LATS[iy - 1] - lat) < np.abs(LATS[iy] - lat), iy - 1, iy)
    ix = np.rint((lon - LONS[0]) / nbm.DLON).astype(int)
    ok = (lat >= LATS[0]) & (lat <= LATS[-1]) & (ix >= 0) & (ix < len(LONS))
    c = np.zeros(LA.shape, np.int32)
    np.add.at(c, (iy[ok], ix[ok]), 1)
    return c


def crop(a):
    return None if a is None else np.nan_to_num(a[np.ix_(ii, jj)], nan=0.0)


def variants(a, b, p6):
    """Forecast candidates -> {name: float field 0-100}."""
    sm = lambda x: ndimage.gaussian_filter(x, SIGMA, mode="nearest")
    nmax = lambda x, n: ndimage.maximum_filter(x, size=n, mode="nearest")
    pmax = np.maximum(a, b)
    pind = 100 * (1 - (1 - a / 100) * (1 - b / 100))
    out = {"today": np.maximum(sm(a), sm(b)),  # current tool: smoothed 3 h, higher of the two
           "max3": pmax, "max3_sm": sm(pmax), "max3_n5": nmax(pmax, 5),
           "ind3": pind, "ind3_sm": sm(pind), "ind3_n5": nmax(pind, 5),
           "p6": p6, "p6_sm": sm(p6), "p6_n5": nmax(p6, 5), "p6_n9": nmax(p6, 9)}
    return out


VARIANTS = ["today", "max3", "max3_sm", "max3_n5", "ind3", "ind3_sm", "ind3_n5", "p6", "p6_sm", "p6_n5", "p6_n9"]
NR = len(REGIONS)


def one(win):
    t0, cyc, dn = win
    hp = OUT / f"hist_{t0:%Y%m%d%H}.npz"
    if hp.exists():
        return f"{t0:%Y%m%d%H} cached"
    a = crop(nbm.record(cyc, 21, "TSTM:surface:18-21 hour acc fcst:probability forecast"))
    b = crop(nbm.record(cyc, 24, "TSTM:surface:21-24 hour acc fcst:probability forecast"))
    p6 = crop(nbm.record(cyc, 24, "TSTM:surface:18-24 hour acc fcst:probability forecast"))
    pop = crop(nbm.record(cyc, 24, "APCP:surface:18-24 hour acc fcst:prob >0.254", "qmd"))
    if any(x is None for x in (a, b, p6, pop)):
        return f"{t0:%Y%m%d%H} NBM missing"
    counts = np.zeros(LA.shape, np.int32)
    view = np.zeros(LA.shape, bool)
    files = {}
    for sat in ("east", "west"):
        f = glm.flashes(sat, t0, 6)
        side = (LO >= SPLIT) if sat == "east" else (LO < SPLIT)
        if f is None:
            files[sat] = 0
            continue
        files[sat] = f["n_files"]
        side &= glm.view_ok(sat, LA, np.where(LO > 180, LO - 360, LO))
        c = grid_counts(f["lat"], f["lon"])
        counts[side] = c[side]
        view |= side
    reg = region_index()
    valid = view & ~land_mask() & (reg >= 0)
    event = ndimage.maximum_filter(counts > 0, size=3) & valid
    num = ndimage.uniform_filter(event.astype(np.float32), COV_BOX, mode="constant")
    den = ndimage.uniform_filter(valid.astype(np.float32), COV_BOX, mode="constant")
    cov = np.where(den > 0, 100 * num / np.maximum(den, 1e-6), 0)
    ocat = np.digitize(cov, EDGES).astype(np.int64)
    popf = (pop >= 70).astype(np.int64)
    ev = event.astype(np.int64)
    r = reg.astype(np.int64)
    sel = valid
    shape = (101, 2, 5, 2, NR)
    hists = {}
    for name, fld in variants(a, b, p6).items():
        v = np.clip(np.rint(fld), 0, 100).astype(np.int64)
        flat = np.ravel_multi_index((v[sel], popf[sel], ocat[sel], ev[sel], r[sel]), shape)
        hists[name] = np.bincount(flat, minlength=int(np.prod(shape))).reshape(shape).astype(np.int32)
    # flash counts per observed category (intensity check) and per region
    np.savez_compressed(hp, daynight=dn, cycle=f"{cyc:%Y%m%d%H}", files_east=files["east"],
                        files_west=files["west"], n_valid=int(sel.sum()), **hists)
    u8 = lambda x: np.clip(np.rint(x), 0, 255).astype(np.uint8)
    np.savez_compressed(OUT / f"map_{t0:%Y%m%d%H}.npz", a=u8(a), b=u8(b), p6=u8(p6), pop=u8(pop),
                        cov=u8(cov), event=event, valid=valid, flashes=np.minimum(counts, 65535).astype(np.uint16))
    return f"{t0:%Y%m%d%H} {dn} ok files {files} valid {int(sel.sum())} event {int(event.sum())}"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--workers", type=int, default=3)
    ap.add_argument("--limit", type=int, default=0)
    args = ap.parse_args()
    land_mask()
    w = windows()
    if args.limit:
        w = w[: args.limit]
    with ProcessPoolExecutor(args.workers) as ex:
        for msg in ex.map(one, w):
            print(msg, flush=True)


if __name__ == "__main__":
    main()
