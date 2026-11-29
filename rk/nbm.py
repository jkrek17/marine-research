"""National Blend of Models, Oceanic domain ("oc"), from the AWS bucket noaa-nbm-grib2-pds.

Byte-range reads of single records through the .idx files. The oc grid is Mercator, 10 km at the
equator, 2517 x 1817, rows south to north (30.4S..80.4N), columns west to east starting at
129.9E and running continuously eastward (use `lon360()` for 0-360 longitudes).

record(cycle, step, match, product="core") -> 2-D float32 [1817, 2517] | None
  `match` is the idx text after the date, e.g. "TSTM:surface:18-21 hour acc fcst:probability forecast"
  or "APCP:surface:18-24 hour acc fcst:prob >0.254" (product "qmd"). Units as posted (% for
  probabilities).
"""

from __future__ import annotations

import datetime as dt

import numpy as np

from . import fetch

BUCKET = "https://noaa-nbm-grib2-pds.s3.amazonaws.com"
NY, NX = 1817, 2517
LON0, DLON = 129.9058, 0.09570087440388875


def _bytes(r):
    """fetch.get returns a response (or None); give its bytes."""
    return None if r is None else getattr(r, "content", r)


def url(cycle: dt.datetime, step: int, product: str = "core") -> str:
    return (f"{BUCKET}/blend.{cycle:%Y%m%d}/{cycle:%H}/{product}/"
            f"blend.t{cycle:%H}z.{product}.f{step:03d}.oc.grib2")


def _index(u: str):
    blob = _bytes(fetch.get(u + ".idx"))
    if blob is None:
        return None
    rows = [ln.split(":") for ln in blob.decode().splitlines() if ln.strip()]
    out = []
    for i, r in enumerate(rows):
        start = int(r[1])
        end = int(rows[i + 1][1]) - 1 if i + 1 < len(rows) else None
        out.append((":".join(r[3:]).rstrip(":"), start, end))
    return out


def record(cycle: dt.datetime, step: int, match: str, product: str = "core") -> np.ndarray | None:
    """One record whose idx text starts with `match` -> float32 grid, or None if not posted."""
    import pygrib
    u = url(cycle, step, product)
    idx = _index(u)
    if idx is None:
        return None
    hits = [(s, e) for txt, s, e in idx if txt.startswith(match)]
    if not hits:
        return None
    s, e = hits[0]
    blob = _bytes(fetch.get(u, (s, e)))
    if blob is None:
        return None
    msg = pygrib.fromstring(blob)
    v = np.ma.filled(msg.values, np.nan).astype(np.float32)
    return v if v.shape == (NY, NX) else None


def lon360() -> np.ndarray:
    """Column longitudes, continuous from 129.9 eastward (values above 360 wrap past 10.7E)."""
    return LON0 + DLON * np.arange(NX)


_LAT = None


def lat() -> np.ndarray:
    """Row latitudes (south to north), from the Mercator projection of the oc grid."""
    global _LAT
    if _LAT is None:
        # Mercator rows equally spaced in y; ends from the grid definition.
        y0, y1 = (np.log(np.tan(np.pi / 4 + np.radians(a) / 2)) for a in (-30.4192, 80.383))
        y = np.linspace(y0, y1, NY)
        _LAT = np.degrees(2 * np.arctan(np.exp(y)) - np.pi / 2)
    return _LAT
