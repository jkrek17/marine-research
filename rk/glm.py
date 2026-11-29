"""GOES GLM lightning flashes (L2 LCFA) from the NOAA open-data buckets on AWS.

Truth for thunder: where and when lightning was seen. GLM sees total lightning (in-cloud and
cloud-to-ground) between about 55S and 55N; detection is lower by day than by night.

flashes(sat, start, hours) -> {"lat", "lon", "n_files"} | None, cached as a small npz under
rk.paths.cache("glm", sat). Only flashes with quality flag 0 are kept.
"""

from __future__ import annotations

import datetime as dt
import io
import re
from concurrent.futures import ThreadPoolExecutor

import numpy as np

from . import fetch, paths

# name: (bucket, platform id in file names, sub-satellite longitude)
SATS = {
    "east": ("noaa-goes19", "G19", -75.2),
    "west": ("noaa-goes18", "G18", -137.0),
}
_START = re.compile(r"_s(\d{4})(\d{3})(\d{2})(\d{2})(\d{2})")


def _bytes(r):
    return None if r is None else getattr(r, "content", r)


def file_start(key: str) -> dt.datetime | None:
    """Scan start time from a GLM file name (..._sYYYYJJJHHMMSSt_...)."""
    m = _START.search(key)
    if not m:
        return None
    y, j, h, mi, s = (int(g) for g in m.groups())
    return dt.datetime(y, 1, 1) + dt.timedelta(days=j - 1, hours=h, minutes=mi, seconds=s)


def _list_hour(bucket: str, t: dt.datetime) -> list[str]:
    prefix = f"GLM-L2-LCFA/{t:%Y}/{t.timetuple().tm_yday:03d}/{t:%H}/"
    keys, token = [], None
    while True:
        url = f"https://{bucket}.s3.amazonaws.com/?list-type=2&prefix={prefix}"
        if token:
            from urllib.parse import quote
            url += "&continuation-token=" + quote(token, safe="")
        blob = _bytes(fetch.get(url))
        if blob is None:
            return keys
        txt = blob.decode()
        keys += re.findall(r"<Key>([^<]+\.nc)</Key>", txt)
        m = re.search(r"<NextContinuationToken>([^<]+)</NextContinuationToken>", txt)
        if not m:
            return keys
        token = m.group(1)


def read_flashes(blob: bytes) -> tuple[np.ndarray, np.ndarray]:
    """One LCFA file -> (lat, lon) of quality-0 flashes, float32."""
    import h5py
    with h5py.File(io.BytesIO(blob), "r") as f:
        if "flash_lat" not in f or f["flash_lat"].shape[0] == 0:
            return np.zeros(0, np.float32), np.zeros(0, np.float32)
        lat = f["flash_lat"][:].astype(np.float32)
        lon = f["flash_lon"][:].astype(np.float32)
        q = f["flash_quality_flag"][:] if "flash_quality_flag" in f else np.zeros(lat.shape, int)
    ok = q == 0
    return lat[ok], lon[ok]


def cache_path(sat: str, start: dt.datetime, hours: int):
    return paths.cache("glm", sat, f"{start:%Y%m%d%H}_{hours:02d}h.npz")


def flashes(sat: str, start: dt.datetime, hours: int, workers: int = 32) -> dict | None:
    """Quality-0 GLM flashes from `sat` ("east" or "west") with scan start in [start, start+hours).
    None when the bucket holds fewer than 90% of the expected 20 s files (a gap would bias truth)."""
    p = cache_path(sat, start, hours)
    if p.exists():
        z = np.load(p)
        return {"lat": z["lat"], "lon": z["lon"], "n_files": int(z["n_files"])}
    bucket, _, _ = SATS[sat]
    end = start + dt.timedelta(hours=hours)
    keys = []
    for h in range(hours):
        keys += _list_hour(bucket, start + dt.timedelta(hours=h))
    keys = [k for k in keys if (t := file_start(k)) is not None and start <= t < end]
    if len(keys) < 0.9 * hours * 180:
        return None

    def one(k):
        b = _bytes(fetch.get(f"https://{bucket}.s3.amazonaws.com/{k}"))
        return (np.zeros(0, np.float32),) * 2 if b is None else read_flashes(b)

    with ThreadPoolExecutor(workers) as ex:
        parts = list(ex.map(one, keys))
    lat = np.concatenate([a for a, _ in parts]) if parts else np.zeros(0, np.float32)
    lon = np.concatenate([b for _, b in parts]) if parts else np.zeros(0, np.float32)
    tmp = p.with_suffix(".tmp.npz")
    np.savez_compressed(tmp, lat=lat, lon=lon, n_files=len(keys))
    tmp.replace(p)
    return {"lat": lat, "lon": lon, "n_files": len(keys)}


def view_ok(sat: str, lat: np.ndarray, lon: np.ndarray, max_deg: float = 60.0) -> np.ndarray:
    """True where the point is within `max_deg` great-circle degrees of the sub-satellite point
    and between 54S and 54N (GLM's useful field of view)."""
    sub = np.radians(SATS[sat][2])
    la, lo = np.radians(lat), np.radians(lon)
    c = np.cos(la) * np.cos(lo - sub)
    return (np.degrees(np.arccos(np.clip(c, -1, 1))) <= max_deg) & (np.abs(lat) <= 54)
