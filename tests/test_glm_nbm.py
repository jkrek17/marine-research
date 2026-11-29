"""Tests for rk.glm and rk.nbm (no network). Run with pytest or `python3 tests/test_glm_nbm.py`."""
import datetime as dt
import io
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

import numpy as np  # noqa: E402

from rk import glm, nbm  # noqa: E402


def test_file_start():
    k = "GLM-L2-LCFA/2026/332/18/OR_GLM-L2-LCFA_G19_s20263321800200_e20263321800400_c20263321800417.nc"
    assert glm.file_start(k) == dt.datetime(2026, 11, 28, 18, 0, 20)
    assert glm.file_start("nothing.nc") is None


def test_read_flashes_keeps_quality_zero():
    import h5py
    buf = io.BytesIO()
    with h5py.File(buf, "w") as f:
        f["flash_lat"] = np.array([10.0, 20.0, 30.0], np.float32)
        f["flash_lon"] = np.array([-70.0, -60.0, -50.0], np.float32)
        f["flash_quality_flag"] = np.array([0, 1, 0], np.int16)
    lat, lon = glm.read_flashes(buf.getvalue())
    assert lat.tolist() == [10.0, 30.0] and lon.tolist() == [-70.0, -50.0]


def test_view_ok():
    lat = np.array([0.0, 30.0, 0.0, 60.0])
    lon = np.array([-75.0, -40.0, 60.0, -75.0])
    assert glm.view_ok("east", lat, lon).tolist() == [True, True, False, False]
    assert glm.view_ok("west", np.array([40.0]), np.array([-150.0])).tolist() == [True]


def test_nbm_grid():
    la, lo = nbm.lat(), nbm.lon360()
    assert la.shape == (nbm.NY,) and lo.shape == (nbm.NX,)
    assert abs(la[0] + 30.4192) < 1e-6 and abs(la[-1] - 80.383) < 1e-6
    assert np.all(np.diff(la) > 0) and np.all(np.diff(lo) > 0)
    assert abs(lo[0] - 129.9058) < 1e-9
    # Mercator: spacing in latitude shrinks with cos(lat)
    i = np.searchsorted(la, 45.0)
    assert abs((la[i + 1] - la[i]) / nbm.DLON - np.cos(np.radians(45))) < 0.01


def test_nbm_url():
    u = nbm.url(dt.datetime(2026, 6, 15, 12), 24, "qmd")
    assert u.endswith("blend.20260615/12/qmd/blend.t12z.qmd.f024.oc.grib2")


if __name__ == "__main__":
    for name, fn in list(globals().items()):
        if name.startswith("test_"):
            fn()
            print("ok", name)
