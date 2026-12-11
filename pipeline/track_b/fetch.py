"""Fetch Kepler / TESS light curves for one star from MAST (astroquery; needs internet, e.g. GitHub Actions).

Kepler long cadence (LLC) is used when it exists, otherwise TESS SPOC 2-min.  Stars are looked up by KIC
or TIC id (cone searches are far too slow).  PDCSAP flux, QUALITY == 0,
finite values only, each quarter/sector divided by its median.  Times are returned as BJD_TDB.
"""
from __future__ import annotations

import hashlib
import pathlib
import time

import numpy as np

ROOT = pathlib.Path(__file__).resolve().parents[2]
CACHE = ROOT / "data" / "mast"


def _retry(fn, *a, **k):
    err = None
    for attempt in range(3):
        try:
            return fn(*a, **k)
        except Exception as e:  # network or archive hiccup
            err = e
            time.sleep(15 * (attempt + 1))
    raise RuntimeError(f"MAST failed: {err}")


def _products(kic=None, tic_id=None):
    """Return (mission, astropy Table of light-curve products) for the target star.

    Lookups are by catalogue id only (Kepler: KIC via target_name kplrNNNNNNNNN; TESS: TIC).  MAST cone
    searches took 7-30 minutes each from GitHub Actions, so stars with neither id are skipped.
    """
    from astropy.table import Table
    from astroquery.mast import Observations
    for mission, ident in (("Kepler", kic), ("TESS", tic_id)):
        if not ident:
            continue
        name = f"kplr{int(ident):09d}" if mission == "Kepler" else str(int(ident))
        kw = {"provenance_name": "SPOC"} if mission == "TESS" else {}
        o = _retry(Observations.query_criteria, target_name=name, obs_collection=mission,
                   dataproduct_type="timeseries", **kw)
        if len(o) == 0:
            continue
        prods = _retry(Observations.get_product_list, o)
        desc = np.array([str(d) for d in prods["productSubGroupDescription"]])
        prods = prods[desc == ("LLC" if mission == "Kepler" else "LC")]
        if mission == "TESS":   # 2-min light curves only (not the 20-s fast ones)
            prods = prods[np.array(["fast" not in str(f) for f in prods["productFilename"]], bool)]
        if len(prods):
            return mission, prods
    return None, None


def _read(path):
    """One light-curve file -> (t, f, e, cadence) or None if unusable (missing columns, too few points)."""
    from astropy.io import fits
    try:
        with fits.open(path, memmap=False) as h:
            d, hdr = h[1].data, h[1].header
            cols = set(d.columns.names)
            if not {"TIME", "PDCSAP_FLUX", "PDCSAP_FLUX_ERR"} <= cols:
                return None
            t = np.asarray(d["TIME"], float) + hdr.get("BJDREFI", 0) + hdr.get("BJDREFF", 0.0)
            f, e = np.asarray(d["PDCSAP_FLUX"], float), np.asarray(d["PDCSAP_FLUX_ERR"], float)
            q = np.asarray(d["QUALITY"]) if "QUALITY" in cols else np.zeros(len(t), int)
            exp = hdr.get("TIMEDEL", np.nan)
    except (OSError, KeyError, ValueError, IndexError):
        return None
    ok = np.isfinite(t) & np.isfinite(f) & np.isfinite(e) & (q == 0) & (e > 0)
    if ok.sum() < 50:
        return None
    med = np.median(f[ok])
    return t[ok], f[ok] / med, e[ok] / med, float(exp)


def fetch(kic=None, tic_id=None, max_files=40):
    """Return dict(time, flux, flux_err, exposure_days, mission, files, sha256) or None if no data."""
    from astroquery.mast import Observations
    mission, prods = _products(kic, tic_id)
    if prods is None:
        return None
    prods = prods[:max_files]
    CACHE.mkdir(parents=True, exist_ok=True)
    man = _retry(Observations.download_products, prods, download_dir=str(CACHE), cache=True)
    parts, files = [], []
    for p in sorted(str(x) for x in man["Local Path"] if x):
        r = _read(p)
        if r is not None:
            parts.append(r)
            files.append(pathlib.Path(p).name)
    if not parts:
        return None
    t = np.concatenate([p[0] for p in parts])
    f = np.concatenate([p[1] for p in parts])
    e = np.concatenate([p[2] for p in parts])
    o = np.argsort(t)
    t, f, e = t[o], f[o], e[o]
    h = hashlib.sha256()
    for a in (t, f, e):
        h.update(np.ascontiguousarray(a).tobytes())
    return {"time": t, "flux": f, "flux_err": e, "exposure_days": float(np.nanmedian([p[3] for p in parts])),
            "mission": mission, "files": files, "sha256": h.hexdigest()}
