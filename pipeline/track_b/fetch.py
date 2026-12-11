"""Fetch Kepler / TESS light curves for one star from MAST (astroquery; needs internet, e.g. GitHub Actions).

Kepler long cadence (LLC) is used when it exists, otherwise TESS SPOC 2-min.  PDCSAP flux, QUALITY == 0,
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


def in_kepler_field(ra, dec):
    """Loose box around the Kepler field (RA 279-302 deg, Dec 35.5-53 deg)."""
    return 279.0 <= ra <= 302.0 and 35.5 <= dec <= 53.0


def _products(ra, dec, tic_id=None):
    """Return (mission, astropy Table of light-curve products) for the target star.

    Kepler: nearest Kepler target within 10" of the archive position.  TESS: by TIC id when known
    (robust to proper motion), else nearest TESS target within 30".
    """
    from astroquery.mast import Observations
    for mission in ("Kepler", "TESS"):
        if mission == "Kepler" and not in_kepler_field(ra, dec):
            continue   # MAST cone searches take minutes; skip the ones that cannot match
        if mission == "TESS" and tic_id:
            o = _retry(Observations.query_criteria, target_name=str(int(tic_id)), obs_collection="TESS",
                       dataproduct_type="timeseries", provenance_name="SPOC")
        else:
            o = _retry(Observations.query_criteria, coordinates=f"{ra} {dec}",
                       radius="0.003 deg" if mission == "Kepler" else "0.008 deg",
                       obs_collection=mission, dataproduct_type="timeseries")
            if mission == "TESS" and len(o):
                o = o[o["provenance_name"] == "SPOC"]
            if len(o):   # keep only the target nearest the position (crowded fields)
                sep = np.hypot((np.asarray(o["s_ra"], float) - ra) * np.cos(np.radians(dec)),
                               np.asarray(o["s_dec"], float) - dec)
                o = o[np.array([t == o["target_name"][int(np.argmin(sep))] for t in o["target_name"]])]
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
    from astropy.io import fits
    with fits.open(path, memmap=False) as h:
        d, hdr = h[1].data, h[1].header
        t = np.asarray(d["TIME"], float) + hdr.get("BJDREFI", 0) + hdr.get("BJDREFF", 0.0)
        f, e, q = (np.asarray(d[c], float) for c in ("PDCSAP_FLUX", "PDCSAP_FLUX_ERR", "QUALITY"))
        exp = hdr.get("TIMEDEL", np.nan)
    ok = np.isfinite(t) & np.isfinite(f) & np.isfinite(e) & (q == 0) & (e > 0)
    if ok.sum() < 50:
        return None
    med = np.median(f[ok])
    return t[ok], f[ok] / med, e[ok] / med, float(exp)


def fetch(ra, dec, tic_id=None, max_files=40):
    """Return dict(time, flux, flux_err, exposure_days, mission, files, sha256) or None if no data."""
    from astroquery.mast import Observations
    mission, prods = _products(ra, dec, tic_id)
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
