"""Build the Track B target list (work_units/track_b_units.csv) from the NASA Exoplanet Archive.

Keeps confirmed transiting planets (pscomppars) that could hold a Clarke belt:
  * not likely tidally locked: Gladman et al. (1996) despinning time > 1 Gyr (see model.py).  A locked
    planet's geosynchronous radius lies outside its Hill sphere, so no belt is stable;
  * room for a belt: half the Hill radius is more than 2.4 planet radii;
  * enough information to fit: period, mid-transit time, planet radius, stellar radius and mass.
Units are ordered by expected sensitivity (best limits first): rank = 2 log10(R*) + 0.2 mag + 0.5 log10(P),
i.e. small, bright stars with many transits first.  Periods over 400 days (too few transits) are dropped.  Needs internet (run in GitHub Actions).

  python -m pipeline.track_b.targets
"""
from __future__ import annotations

import csv
import io
import pathlib

import numpy as np
import requests

from . import model as M
from .search import radius_grid

ROOT = pathlib.Path(__file__).resolve().parents[2]
OUT = ROOT / "work_units" / "track_b_units.csv"
TAP = "https://exoplanetarchive.ipac.caltech.edu/TAP/sync"
COLS = ("pl_name,hostname,tic_id,disc_facility,ra,dec,pl_orbper,pl_tranmid,pl_trandur,pl_rade,pl_bmasse,"
        "pl_orbsmax,pl_ratdor,pl_ratror,pl_imppar,st_rad,st_mass,sy_kepmag,sy_tmag")
QUERY = (f"select {COLS} from pscomppars where tran_flag = 1 and pl_orbper is not null and pl_tranmid is not null "
         "and pl_rade is not null and st_rad is not null and st_mass is not null")
AU = 1.495978707e11
KOI = "select kepid, kepler_name from cumulative where kepler_name is not null"
FIELDS = ["unit", "pl_name", "hostname", "kic", "tic_id", "ra", "dec", "period", "t0", "t14", "p", "a_r", "b", "rp_m",
          "mp_kg", "mass_source", "rstar_m", "mstar_kg", "a_m", "t_lock_yr", "mag", "others"]


def _f(x):
    try:
        v = float(x)
        return v if np.isfinite(v) else None
    except (TypeError, ValueError):
        return None


def row_to_target(r):
    """Convert one archive row to a target dict, or None if it fails the cuts."""
    P, t0, rp_e, rs, ms = (_f(r[k]) for k in ("pl_orbper", "pl_tranmid", "pl_rade", "st_rad", "st_mass"))
    if not all((P, t0, rp_e, rs, ms)) or not 0 < P < 400:
        return None
    rstar, mstar, rp = rs * M.R_SUN, ms * M.M_SUN, rp_e * M.R_EARTH
    m_e, src = _f(r.get("pl_bmasse")), "archive"
    if not m_e:
        m_e, src = float(M.mass_from_radius(rp_e)), "chen_kipping_2017"
    mp = m_e * M.M_EARTH
    a = (_f(r.get("pl_orbsmax")) or 0) * AU or (M.G * (mstar + mp) * (P * M.DAY) ** 2 / (4 * np.pi ** 2)) ** (1 / 3)
    a_r = _f(r.get("pl_ratdor")) or a / rstar
    p = _f(r.get("pl_ratror")) or rp / rstar
    b = _f(r.get("pl_imppar"))
    b = 0.3 if b is None or not 0 <= b < 1 + p else min(b, 0.95)
    tlock = float(M.tidal_lock_time_yr(a, mp, rp, mstar))
    if tlock < 1e9 or p >= 0.5:
        return None
    dur = _f(r.get("pl_trandur"))
    pl = {"period": P, "t0": t0, "t14": dur / 24 if dur else None, "p": p, "a_r": a_r, "b": b, "rp_m": rp,
          "mp_kg": mp, "rstar_m": rstar, "mstar_kg": mstar, "a_m": a}
    if len(radius_grid(pl)) == 0:
        return None
    mag = _f(r.get("sy_kepmag")) or _f(r.get("sy_tmag")) or 99.0
    tic = "".join(ch for ch in str(r.get("tic_id") or "") if ch.isdigit())
    return {**pl, "pl_name": r["pl_name"], "hostname": r["hostname"], "tic_id": tic, "ra": _f(r["ra"]),
            "dec": _f(r["dec"]), "mass_source": src, "t_lock_yr": tlock, "mag": mag}


def kepler_ids():
    """pl_name -> KIC id for confirmed Kepler planets (KOI cumulative table)."""
    resp = requests.get(TAP, params={"query": KOI, "format": "csv"}, timeout=300)
    resp.raise_for_status()
    return {r["kepler_name"].strip(): r["kepid"] for r in csv.DictReader(io.StringIO(resp.text)) if r["kepid"]}


def rank(t):
    """Lower is better: limit on S scales as R*^2 x photon noise / sqrt(number of transits)."""
    return 2 * np.log10(t["rstar_m"] / M.R_SUN) + 0.2 * min(t["mag"], 20.0) + 0.5 * np.log10(t["period"])


def add_kic():
    """Add the kic column to an existing target list without renumbering units."""
    with OUT.open() as fh:
        rows = list(csv.DictReader(fh))
    kic = kepler_ids()
    for r in rows:
        r["kic"] = kic.get(r["pl_name"], r.get("kic", ""))
    with OUT.open("w", newline="") as fh:
        w = csv.DictWriter(fh, FIELDS)
        w.writeheader()
        w.writerows({k: r.get(k, "") for k in FIELDS} for r in rows)
    print(f"kic added for {sum(1 for r in rows if r['kic'])} of {len(rows)} units")


def main():
    import sys
    if "--add-kic" in sys.argv:
        return add_kic()
    resp = requests.get(TAP, params={"query": QUERY, "format": "csv"}, timeout=300)
    resp.raise_for_status()
    rows = list(csv.DictReader(io.StringIO(resp.text)))
    targets = [t for t in (row_to_target(r) for r in rows) if t]
    kic = kepler_ids()
    for t in targets:
        t["kic"] = kic.get(t["pl_name"], "")
    # other transiting planets of the same star: their transits are masked out of the windows
    sib = {}
    for r in rows:
        P, t0, dur = _f(r["pl_orbper"]), _f(r["pl_tranmid"]), _f(r.get("pl_trandur"))
        if P and t0:
            sib.setdefault(r["hostname"], []).append((r["pl_name"], P, t0, (dur or 6.0) / 24))
    for t in targets:
        t["others"] = ";".join(f"{P:.7f}:{t0:.6f}:{d:.4f}" for n, P, t0, d in sib.get(t["hostname"], [])
                               if n != t["pl_name"])
    targets.sort(key=lambda t: (round(rank(t), 4), t["pl_name"]))
    with OUT.open("w", newline="") as fh:
        w = csv.DictWriter(fh, FIELDS)
        w.writeheader()
        for i, t in enumerate(targets):
            w.writerow({"unit": f"B-{i:04d}", **{k: t[k] for k in FIELDS[1:]}})
    print(f"{len(rows)} transiting planets in the archive; {len(targets)} kept; wrote {OUT.relative_to(ROOT)}")


if __name__ == "__main__":
    main()
