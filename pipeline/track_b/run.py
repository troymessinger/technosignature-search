"""Process one Track B unit (one transiting planet) and write results/clarke/<unit>.json.

  python -m pipeline.track_b.run B-0007 --contributor <github handle>
  python -m pipeline.track_b.run --next 3        # free units (not done, not claimed by an open issue)

Needs internet access to MAST (e.g. GitHub Actions).  Never edit the output by hand.
"""
from __future__ import annotations

import argparse
import csv
import datetime as dt
import json
import pathlib
import subprocess

from .. import __version__
from . import fetch, search

ROOT = pathlib.Path(__file__).resolve().parents[2]
UNITS = ROOT / "work_units" / "track_b_units.csv"
OUT = ROOT / "results" / "clarke"
TRACK_B_VERSION = "b0.2.0"
NUM = ["ra", "dec", "period", "t0", "t14", "p", "a_r", "b", "rp_m", "mp_kg", "rstar_m", "mstar_kg", "a_m",
       "t_lock_yr", "mag"]


def is_current(path):
    """True if a unit result was made by this Track B version (older ones are re-run)."""
    try:
        return json.loads(path.read_text())["provenance"].get("track_b_version") == TRACK_B_VERSION
    except (OSError, ValueError, KeyError):
        return False


def units():
    with UNITS.open() as fh:
        return {r["unit"]: r for r in csv.DictReader(fh)}


def target(row):
    t = dict(row)
    for k in NUM:
        t[k] = float(t[k]) if t.get(k) not in (None, "") else None
    t["others"] = [tuple(float(v) for v in o.split(":")) for o in (t.get("others") or "").split(";") if o]
    return t


def _git_commit():
    try:
        return subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT, text=True).strip()
    except Exception:
        return None


def run(unit, contributor=None):
    pl = target(units()[unit])
    lc = fetch.fetch(pl.get("kic") or None, pl["tic_id"] or None)
    if lc is None:
        res = {"status": "no_light_curve", "note": "no KIC/TIC id, or no Kepler LLC / TESS SPOC 2-min light curve at MAST"}
    else:
        res = search.analyse(lc["time"], lc["flux"], lc["flux_err"], pl, lc["exposure_days"])
    res = {"unit": unit, "track": "B", "planet": pl["pl_name"], "host": pl["hostname"], "inputs": pl, **res}
    res["provenance"] = {
        "pipeline_version": __version__, "track_b_version": TRACK_B_VERSION, "git_commit": _git_commit(),
        "mission": lc and lc["mission"], "files": lc and lc["files"], "input_sha256": lc and lc["sha256"],
        "input_points": lc and int(len(lc["time"])), "exposure_days": lc and lc["exposure_days"],
        "run_utc": dt.datetime.now(dt.timezone.utc).isoformat(timespec="seconds"), "contributor": contributor,
    }
    OUT.mkdir(parents=True, exist_ok=True)
    path = OUT / f"{unit}.json"
    path.write_text(json.dumps(res, indent=1, default=float) + "\n")
    lim = res.get("best_limit_km2")
    print(f"{unit} {pl['pl_name']}: {res['status']}, flag={res.get('flag')}, "
          f"max snr={res.get('max_snr', float('nan')):.1f}, best 95% limit={lim if lim is None else f'{lim:.3g} km2'}")
    if res["status"] == "ok":
        inj, pf = res.get("injection") or {}, res["planet_fit"]
        print(f"  transits={res['n_transits']} timing={res['timing']} fit p={pf['p']:.4f} b={pf['b']:.2f} "
              f"a/R*={pf['a_r']:.1f} dt={pf['dt'] * 1440:.1f} min chi2r={pf['chi2r']:.2f}; injection "
              f"{inj.get('recovered_fraction', float('nan')):.2f} of s={inj.get('s_injected', float('nan')):.2g}")
    return res


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("unit", nargs="?")
    ap.add_argument("--contributor")
    ap.add_argument("--next", type=int)
    ap.add_argument("--is-current", help="exit 0 if this unit's result is from the current version")
    a = ap.parse_args()
    if a.is_current:
        raise SystemExit(0 if is_current(OUT / f"{a.is_current}.json") else 1)
    if a.next:
        from ..next_unit import claimed
        done = {p.stem for p in OUT.glob("B-*.json") if is_current(p)}
        free = [u for u in units() if u not in done]
        taken = claimed() if free else set()
        free = [u for u in free if u not in taken][: a.next]
        print("\n".join(free) if free else "ALL_DONE")
        return
    run(a.unit, a.contributor)


if __name__ == "__main__":
    main()
