"""Process one Track V unit and write results/track_v/units/<unit>.json.

  python -m pipeline.track_v.run V-19876 --contributor github-actions
  python -m pipeline.track_v.run V-19876 --usno u.csv --gaia g.csv --ps1 p.csv   # offline re-analysis
"""
from __future__ import annotations

import argparse
import collections
import datetime as dt
import hashlib
import json
import pathlib

import pandas as pd

from pipeline import __version__
from pipeline.run_unit import _git_commit
from pipeline.track_v import VERSION, analysis, fetch, units

ROOT = pathlib.Path(__file__).resolve().parents[2]
OUT = ROOT / "results" / "track_v" / "units"


def write_unit(path, res):
    head = {k: v for k, v in res.items() if k != "sources"}
    body = ",\n".join(json.dumps(s, separators=(",", ":")) for s in res["sources"])
    txt = json.dumps(head, indent=1)[:-2] + ',\n "sources": [\n' + body + ("\n" if body else "") + " ]\n}\n"
    json.loads(txt)
    path.write_text(txt)


def _sha(df, key):
    return hashlib.sha256(df.sort_values(key).to_csv(index=False).encode()).hexdigest() if len(df) else ""


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("unit")
    ap.add_argument("--usno")
    ap.add_argument("--gaia")
    ap.add_argument("--ps1")
    ap.add_argument("--contributor", default="anonymous")
    a = ap.parse_args(argv)
    u = units.unit(a.unit)
    src = {}
    if a.usno:
        us = pd.read_csv(a.usno, dtype={"id": str, "flags": str})
        ga = pd.read_csv(a.gaia, dtype={"source_id": str})
        ps = pd.read_csv(a.ps1, dtype={"objid": str})
        src = {"offline": True}
    else:
        us, src["usno"] = fetch.usno(u)
        ga, src["gaia"] = fetch.gaia(u)
        ps, src["ps1"] = fetch.ps1(u)
    import math
    dec_c = (u["dec0"] + u["dec1"]) / 2
    ref_area = ((u["ra1"] - u["ra0"]) * math.cos(math.radians(dec_c)) + 2 * fetch.PAD_DEG) * (
        (u["dec1"] - u["dec0"]) + 2 * fetch.PAD_DEG)
    rows, counts = analysis.analyse(us, ga, ps, ref_area)
    flag_counts = collections.Counter(f for r in rows for f in r["flags"])
    ra_c, dec_c = (u["ra0"] + u["ra1"]) / 2, (u["dec0"] + u["dec1"]) / 2
    res = {
        "unit_id": a.unit, "track": "V", "track_version": VERSION, "box": u,
        "glat_centre": round(float(units.galactic(ra_c, dec_c)[1]), 2), "area_deg2": round(units.area_deg2(u), 3),
        "counts": counts, "flag_counts": dict(sorted(flag_counts.items())),
        "thresholds": {"R1_max": analysis.R1_MAX, "gaia_match_arcsec": analysis.MATCH_R, "ps1_match_arcsec": analysis.PS1_R,
                       "ps1_min_detections": fetch.PS1_MIN_DET, "loose_arcsec": analysis.LOOSE_R},
        "sources": rows,
        "provenance": {"pipeline_version": __version__, "git_commit": _git_commit(), "archives": src,
                       "input_sha256": {"usno": _sha(us, "id"), "gaia": _sha(ga, ["ra", "dec"]),
                                        "ps1": _sha(ps, ["ra", "dec"])},
                       "input_rows": {"usno": int(len(us)), "gaia": int(len(ga)), "ps1": int(len(ps))},
                       "run_utc": dt.datetime.now(dt.timezone.utc).isoformat(timespec="seconds"),
                       "contributor": a.contributor},
    }
    OUT.mkdir(parents=True, exist_ok=True)
    write_unit(OUT / f"{a.unit}.json", res)
    print(f"{a.unit}: {json.dumps(counts)} flags={dict(flag_counts)}")


if __name__ == "__main__":
    main()
