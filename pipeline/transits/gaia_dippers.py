"""Cross-check Track C's Gaia DR4 dippers against Kepler and TESS light curves.

Gaia samples a star a few dozen times over years, so one bad scan can look like a dip.  Kepler and TESS
watch continuously.  For each unclassified dipper in results/catalogue/dippers.csv (nearest first), find
SPOC / TESS-SPOC / Kepler light curves within 8 arcsec and run the same shape analysis.

  python -m pipeline.transits.gaia_dippers --max 300

Writes results/transits/gaia_dippers.json: source_id_dr4 -> per-file results (label, flags, score).
A dipper with continuous coverage and no dips is not ruled out (dips can be rare), but it is down-weighted.
"""
from __future__ import annotations

import argparse
import csv
import json
import pathlib

from pipeline.transits import fetch, shapes

ROOT = pathlib.Path(__file__).resolve().parents[2]
OUT = ROOT / "results" / "transits" / "gaia_dippers.json"
KEEP = ("label", "flags", "anomaly_score", "n_points", "baseline_d", "sigma_ppm", "n_events", "aperiodic_max_depth")


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--max", type=int, default=300)
    ap.add_argument("--files-per-star", type=int, default=6)
    a = ap.parse_args(argv)
    rows = [r for r in csv.DictReader(open(ROOT / "results" / "catalogue" / "dippers.csv")) if not r["flags"]]
    rows.sort(key=lambda r: float(r["dist_pc"]))
    OUT.parent.mkdir(parents=True, exist_ok=True)
    done = json.loads(OUT.read_text()) if OUT.exists() else {}
    todo = [r for r in rows if done.get(r["source_id_dr4"], {}).get("v") != shapes.VERSION][: a.max]
    for i, r in enumerate(todo):
        sid = r["source_id_dr4"]
        try:
            files = fetch.lightcurves_near(float(r["ra"]), float(r["dec"]))
        except Exception as e:
            print(f"::warning::{sid}: MAST search failed: {e}")
            continue
        res = []
        for p in files[: a.files_per_star]:
            try:
                t, f, _, raw = fetch.read_url(p["url"])
                an = shapes.analyse(t, f, f_raw=raw)
                res.append({"file": p["file"], **{k: an[k] for k in KEEP if k in an}})
            except Exception as e:
                res.append({"file": p["file"], "label": "download_failed", "error": str(e)[:120]})
        done[sid] = {"v": shapes.VERSION, "dist_pc": float(r["dist_pc"]), "n_files": len(files), "results": res,
                     "best_score": max((x.get("anomaly_score", 0) for x in res), default=None)}
        if i % 25 == 0:
            OUT.write_text(json.dumps(done, indent=0) + "\n")
            print(i, sid, len(files))
    OUT.write_text(json.dumps(done, indent=0) + "\n")
    covered = [v for v in done.values() if v["n_files"]]
    print(f"{len(done)} dippers checked, {len(covered)} with Kepler/TESS light curves, "
          f"{sum(1 for v in covered if (v['best_score'] or 0) > 0)} with flagged dips")


if __name__ == "__main__":
    main()
