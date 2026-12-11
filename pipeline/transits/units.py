"""Build work_units/transit_units.csv: Kepler and TESS targets split into units of UNIT_SIZE stars.

  python -m pipeline.transits.units                 # all Kepler targets + TESS sectors 1..last available
  python -m pipeline.transits.units --sectors 1-10  # only some TESS sectors

Unit ids: K-0000 ... (Kepler, sorted KIC ids) and T014-0003 (TESS sector 14, chunk 3, sorted TIC ids).
Each row stores the first and last target id, so a unit is reproducible even if MAST adds targets later.
Needs network access to MAST and the NASA Exoplanet Archive (run it in GitHub Actions).
"""
from __future__ import annotations

import argparse
import csv
import pathlib

from pipeline.transits import fetch

ROOT = pathlib.Path(__file__).resolve().parents[2]
UNITS = ROOT / "work_units" / "transit_units.csv"
UNIT_SIZE = 250
COLS = ["unit_id", "mission", "sector", "first_id", "last_id", "n_targets"]


def chunks(ids, size=UNIT_SIZE):
    for c in range(0, len(ids), size):
        yield c // size, ids[c:c + size]


def load() -> list[dict]:
    with open(UNITS) as f:
        return list(csv.DictReader(f))


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--sectors", default="1-120")
    ap.add_argument("--no-kepler", action="store_true")
    a = ap.parse_args(argv)
    lo, hi = (int(x) for x in a.sectors.split("-"))
    rows = []
    if not a.no_kepler:
        ids = fetch.kepler_targets()
        print(f"Kepler: {len(ids)} targets")
        rows += [{"unit_id": f"K-{c:04d}", "mission": "Kepler", "sector": "", "first_id": ch[0], "last_id": ch[-1],
                  "n_targets": len(ch)} for c, ch in chunks(ids)]
    misses = 0
    for s in range(lo, hi + 1):
        ids = [tic for tic, _ in fetch.tess_targets(s)]
        if not ids:
            misses += 1
            if misses >= 3:
                break
            continue
        misses = 0
        print(f"TESS sector {s}: {len(ids)} targets")
        rows += [{"unit_id": f"T{s:03d}-{c:04d}", "mission": "TESS", "sector": s, "first_id": ch[0],
                  "last_id": ch[-1], "n_targets": len(ch)} for c, ch in chunks(ids)]
    if UNITS.exists():  # keep units that were defined before (their target ranges must not change)
        old = {r["unit_id"]: r for r in load()}
        rows = list({**{r["unit_id"]: r for r in rows}, **old}.values())
    rows.sort(key=lambda r: (r["mission"] != "Kepler", r["unit_id"]))
    with open(UNITS, "w", newline="") as f:
        w = csv.DictWriter(f, COLS)
        w.writeheader()
        w.writerows(rows)
    print(f"wrote {len(rows)} units to {UNITS.relative_to(ROOT)}")


if __name__ == "__main__":
    main()
