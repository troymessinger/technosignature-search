"""Combine results/track_v/units/*.json into summary.json, SUMMARY.md and candidates.csv."""
from __future__ import annotations

import collections
import csv
import json
import pathlib

from pipeline.track_v import units as U

ROOT = pathlib.Path(__file__).resolve().parents[2]
V = ROOT / "results" / "track_v"
COLS = ["usno_id", "unit_id", "ra", "dec", "glat", "B1", "R1", "B2", "R2", "I2", "pmra", "pmdec",
        "gaia_nearest_arcsec", "ps1_nearest_arcsec", "bright_star_arcsec", "neighbours_60", "flags",
        "vetting_status", "vetting_reason"]


def main():
    units = [json.loads(p.read_text()) for p in sorted((V / "units").glob("V-*.json"))]
    vet_path = V / "vetting.json"
    vetting = json.loads(vet_path.read_text()) if vet_path.exists() else {}
    counts, flags = collections.Counter(), collections.Counter()
    area, cands = 0.0, []
    for u in units:
        area += u["area_deg2"]
        counts.update({k: v for k, v in u["counts"].items() if not k.startswith("chance")})
        flags.update(u["flag_counts"])
        for s in u["sources"]:
            if s["tier"] == "candidate":
                v = vetting.get(s["usno_id"], {"status": "unvetted"})
                cands.append(dict(s, unit_id=u["unit_id"], vetting_status=v["status"], vetting_reason=v.get("reason", "")))
    cands.sort(key=lambda s: s["R1"])
    open_ = [c for c in cands if c["vetting_status"] != "rejected"]
    summary = {
        "units_done": len(units), "units_total": len(U.units()), "area_deg2": round(area, 1),
        "counts": dict(counts), "flag_counts": dict(flags.most_common()),
        "candidates": len(cands), "candidates_not_rejected": len(open_),
        "candidates_per_deg2": round(len(cands) / area, 4) if area else None,
        "notes": "A candidate is a USNO-B1.0 source on both POSS-I plates with no Gaia DR3 or PS1 counterpart "
                 "and no automatic flag. Most will be catalogue or plate artefacts; each needs a look at the "
                 "DSS/SuperCOSMOS images. Nothing here is a detection.",
    }
    V.mkdir(parents=True, exist_ok=True)
    (V / "summary.json").write_text(json.dumps(summary, indent=1) + "\n")
    with open(V / "candidates.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=COLS, extrasaction="ignore")
        w.writeheader()
        for c in cands:
            w.writerow(dict(c, flags=";".join(c["flags"])))
    lines = ["# Track V: vanishing POSS-I sources", "",
             f"{len(units)} of {len(U.units())} units ({area:.0f} deg²). "
             f"{counts.get('selected', 0)} USNO-B sources on both POSS-I plates with R1 ≤ 19; "
             f"{counts.get('unmatched', 0)} have no Gaia DR3 or Pan-STARRS1 counterpart; "
             f"{len(cands)} carry no automatic flag ({len(open_)} not yet rejected by vetting).", "",
             "Nothing here is a detection; see docs/track_v.md and docs/cautions.md.", "",
             "| USNO-B1.0 | RA | Dec | B1 | R1 | vetting |", "|---|---|---|---|---|---|"]
    lines += [f"| {c['usno_id']} | {c['ra']:.5f} | {c['dec']:+.5f} | {c['B1']} | {c['R1']} | {c['vetting_status']} |"
              for c in open_[:50]]
    (V / "SUMMARY.md").write_text("\n".join(lines) + "\n")
    print(json.dumps(summary))


if __name__ == "__main__":
    main()
