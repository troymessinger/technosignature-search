"""Combine Track B unit results into results/clarke/summary.json and results/clarke/SUMMARY.md.

  python -m pipeline.track_b.summarize
"""
from __future__ import annotations

import collections
import csv
import json
import pathlib

ROOT = pathlib.Path(__file__).resolve().parents[2]
DIR = ROOT / "results" / "clarke"
UNITS = ROOT / "work_units" / "track_b_units.csv"


def main():
    rows, bad = [], []
    for p in sorted(DIR.glob("B-*.json")):
        try:
            rows.append(json.loads(p.read_text()))
        except ValueError as e:              # keep going; the unit will be re-run (run.is_current fails)
            bad.append(p.name)
            print(f"unreadable {p.name}: {e}")
    total = sum(1 for _ in csv.DictReader(UNITS.open())) if UNITS.exists() else None
    status = collections.Counter(r["status"] for r in rows)
    ok = [r for r in rows if r["status"] == "ok"]
    flagged = [r for r in ok if r["flag"] == "shoulder_candidate"]
    table = sorted(({"unit": r["unit"], "planet": r["planet"], "mission": r["provenance"]["mission"],
                     "n_transits": r["n_transits"], "max_snr": round(r["max_snr"], 2),
                     "best_limit_km2": float(f"{r['best_limit_km2']:.3g}"),
                     "limits_reliable": r.get("limits_reliable"),
                     "injection_recovered_fraction": (round(r["injection"]["recovered_fraction"], 2)
                                                      if r.get("injection") else None)} for r in ok),
                   key=lambda x: x["best_limit_km2"])
    summary = {"units_total": total, "units_done": len(rows), "unreadable": bad, "status": dict(status),
               "flagged": [x for x in table if x["unit"] in {r["unit"] for r in flagged}], "planets": table}
    (DIR / "summary.json").write_text(json.dumps(summary, indent=1) + "\n")
    md = ["# Track B: Clarke-belt shoulders (summary)", "",
          "Nothing here is a detection. A flag means a shoulder-shaped signal worth checking; rings, moons,",
          "spots, limb darkening and detrending can all make one. See docs/clarke.md.", "",
          f"Units done: {len(rows)} of {total}. Status: " + ", ".join(f"{k} {v}" for k, v in sorted(status.items())),
          f"Flagged (s/sigma >= 5 with a sound planet fit): {len(flagged)}; "
          f"fits on a parameter bound (not flagged): {sum(1 for r in ok if r['flag'] == 'fit_at_bound')}",
          f"Limits passing the injection test: {sum(1 for x in table if x['limits_reliable'])} of {len(table)}", "",
          "Tightest limits that pass the injection test (95 % upper limit on the belt's total cross-section, best radius):", "",
          "| unit | planet | mission | transits | max s/sigma | limit (km^2) | injection recovered |",
          "|---|---|---|---|---|---|---|"]
    for x in [x for x in table if x["limits_reliable"]][:30]:
        md.append(f"| {x['unit']} | {x['planet']} | {x['mission']} | {x['n_transits']} | {x['max_snr']} | "
                  f"{x['best_limit_km2']:.3g} | {x['injection_recovered_fraction']} |")
    vp = ROOT / "results" / "vetting.json"
    vetting = json.loads(vp.read_text()) if vp.exists() else {}
    for x in summary["flagged"]:
        x["vetting"] = vetting.get(x["unit"], {}).get("status", "unvetted")
    (DIR / "summary.json").write_text(json.dumps(summary, indent=1) + "\n")
    if flagged:
        md += ["", "## Flagged for vetting", "", "Verdicts and reasons are in results/vetting.json, checks in results/clarke/vet/.",
               ""] + [f"- {r['unit']} {r['planet']}: s/sigma = {r['max_snr']:.1f} at {r['max_snr_r_planet_radii']:.1f} "
                      f"planet radii; vetting: {vetting.get(r['unit'], {}).get('status', 'unvetted')}" for r in flagged]
    (DIR / "SUMMARY.md").write_text("\n".join(md) + "\n")
    print(f"{len(rows)} units, {len(flagged)} flagged")


if __name__ == "__main__":
    main()
