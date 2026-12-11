"""Combine results/track_d/units/*.json into summary.json, SUMMARY.md and candidates.csv."""
from __future__ import annotations

import collections
import csv
import json
import pathlib

from pipeline.track_d import limits, query

ROOT = pathlib.Path(__file__).resolve().parents[2]
D = ROOT / "results" / "track_d"


def main():
    from pipeline.track_d.run import write_unit
    units = []
    for p in sorted((D / "units").glob("D-*.json")):
        u = json.loads(p.read_text())
        write_unit(p, u)  # normalise older indented files to the compact layout (content unchanged)
        units.append(u)
    vet_path = D / "vetting.json"
    vetting = json.loads(vet_path.read_text()) if vet_path.exists() else {}
    counts, flags = collections.Counter(), collections.Counter()
    sources = []
    area = 0.0
    for u in units:
        area += u["area_deg2"]
        counts.update(u["counts"])
        flags.update(u["flag_counts"])
        for s in u["sources"]:
            s = dict(s, unit_id=u["unit_id"], vetting=vetting.get(s["designation"], {"status": "unvetted"}))
            sources.append(s)
    sky_fraction = area / 41252.96
    unexplained = [s for s in sources if s["vetting"]["status"] != "rejected"]
    lim = limits.table(len(unexplained), sky_fraction)
    clean = sorted((s for s in unexplained if s["tier"] == "clean"), key=lambda s: s["W3"])
    # Surface density of clean sources against |b|: a Galactic population piles up towards the plane,
    # an extragalactic one (dusty galaxies, obscured AGN) is flat.  Bin areas from the unit boxes are not
    # aligned with b, so use the analytic all-sky fraction times the processed sky fraction.
    import math
    bins = [(0, 5), (5, 10), (10, 20), (20, 30), (30, 60), (60, 90)]
    dens = []
    for b0, b1 in bins:
        n = sum(1 for s in clean if b0 <= abs(s["glat"]) < b1)
        a = 41252.96 * (math.sin(math.radians(b1)) - math.sin(math.radians(b0))) * sky_fraction
        dens.append({"abs_b": f"{b0}-{b1}", "n_clean": n, "per_deg2": round(n / a, 4) if a else None})
    summary = {
        "units_done": len(units), "units_total": len(query.units()), "area_deg2": round(area, 1),
        "sky_fraction": round(sky_fraction, 4), "counts": dict(counts), "flag_counts": dict(flags.most_common()),
        "n_unexplained": len(unexplained), "n_clean": len(clean),
        "clean_density_vs_latitude": dens,
        "upper_limits": lim,
        "notes": "Upper limits treat every source not rejected by vetting as possibly real; star counts are "
                 "order-of-magnitude (see pipeline/track_d/limits.py). Nothing here is a detection.",
    }
    D.mkdir(parents=True, exist_ok=True)
    (D / "summary.json").write_text(json.dumps(summary, indent=1) + "\n")
    cols = ["designation", "unit_id", "ra", "dec", "glon", "glat", "W1", "W2", "W3", "W4", "ph_qual", "bb1_T_K",
            "bb1_chi2", "bb2_T1_K", "bb2_T2_K", "bb2_chi2", "pl_alpha", "pl_chi2", "gaia_nearest_arcsec",
            "n_cluster_10arcmin", "tier", "flags", "vetting_status", "vetting_reason"]
    with open(D / "candidates.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(cols)
        for s in sorted(sources, key=lambda s: (s["tier"] != "clean", s["W3"])):
            w.writerow([s["designation"], s["unit_id"], round(s["ra"], 6), round(s["dec"], 6), round(s["glon"], 4),
                        round(s["glat"], 4), s["W1"], s["W2"], s["W3"], s["W4"], s["ph_qual"], s["bb1"]["T_K"],
                        s["bb1"]["chi2"], s["bb2"]["T1_K"], s["bb2"]["T2_K"], s["bb2"]["chi2"], s["power_law"]["alpha"],
                        s["power_law"]["chi2"], s["gaia_nearest_arcsec"], s["n_cluster_10arcmin"], s["tier"],
                        ";".join(s["flags"]), s["vetting"]["status"], s["vetting"].get("reason", "")])
    md = [f"# Track D: fully covered Dyson spheres (no optical counterpart)\n",
          f"Units {len(units)}/{len(query.units())}, {area:.0f} deg² ({100 * sky_fraction:.1f} % of sky).\n",
          "**Nothing here is a detection.** See docs/track_d.md and docs/cautions.md.\n",
          "| stage | sources |", "|---|---|",
          f"| AllWISE colour pre-selection | {counts['preselected']} |",
          f"| rejected (optical/near-IR counterpart, or not a cool blackbody) | {counts['rejected']} |",
          f"| flagged (passes, but in a mimic-dominated regime) | {counts['flagged']} |",
          f"| clean (passes every automatic check) | {counts['clean']} |",
          f"| rejected by vetting | {len(sources) - len(unexplained)} |\n",
          "## Flag counts (a source can carry several)\n", "| flag | n |", "|---|---|"]
    md += [f"| {k} | {v} |" for k, v in flags.most_common()]
    md += ["\n## Clean sources per deg² against Galactic latitude\n",
           "Flat means extragalactic-dominated; a rise towards the plane would point to a Galactic population.\n",
           "| abs(b) | n | per deg² |", "|---|---|---|"] + [f"| {d['abs_b']} | {d['n_clean']} | {d['per_deg2']} |" for d in dens]
    md += ["\n## 95 % upper limits on the fraction of stars that are fully enclosed\n",
           f"Conservative: all {len(unexplained)} unexplained sources counted as possibly real. Star counts are order-of-magnitude.\n",
           "| class | L (L☉) | T (K) | reach (pc) | stars searched | f < |", "|---|---|---|---|---|---|"]
    md += [f"| {r['class']} | {r['L_lsun']} | {r['T_K']:.0f} | {r['reach_pc']} | {r['N_stars_searched']:.2g} | {r['f_enclosed_95_upper']} |"
           for r in lim]
    md += ["\n## Brightest clean sources (W3) — unvetted\n", "| designation | W3 | W4 | T_bb (K) | b (deg) | flags |", "|---|---|---|---|---|---|"]
    md += [f"| {s['designation']} | {s['W3']} | {s['W4']} | {s['bb1']['T_K']:.0f} | {s['glat']:.1f} | {';'.join(s['flags'])} |"
           for s in clean[:30]]
    (D / "SUMMARY.md").write_text("\n".join(md) + "\n")
    print(f"Track D: {len(units)} units, {counts['preselected']} preselected, {counts['clean']} clean, {len(unexplained)} unexplained")


if __name__ == "__main__":
    main()
