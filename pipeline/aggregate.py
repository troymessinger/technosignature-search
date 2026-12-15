"""Combine all results/units/*.json into results/summary.json and results/SUMMARY.md.

Upper limit on the fraction of stars hosting a swarm: if N stars are sensitive to covering fraction f
(their 3-sigma limit is below f) and none of them hosts a surviving candidate, the 95 % upper limit on
the hosting fraction is about 3 / N (Poisson, zero events).  Surviving candidates are those whose
vetting status in results/vetting.json is not 'rejected'.  That 3 / N table is kept for reference but is not a
valid limit while candidates remain; summary.json "limits_vetted" (pipeline/track_a/limits.py) is the valid one.
"""
from __future__ import annotations

import json
import pathlib

import numpy as np

from pipeline.track_a import limits as track_a_limits

ROOT = pathlib.Path(__file__).resolve().parents[1]


def write_catalogues(cands, under, dips=()):
    """Flat CSV catalogues for reuse by anyone (CC BY 4.0)."""
    import csv
    d = ROOT / "results" / "catalogue"
    d.mkdir(exist_ok=True)
    cols = ["source_id", "unit_id", "ra", "dec", "dist_pc", "bp_rp", "teff_K", "chi_W3", "chi_W4",
            "dust_T_K", "dust_Lir_over_L", "dust_chi2", "swarm_f", "swarm_T_rad_K", "swarm_T_arr_K", "swarm_chi2",
            "prefers_swarm_template", "optical_dM", "flags", "vetting_status", "vetting_reason"]
    with open(d / "ir_excess.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(cols)
        for c in sorted(cands, key=lambda c: c["source_id"]):
            w.writerow([c["source_id"], c["unit_id"], round(c["ra"], 6), round(c["dec"], 6), round(c["dist_pc"], 2),
                        round(c["bp_rp"], 4), round(c["teff_K"]), round(c["chi_W3"], 2), round(c["chi_W4"], 2),
                        round(c["dust_fit"]["T_dust_K"]), f"{c['dust_fit']['L_ir_over_L']:.3g}", round(c["dust_fit"]["chi2"], 2),
                        f"{c['swarm_fit']['f']:.3g}", c["swarm_fit"]["T_rad_K"], c["swarm_fit"]["T_arr_K"],
                        round(c["swarm_fit"]["chi2"], 2), c["prefers_swarm_template"], c.get("optical_dM"),
                        ";".join(c["flags"]), c["vetting"]["status"], c["vetting"].get("reason", "")])
    ucols = ["source_id", "unit_id", "bp_rp", "M_G", "dM", "dM_sig", "f_opt"]
    with open(d / "underluminous.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(ucols)
        for u in sorted(under, key=lambda u: u["source_id"]):
            w.writerow([u[k] for k in ucols])
    dcols = ["source_id_dr4", "unit_id", "ra", "dec", "dist_pc", "G", "bp_rp", "n_epochs", "skew",
             "trimmed_range_mag", "scatter_over_err", "flags"]
    with open(d / "dippers.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(dcols)
        for x in sorted(dips, key=lambda x: -x["skew"]):
            w.writerow([";".join(x[k]) if k == "flags" else x[k] for k in dcols])


def main():
    units = sorted((ROOT / "results" / "units").glob("A-*.json"))
    vetting_path = ROOT / "results" / "vetting.json"
    vetting = json.loads(vetting_path.read_text()) if vetting_path.exists() else {}
    if not units:
        print("no unit results yet")
        return
    res = [json.loads(p.read_text()) for p in units]
    ok = [r for r in res if r["status"] == "ok"]
    f_bins = ok[0]["f_bins"] if ok else []
    T_rad = ok[0]["T_rad_grid_K"] if ok else []
    sens = np.sum([r["limits"]["n_sensitive_by_Trad_and_f"] for r in ok], axis=0) if ok else np.zeros((0, 0))
    cands = [dict(c, unit_id=r["unit_id"], vetting=vetting.get(str(c["source_id"]), {"status": "unvetted"}))
             for r in res for c in r.get("candidates", [])]
    surviving = [c for c in cands if c["vetting"]["status"] != "rejected"]
    swarmlike = [c for c in surviving if c["prefers_swarm_template"]]
    limits = (3.0 / np.maximum(sens, 1)).tolist() if ok else []
    n_stars = int(sum(r["limits"]["n_stars"] for r in ok))
    summary = {
        "units_done": len(res), "units_total": 768, "stars_analysed": n_stars,
        "candidates_total": len(cands), "candidates_unrejected": len(surviving),
        "candidates_unrejected_preferring_swarm": len(swarmlike),
        "f_bins": f_bins, "T_rad_grid_K": T_rad, "n_sensitive_by_Trad_and_f": sens.tolist(),
        "hosting_fraction_95pct_upper_limit_by_Trad_and_f": limits,
        "note": "hosting_fraction_95pct_upper_limit_by_Trad_and_f assumes no unrejected candidate and is not valid; "
                "use limits_vetted, which counts every unrejected candidate as a possible host.",
    }
    checks = track_a_limits.load_checks()
    if checks:
        summary["limits_vetted"] = track_a_limits.compute(res, checks, vetting)
    (ROOT / "results" / "summary.json").write_text(json.dumps(summary, indent=1) + "\n")

    lines = ["# Results summary", "",
             f"Sky units done: **{len(res)} / 768**. Stars analysed: **{n_stars:,}**.", "",
             f"Candidates with a >= 5 sigma mid-infrared excess: {len(cands)} "
             f"({len(surviving)} not yet rejected; {len(swarmlike)} of those fit the swarm template better than dust).", "",
             "None of these is a detection. Most infrared excesses are background galaxies, dust or bad photometry; "
             "see docs/cautions.md.", ""]
    lv = summary.get("limits_vetted")
    if lv:
        lines += ["## 95 % upper limit on the fraction of nearby stars hosting a swarm (vetted)", "",
                  f"Every candidate not rejected by the automated vetting ({lv['candidates'] - lv['candidates_rejected_auto']}"
                  f" of {lv['candidates']}, {lv['candidates_pending']} still pending) counts as a possible host. "
                  f"Sensitivity uses injection recovery (T_arr = {lv['T_arr_K']:g} K) and the fraction of "
                  f"{lv['controls_checked']} random control stars passing the same vetting "
                  f"({lv['control_pass_fraction']:.0%}; 95 % lower bound {lv['control_pass_fraction_95pct_lower']:.0%} used). "
                  "See pipeline/track_a/limits.py.", "",
                  "| T_rad (K) | " + " | ".join(f"f>={f:g}" for f in lv["f"]) + " |",
                  "|---|" + "---|" * len(lv["f"])]
        for i, T in enumerate(lv["T_rad_grid_K"]):
            row = lv["hosting_fraction_95pct_upper_limit_by_Trad_and_f"][i]
            lines.append(f"| {T:.0f} | " + " | ".join(
                f"{v:.2g} (k={lv['k_possible_hosts_by_Trad_and_f'][i][j]})" if v is not None and v < 1 else "none"
                for j, v in enumerate(row)) + " |")
        lines.append("")
    if ok and not lv:
        lines += ["## 95 % upper limit on the fraction of nearby stars hosting a swarm", "",
                  "Rows: radiator temperature. Columns: swarm covering fraction at least f. "
                  "Valid only once every candidate is vetted.", "",
                  "| T_rad (K) | " + " | ".join(f"f>={f:g}" for f in f_bins) + " |",
                  "|---|" + "---|" * len(f_bins)]
        for i, T in enumerate(T_rad):
            lines.append(f"| {T:.0f} | " + " | ".join(f"{v:.2g}" if sens[i][j] > 0 else "n/a"
                                                     for j, v in enumerate(limits[i])) + " |")
        lines.append("")
    if cands:
        lines += ["## Candidates", "", "| unit | Gaia DR3 source_id | dist (pc) | chi W3 | chi W4 | swarm f | "
                  "prefers swarm | flags | vetting |", "|---|---|---|---|---|---|---|---|---|"]
        for c in sorted(cands, key=lambda c: -max(c["chi_W3"], c["chi_W4"])):
            lines.append(f"| {c['unit_id']} | {c['source_id']} | {c['dist_pc']:.0f} | {c['chi_W3']:.1f} | "
                         f"{c['chi_W4']:.1f} | {c['swarm_fit']['f']:.2g} | {'yes' if c['prefers_swarm_template'] else 'no'} | "
                         f"{', '.join(c['flags']) or '-'} | {c['vetting']['status']} |")
    under = [dict(u, unit_id=r["unit_id"]) for r in res for u in (r.get("optical_deficit") or {}).get("underluminous", [])]
    lines += ["", "## Stars too faint for their colour", "",
              f"{len(under)} stars sit 0.75–3 mag below the main sequence at > 4 sigma "
              "(subdwarfs, unresolved white-dwarf pairs and bad parallaxes are the usual causes). "
              "See results/catalogue/underluminous.csv.", ""]
    dips = [dict(d, unit_id=r["unit_id"]) for p in sorted((ROOT / "results" / "dippers").glob("A-*.json"))
            for r in [json.loads(p.read_text())] for d in r["dippers"]]
    n_dip_units = len(list((ROOT / "results" / "dippers").glob("A-*.json")))
    if n_dip_units:
        unclassified = [d for d in dips if not d["flags"]]
        lines += ["## Irregular dimming (Gaia DR4)", "",
                  f"Sky units searched: {n_dip_units} / 768. Nearby stars with dip-like light-curve statistics: "
                  f"{len(dips)}, of which {len(unclassified)} are not already classified by Gaia "
                  "(eclipsing binary, rotation, RR Lyrae, microlensing, AGN). See results/catalogue/dippers.csv.", ""]
        summary["dimming"] = {"units_searched": n_dip_units, "dippers": len(dips), "unclassified": len(unclassified)}
        (ROOT / "results" / "summary.json").write_text(json.dumps(summary, indent=1) + "\n")
    write_catalogues(cands, under, dips)
    (ROOT / "results" / "SUMMARY.md").write_text("\n".join(lines) + "\n")
    print(json.dumps({k: summary[k] for k in ("units_done", "stars_analysed", "candidates_total")}))


if __name__ == "__main__":
    main()
