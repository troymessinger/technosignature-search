"""Combine all results/units/*.json into results/summary.json and results/SUMMARY.md.

Upper limit on the fraction of stars hosting a swarm: if N stars are sensitive to covering fraction f
(their 3-sigma limit is below f) and none of them hosts a surviving candidate, the 95 % upper limit on
the hosting fraction is about 3 / N (Poisson, zero events).  Surviving candidates are those whose
vetting status in results/vetting.json is not 'rejected'.
"""
from __future__ import annotations

import json
import pathlib

import numpy as np

ROOT = pathlib.Path(__file__).resolve().parents[1]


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
        "note": "Upper limits assume no unrejected swarm-like candidate; they are invalid while any remain unvetted.",
    }
    (ROOT / "results" / "summary.json").write_text(json.dumps(summary, indent=1) + "\n")

    lines = ["# Results summary", "",
             f"Sky units done: **{len(res)} / 768**. Stars analysed: **{n_stars:,}**.", "",
             f"Candidates with a >= 5 sigma mid-infrared excess: {len(cands)} "
             f"({len(surviving)} not yet rejected; {len(swarmlike)} of those fit the swarm template better than dust).", "",
             "None of these is a detection. Most infrared excesses are background galaxies, dust or bad photometry; "
             "see docs/cautions.md.", ""]
    if ok:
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
    (ROOT / "results" / "SUMMARY.md").write_text("\n".join(lines) + "\n")
    print(json.dumps({k: summary[k] for k in ("units_done", "stars_analysed", "candidates_total")}))


if __name__ == "__main__":
    main()
