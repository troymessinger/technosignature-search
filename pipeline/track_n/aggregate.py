"""Score all Track N units together (twins need the whole sample) and write the summary files.

  python -m pipeline.track_n.aggregate            # fetches the natural look-alike catalogues once
  python -m pipeline.track_n.aggregate --offline  # use the cached catalogue file only

Writes results/track_n/{summary.json, SUMMARY.md, candidates.csv, scores.csv}.
"""
from __future__ import annotations

import argparse
import csv
import json
import pathlib

import numpy as np
import pandas as pd

from pipeline.track_n import VERSION, fetch, score, targets
from pipeline.track_n import lines as L

ROOT = pathlib.Path(__file__).resolve().parents[2]
N = ROOT / "results" / "track_n"
NATURAL_CACHE = ROOT / "work_units" / "track_n_natural.csv"
MATCH_ARCSEC = 10.0
CONTROLS = {"HD 101065 (Przybylski's star)": (174.4060, -46.7097)}


def natural_table(offline: bool) -> tuple[pd.DataFrame, dict]:
    if NATURAL_CACHE.exists():
        return pd.read_csv(NATURAL_CACHE), {"cache": str(NATURAL_CACHE.relative_to(ROOT))}
    if offline:
        return pd.DataFrame(columns=["kind", "ra", "dec"]), {"note": "not checked (offline, no cache)"}
    parts, prov = [], {}
    for kind, (cat, desc) in fetch.NATURAL_CATALOGUES.items():
        try:
            df, m = fetch.natural_catalogue(cat)
            parts.append(df.assign(kind=kind))
            prov[kind] = {"catalogue": f"VizieR {cat}", "description": desc, "rows": int(len(df)), "mirror": m}
        except Exception as e:  # noqa: BLE001
            prov[kind] = {"catalogue": f"VizieR {cat}", "error": str(e)[:300]}
    t = pd.concat(parts, ignore_index=True) if parts else pd.DataFrame(columns=["kind", "ra", "dec"])
    if parts and all("error" not in v for v in prov.values()):
        NATURAL_CACHE.parent.mkdir(parents=True, exist_ok=True)
        t[["kind", "ra", "dec"]].to_csv(NATURAL_CACHE, index=False, float_format="%.6f")
    return t, prov


def natural_flags(stars, nat: pd.DataFrame) -> list[set]:
    out = [set() for _ in stars]
    if not len(nat) or not stars:
        return out
    from scipy.spatial import cKDTree
    xyz = targets.unitvec(nat.ra.values, nat.dec.values)
    tree = cKDTree(xyz)
    s_xyz = targets.unitvec([s["ra"] for s in stars], [s["dec"] for s in stars])
    r = np.radians(MATCH_ARCSEC / 3600)
    kinds = nat.kind.values
    for i, hits in enumerate(tree.query_ball_point(s_xyz, r)):
        out[i] = {kinds[j] for j in hits}
    return out


def sep_arcsec(ra1, dec1, ra2, dec2):
    a, b = targets.unitvec([ra1], [dec1])[0], targets.unitvec([ra2], [dec2])[0]
    return float(np.degrees(np.arccos(np.clip(a @ b, -1, 1))) * 3600)


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--offline", action="store_true")
    a = ap.parse_args(argv)
    units = [json.loads(p.read_text()) for p in sorted((N / "units").glob("N-*.json"))]
    stars = [dict(s, unit_id=u["unit_id"]) for u in units for s in u["stars"]]
    n_err = sum("error" in s for s in stars)
    scored = score.score_all(stars)
    nat, nat_prov = natural_table(a.offline)
    nflags = natural_flags([s for s, _ in scored], nat)
    vet_path = N / "vetting.json"
    vetting = json.loads(vet_path.read_text()) if vet_path.exists() else {}
    rows, tiers, el_pass = [], {}, {el: 0 for el in L.CANDIDATE_ELEMENTS}
    limits = {el: [] for el in L.CANDIDATE_ELEMENTS}
    from pipeline.track_n.measure import INJECT_EW_MA
    inj = {el: [] for el in L.CANDIDATE_ELEMENTS}
    flag_counts = {}
    for (s, sc), nf in zip(scored, nflags):
        sc["flags"] += sorted(nf)
        t, passed = score.tier(sc)
        tiers[t] = tiers.get(t, 0) + 1
        for el in passed:
            el_pass[el] += 1
        for f in sc["flags"]:
            flag_counts[f] = flag_counts.get(f, 0) + 1
        for el in L.CANDIDATE_ELEMENTS:
            e = sc["elements"].get(el)
            if e and not (set(sc["flags"]) & score.BLOCK[el]):
                limits[el].append(e["ew5_mA_best"])
                if sc.get("injection", {}).get(el):
                    inj[el].append(sc["injection"][el])
        g = s.get("gaia") or {}
        sid = g.get("source_id") or s["dp_id"]
        v = vetting.get(sid, {"status": "unvetted"})
        rows.append({
            "id": sid, "unit_id": s["unit_id"], "target_name": s["target_name"], "ra": s["ra"], "dec": s["dec"],
            "dp_id": s["dp_id"], "snr": s["snr"], "bp_rp": g.get("bp_rp"), "abs_g": g.get("abs_g"),
            "teff": g.get("teff"), "logg": g.get("logg"), "rv_kms": s.get("rv_kms"),
            "ccf_fwhm_kms": s.get("ccf_fwhm_kms"), "fe_index": s.get("fe_index"),
            "n_peers": sc["n_peers"], "peer_dist": sc["peer_dist"], "control_odd_fraction": sc.get("control_odd_fraction"),
            **{f"{el}_z": sc["elements"].get(el, {}).get("z_mean") for el in list(L.TARGET) + list(L.TRACER)},
            **{f"{el}_hits": sc["elements"].get(el, {}).get("n_hit") for el in L.TARGET},
            "passed": ";".join(passed), "flags": ";".join(sc["flags"]), "tier": t,
            "vetting_status": v["status"], "vetting_reason": v.get("reason", ""),
        })
    controls = {}
    for name, (ra, dec) in CONTROLS.items():
        best = min(rows, key=lambda r: sep_arcsec(r["ra"], r["dec"], ra, dec), default=None)
        if best and sep_arcsec(best["ra"], best["dec"], ra, dec) < 30:
            sc = next(sc for s, sc in scored if s["dp_id"] == best["dp_id"])
            st = next(s for s, _ in scored if s["dp_id"] == best["dp_id"])
            controls[name] = {"row": best, "elements": sc["elements"], "lines": sc["lines"],
                              "injection": sc.get("injection"), "rv_kms": st.get("rv_kms"),
                              "rv_source": st.get("rv_source") or "ccf", "drs_rv_kms": st.get("drs_rv_kms")}
    N.mkdir(parents=True, exist_ok=True)
    cols = list(rows[0].keys()) if rows else ["id"]
    pd.DataFrame(rows, columns=cols).to_csv(N / "scores.csv", index=False, float_format="%.4g")
    cands = sorted([r for r in rows if r["tier"] != "none"], key=lambda r: (r["tier"] != "candidate", r["id"]))
    with open(N / "candidates.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols)
        w.writeheader()
        w.writerows(cands)
    lim = {el: {"stars": len(v), "ew5_mA_median": round(float(np.median(v)), 1) if v else None,
                "ew5_mA_p10": round(float(np.percentile(v, 10)), 1) if v else None,
                "ew5_mA_p90": round(float(np.percentile(v, 90)), 1) if v else None} for el, v in limits.items()}
    injection = {el: {"stars": len(v), **({f"recovered_{ew:g}mA": round(float(np.mean([x[j] for x in v])), 3)
                                             for j, ew in enumerate(INJECT_EW_MA)} if v else {})}
                 for el, v in inj.items()}
    open_c = [r for r in cands if r["tier"] == "candidate" and r["vetting_status"] != "rejected"]
    summary = {
        "track": "N", "track_version": VERSION, "units_done": len(units),
        "units_total": int(targets.table().unit_id.nunique()) if targets.CSV.exists() else None,
        "stars": len(stars), "stars_scored": len(scored), "spectrum_errors": n_err,
        "tiers": tiers, "element_passes": el_pass, "flag_counts": dict(sorted(flag_counts.items(), key=lambda x: -x[1])),
        "upper_limits_5sigma": lim, "injection_recovery": injection, "natural_catalogues": nat_prov,
        "controls": {k: {"elements": v["elements"], "flags": v["row"]["flags"], "tier": v["row"]["tier"],
                         "rv_kms": v["rv_kms"], "rv_source": v["rv_source"], "drs_rv_kms": v["drs_rv_kms"],
                         "injection": v["injection"], "gaia_source_id": v["row"]["id"]}
                     for k, v in controls.items()},
        "thresholds": {"k_peers": score.K_PEERS, "z_line": score.Z_LINE, "z_element": score.Z_ELEMENT,
                       "min_lines": score.MIN_LINES, "control_odd_max": score.CONTROL_ODD_MAX},
        "notes": "A candidate is a star whose spectrum is deeper than its spectral twins at >= 2 lines of Tc, Pm, Th "
                 "or U, with no natural explanation flagged. Most will be unrecognised blends, binaries or "
                 "peculiar stars. Nothing here is a detection.",
    }
    (N / "summary.json").write_text(json.dumps(summary, indent=1) + "\n")
    md = ["# Track N: odd elements in HARPS spectra", "",
          f"{len(units)} units, {len(scored)} stars scored ({n_err} spectra failed). Tiers: {json.dumps(tiers)}.", "",
          "Nothing here is a detection; see docs/track_n.md and docs/cautions.md.", "",
          "## 5-sigma equivalent-width limits (stars with no blocking flag)", "",
          "| element | stars | median mÅ | 10th pct | 90th pct |", "|---|---|---|---|---|"]
    md += [f"| {el} | {v['stars']} | {v['ew5_mA_median']} | {v['ew5_mA_p10']} | {v['ew5_mA_p90']} |" for el, v in lim.items()]
    md += ["", "## Injection-recovery (fake lines added to each real spectrum, same test, stars with no blocking flag)", "",
           "| element | stars | " + " | ".join(f"{ew:g} mÅ" for ew in INJECT_EW_MA) + " |",
           "|---|---|" + "---|" * len(INJECT_EW_MA)]
    md += [f"| {el} | {v['stars']} | " + " | ".join(f"{100 * v.get(f'recovered_{ew:g}mA', 0):.0f}%" for ew in INJECT_EW_MA) + " |"
           for el, v in injection.items()]
    md += ["", "## Candidates not rejected", "", "| id | target | passed | flags | vetting |", "|---|---|---|---|---|"]
    md += [f"| {r['id']} | {r['target_name']} | {r['passed']} | {r['flags']} | {r['vetting_status']} |" for r in open_c[:60]]
    md += ["", "## Controls", ""]
    for k, v in controls.items():
        md.append(f"- {k}: RV {v['rv_kms']} km/s ({v['rv_source']}), tier {v['row']['tier']}, flags {v['row']['flags'] or 'none'}, element mean z: "
                  + ", ".join(f"{el} {e['z_mean']}" for el, e in v["elements"].items()))
    (N / "SUMMARY.md").write_text("\n".join(md) + "\n")
    print(json.dumps({k: summary[k] for k in ("units_done", "stars_scored", "tiers", "element_passes")}))


if __name__ == "__main__":
    main()
