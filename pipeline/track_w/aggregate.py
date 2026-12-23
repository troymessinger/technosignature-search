"""Combine Track W units, ZTF shards, literature checks and vetting into summary.json, SUMMARY.md and
candidates.csv under results/track_w/.

  python -m pipeline.track_w.aggregate
"""
from __future__ import annotations

import collections
import csv
import json
import pathlib

from pipeline.track_d.limits import poisson_upper_95
from pipeline.track_w import analysis, units

ROOT = pathlib.Path(__file__).resolve().parents[2]
D = ROOT / "results" / "track_w"


def _load(path, default):
    return json.loads(path.read_text()) if path.exists() else default


def status(s, known, vetting):
    v = vetting.get(s["gaia_id"])
    if v:
        return v["status"], v.get("reason", "")
    k = known.get(s["gaia_id"], {}).get("verdict", [])
    if "known_ir_excess" in k:
        return "explained", "excess already published (" + ", ".join(
            c for c, x in known[s["gaia_id"]]["catalogues"].items() if x.get("n")) + ")"
    if "known_binary" in k:
        return "explained", f"SIMBAD: binary/companion ({known[s['gaia_id']].get('simbad_main_id')})"
    return "unvetted", ""


def main():
    us = [json.loads(p.read_text()) for p in sorted((D / "units").glob("W-*.json"))]
    from pipeline.track_w.known import verdict
    known = {k: dict(v, **verdict(v)) for k, v in _load(D / "known.json", {}).items()}
    vetting = _load(D / "vetting.json", {})
    counts, flags, classes = collections.Counter(), collections.Counter(), collections.Counter()
    sens = {T: collections.Counter() for T in us[0]["sensitivity"]} if us else {}
    area, sources = 0.0, []
    control, observed = collections.Counter(), collections.Counter()
    for u in us:
        area += u["area_deg2"]
        counts.update(u["counts"])
        flags.update(u["flag_counts"])
        classes.update(u["class_counts"])
        control.update(u.get("control", {}).get("excess_not_rejected_by_class", {}))
        observed.update(s["class"] for s in u["sources"] if s["tier"] != "rejected")
        for T, c in u["sensitivity"].items():
            sens[T].update(c)
        for s in u["sources"]:
            st, why = status(s, known, vetting)
            sources.append(dict(s, unit_id=u["unit_id"], status=st, status_reason=why,
                                known=known.get(s["gaia_id"], {}).get("verdict", [])))
    live = [s for s in sources if s["tier"] != "rejected" and s["status"] not in ("rejected", "explained")]
    by_class = collections.Counter(s["class"] for s in live)
    k_waste = by_class.get("waste_heat_compatible", 0)
    limits = []
    for T, c in sens.items():
        for lvl, n in sorted(c.items()):
            limits.append({"T_K": int(T[:-1]), "covering_fraction": lvl, "N_wd_sensitive": n,
                           "k_unexplained": k_waste if int(T[:-1]) < 700 else by_class.get("warm_dust_like", 0),
                           "frac_95_upper": float(f"{min(1.0, poisson_upper_95(k_waste if int(T[:-1]) < 700 else by_class.get('warm_dust_like', 0)) / n):.2g}") if n else None})
    ztf = [_load(p, {}) for p in sorted((D / "ztf").glob("shard-*.json"))]
    ztf_flagged = []
    for z in ztf:
        for f in z.get("flagged", []):
            st, why = status(f, known, vetting)
            ztf_flagged.append(dict(f, status=st, status_reason=why, known=known.get(f["gaia_id"], {}).get("verdict", [])))
    zsum = {k: sum(z.get(k, 0) for z in ztf) for k in ("n_targets", "done", "no_data", "errors")}
    zsum["flagged"] = len(ztf_flagged)
    zsum["flagged_by_status"] = dict(collections.Counter(f["status"] for f in ztf_flagged))
    summary = {
        "units_done": len(us), "units_total": len(units.units()), "area_deg2": round(area, 1),
        "counts": dict(counts), "class_counts": dict(classes), "flag_counts": dict(flags.most_common()),
        "excess_not_rejected": sum(1 for s in sources if s["tier"] != "rejected"),
        "explained_by_literature": sum(1 for s in sources if s["status"] == "explained"),
        "unexplained_by_class": dict(by_class), "limits": limits, "ztf": zsum,
        "observed_vs_chance_by_class": {c: {"observed_not_rejected": observed.get(c, 0), "chance_control": control.get(c, 0)}
                                        for c in ("waste_heat_compatible", "warm_dust_like", "companion_like")},
        "notes": "Classes describe the excess spectrum only. Limits count every unexplained source in the matching "
                 "temperature range as possibly real. Nothing here is a detection (docs/cautions.md).",
    }
    D.mkdir(parents=True, exist_ok=True)
    (D / "summary.json").write_text(json.dumps(summary, indent=1) + "\n")
    cols = ["gaia_id", "wdj", "unit_id", "ra", "dec", "G", "dist_pc", "teff_K", "allwise", "excess_bands", "T_ex_K",
            "L_ex_over_L_wd", "class", "tier", "flags", "known", "status", "status_reason"]
    order = {"waste_heat_compatible": 0, "warm_dust_like": 1, "companion_like": 2, "unfit": 3}
    srt = sorted(sources, key=lambda s: (s["tier"] == "rejected", s["status"] != "unvetted", order[s["class"]], s["G"] or 99))
    with open(D / "candidates.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(cols)
        for s in srt:
            w.writerow([s["gaia_id"], s["wdj"], s["unit_id"], s["ra"], s["dec"], s["G"], s["dist_pc"], s["teff_K"],
                        s["allwise"], ";".join(s["excess_bands"]), s["excess_fit"]["T_K"], s["L_ex_over_L_wd"],
                        s["class"], s["tier"], ";".join(s["flags"]), ";".join(s["known"]), s["status"], s["status_reason"]])
    md = ["# Track W: white dwarfs\n",
          f"Units {len(us)}/{len(units.units())}, {area:.0f} deg². **Nothing here is a detection.** See docs/track_w.md.\n",
          "| stage | white dwarfs |", "|---|---|",
          f"| Gentile Fusillo+2021, P_WD ≥ 0.75 | {counts['white_dwarfs']} |",
          f"| matched to AllWISE (≤ 2″) | {counts['allwise_matched']} |",
          f"| infrared excess | {counts['excess']} |",
          f"| rejected (blend or WISE artefact) | {counts['rejected']} |",
          f"| not rejected | {summary['excess_not_rejected']} |",
          f"| already published / known binary | {summary['explained_by_literature']} |\n",
          "## Unexplained excess sources by spectrum class\n", "| class | n |", "|---|---|"]
    md += [f"| {c} | {by_class.get(c, 0)} |" for c in order]
    md += ["\n## Observed against chance alignments\n",
           "The control repeats the AllWISE match 60″ north of every white dwarf, so each control 'excess' is an "
           "unrelated source. Where the two numbers are close, the class is dominated by chance alignments.\n",
           "| class | observed (not rejected) | chance control |", "|---|---|---|"]
    md += [f"| {c} | {v['observed_not_rejected']} | {v['chance_control']} |" for c, v in summary["observed_vs_chance_by_class"].items()]
    md += ["\n## 95 % upper limits on the fraction of white dwarfs with a structure\n",
           "A structure intercepting a fraction f of the white dwarf's light and re-radiating it all at T. "
           "Every unexplained source in the matching class counts as possibly real.\n",
           "| T (K) | f | WDs sensitive | unexplained | fraction < |", "|---|---|---|---|---|"]
    md += [f"| {r['T_K']} | {r['covering_fraction']} | {r['N_wd_sensitive']} | {r['k_unexplained']} | {r['frac_95_upper']} |" for r in limits]
    md += [f"\n## ZTF dips\n", f"{zsum['done']}/{zsum['n_targets']} light curves read, {zsum['no_data']} without data, "
           f"{zsum['errors']} errors, {zsum['flagged']} with repeated deep dips.\n",
           "| Gaia id | G | sample | flags | status | reason |", "|---|---|---|---|---|---|"]
    md += [f"| {f['gaia_id']} | {f['G']} | {f['sample']} | {';'.join(f['flags'])} | {f['status']} | {f['status_reason']} |" for f in ztf_flagged[:60]]
    md += ["\n## Unexplained waste-heat-compatible excesses (unvetted)\n",
           "| Gaia id | G | d (pc) | Teff | bands | T_ex | L_ex/L | flags |", "|---|---|---|---|---|---|---|---|"]
    md += [f"| {s['gaia_id']} | {s['G']} | {s['dist_pc']} | {s['teff_K']} | {','.join(s['excess_bands'])} | {s['excess_fit']['T_K']} | "
           f"{s['L_ex_over_L_wd']} | {';'.join(s['flags'])} |" for s in srt if s in live and s["class"] == "waste_heat_compatible"][:60]
    (D / "SUMMARY.md").write_text("\n".join(md) + "\n")
    print(json.dumps({k: summary[k] for k in ("units_done", "counts", "unexplained_by_class", "ztf")}))


if __name__ == "__main__":
    main()
