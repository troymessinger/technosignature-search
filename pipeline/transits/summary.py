"""Combine results/transits/*.json into results/transits_summary.json and results/catalogue/transit_anomalies.csv.

  python -m pipeline.transits.summary
  python -m pipeline.transits.summary --next 5     # print 5 units not yet processed (Kepler first)
"""
from __future__ import annotations

import argparse
import csv
import json
import pathlib
from collections import Counter

from pipeline.transits import known, shapes, units

ROOT = pathlib.Path(__file__).resolve().parents[2]
RES = ROOT / "results" / "transits"


def current(p) -> bool:
    return json.loads(p.read_text())["provenance"].get("shapes_version", 1) == shapes.VERSION


def done_units() -> set[str]:
    """Units with results from the current shape-analysis version (older ones are re-run)."""
    return {p.stem for p in RES.glob("[KT]*-*.json") if current(p)}


def free_units(n: int) -> list[str]:
    done = done_units()
    return [r["unit_id"] for r in units.load() if r["unit_id"] not in done][:n]


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--next", type=int)
    a = ap.parse_args(argv)
    if a.next:
        for u in free_units(a.next) or ["ALL_DONE"]:
            print(u)
        return
    labels, flagged, n_t, n_a = Counter(), [], 0, 0
    ebs, set_aside = known.load(), Counter()
    files = [p for p in sorted(RES.glob("[KT]*-*.json")) if current(p)]
    for p in files:
        d = json.loads(p.read_text())
        labels.update(d["labels"])
        n_t += d["n_targets"]
        n_a += d["n_analysed"]
        for s in d["stars"]:
            if s.get("anomaly_score", 0) > 0 and d["mission"] == "Kepler" and s["id"] in ebs:
                set_aside["known_eclipsing_binary"] += 1
                continue
            if s.get("anomaly_score", 0) > 0 and "FALSE POSITIVE" in (s.get("known") or "") and \
                    "odd_even_mismatch_eb_like" in s["flags"]:
                set_aside["koi_false_positive_eb_like"] += 1
                continue
            if s.get("anomaly_score", 0) > 0:
                per = s.get("periodic") or {}
                flagged.append([d["mission"], d["id_type"], s["id"], d["unit_id"], d.get("sector") or "",
                                s["anomaly_score"], ";".join(s["flags"]), s.get("known", ""), s["n_events"],
                                s.get("n_aperiodic", 0), s.get("aperiodic_max_depth", 0), per.get("period_d", ""),
                                per.get("depth_cv", ""), per.get("folded_asymmetry_chi2", ""), s.get("sigma_ppm", "")])
    flagged.sort(key=lambda r: -r[5])
    cat = ROOT / "results" / "catalogue"
    cat.mkdir(exist_ok=True)
    with open(cat / "transit_anomalies.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["mission", "id_type", "id", "unit_id", "sector", "anomaly_score", "flags", "known", "n_events",
                    "n_aperiodic", "aperiodic_max_depth", "period_d", "depth_cv", "folded_asymmetry_chi2", "sigma_ppm"])
        w.writerows(flagged)
    total_units = len(units.load()) if units.UNITS.exists() else None
    summ = {"units_done": len(files), "units_total": total_units, "targets": n_t, "analysed": n_a,
            "labels": dict(labels), "n_flagged": len(flagged), "set_aside": dict(set_aside),
            "known_eb_list_size": len(ebs),
            "flag_counts": dict(Counter(fl for r in flagged for fl in r[6].split(";") if fl)),
            "top20": [{"mission": r[0], "id": f"{r[1]} {r[2]}", "score": r[5], "flags": r[6], "known": r[7]}
                      for r in flagged[:20]],
            "note": "Ranked for follow-up only. None of these is a detection; see docs/transits.md."}
    (ROOT / "results" / "transits_summary.json").write_text(json.dumps(summ, indent=1) + "\n")
    print(json.dumps({k: summ[k] for k in ("units_done", "units_total", "analysed", "n_flagged", "set_aside", "flag_counts")}))


if __name__ == "__main__":
    main()
