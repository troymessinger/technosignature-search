"""Summarise Track R units into results/radio/summary.json and results/radio/SUMMARY.md; list free units.

  python -m pipeline.track_r.summary            # write the summaries
  python -m pipeline.track_r.summary --next 12  # print the next 12 unprocessed unit ids
"""
from __future__ import annotations

import argparse
import json
import pathlib

ROOT = pathlib.Path(__file__).resolve().parents[2]
RES = ROOT / "results" / "radio"
UNITS = ROOT / "work_units" / "track_r_units.json"


def all_units():
    return json.loads(UNITS.read_text())["units"] if UNITS.exists() else []


def done():
    return {p.stem: json.loads(p.read_text()) for p in sorted(RES.glob("R-[0-9]*.json"))}


def next_units(n):
    d = done()
    return [u["unit"] for u in all_units() if u["unit"] not in d][:n]


def summarise():
    d = done()
    units = all_units()
    tot = {"units_total": len(units), "units_done": len(d), "coarse_channels": 0, "hits": 0, "events": 0,
           "events_continuous": 0, "events_partial": 0, "events_intermittent": 0, "bytes_read": 0}
    top = []
    for u, r in d.items():
        for k in ("coarse_channels", "hits", "events", "events_continuous", "events_partial", "events_intermittent"):
            tot[k] += r["counts"].get(k, 0)
        tot["bytes_read"] += r["provenance"].get("bytes_read", 0)
        for e in r["events"]:
            top.append({"unit": u, "target": r["target"], **{k: e[k] for k in
                        ("class", "f_mhz", "drift_hz_s", "max_on_snr", "max_on_top2", "off_max_snr", "duty",
                         "anomaly")}})
    rank = {"continuous": 0, "partial": 1, "intermittent": 2}
    top.sort(key=lambda e: (rank[e["class"]], -e["anomaly"]))
    out = {"totals": tot, "top_events": top[:50]}
    RES.mkdir(parents=True, exist_ok=True)
    (RES / "summary.json").write_text(json.dumps(out, indent=1) + "\n")
    lines = ["# Track R (radio) summary", "",
             "Narrowband search of Breakthrough Listen Green Bank cadences. **No event here is a detection**: "
             "almost all are interference; see docs/track-r.md and docs/cautions.md.", "",
             "| | |", "|---|---|"] + [f"| {k} | {v} |" for k, v in tot.items()] + [
             "", "## Events to review (cadence-consistent first, then by anomaly score)", "",
             "| unit | target | class | MHz | drift Hz/s | ON SNR | OFF max | duty | anomaly |",
             "|---|---|---|---|---|---|---|---|---|"]
    for e in top[:30]:
        lines.append(f"| {e['unit']} | {e['target']} | {e['class']} | {e['f_mhz']:.6f} | {e['drift_hz_s']} | "
                     f"{e['max_on_snr']} | {e['off_max_snr']} | {e['duty']} | {e['anomaly']} |")
    (RES / "SUMMARY.md").write_text("\n".join(lines) + "\n")
    return out


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--next", type=int)
    a = ap.parse_args(argv)
    if a.next:
        print(" ".join(next_units(a.next)))
    else:
        print(json.dumps(summarise()["totals"]))


if __name__ == "__main__":
    main()
