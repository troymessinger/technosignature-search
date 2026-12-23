"""Process one transit-anomaly unit and write results/transits/<unit>.json.

  python -m pipeline.transits.run K-0012 --contributor <you>
  python -m pipeline.transits.run T014-0003 --max-targets 10     # quick smoke test
  python -m pipeline.transits.run K-0012 --dry-run                # print the targets only

For each star: download, analyse (shapes.analyse), then find "common-mode" dips that many stars of the
unit share at the same time (spacecraft systematics) and analyse affected stars again without them.
Only flagged stars keep their event lists, so the file stays small.
"""
from __future__ import annotations

import argparse
import datetime as dt
import json
import pathlib
import subprocess
import time
from concurrent.futures import ThreadPoolExecutor

import numpy as np

from pipeline import __version__
from pipeline.transits import fetch, shapes, units

ROOT = pathlib.Path(__file__).resolve().parents[2]
OUT = ROOT / "results" / "transits"
KEEP = ("label", "flags", "anomaly_score", "n_points", "baseline_d", "sigma_ppm", "rms_long_ppm", "n_events",
        "n_events_near_gap", "n_events_pdc_only", "n_common_mode_events_removed", "n_other_periodic_groups", "n_aperiodic", "aperiodic_max_depth", "periodic",
        "n_quarters")


def _git_commit():
    try:
        return subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT, text=True).strip()
    except Exception:
        return "unknown"


def targets(row) -> list[tuple[int, object]]:
    lo, hi = int(row["first_id"]), int(row["last_id"])
    if row["mission"] == "Kepler":
        return [(k, k) for k in fetch.kepler_targets() if lo <= k <= hi]
    return [(tic, url) for tic, url in fetch.tess_targets(int(row["sector"])) if lo <= tic <= hi]


def load_lc(mission, ref):
    if mission == "Kepler":
        t, f, e, raw, nq = fetch.kepler_lightcurve(ref)
        return t, f, raw, nq
    t, f, e, raw = fetch.tess_lightcurve(ref)
    return t, f, raw, 1


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("unit")
    ap.add_argument("--max-targets", type=int)
    ap.add_argument("--workers", type=int, default=16)
    ap.add_argument("--contributor", default="anonymous")
    ap.add_argument("--dry-run", action="store_true")
    ap.add_argument("--out", help="write here instead of results/transits/<unit>.json")
    a = ap.parse_args(argv)

    row = next((r for r in units.load() if r["unit_id"] == a.unit), None)
    if row is None:
        raise SystemExit(f"{a.unit} is not in {units.UNITS.relative_to(ROOT)}")
    tg = targets(row)
    if a.max_targets:
        tg = tg[: a.max_targets]
    if a.dry_run:
        print(row, len(tg), tg[:3])
        return
    known = fetch.known_kois() if row["mission"] == "Kepler" else fetch.known_tois()
    t_start = time.time()

    def work(item):
        tid, ref = item
        try:
            t, f, raw, nq = load_lc(row["mission"], ref)
            return tid, (t, f, raw), dict(shapes.analyse(t, f, f_raw=raw), n_quarters=nq)
        except Exception as e:
            return tid, None, {"label": "download_failed", "error": str(e)[:200]}

    with ThreadPoolExecutor(a.workers) as ex:
        done = list(ex.map(work, tg))
    again = [i for i, (_, _, r) in enumerate(done) if r["label"] == "download_failed"]
    if again:                                    # archives fail in bursts: try these once more, a few at a time
        with ThreadPoolExecutor(4) as ex:
            for i, res in zip(again, ex.map(work, [tg[i] for i in again])):
                done[i] = res
    bad = shapes.common_mode_times([r for _, _, r in done if "events" in r])
    stars = []
    for tid, lc, res in done:
        if bad and lc is not None and res.get("n_events"):
            res = dict(shapes.analyse(lc[0], lc[1], exclude_times=bad, f_raw=lc[2]), n_quarters=res.get("n_quarters"))
        s = {"id": tid, **{k: res[k] for k in KEEP if k in res}}
        if tid in known:
            s["known"] = known[tid]
        if res.get("flags"):
            s["events"] = res.get("events", [])
        if "error" in res:
            s["error"] = res["error"]
        stars.append(s)
    from collections import Counter
    labels = Counter(s["label"] for s in stars)
    flagged = sorted((s for s in stars if s.get("anomaly_score", 0) > 0), key=lambda s: -s["anomaly_score"])
    out = {
        "unit_id": a.unit, "track": "C-transits", "mission": row["mission"], "sector": row["sector"] or None,
        "id_type": "KIC" if row["mission"] == "Kepler" else "TIC",
        "n_targets": len(tg), "n_analysed": sum(1 for s in stars if s["label"] not in ("download_failed", "insufficient_data")),
        "labels": dict(labels), "common_mode_times": bad,
        "top": [{"id": s["id"], "score": s["anomaly_score"], "flags": s["flags"], "known": s.get("known")} for s in flagged[:10]],
        "stars": stars,
        "provenance": {"pipeline_version": __version__, "git_commit": _git_commit(),
                       "first_id": row["first_id"], "last_id": row["last_id"],
                       "shapes_version": shapes.VERSION,
                       "criteria": {"bin_days": shapes.BIN_DAYS, "thresh_sigma": shapes.THRESH, "min_snr": shapes.MIN_SNR,
                                    "windows_d": [shapes.SHORT_WINDOW, shapes.LONG_WINDOW]},
                       "run_seconds": round(time.time() - t_start),
                       "run_utc": dt.datetime.now(dt.timezone.utc).isoformat(timespec="seconds"),
                       "contributor": a.contributor},
    }
    path = pathlib.Path(a.out) if a.out else OUT / f"{a.unit}.json"
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(out, indent=1, default=lambda x: x.item() if isinstance(x, np.generic) else str(x)) + "\n")
    print(f"{a.unit}: {out['n_analysed']}/{len(tg)} analysed, labels {dict(labels)}, "
          f"{len(bad)} common-mode times, top {[(s['id'], s['score']) for s in out['top'][:3]]}")


if __name__ == "__main__":
    main()
