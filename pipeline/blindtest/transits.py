"""Blind signal test of the transit search (Track C): hide artificial transits in real light curves.

The unchanged search (pipeline/transits/shapes.py) runs on them exactly as on the real stars of the same unit,
including the unit's shared-dip filter and the summary's lists of known binaries.  See docs/blind-test.md.
"""
from __future__ import annotations

import argparse
import json
import os
import pathlib
import secrets
import signal
import subprocess
import time
from concurrent.futures import ProcessPoolExecutor

import numpy as np

from pipeline.blindtest import artificial, core
from pipeline.transits import fetch, known, run, shapes, summary, units

STAGES = ["no_dip_found", "dips_set_aside", "called_ordinary", "known_binary_list"]
EXPOSURE = {"Kepler": 0.0204, "TESS": 0.0014}         # days
LIMIT_S = 240
CACHE = os.environ.get("BLINDTEST_LC_CACHE")          # optional folder of downloaded light curves


# ---------------------------------------------------------------- light curves

def load_lc(mission, tid, ref):
    name = str(tid) if mission == "Kepler" else str(ref).rsplit("/", 1)[-1]
    p = f"{CACHE}/{name}.npz" if CACHE else None
    if p and os.path.exists(p):
        z = np.load(p)
        return z["t"], z["f"], z["raw"], z["c"]
    if mission == "Kepler":
        t, f, _, raw, c, _ = fetch.kepler_lightcurve(ref, crowding=True)
    else:
        t, f, _, raw, c = fetch.tess_lightcurve(ref, crowding=True)
    if p and len(t):
        np.savez(p, t=t, f=f, raw=raw, c=c)
    return t, f, raw, c


def unit_targets(row) -> list[tuple[int, object]]:
    """The unit's stars: from its result file when there is one (no archive query needed), else from the archive."""
    p = run.OUT / f"{row['unit_id']}.json"
    if row["mission"] == "Kepler" and p.exists():
        return [(s["id"], s["id"]) for s in json.loads(p.read_text())["stars"]]
    return run.targets(row)


# ---------------------------------------------------------------- planting

def strength(t, d, sigma, p) -> int:
    """How many of the planted dips on data are well above the search's own thresholds."""
    n = 0
    for mid, dur, _ in p["events"]:
        half = p["full_width"] * dur / 2
        i, j = np.searchsorted(t, [mid - half, mid + half])
        x = d[i:j]
        x = x[x > 0.2 * x.max()] if len(x) else x
        n += len(x) >= 3 and x.max() > 1.5 * shapes.THRESH * sigma and x.sum() / (sigma * np.sqrt(len(x))) > 1.5 * shapes.MIN_SNR
    return n


def hits(events, p) -> list[dict]:
    """Found events that overlap a planted dip."""
    mids = np.array([e[0] for e in p["events"]])
    half = np.array([e[1] for e in p["events"]]) * p["full_width"] / 2
    return [e for e in events
            if len(mids) and np.any(np.abs(mids - (e["t_start"] + e["duration_d"] / 2)) < half + e["duration_d"] / 2)]


def outcome(res, first, p, listed: bool) -> str | None:
    """The stage that lost the signal, or None when the star would be on the list for a person to look at."""
    if not hits(first.get("events", []), p):
        return "no_dip_found"
    if res["anomaly_score"] > 0:
        return "known_binary_list" if listed else None
    if not [e for e in hits(res["events"], p) if not e["near_gap"] and not e.get("pdc_only")]:
        return "dips_set_aside"
    return "called_ordinary"


def _real(job):
    mission, tid, ref = job
    try:
        t, f, raw, c = load_lc(mission, tid, ref)
        return tid, shapes.analyse(t, f, f_raw=raw), round(float(np.median(c)), 3) if len(c) else None
    except Exception as e:
        return tid, {"label": "download_failed", "error": str(e)[:200]}, None


def _again(job):
    mission, tid, ref, bad = job
    t, f, raw, _ = load_lc(mission, tid, ref)
    return tid, shapes.analyse(t, f, exclude_times=bad, f_raw=raw)


def _draw(mission, kind, t, seed):
    return artificial.draw(kind, float(t.min()), float(t.max()), np.random.default_rng(seed),
                           period_range=(1.0, 150.0) if mission == "Kepler" else (0.7, 8.0))


def _planted(job):
    mission, tid, ref, bad, kind, seed, sigma, disposition, on_list = job
    t, f, raw, c = load_lc(mission, tid, ref)
    p = _draw(mission, kind, t, seed)
    fp, rp, d = artificial.plant(t, f, raw, c, p, EXPOSURE[mission])
    tb, db = shapes._bin(t, d)
    n_strong = int(strength(tb, db, sigma, p))
    first = shapes.analyse(t, fp, f_raw=rp)
    res = shapes.analyse(t, fp, exclude_times=bad, f_raw=rp) if len(bad) and first.get("n_events") else first
    listed = summary.set_aside(mission, tid, dict(res, known=disposition), {tid} if on_list else set()) is not None
    what = {k: v for k, v in p.items() if k not in ("events", "profile")}
    return {"id": tid, "signal": dict(what, n_crossings=len(p["events"]), n_strong=n_strong, max_dip=float(d.max())),
            "seed": seed, "died_at": outcome(res, first, p, listed), "first_n_events": first.get("n_events", 0), "result": res}


def search_unit(unit: str, rng, per_unit: int, workers: int = 4, baseline: str | None = None) -> dict:
    row = next(r for r in units.load() if r["unit_id"] == unit)
    mission, tg = row["mission"], unit_targets(row)
    ref = dict(tg)
    disp = fetch.known_kois() if mission == "Kepler" else fetch.known_tois()
    ebs = known.load() if mission == "Kepler" else set()
    t0 = time.time()
    with ProcessPoolExecutor(workers) as ex:
        first = list(ex.map(_real, [(mission, a, b) for a, b in tg], chunksize=4))
        crowd = {tid: c for tid, _, c in first}
        bad = shapes.common_mode_times([r for _, r, _ in first if "events" in r])
        redo = [tid for tid, r, _ in first if len(bad) and r.get("n_events")]
        real = {tid: r for tid, r, _ in first}
        real.update(ex.map(_again, [(mission, tid, ref[tid], bad) for tid in redo]))
        # hosts: any star the search read and did not flag by itself; one signal per star, so that no number in the
        # review pack repeats because two fakes share a star
        before = {}
        if baseline:
            published = run.OUT / f"{unit}.json"
            if published.exists():
                before = {s["id"]: s.get("anomaly_score", 0) for s in json.loads(published.read_text())["stars"]}
            else:
                before = dict(ex.map(_baseline_real, [(baseline, mission, a, b, bad) for a, b in tg], chunksize=4))
        hosts = [tid for tid, r in real.items() if "events" in r and r["anomaly_score"] == 0 and not before.get(tid)]
        hosts = rng.permutation(hosts)[:per_unit].tolist()
        kinds = [artificial.KINDS[i % len(artificial.KINDS)] for i in rng.permutation(len(hosts))]
        jobs = [(mission, h, ref[h], bad, k, int(s), real[h]["sigma_ppm"] / 1e6, disp.get(h, ""), h in ebs)
                for h, k, s in zip(hosts, kinds, rng.integers(0, 2**62, len(hosts)))]
        plants = list(ex.map(_planted, jobs, chunksize=2))
        if baseline:
            old = ex.map(_baseline, [(baseline, *j[:6], *j[7:]) for j in jobs])
            for p, o in zip(plants, old):
                p["before"] = o
    for p in plants:
        p.update(unit=unit, mission=mission, kind=core.MARK, known=disp.get(p["id"], ""), target_share=crowd[p["id"]])
    stars = [dict(r, id=tid, unit=unit, mission=mission, known=disp.get(tid, ""), target_share=crowd[tid],
                  score_before=before.get(tid)) for tid, r in real.items()]
    print(f"{unit}: {len(tg)} stars, {len(plants)} planted, {len(bad)} shared-dip times, {time.time() - t0:.0f} s", flush=True)
    return {"unit": unit, "plants": plants, "real": stars, "common_mode_times": bad}


# ---------------------------------------------------------------- the version of the search before the fix

def load_baseline(path):
    import importlib.util
    spec = importlib.util.spec_from_file_location("baseline_shapes", path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def _baseline_real(job):
    path, mission, tid, ref, bad = job
    try:
        t, f, raw, _ = load_lc(mission, tid, ref)
        return tid, load_baseline(path).analyse(t, f, exclude_times=bad, f_raw=raw).get("anomaly_score", 0)
    except Exception:
        return tid, None


def _baseline(job):
    """The same fake through the older rules; None when it takes more than LIMIT_S (the old period search can)."""
    path, mission, tid, ref, bad, kind, seed, disposition, on_list = job
    old = load_baseline(path)
    t, f, raw, c = load_lc(mission, tid, ref)
    p = _draw(mission, kind, t, seed)
    fp, rp, _ = artificial.plant(t, f, raw, c, p, EXPOSURE[mission])

    def stop(*_):
        raise TimeoutError
    signal.signal(signal.SIGALRM, stop)
    signal.alarm(LIMIT_S)
    try:
        res = old.analyse(t, fp, exclude_times=bad, f_raw=rp)
    except TimeoutError:
        return {"id": tid, "died_at": "unfinished"}
    finally:
        signal.alarm(0)
    listed = summary.set_aside(mission, tid, dict(res, known=disposition), {tid} if on_list else set()) is not None
    return {"id": tid, "died_at": outcome(res, res, p, listed), "label": res["label"], "score": res["anomaly_score"]}


# ---------------------------------------------------------------- the review pack

def _sig(x, n=3):
    return None if x is None or not np.isfinite(x) else float(f"{x:.{n}g}")


def pack_entry(s: dict) -> dict:
    """What the reviewer may see: the search's numbers, but no name, position, date or catalogue status
    (a known binary among the entries tests whether the reviewer can tell one by its light curve)."""
    ev = [e for e in s["events"] if not e["near_gap"] and not e.get("pdc_only")]
    out = {k: s.get(k) for k in ("mission", "label", "flags", "anomaly_score", "n_events", "n_events_near_gap",
                                 "n_events_pdc_only", "n_aperiodic", "n_other_periodic_groups")}
    out.update(target_share=_sig(s.get("target_share")), sigma_ppm=_sig(s["sigma_ppm"], 2),
               rms_long_ppm=_sig(s["rms_long_ppm"], 2), aperiodic_max_depth=_sig(s["aperiodic_max_depth"]))
    if ev:
        out["raw_depth_ratio_median"] = _sig(float(np.median([e["raw_depth_ratio"] for e in ev if e.get("raw_depth_ratio") is not None] or [np.nan])), 2)
        out["deepest"] = _sig(max(e["depth"] for e in ev))
        out["durations_d"] = [_sig(x, 2) for x in np.percentile([e["duration_d"] for e in ev], [0, 50, 100])]
    if s.get("periodic"):
        out["periodic"] = {k: v if v is None or isinstance(v, int)
                           else _sig(v, 2 if k in ("duration_d", "odd_even_ratio") else 3) for k, v in s["periodic"].items() if k != "t0"}
    return out


def draw_plot(path, s: dict, t, f, raw):
    """Whole light curve, the six deepest usable dips with raw flux, and the folded dip with its mirror image."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    tb, fb = shapes._bin(t, f)
    _, rb = shapes._bin(t, raw)
    ev = sorted((e for e in s["events"] if not e["near_gap"] and not e.get("pdc_only")), key=lambda e: -e["depth"])[:6]
    fig = plt.figure(figsize=(12, 7), layout="constrained")
    g = fig.add_gridspec(3, 6)
    ax = fig.add_subplot(g[0, :])
    ax.plot(tb - tb[0], fb, ".", ms=1.5, color="#1f5fa8")
    ax.set(xlabel="days since start", ylabel="flux", title=f"{path.stem}: whole light curve")
    for i, e in enumerate(ev):
        ax = fig.add_subplot(g[1, i])
        mid, w = e["t_start"] + e["duration_d"] / 2, max(1.5 * e["duration_d"], 0.4)
        k = np.abs(tb - mid) < w
        ax.plot(24 * (tb[k] - mid), rb[k] / np.median(rb[k]), ".", ms=3, color="#b0b0b0")
        ax.plot(24 * (tb[k] - mid), fb[k] / np.median(fb[k]), ".-", ms=3, lw=0.7, color="#1f5fa8")
        ax.set_xlabel("hours")
        ax.tick_params(labelsize=7)
    if s.get("periodic"):
        q = s["periodic"]
        r, _, _ = shapes._two_pass(tb, fb, shapes.SHORT_WINDOW)
        x = ((tb - q["t0"] + 0.5 * q["period_d"]) % q["period_d"]) - 0.5 * q["period_d"]
        k = np.abs(x) < 1.5 * q["duration_d"]
        ax = fig.add_subplot(g[2, :3])
        ax.plot(24 * x[k], r[k], ".", ms=1.5, color="#c8d4e4")
        edges = np.linspace(-1.5, 1.5, 61) * q["duration_d"]
        i = np.digitize(x[k], edges) - 1
        m = np.array([np.nanmedian(r[k][i == j]) if (i == j).any() else np.nan for j in range(60)])
        c = 12 * (edges[1:] + edges[:-1])
        ax.plot(c, m, "-", color="#1f5fa8", label="folded")
        ax.plot(-c, m, "--", color="#c0504d", label="mirror image")
        ax.set(xlabel="hours from mid-dip", ylabel="flux change")
        ax.legend(fontsize=7)
        ax = fig.add_subplot(g[2, 3:])
        p = [e for e in s["events"] if not e["near_gap"]]
        ax.plot([e["t_min"] - tb[0] for e in p], [100 * e["depth"] for e in p], "o", ms=3, color="#1f5fa8")
        ax.set(xlabel="days since start (first 40 dips)", ylabel="depth %")
    fig.savefig(path, dpi=70)
    plt.close(fig)


def giveaways(pack: dict, fake_ids: set, natural: list | None = None) -> dict:
    """Values that would tell fakes from real stars by themselves: a number that several fakes share and no real star
    has. (In the first Track A test one repeated number gave seven fakes away.) Round values such as 0, 1 or 0.12
    repeat by chance and are left out, and so are values that real stars outside the pack have (natural: their entries),
    such as a duration of so many 30-minute steps."""
    def flat(d, pre=""):
        for k, v in d.items():
            if isinstance(v, dict):
                yield from flat(v, f"{pre}{k}.")
            elif isinstance(v, float) and len(f"{v:.6e}".split("e")[0].replace(".", "").rstrip("0")) >= 3:
                yield pre + k, v
    usual = {kv for e in natural or [] for kv in flat(e)}
    seen = {}
    for i, e in pack.items():
        for kv in flat(e):
            seen.setdefault(kv, set()).add(i)
    return {f"{k}={v}": len(ids) for (k, v), ids in seen.items() if len(ids) >= 3 and ids <= fake_ids and len(fake_ids) < len(pack) and (k, v) not in usual}


# ---------------------------------------------------------------- commands

def not_set_aside(s: dict, ebs: set) -> bool:
    return s.get("anomaly_score", 0) > 0 and summary.set_aside(s["mission"], s["id"], s, ebs) is None


def cmd_search(a, cfg):
    out = core.check_out_dir(a.out)
    base = None
    if cfg.get("baseline_commit"):
        base = str(out.parent / "baseline_shapes.py")
        pathlib.Path(base).write_bytes(subprocess.run(
            ["git", "show", f"{cfg['baseline_commit']}:pipeline/transits/shapes.py"], cwd=core.ROOT, check=True,
            capture_output=True).stdout)
    for u in cfg["units"][a.shard::a.shards]:
        seed = secrets.randbits(63)  # drawn on the runner, so the published code and config can't give the key away
        try:
            got = search_unit(u, np.random.default_rng(seed), cfg["plants_per_unit"], baseline=base)
        except Exception as e:
            print(f"::warning::{u} not searched: {str(e)[:200]}", flush=True)
            continue
        (out / f"{u}.json").write_text(json.dumps(dict(got, seed=seed), default=float))


def cmd_vet(a, cfg):
    """Mix surviving fakes with real flagged stars of the same units, under neutral ids."""
    pack_dir, sealed = core.check_out_dir(a.pack), core.check_out_dir(a.sealed)
    found = [json.loads(p.read_text()) for p in sorted(pathlib.Path(a.found).glob("[KT]*.json"))]
    seed = secrets.randbits(63)
    rng = np.random.default_rng(seed)
    ebs = known.load()
    plants = [p for u in found for p in u["plants"]]
    real = [s for u in found for s in u["real"] if not_set_aside(s, ebs)]
    passed = [p for p in plants if p["died_at"] is None]
    n = cfg["pack_size"]
    # known binaries that the summary sets aside: natural periodic dips, so that "periodic" does not mean "fake"
    listed = [s for u in found for s in u["real"] if s.get("anomaly_score", 0) > 0 and not not_set_aside(s, ebs)]
    natural = [pack_entry(s) for u in found for s in u["real"] if s.get("events")]
    for _ in range(20):
        # the number of fakes in the pack is random, so the reviewer can't work it out by counting
        n_fake = min(len(passed), int(rng.integers(round(0.3 * n), round(0.7 * n) + 1)))
        entries = [("fake", dict(p["result"], **{k: p[k] for k in ("id", "unit", "mission", "known", "target_share")}), p)
                   for p in (passed[i] for i in rng.permutation(len(passed))[:n_fake])]
        chosen = [("binary", listed[i], None) for i in rng.permutation(len(listed))[:cfg.get("binaries", 0)]]
        entries += chosen + [("real", real[i], None) for i in rng.permutation(len(real))[:n - n_fake - len(chosen)]]
        trial = {str(i): pack_entry(e[1]) for i, e in enumerate(entries)}
        gave = giveaways(trial, {str(i) for i, e in enumerate(entries) if e[0] == "fake"}, natural)
        if not gave:
            break
    else:
        # the field names help to mend the test; the values stay private because the log is public
        raise SystemExit(f"numbers in {sorted({g.split('=')[0] for g in gave})} would tell the fakes apart; no pack published")
    (pack_dir / "plots").mkdir(exist_ok=True)
    refs = {}
    pack, key = {}, {}
    for k, i in enumerate(rng.permutation(len(entries)), 1):
        what, s, p = entries[i]
        bid = f"{cfg['prefix']}-{k:02d}"
        if s["unit"] not in refs:
            refs[s["unit"]] = dict(unit_targets(next(r for r in units.load() if r["unit_id"] == s["unit"])))
        t, f, raw, c = load_lc(s["mission"], s["id"], refs[s["unit"]][s["id"]])
        if p:
            f, raw, _ = artificial.plant(t, f, raw, c, _draw(s["mission"], p["signal"]["kind"], t, p["seed"]),
                                         EXPOSURE[s["mission"]])
        pack[bid] = pack_entry(s)
        key[bid] = {"what": what, "id": s["id"], "unit": s["unit"]}
        draw_plot(pack_dir / "plots" / f"{bid}.png", s, t, f, raw)
    (pack_dir / "pack.json").write_text(json.dumps(pack, indent=1) + "\n")
    for p in plants:                           # the key keeps the outcome, not every dip
        p["result"] = {k: v for k, v in p["result"].items() if k != "events"}
    stars = [{k: s.get(k) for k in ("id", "unit", "mission", "label", "flags", "anomaly_score", "score_before", "known")}
             for u in found for s in u["real"] if s.get("anomaly_score") or s.get("score_before")]
    kp = sealed / "key.json"
    kp.write_text(json.dumps({"config": cfg, "vet_seed": seed, "units": [{"unit": u["unit"], "seed": u["seed"],
                              "stars": len(u["real"])} for u in found], "pack": key, "plants": plants,
                              "real_flagged": stars}, default=float) + "\n")
    (pack_dir / "seal.json").write_text(json.dumps({"key_sha256": core.digest(kp), "run_id": os.environ.get("GITHUB_RUN_ID"),
                                                    "units_requested": len(cfg["units"]), "units_searched": len(found)},
                                                   indent=1) + "\n")


def is_strong(p) -> bool:
    """Enough planted dips well above the search's own thresholds: the search has no excuse for missing it."""
    return p["signal"]["n_strong"] >= {"swarm": 2, "slow": 1}.get(p["signal"]["kind"], 3)


def summarise(key: dict, verdicts: dict) -> dict:
    ebs = known.load()
    plants, strong = key["plants"], [p for p in key["plants"] if is_strong(p)]

    def funnels(ps):
        out = {"now": core.funnel(ps, STAGES)}
        old = [dict(p["before"]) for p in ps if p.get("before")]
        if old:
            done = [p for p in old if p["died_at"] != "unfinished"]
            out["before"] = dict(core.funnel(done, STAGES), unfinished=len(old) - len(done))
        return out

    def ordinary(ps):
        out = {}
        for p in ps:
            if p["died_at"] == "called_ordinary":
                out[p["result"]["label"]] = out.get(p["result"]["label"], 0) + 1
        return out

    by = lambda f: {k: funnels([p for p in strong if f(p) == k]) for k in sorted({f(p) for p in strong})}  # noqa: E731
    review = {}
    for what in ("fake", "real", "binary"):
        ids = [i for i, k in key["pack"].items() if k["what"] == what]
        kept = [i for i in ids if verdicts[i]["verdict"] == "keep"]
        review[what] = {"kept": core.rate(len(kept), len(ids)),
                        "rejected": {i: verdicts[i]["reason"] for i in ids if i not in kept}}
    real = key["real_flagged"]
    now = sorted((s["anomaly_score"] for s in real if not_set_aside(s, ebs)), reverse=True)
    ranks = [sum(q > p["result"]["anomaly_score"] for q in now) + 1 for p in strong if p["died_at"] is None]
    return {
        "planted": len(plants), "strong": len(strong), "all": funnels(plants), "strong_only": funnels(strong),
        "strong_by_kind": by(lambda p: p["signal"]["kind"]), "strong_by_mission": by(lambda p: p["mission"]),
        "labels_of_strong_signals_called_ordinary": ordinary(strong), "review": review,
        "real_stars": {"searched": sum(u["stars"] for u in key["units"]), "flagged_now": len(now),
                       "flagged_before": sum(not_set_aside(dict(s, anomaly_score=s["score_before"] or 0), ebs) for s in real)},
        "review_queue": {"median_rank_of_surviving_signal": float(np.median(ranks)) if ranks else None,
                         "in_top_20": core.rate(sum(r <= 20 for r in ranks), len(ranks)),
                         "real_stars_ahead_of_them": len(now)},
    }


def cmd_score(a, cfg):
    test = core.check_out_dir(a.test)
    kp = pathlib.Path(a.sealed) / "key.json"
    if core.digest(kp) != json.loads((test / "seal.json").read_text())["key_sha256"]:
        raise SystemExit("the key does not match the hash published with the pack")
    pack = json.loads((test / "pack.json").read_text())
    verdicts = core.load_verdicts(test / "verdicts.json", set(pack))
    key = json.loads(kp.read_text())
    (test / "score.json").write_text(json.dumps(summarise(key, verdicts), indent=1) + "\n")
    (test / "key.json").write_text(kp.read_text())


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    sub = ap.add_subparsers(dest="cmd", required=True)
    s = sub.add_parser("search")
    s.add_argument("--config", required=True), s.add_argument("--out", required=True)
    s.add_argument("--shard", type=int, default=0), s.add_argument("--shards", type=int, default=1)
    v = sub.add_parser("vet")
    for o in ("--config", "--found", "--pack", "--sealed"):
        v.add_argument(o, required=True)
    c = sub.add_parser("score")
    c.add_argument("--sealed", required=True), c.add_argument("--test", required=True)
    a = ap.parse_args(argv)
    cfg = json.loads(pathlib.Path(a.config).read_text()) if getattr(a, "config", None) else {}
    {"search": cmd_search, "vet": cmd_vet, "score": cmd_score}[a.cmd](a, cfg)


if __name__ == "__main__":
    main()
