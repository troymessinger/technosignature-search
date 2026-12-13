"""Process one Track R unit (one Green Bank ON/OFF cadence over one band) and write results/radio/<unit>.json.

  python -m pipeline.track_r.run R-0000                     # unit from work_units/track_r_units.json
  python -m pipeline.track_r.run --single FILE_OR_URL       # one scan, hits only (e.g. the Voyager 1 check)

Data are read over HTTP from the Breakthrough Listen Open Data Archive, one coarse channel at a time.
"""
from __future__ import annotations

import argparse
import contextlib
import datetime as dt
import hashlib
import json
import pathlib
import subprocess
import sys
import time

from pipeline import __version__
from pipeline.track_r import archive, core, injection

ROOT = pathlib.Path(__file__).resolve().parents[2]
UNITS = ROOT / "work_units" / "track_r_units.json"
CHECKS = ROOT / "work_units" / "track_r_checks.json"
OUT = ROOT / "results" / "radio"
TRACK_R_VERSION = "r0.2.0"   # r0.2.0: OFF scans also searched over the whole wander window
MAX_EVENTS_STORED = 100
CLASS_RANK = {"continuous": 0, "partial": 1, "intermittent": 2}


def _git_commit() -> str:
    try:
        return subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT, text=True).strip()
    except Exception:
        return "unknown"


def load_unit(unit_id: str):
    for f in (UNITS, CHECKS):
        if f.exists():
            for u in json.loads(f.read_text())["units"]:
                if u["unit"] == unit_id:
                    return u
    raise SystemExit(f"{unit_id} is not in {UNITS.relative_to(ROOT)} or {CHECKS.relative_to(ROOT)}")


def run_unit(unit, max_coarse=None, n_inject=4, contributor="anonymous", log=print):
    t_start = time.time()
    fmin, fmax = (f * 1e6 for f in unit["band_mhz"])
    urls = [s["url"] for s in unit["scans"]]
    on_mask = [bool(s["on"]) for s in unit["scans"]]
    with contextlib.ExitStack() as st:
        scans = [st.enter_context(archive.Scan(u)) for u in urls]
        ref = scans[0]
        for s in scans[1:]:
            if (s.nfpc, round(s.foff, 6), s.nchans) != (ref.nfpc, round(ref.foff, 6), ref.nchans) or \
                    abs(s.fch1 - ref.fch1) > abs(ref.foff) / 2:
                raise SystemExit("scans of the cadence are not on the same channel grid")
        tstarts = [s.tstart for s in scans]
        order = sorted(range(len(scans)), key=lambda i: tstarts[i])
        if order != list(range(len(scans))):
            raise SystemExit("scans are not in time order")
        coarse = ref.coarse_channels_in(fmin, fmax)
        if max_coarse:
            coarse = coarse[:max_coarse]
        log(f"{unit['unit']} {unit['target']}: {len(coarse)} coarse channels, nfpc={ref.nfpc}, "
            f"tsamp={ref.tsamp:.3f}s, foff={ref.foff:.4f}Hz, shape={ref.shape}")
        events, per_coarse, inj = [], [], None
        for k in coarse:
            t0 = time.time()
            data = [s.read_coarse(k) for s in scans]
            raws, f0 = [d[0] for d in data], data[0][1]
            ev, counts = core.process_channel(raws, tstarts, on_mask, ref.foff, ref.tsamp, f0)
            for e in ev:
                e["coarse"] = k
            events.extend(ev)
            lo, hi = ref.coarse_range_hz(k)
            per_coarse.append({"coarse": k, "f_lo_mhz": round(lo / 1e6, 6), "f_hi_mhz": round(hi / 1e6, 6),
                               **counts, "events": len(ev), "seconds": round(time.time() - t0, 1)})
            log(f"  coarse {k}: {counts['hits']} hits, {len(ev)} events ({time.time() - t0:.0f}s)")
            if inj is None and n_inject and not counts["rfi_dense"]:
                t1 = time.time()
                inj = injection.run(raws, tstarts, on_mask, ref.foff, ref.tsamp, f0, n_per=n_inject)
                inj["coarse"] = k
                log(f"  injection-recovery on coarse {k}: {time.time() - t1:.0f}s")
        net = {"bytes": sum(s.net["bytes"] for s in scans), "requests": sum(s.net["requests"] for s in scans)}
        scan_meta = [{"url": s.path, "on": on, "source": s.source, "tstart_mjd": s.tstart}
                     for s, on in zip(scans, on_mask)]
        header = {k: ref.attrs.get(k) for k in ("telescope_id", "machine_id", "src_raj", "src_dej", "nbits")}
    for e in events:
        e.pop("f_ref_hz", None)
    events.sort(key=lambda e: (CLASS_RANK[e["class"]], -e.get("anomaly", 0)))
    n_by_class = {c: sum(e["class"] == c for e in events) for c in CLASS_RANK}
    res = {
        "unit": unit["unit"], "track": "R", "status": "ok", "target": unit["target"],
        "band_mhz": unit["band_mhz"], "scans": scan_meta, "header": header,
        "grid": {"foff_hz": ref.foff, "tsamp_s": ref.tsamp, "nfpc": ref.nfpc, "nt": int(ref.shape[0])},
        "search": {"snr_min": core.dd.SNR_MIN, "top2_z_min": core.dd.TOP2_Z_MIN,
                   "max_drift_nhz": core.MAX_DRIFT_NHZ, "off_snr_max": core.cadence.OFF_SNR_MAX,
                   "off_top2_max": core.cadence.OFF_TOP2_MAX, "off_window_snr_max": core.cadence.OFF_WINDOW_SNR_MAX},
        "counts": {"coarse_channels": len(per_coarse), "hits": sum(p["hits"] for p in per_coarse),
                   "rfi_dense_channels": sum(p["rfi_dense"] for p in per_coarse),
                   "events": len(events), **{f"events_{c}": n for c, n in n_by_class.items()}},
        "coarse": per_coarse,
        "events": events[:MAX_EVENTS_STORED],
        "injection_recovery": inj,
        "provenance": {
            "pipeline_version": __version__, "track_r_version": TRACK_R_VERSION, "git_commit": _git_commit(),
            "archive": archive.API, "bytes_read": net["bytes"], "http_requests": net["requests"],
            "unit_sha256": hashlib.sha256(json.dumps(unit, sort_keys=True).encode()).hexdigest(),
            "run_utc": dt.datetime.now(dt.timezone.utc).isoformat(timespec="seconds"),
            "seconds": round(time.time() - t_start, 1), "contributor": contributor,
        },
    }
    return res


def run_single(path, band=None, max_coarse=None, log=print):
    out = []
    with archive.Scan(path) as s:
        ks = s.coarse_channels_in(band[0] * 1e6, band[1] * 1e6) if band else list(range(s.n_coarse))
        if max_coarse:
            ks = ks[:max_coarse]
        log(f"{path}: source={s.source} shape={s.shape} nfpc={s.nfpc} foff={s.foff:.4f}Hz tsamp={s.tsamp:.3f}s "
            f"fch1={s.fch1 / 1e6:.6f}MHz coarse={ks}")
        for k in ks:
            x, f0 = s.read_coarse(k)
            hits, info = core.process_single(x, s.foff, s.tsamp, f0)
            for h in hits:
                h["coarse"] = k
            out.extend(hits)
        net = dict(s.net)
    out.sort(key=lambda h: -h["snr"])
    return {"file": path, "hits": out[:50], "n_hits": len(out), "net": net}


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("unit", nargs="?", help="unit id, e.g. R-0000")
    ap.add_argument("--single", help="search one scan (path or URL) without a cadence; print hits")
    ap.add_argument("--band", nargs=2, type=float, metavar=("FMIN_MHZ", "FMAX_MHZ"))
    ap.add_argument("--max-coarse", type=int)
    ap.add_argument("--no-injection", action="store_true")
    ap.add_argument("--contributor", default="anonymous")
    ap.add_argument("--out", help="output path (default results/radio/<unit>.json)")
    a = ap.parse_args(argv)
    if a.single:
        res = run_single(a.single, a.band, a.max_coarse)
        txt = json.dumps(res, indent=1, default=float)
        if a.out:
            pathlib.Path(a.out).write_text(txt + "\n")
        print(txt[:6000])
        return
    if not a.unit:
        ap.error("give a unit id or --single")
    unit = load_unit(a.unit)
    if a.band:
        unit = {**unit, "band_mhz": list(a.band)}
    res = run_unit(unit, a.max_coarse, 0 if a.no_injection else 4, a.contributor)
    out = pathlib.Path(a.out) if a.out else OUT / f"{a.unit}.json"
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(res, indent=1, default=float) + "\n")
    print(f"{a.unit}: {res['counts']}; wrote {out}")


if __name__ == "__main__":
    sys.exit(main())
