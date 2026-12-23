"""ON/OFF swap test, step 1: search all six scans of a cadence and record one-scan signals of both roles.

  python -m pipeline.track_r.onoff R-0000            # writes results/radio_onoff/R-0000.json

The normal search (run.py) looks for signals only in the ON scans and uses the OFF scans as a veto.  A signal seen
in one ON scan could be a blinking beacon or a burst of interference, and one event cannot tell which.  Here every
scan is searched, and the same cadence test is run twice: once as usual, once with the roles swapped (OFF scans
searched, ON scans as the veto).  Interference should give as many one-scan events either way.
``onoff_stats.py`` does the counting; its rules were fixed before any OFF-role count was seen.

The scan order A B A C A D is its own mirror image with the roles exchanged (scan 1 <-> 6, 2 <-> 5, 3 <-> 4), so ON
and OFF scans have the same number of vetoing scans at the same time separations.
"""
from __future__ import annotations

import argparse
import contextlib
import datetime as dt
import hashlib
import json
import math
import pathlib
import sys
import time

import numpy as np

from pipeline import __version__
from pipeline.track_r import archive, cadence, core, dedoppler as dd, injection, run

OUT = run.ROOT / "results" / "radio_onoff"
VERSION = "onoff-1"
MAX_EVENTS = 200                 # per role and coarse channel; a channel that reaches it is marked dense
INJ_SNRS = (15, 25)
INJ_KINDS = ("scan_long", "two_integrations")
INJ_NF = 2 ** 18
FIELDS = ("role", "scan", "coarse", "f_mhz", "drift_hz_s", "class", "one_scan", "trigger", "level", "snr", "top2",
          "veto_snr", "same_role_snr", "same_role_top2")


def is_one_scan(e) -> bool:
    """True if the signal is quiet in the other two scans of its own role too, by the OFF-scan thresholds."""
    same = [p for j, p in enumerate(e["scans"]) if p["on"] and j != e["seed_scan"] and p["snr"] is not None]
    return all(p["snr"] < cadence.OFF_SNR_MAX and p["top2"] < cadence.OFF_TOP2_MAX for p in same)


def _row(role, e, coarse):
    same = [p for j, p in enumerate(e["scans"]) if p["on"] and j != e["seed_scan"] and p["snr"] is not None]
    seed = e["scans"][e["seed_scan"]]
    return [role, e["seed_scan"], coarse, e["f_mhz"], e["drift_hz_s"], e["class"], is_one_scan(e), e["trigger"],
            e["level"], seed["snr"], seed["top2"], e["off_max_snr"],
            max((p["snr"] for p in same), default=None), max((p["top2"] for p in same), default=None)]


def process_channel(raws, tstarts, on_mask, foff, tsamp, f0, max_drift_nhz=core.MAX_DRIFT_NHZ):
    """Search every scan once, then run the cadence test for both roles.  Returns ({role: events}, info)."""
    ys = [dd.normalise(x)[0] for x in raws]
    mdr = core.max_drift_hz_s(f0 + foff * ys[0].shape[1] / 2, max_drift_nhz)
    hits, overflow = [], []
    for y in ys:
        h, info = dd.search(y, foff, tsamp, f0, mdr)
        hits.append(h)
        overflow.append(int(info["overflow"]))
    out = {}
    for role, mask in (("on", list(on_mask)), ("off", [not m for m in on_mask])):
        out[role], _ = cadence.events_for_channel(ys, tstarts, mask, hits, foff, tsamp, f0, max_events=MAX_EVENTS)
    dense = any(overflow) or any(len(v) >= MAX_EVENTS for v in out.values())
    return out, {"hits_per_scan": [len(h) for h in hits], "dense": bool(dense)}


def one_scan_recovery(raws, tstarts, on_mask, foff, tsamp, f0, seed):
    """Add tones that are present in a single scan and see which come back as one-scan events of the right role.

    Every tone (kind, strength, drift) is injected once into each of the six scans, at rotating positions in the
    band, so the ON and OFF efficiencies are compared on identical signals."""
    rng = np.random.default_rng(seed)
    raws = [x[:, :INJ_NF] for x in raws]
    nt, nf = raws[0].shape
    tsec = [(t - tstarts[0]) * 86400.0 for t in tstarts]
    scales = [dd.normalise(x, dc_blank=False)[1] for x in raws]
    kinds = [(k, s) for k in INJ_KINDS for s in INJ_SNRS]
    tones = [(k, s, float(rng.choice([-1, 1]) * 10 ** rng.uniform(math.log10(0.05), 1)),
              rng.choice(nt, injection.INTERMITTENT_ON, replace=False).tolist()) for k, s in kinds]
    slots = len(tones) * 3
    width = nf // (slots + 1)
    found = {f"{k}_snr{s}": [0] * 6 for k, s in kinds}
    for p in range(2):                       # two passes of 12 tones: each tone in scans 0,2,4 then 1,3,5
        xs = [x.astype(np.float32, copy=True) for x in raws]
        truth = []
        for b in range(slots):
            kind, snr, drift, rows = tones[b % len(tones)]
            i = 2 * (b // len(tones)) + p
            d_cpi = drift / foff * tsamp
            chan = width * (b + 1)
            smear = math.sqrt(max(1.0, abs(d_cpi)))
            if kind == "scan_long":
                injection.add_tone(xs[i], scales[i], chan, d_cpi, smear * snr / math.sqrt(nt))
            else:
                injection.add_tone(xs[i], scales[i], chan, d_cpi,
                                   smear * snr / math.sqrt(injection.INTERMITTENT_ON), set(rows))
            truth.append((f"{kind}_snr{snr}", i, drift, f0 + chan * foff))
        ev, _ = process_channel(xs, tstarts, on_mask, foff, tsamp, f0)
        for key, i, drift, f in truth:
            for e in ev["on" if on_mask[i] else "off"]:
                f_scan = e["f_ref_hz"] + e["drift_hz_s"] * tsec[i]
                if e["seed_scan"] == i and is_one_scan(e) and \
                        abs(f_scan - f) <= 20 * 2 ** e["level"] * abs(foff) + abs(drift) * tsamp * 2:
                    found[key][i] += 1
                    break
    return {"injected_per_scan": 1, "found": found}


def run_unit(unit, max_coarse=None, contributor="anonymous", log=print):
    t_start = time.time()
    on_mask = [bool(s["on"]) for s in unit["scans"]]
    if on_mask != [True, False] * 3:
        raise SystemExit("the swap test needs an ABACAD cadence")
    fmin, fmax = (f * 1e6 for f in unit["band_mhz"])
    with contextlib.ExitStack() as st:
        scans = [st.enter_context(archive.Scan(s["url"])) for s in unit["scans"]]
        ref = scans[0]
        for s in scans[1:]:
            if (s.nfpc, round(s.foff, 6), s.nchans) != (ref.nfpc, round(ref.foff, 6), ref.nchans) or \
                    abs(s.fch1 - ref.fch1) > abs(ref.foff) / 2:
                raise SystemExit("scans of the cadence are not on the same channel grid")
        tstarts = [s.tstart for s in scans]
        if tstarts != sorted(tstarts):
            raise SystemExit("scans are not in time order")
        coarse = ref.coarse_channels_in(fmin, fmax)[:max_coarse]
        rows, per_coarse, inj = [], [], None
        for k in coarse:
            t0 = time.time()
            data = [s.read_coarse(k) for s in scans]
            raws, f0 = [d[0] for d in data], data[0][1]
            ev, info = process_channel(raws, tstarts, on_mask, ref.foff, ref.tsamp, f0)
            for role in ("on", "off"):
                rows += [_row(role, e, k) for e in ev[role]]
            per_coarse.append({"coarse": k, **info, "events": {r: len(v) for r, v in ev.items()}})
            if inj is None and not info["dense"]:
                inj = one_scan_recovery(raws, tstarts, on_mask, ref.foff, ref.tsamp, f0,
                                        seed=int(unit["unit"].split("-")[1]))
            log(f"  coarse {k}: hits {info['hits_per_scan']} dense={info['dense']} ({time.time() - t0:.0f}s)")
        return {
            "unit": unit["unit"], "target": unit["target"], "on_mask": on_mask,
            "scans": [{"source": s.source, "tstart_mjd": s.tstart} for s in scans],
            "coarse": per_coarse, "event_fields": list(FIELDS), "events": rows, "one_scan_injection": inj,
            "provenance": {
                "pipeline_version": __version__, "track_r_version": run.TRACK_R_VERSION, "onoff_version": VERSION,
                "git_commit": run._git_commit(), "archive": archive.API,
                "bytes_read": sum(s.net["bytes"] for s in scans),
                "unit_sha256": hashlib.sha256(json.dumps(unit, sort_keys=True).encode()).hexdigest(),
                "run_utc": dt.datetime.now(dt.timezone.utc).isoformat(timespec="seconds"),
                "seconds": round(time.time() - t_start, 1), "contributor": contributor}}


def dumps(res) -> str:
    """JSON with one event per line, to keep the files small and the diffs readable."""
    head = json.dumps({k: v for k, v in res.items() if k != "events"}, indent=1, default=float)
    body = ",\n".join("  " + json.dumps(r, default=float) for r in res["events"])
    return head[:-2] + ',\n "events": [\n' + body + "\n ]\n}\n"


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("unit")
    ap.add_argument("--max-coarse", type=int)
    ap.add_argument("--contributor", default="anonymous")
    ap.add_argument("--out", help="output path (default results/radio_onoff/<unit>.json)")
    a = ap.parse_args(argv)
    res = run_unit(run.load_unit(a.unit), a.max_coarse, a.contributor)
    out = pathlib.Path(a.out) if a.out else OUT / f"{a.unit}.json"
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(dumps(res))
    print(f"{a.unit}: {len(res['events'])} events; wrote {out}")      # no ON/OFF split here: see onoff_stats


if __name__ == "__main__":
    sys.exit(main())
