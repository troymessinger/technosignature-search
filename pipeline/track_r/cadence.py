"""ON/OFF cadence test for one coarse channel.

Breakthrough Listen observes a star in an ABACAD cadence: three 5-minute scans ON the star, each followed by a scan
of a different OFF target.  A signal from the star's direction should appear in ON scans and in no OFF scan;
terrestrial interference usually appears in both.

Instead of matching lists of hits (a hit at SNR 9 in an OFF scan is invisible to a list with threshold 10), every
ON hit is extrapolated with its drift rate to the time of every other scan and the predicted track is **measured
directly**.  An event survives only if every OFF scan is quiet along its track (summed SNR < OFF_SNR_MAX and
top-two < OFF_TOP2_MAX), which is a much stricter rejection of interference.

Event classes (all require quiet OFF scans):
  * ``continuous``: summed SNR >= threshold in all three ON scans;
  * ``partial``: in two of the three ON scans;
  * ``intermittent``: in one ON scan only, or seen only by the top-two statistic.  Expected to be dominated by
    sporadic interference; kept because a sparse beacon would look like this.
"""
from __future__ import annotations

import math

import numpy as np

from pipeline.track_r import dedoppler as dd

OFF_SNR_MAX = 5.0
OFF_TOP2_MAX = 6.0
ON_SNR_MIN = dd.SNR_MIN
ON_TOP2_MIN = 7.0       # raw top-two value counted as "seen" in an ON scan when measured on a predicted track
# OFF scans are also searched over the whole frequency range the signal could have wandered to (from the
# seed frequency to the extrapolated one), for drifts within +-(2 channels per integration + 30 %) of the hit's.  Interference often drifts
# non-linearly, so a straight extrapolation can miss it (R-0004, 1426.613 MHz).  Many more trials, so a higher
# threshold, and summed power only (the top-two statistic of a fast track that crosses unrelated interference is
# high without meaning anything).
OFF_WINDOW_SNR_MAX = 7.0
OFF_WINDOW_MAX_CH = 4096


def _tol(drift_ch_per_int: float, dt_s: float, tsamp: float, level: int, t_scan: float) -> int:
    """Frequency tolerance (channels) when extrapolating a track by dt_s seconds: the start-channel error, the
    drift error of one scan (~1 channel per scan, times the boxcar width) carried over dt_s, and 2 % of the span
    for drift-rate changes."""
    w = 2 ** level
    span = abs(drift_ch_per_int) * dt_s / tsamp
    return int(min(600, 4 * w + math.ceil(w * dt_s / t_scan) + math.ceil(0.02 * span)))


def off_window_max(y, c_a, c_b, d_cpi, level):
    """Strongest summed SNR and top-two statistic of any track starting between channels c_a and c_b (plus a
    margin) whose drift is within +-(2 channels per integration + 30 %) of the hit's drift, at the hit's boxcar
    level and level 0."""
    nt, nf = y.shape
    lo, hi = sorted((c_a, c_b))
    w = 2 ** level
    margin = 8 * w + int(abs(d_cpi) * nt)
    lo, hi = int(lo) - margin, int(hi) + margin
    if hi - lo > OFF_WINDOW_MAX_CH + 2 * margin:
        mid = 0.5 * (c_a + c_b) if abs(c_b - c_a) < OFF_WINDOW_MAX_CH else c_b
        lo, hi = int(mid - OFF_WINDOW_MAX_CH / 2) - margin, int(mid + OFF_WINDOW_MAX_CH / 2) + margin
    lo, hi = max(0, lo), min(nf, hi)
    if hi - lo < 4:
        return -np.inf, -np.inf
    seg = y[:, lo:hi]
    best_s = best_t = -np.inf
    for L in sorted({0, level}):
        s, width, kmin, kmax = dd.level_geometry(L, nt)
        ys = dd.boxcar(seg, s, width)
        if ys.shape[1] < 2:
            continue
        dk = (2 + 0.3 * abs(d_cpi)) / s * (nt - 1)
        k0 = d_cpi / s * (nt - 1)
        ks = range(int(math.floor(k0 - dk)), int(math.ceil(k0 + dk)) + 1)
        if len(ks) > 8 * (nt - 1):                      # keep the cost bounded for very fast drifts
            ks = np.unique(np.linspace(k0 - dk, k0 + dk, 8 * (nt - 1)).round().astype(int))
        bs, _, bt, _ = dd.search_level(ys, 0, 0, ks=ks)
        best_s, best_t = max(best_s, float(bs.max())), max(best_t, float(bt.max()))
    return best_s, best_t


def events_for_channel(ys, tstarts_mjd, on_mask, hits_by_scan, foff_hz, tsamp_s, f0_hz, max_events=200):
    """Turn ON-scan hits into cadence-tested events for one coarse channel.

    ys: normalised dynamic spectra of all scans (same channel grid); tstarts_mjd: scan start times;
    on_mask: True for ON scans; hits_by_scan: hits from ``dedoppler.search`` (empty for OFF scans).
    Returns (events, counts).
    """
    t0 = tstarts_mjd[0]
    tsec = [(t - t0) * 86400.0 for t in tstarts_mjd]
    nt = ys[0].shape[0]
    seeds = []
    for i, hits in enumerate(hits_by_scan):
        if not on_mask[i]:
            continue
        for h in hits:
            seeds.append((i, h))
    seeds.sort(key=lambda ih: -max(ih[1]["snr"], ih[1]["top2_z"]))
    counts = {"on_hits": len(seeds), "rejected_off": 0, "duplicates": 0, "not_confirmed": 0}
    events = []
    for i, h in seeds:
        drift = h["drift_hz_s"]
        d_cpi = drift / foff_hz * tsamp_s                     # channels per integration
        # start channel of the track at the start of scan i, then at t = 0 (first scan)
        chan_i = (h["f_start_mhz"] * 1e6 - f0_hz) / foff_hz
        f_ref = h["f_start_mhz"] * 1e6 - drift * tsec[i]      # Hz at t=0
        # same signal already turned into an event from another ON scan: its track passes here in scan i
        t_scan = nt * tsamp_s
        if any(abs(e["f_ref_hz"] + e["drift_hz_s"] * tsec[i] - h["f_start_mhz"] * 1e6)
               <= (8 * 2 ** max(e["level"], h["level"]) + 2) * abs(foff_hz) + max(abs(drift), abs(e["drift_hz_s"])) * t_scan
               for e in events):
            counts["duplicates"] += 1
            continue
        per_scan = []
        for j, y in enumerate(ys):
            chan_j = chan_i + drift * (tsec[j] - tsec[i]) / foff_hz
            tol = _tol(d_cpi, abs(tsec[j] - tsec[i]), tsamp_s, h["level"], nt * tsamp_s) if j != i else 2
            if not (-tol <= chan_j < y.shape[1] + tol):
                per_scan.append({"on": bool(on_mask[j]), "snr": None, "top2": None, "outside": True})
                continue
            s, t2 = dd.measure_track(y, chan_j, d_cpi, tol)
            rec = {"on": bool(on_mask[j]), "snr": round(s, 2), "top2": round(t2, 2)}
            if not on_mask[j]:
                ws, _ = off_window_max(y, chan_i, chan_j, d_cpi, h["level"])
                rec["window_snr"] = round(ws, 2)
            per_scan.append(rec)
        offs = [p for p in per_scan if not p["on"] and p["snr"] is not None]
        off_snr = max([p["snr"] for p in offs], default=float("nan"))
        off_t2 = max([p["top2"] for p in offs], default=float("nan"))
        off_ws = max([p.get("window_snr", -np.inf) for p in offs], default=-np.inf)
        if offs and (off_snr >= OFF_SNR_MAX or off_t2 >= OFF_TOP2_MAX
                     or off_ws >= OFF_WINDOW_SNR_MAX):
            counts["rejected_off"] += 1
            continue
        ons = [p for p in per_scan if p["on"] and p["snr"] is not None]
        n_sum = sum(p["snr"] >= ON_SNR_MIN for p in ons)
        n_any = sum(p["snr"] >= ON_SNR_MIN or p["top2"] >= ON_TOP2_MIN for p in ons)
        if n_sum >= 3:
            cls = "continuous"
        elif n_sum == 2:
            cls = "partial"
        elif n_any >= 1:
            cls = "intermittent"
        else:
            counts["not_confirmed"] += 1
            continue
        prof = dd.track_profile(ys[i], chan_i, d_cpi)
        pk = float(prof.max()) if prof.size else 0.0
        duty = float(np.mean(prof > 0.5 * pk)) if pk > 0 else 0.0
        events.append({
            "f_ref_hz": f_ref, "f_mhz": round(f_ref / 1e6, 7), "drift_hz_s": round(drift, 4),
            "drift_nhz": round(drift / (f_ref or 1.0) * 1e9, 3), "class": cls, "seed_scan": i,
            "level": h["level"], "trigger": h["trigger"], "n_on_sum": int(n_sum), "n_on_any": int(n_any),
            "max_on_snr": round(max(p["snr"] for p in ons), 2), "max_on_top2": round(max(p["top2"] for p in ons), 2),
            "off_max_snr": None if math.isnan(off_snr) else round(off_snr, 2),
            "off_max_top2": None if math.isnan(off_t2) else round(off_t2, 2),
            "duty": round(duty, 3), "profile": [round(float(v), 1) for v in prof], "scans": per_scan,
        })
        if len(events) >= max_events:
            break
    return events, counts
