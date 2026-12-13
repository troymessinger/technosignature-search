"""Narrowband drift search of one coarse channel: wide drift rates and intermittent signals.

Input: a dynamic spectrum ``x`` of shape (nt, nf) (Breakthrough Listen "0000" product: ~2.79 Hz channels,
~18.25 s integrations, 16 integrations per 5-minute scan).

What is new compared with the standard search (turboSETI, |drift| <= 4 Hz/s, summed power only):

* **Wide drift rates by frequency scrunching.** Above about 1 channel per integration a drifting tone is smeared
  across several channels within one integration, so searching it at full resolution wastes work and sensitivity.
  Level L >= 1 of the search adds boxcars of 2**L channels every 2**(L-1) channels and searches drifts of
  2**(L-1) to 2**L channels per integration. Every octave of drift then costs the same small number of trials, and the default range reaches
  +-200 nHz (about +-280 Hz/s at 1.4 GHz), the accelerations of a transmitter on a fast-spinning planet or in a tight
  orbit (Sheikh et al. 2019), at roughly the cost of a +-4 Hz/s search.
* **Intermittent signals.** Along every drift track we keep, besides the summed power, the two brightest
  integrations.  A tone that is on in only one or two of the 16 integrations is diluted by a factor 4 in the sum but
  stands out in the top-two statistic.

The output is a list of "hits" for one scan; ``cadence.py`` turns hits from ON scans into events.
"""
from __future__ import annotations

import math

import numpy as np

BLOCK = 1024          # channels per block for the bandpass and noise estimates
SNR_MIN = 10.0        # summed-power threshold (as in turboSETI-based surveys)
TOP2_Z_MIN = 10.0     # robust z threshold for the intermittent (top-two) statistic
MAX_HITS = 300        # per scan and coarse channel; more than this marks the channel as RFI-dense
DC_HALF_WIDTH = 3     # channels blanked around the coarse-channel centre (FFT DC spike)


def normalise(x: np.ndarray, dc_blank: bool = True):
    """Return (y, scale): y = (x / bandpass - 1) / sigma, so noise is ~N(0, 1) in every channel.

    Bandpass and sigma are robust per-block estimates (median and MAD of the time-averaged spectrum and of
    all pixels), interpolated across the block centres, so narrowband signals do not bias them.
    ``scale`` is the factor that turns an amplitude in y units back into raw units (used for injections).
    """
    x = np.asarray(x, dtype=np.float32)
    nt, nf = x.shape
    nb = max(1, nf // BLOCK)
    edges = np.linspace(0, nf, nb + 1).astype(int)
    centres = 0.5 * (edges[:-1] + edges[1:])
    spec = x.mean(axis=0)
    bp_b = np.array([np.median(spec[a:b]) for a, b in zip(edges[:-1], edges[1:])])
    bp_b = np.where(bp_b > 0, bp_b, np.nanmax(np.abs(bp_b)) or 1.0)
    bp = np.interp(np.arange(nf), centres, bp_b).astype(np.float32)
    y = x / bp - 1.0
    sig_b = np.empty(nb)
    for i, (a, b) in enumerate(zip(edges[:-1], edges[1:])):
        blk = y[:, a:b]
        sig_b[i] = 1.4826 * np.median(np.abs(blk - np.median(blk)))
    sig_b = np.where(sig_b > 0, sig_b, np.nanmedian(sig_b[sig_b > 0]) if np.any(sig_b > 0) else 1.0)
    sig = np.interp(np.arange(nf), centres, sig_b).astype(np.float32)
    y -= np.median(y, axis=1, keepdims=True)
    y /= sig
    if dc_blank:
        c = nf // 2
        y[:, max(0, c - DC_HALF_WIDTH): c + DC_HALF_WIDTH + 1] = 0.0
    return y.astype(np.float32), (bp * sig).astype(np.float32)


def boxcar(y: np.ndarray, stride: int, width: int) -> np.ndarray:
    """Sum `width` neighbouring channels every `stride` channels, rescaled so that noise stays ~N(0, 1)."""
    if width == 1:
        return y
    nt, nf = y.shape
    c = np.concatenate([np.zeros((nt, 1), dtype=np.float64), np.cumsum(y, axis=1, dtype=np.float64)], axis=1)
    starts = np.arange(0, nf - width + 1, stride)
    return ((c[:, starts + width] - c[:, starts]) / math.sqrt(width)).astype(np.float32)


def level_geometry(L: int, nt: int):
    """(stride, width, kmin, kmax) of search level L.

    Level 0: full resolution, drifts up to 1 channel per integration.  Level L >= 1: boxcars of 2s channels
    every s = 2**(L-1) channels, drifts of s to 2s channels per integration, so a tone that crosses up to 2s
    channels within one integration is still collected in one boxcar.
    """
    n1 = nt - 1
    if L == 0:
        return 1, 1, 0, n1
    s = 2 ** (L - 1)
    return s, 2 * s, n1 + 1, 2 * n1


def levels_for(max_drift_ch_per_int: float):
    """Search levels needed to reach a drift of max_drift_ch_per_int raw channels per integration."""
    L = 0
    while L == 0 and max_drift_ch_per_int > 1 or L > 0 and 2 ** L < max_drift_ch_per_int:
        L += 1
    return list(range(L + 1))


def _track_shifts(k: int, nt: int) -> np.ndarray:
    """Channel offset of each integration for a track that moves k channels over the scan."""
    return np.rint(k * np.arange(nt) / max(nt - 1, 1)).astype(int)


def search_level(ys: np.ndarray, kmin: int, kmax: int, ks=None):
    """Shift-and-add over drift trials k in [-kmax, -kmin] U [kmin, kmax] (k=0 included when kmin == 0).

    Returns per start channel j: best summed SNR and its k, best top-two statistic and its k.
    """
    nt, nf = ys.shape
    if ks is not None:
        ks = [int(k) for k in ks]
        kmax = max(abs(k) for k in ks)
    pad = kmax + 1
    yp = np.zeros((nt, nf + 2 * pad), dtype=np.float32)
    yp[:, pad: pad + nf] = ys
    best_s = np.full(nf, -np.inf, dtype=np.float32)
    best_sk = np.zeros(nf, dtype=np.int32)
    best_t = np.full(nf, -np.inf, dtype=np.float32)
    best_tk = np.zeros(nf, dtype=np.int32)
    if ks is None:
        ks = [k for k in range(-kmax, kmax + 1) if abs(k) >= kmin]
    norm = np.float32(1.0 / math.sqrt(nt))
    for k in ks:
        sh = _track_shifts(k, nt)
        acc = np.zeros(nf, dtype=np.float32)
        m1 = np.full(nf, -np.inf, dtype=np.float32)
        m2 = np.full(nf, -np.inf, dtype=np.float32)
        for t in range(nt):
            row = yp[t, pad + sh[t]: pad + sh[t] + nf]
            acc += row
            np.maximum(m2, np.minimum(m1, row), out=m2)
            np.maximum(m1, row, out=m1)
        acc *= norm
        top2 = (m1 + m2) * np.float32(1 / math.sqrt(2))
        upd = acc > best_s
        best_s[upd] = acc[upd]
        best_sk[upd] = k
        upd = top2 > best_t
        best_t[upd] = top2[upd]
        best_tk[upd] = k
    return best_s, best_sk, best_t, best_tk


def _robust_z(v: np.ndarray) -> np.ndarray:
    med = np.median(v)
    mad = 1.4826 * np.median(np.abs(v - med))
    return (v - med) / (mad if mad > 0 else 1.0)


def _peaks(stat: np.ndarray, thresh: float, ks: np.ndarray, guard: int, limit: int):
    """Greedy non-maximum suppression: strongest first, suppress +-(|k| + guard) around each accepted peak."""
    idx = np.flatnonzero(stat >= thresh)
    if idx.size == 0:
        return [], 0
    idx = idx[np.argsort(stat[idx])[::-1]]
    taken = np.zeros(stat.size, dtype=bool)
    out = []
    for j in idx:
        if taken[j]:
            continue
        w = abs(int(ks[j])) + guard
        taken[max(0, j - w): j + w + 1] = True
        out.append(int(j))
    return out[:limit], max(0, len(out) - limit)


def search(y: np.ndarray, foff_hz: float, tsamp_s: float, f0_hz: float, max_drift_hz_s: float,
           snr_min: float = SNR_MIN, top2_z_min: float = TOP2_Z_MIN, max_hits: int = MAX_HITS):
    """Search a normalised dynamic spectrum.  f0_hz is the frequency of channel 0, foff_hz the channel step.

    Returns (hits, info).  Each hit: start frequency (at the first integration), drift (Hz/s), summed SNR,
    top-two statistic and its robust z, the scrunch level and the raw start channel.
    """
    nt, nf = y.shape
    ch_per_int_per_hz_s = tsamp_s / abs(foff_hz)          # raw channels per integration for 1 Hz/s
    max_cpi = max_drift_hz_s * ch_per_int_per_hz_s
    hits, overflow = [], 0
    per_level = []
    n1 = nt - 1
    for L in levels_for(max_cpi):
        s, width, kmin, kmax = level_geometry(L, nt)
        ys = boxcar(y, s, width)
        kmax = min(kmax, max(kmin, int(math.ceil(max_cpi / s * n1))))   # stay within the requested drift range
        bs, bsk, bt, btk = search_level(ys, kmin, kmax)
        tz = _robust_z(bt)
        found = {}
        for stat, ks, thr, kind in ((bs, bsk, snr_min, "sum"), (tz, btk, top2_z_min, "top2")):
            pk, ov = _peaks(stat, thr, ks, guard=4, limit=20 * max_hits)
            overflow += ov          # only when a level is flooded with peaks (very RFI-dense channel)
            for j in pk:
                k = int(ks[j])
                key = (j // 4, k)
                if key in found:
                    continue
                raw = j * s + (width - 1) / 2
                drift = k * s / n1 / tsamp_s * foff_hz            # Hz/s, sign follows frequency
                found[key] = {
                    "f_start_mhz": (f0_hz + raw * foff_hz) / 1e6, "drift_hz_s": drift,
                    "snr": float(bs[j]) if bsk[j] == k else float(_sum_at(ys, j, k)),
                    "top2": float(bt[j]) if btk[j] == k else float(_top2_at(ys, j, k)),
                    "top2_z": float(tz[j]), "level": L, "chan": float(raw), "trigger": kind,
                }
        per_level.append({"level": L, "stride": s, "width": width, "k_range": [kmin, kmax], "hits": len(found)})
        hits.extend(found.values())
    hits = _merge(hits, foff_hz, nt * tsamp_s)
    for h in hits:
        refine(y, h, f0_hz, foff_hz, tsamp_s)
    hits = _merge(hits, foff_hz, nt * tsamp_s)
    hits.sort(key=lambda h: -max(h["snr"], h["top2_z"]))
    if len(hits) > max_hits:
        overflow += len(hits) - max_hits
        hits = hits[:max_hits]
    return hits, {"levels": per_level, "overflow": overflow, "max_drift_hz_s": max_drift_hz_s}


def _sum_at(ys, j, k):
    nt, nf = ys.shape
    sh = _track_shifts(k, nt)
    c = j + sh
    ok = (c >= 0) & (c < nf)
    return ys[np.arange(nt)[ok], c[ok]].sum() / math.sqrt(nt)


def _top2_at(ys, j, k):
    nt, nf = ys.shape
    c = j + _track_shifts(k, nt)
    ok = (c >= 0) & (c < nf)
    v = np.sort(ys[np.arange(nt)[ok], c[ok]])
    return (v[-1] + v[-2]) / math.sqrt(2) if v.size >= 2 else -np.inf


def _merge(hits, foff_hz, t_scan_s):
    """Keep one hit per patch of the dynamic spectrum.

    A strong tone also lights up neighbouring drift trials, other search levels, the top-two statistic of tracks
    that cross it, and wide boxcars of fast-drift tracks that cross it.  A hit whose track touches or crosses the
    track of a stronger hit within the scan is dropped.  (Two real signals that cross are reported once.)
    """
    hits = sorted(hits, key=lambda h: -max(h["snr"], h["top2_z"]))
    kept = []
    for h in hits:
        for g in kept:
            d0 = (h["f_start_mhz"] - g["f_start_mhz"]) * 1e6
            d1 = d0 + (h["drift_hz_s"] - g["drift_hz_s"]) * t_scan_s
            guard = (4 * 2 ** max(h["level"], g["level"]) + 2) * abs(foff_hz)
            if d0 * d1 <= 0 or min(abs(d0), abs(d1)) <= guard:
                break
        else:
            kept.append(h)
    return kept


def refine(y, h, f0_hz, foff_hz, tsamp_s, n_drift=41):
    """Refine a hit's drift and start channel at full resolution.

    Boxcar levels are not directly comparable for very strong signals (a narrow boxcar at the wrong drift can
    beat a wide one at the right drift), and the cadence test extrapolates with the drift, so it must be
    accurate.  The track is re-measured on a fine drift grid around the found value, adding the channels the
    track crosses within each integration (the same smearing-matched statistic at every drift).
    """
    nt = y.shape[0]
    d0 = h["drift_hz_s"] / foff_hz * tsamp_s                        # channels per integration
    w = 2 ** h["level"]
    lo, hi = (d0 - 1.0, d0 + 1.0) if abs(d0) < 2 else (d0 * 0.5, d0 * 1.5)
    best = (-np.inf, h["chan"], d0)
    for d in np.linspace(lo, hi, n_drift):
        for off in range(-2 * w, 2 * w + 1, max(1, w // 4)):
            c = h["chan"] + off
            s = track_profile(y, c, d).sum() / math.sqrt(nt)
            if s > best[0]:
                best = (s, c, d)
    s, c, d = best
    if s > h["snr"] * 0.9:
        h["snr_boxcar"] = h["snr"]
        h["snr"] = float(s)
        h["chan"] = float(c)
        h["drift_hz_s"] = float(d * foff_hz / tsamp_s)
        h["f_start_mhz"] = (f0_hz + c * foff_hz) / 1e6
    return h


def measure_track(y: np.ndarray, chan0: float, drift_ch_per_int: float, tol: int):
    """Measure a predicted track in a scan: best summed SNR and top-two over start offsets of +-tol channels.

    Used for OFF scans (which must be empty) and for ON scans where no hit was triggered.  Works at full
    resolution, adding the channels the track crosses within each integration, so fast drifts are not lost.
    """
    nt = y.shape[0]
    best_s, best_t = -np.inf, -np.inf
    for off in range(-tol, tol + 1):
        v = np.sort(track_profile(y, chan0 + off, drift_ch_per_int))
        best_s = max(best_s, v.sum() / math.sqrt(nt))
        best_t = max(best_t, (v[-1] + v[-2]) / math.sqrt(2))
    return float(best_s), float(best_t)


def track_profile(y: np.ndarray, chan0: float, drift_ch_per_int: float):
    """Per-integration power along a track (used for the duty cycle and the stored thumbnail)."""
    nt, nf = y.shape
    span = max(1, int(math.ceil(abs(drift_ch_per_int))))
    out = np.zeros(nt, dtype=np.float32)
    for ti in range(nt):
        c = int(round(chan0 + drift_ch_per_int * ti))
        a = c if drift_ch_per_int >= 0 else c - span + 1
        a, b = max(0, a), min(nf, a + span)
        if b > a:
            out[ti] = y[ti, a:b].sum() / math.sqrt(b - a)
    return out
