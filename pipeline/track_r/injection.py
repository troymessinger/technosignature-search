"""Injection-recovery test: add synthetic drifting tones to real data and see which ones the search recovers.

Signals are added to the raw (un-normalised) ON scans of one coarse channel along one physical track across the
whole cadence, so they pass through every step (bandpass, noise estimate, drift search, cadence test).
Two kinds: continuous tones, and intermittent tones that are on in only INTERMITTENT_ON of 16 integrations.
"""
from __future__ import annotations

import math

import numpy as np

from pipeline.track_r import core, dedoppler as dd

SNRS = (10, 15, 25, 50)
INTERMITTENT_ON = 2
SUBSTEPS = 32


def add_tone(x, scale, chan0, d_cpi, amp, on_rows=None):
    """Add a tone of power `amp` (noise units of one channel and integration) to x along a track.  Its power is
    shared among the channels it crosses within each integration, as for a real drifting transmitter, so fast
    drifts lose sensitivity exactly as real signals would."""
    nt, nf = x.shape
    for t in range(nt):
        if on_rows is not None and t not in on_rows:
            continue
        for u in range(SUBSTEPS):
            c = int(math.floor(chan0 + d_cpi * (t + (u + 0.5) / SUBSTEPS)))
            if 0 <= c < nf:
                x[t, c] += scale[c] * amp / SUBSTEPS
    return x


def run(raws, tstarts_mjd, on_mask, foff_hz, tsamp_s, f0_hz, n_per=4, seed=0,
        max_drift_nhz=core.MAX_DRIFT_NHZ, nf_max=2 ** 18):
    """Inject into the first nf_max channels of one coarse channel (a quarter of a Green Bank coarse channel,
    away from the centre spike), enough for the fastest tracks over a whole cadence."""
    rng = np.random.default_rng(seed)
    raws = [x[:, :nf_max] for x in raws]
    nt, nf = raws[0].shape
    tsec = [(t - tstarts_mjd[0]) * 86400.0 for t in tstarts_mjd]
    fmid = f0_hz + foff_hz * nf / 2
    mdr = core.max_drift_hz_s(fmid, max_drift_nhz)
    scales = [dd.normalise(x, dc_blank=False)[1] for x in raws]
    cases = []
    for kind in ("continuous", "intermittent"):
        for snr in SNRS:
            for _ in range(n_per):
                drift = float(rng.choice([-1, 1]) * 10 ** rng.uniform(math.log10(0.05), math.log10(mdr)))
                cases.append((kind, snr, drift))
    # several slow tones per pass, spaced so that they do not overlap; tones whose track spans more than a slot
    # over the cadence get a pass of their own (a weaker track that crosses a stronger one is merged away)
    per_pass = 8
    slot = nf // (per_pass + 1)
    total_s = tsec[-1] + nt * tsamp_s
    fast = [c for c in cases if abs(c[2]) * total_s / abs(foff_hz) > slot * 0.8]
    slow = [c for c in cases if c not in fast]
    batches = [slow[p: p + per_pass] for p in range(0, len(slow), per_pass)] + [[c] for c in fast]
    results = []
    for batch in batches:
        xs = [x.astype(np.float32, copy=True) for x in raws]
        truth = []
        for b, (kind, snr, drift) in enumerate(batch):
            d_cpi = drift / foff_hz * tsamp_s
            span = abs(drift) * total_s / abs(foff_hz)
            if span > slot * 0.8:           # fast drift, alone in its pass: centre the whole cadence's track
                chan_ref = nf / 2 - drift * total_s / 2 / foff_hz
            else:                           # pass the middle ON scan near the slot centre
                chan_ref = slot * (b + 1) - drift * tsec[2] / foff_hz
            smear = math.sqrt(max(1.0, abs(d_cpi)))      # quote strength after the unavoidable smearing loss
            for i, x in enumerate(xs):
                if not on_mask[i]:
                    continue
                c_i = chan_ref + drift * tsec[i] / foff_hz
                if kind == "continuous":
                    add_tone(x, scales[i], c_i, d_cpi, smear * snr / math.sqrt(nt))
                else:
                    rows = set(rng.choice(nt, INTERMITTENT_ON, replace=False).tolist())
                    add_tone(x, scales[i], c_i, d_cpi, smear * snr / math.sqrt(INTERMITTENT_ON), rows)
            truth.append((kind, snr, drift, f0_hz + chan_ref * foff_hz))
        events, _ = core.process_channel(xs, tstarts_mjd, on_mask, foff_hz, tsamp_s, f0_hz, max_drift_nhz)
        for kind, snr, drift, fref in truth:
            ok = any(abs(e["f_ref_hz"] - fref) <= 20 * 2 ** e["level"] * abs(foff_hz) + 0.03 * abs(drift) * tsec[-1]
                     and abs(e["drift_hz_s"] - drift) <= 0.3 * abs(drift) + 0.05 for e in events)
            results.append({"kind": kind, "snr": snr, "drift_hz_s": round(drift, 3), "recovered": bool(ok)})
    bins = ((0, 1), (1, 10), (10, 100), (100, 1e9))
    summary = {}
    for kind in ("continuous", "intermittent"):
        for snr in SNRS:
            for lo, hi in bins:
                r = [x["recovered"] for x in results
                     if x["kind"] == kind and x["snr"] == snr and lo <= abs(x["drift_hz_s"]) < hi]
                if r:
                    summary[f"{kind}_snr{snr}_drift{lo:g}-{hi:g}"] = [int(sum(r)), len(r)]
    return {"recovery": summary, "cases": results,
            "note": "snr: ideal summed SNR of the tone in one ON scan (continuous), or its ideal top-two statistic "
                    f"(intermittent: on in {INTERMITTENT_ON} of {nt} integrations), after the unavoidable loss from "
                    "spreading a fast-drifting tone over sqrt(channels crossed per integration). This measures the "
                    "search's own efficiency; for a fixed transmitter power the sensitivity falls as sqrt(|drift|) "
                    "above ~0.15 Hz/s. recovery: [found, injected] per drift bin (Hz/s)."}
