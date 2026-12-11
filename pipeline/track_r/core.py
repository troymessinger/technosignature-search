"""Search one coarse channel of one cadence (all scans on the same channel grid)."""
from __future__ import annotations

import numpy as np

from pipeline.track_r import anomaly, cadence, dedoppler as dd

MAX_DRIFT_NHZ = 200.0     # +-200 nHz: about +-280 Hz/s at 1.4 GHz


def max_drift_hz_s(f_hz: float, nhz: float = MAX_DRIFT_NHZ) -> float:
    return abs(f_hz) * nhz * 1e-9


def process_channel(raws, tstarts_mjd, on_mask, foff_hz, tsamp_s, f0_hz, max_drift_nhz=MAX_DRIFT_NHZ,
                    normalised=False):
    """raws: list of (nt, nf) arrays, one per scan.  Returns (events, stats)."""
    ys = list(raws) if normalised else [dd.normalise(x)[0] for x in raws]
    fmid = f0_hz + foff_hz * ys[0].shape[1] / 2
    mdr = max_drift_hz_s(fmid, max_drift_nhz)
    hits_by_scan, overflow, n_hits = [], 0, 0
    for y, on in zip(ys, on_mask):
        if not on:
            hits_by_scan.append([])
            continue
        hits, info = dd.search(y, foff_hz, tsamp_s, f0_hz, mdr)
        hits_by_scan.append(hits)
        overflow += info["overflow"]
        n_hits += len(hits)
    events, counts = cadence.events_for_channel(ys, tstarts_mjd, on_mask, hits_by_scan, foff_hz, tsamp_s, f0_hz)
    population = [h for hs in hits_by_scan for h in hs]
    anomaly.score(events, population)
    counts.update({"hits": n_hits, "overflow": overflow, "rfi_dense": overflow > 0,
                   "max_drift_hz_s": round(mdr, 2)})
    return events, counts


def process_single(raw, foff_hz, tsamp_s, f0_hz, max_drift_nhz=MAX_DRIFT_NHZ):
    """One scan without a cadence (e.g. the Voyager 1 check): hits only."""
    y, _ = dd.normalise(raw)
    fmid = f0_hz + foff_hz * y.shape[1] / 2
    hits, info = dd.search(y, foff_hz, tsamp_s, f0_hz, max_drift_hz_s(fmid, max_drift_nhz))
    return hits, info
