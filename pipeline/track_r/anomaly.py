"""Anomaly ranking of events: how unlike the unit's own interference is each event?

Almost every hit in a Green Bank scan is human-made interference (RFI).  The hits of a unit therefore form a
sample of the local RFI population, measured with the same pipeline.  Each surviving event is scored by its robust
distance from that population in a small feature space; events that look like ordinary local RFI score low.

This is deliberately simple and transparent (no trained model): a later stage can replace it with a learned
model trained on the events and thumbnails of all units (e.g. on labelled data from citizen-science projects),
without changing the unit files.
"""
from __future__ import annotations

import math

import numpy as np

FEATURES = ("log_snr", "log_abs_drift", "drift_nhz", "top2_ratio", "level")


def features(h, f_mhz=None):
    snr = max(h.get("snr", h.get("max_on_snr", 1.0)) or 1.0, 1.0)
    top2 = h.get("top2", h.get("max_on_top2", 0.0)) or 0.0
    drift = h["drift_hz_s"]
    f = (f_mhz or h.get("f_start_mhz") or h.get("f_mhz") or 1.0) * 1e6
    return [math.log10(snr), math.log10(abs(drift) + 0.01), drift / f * 1e9, top2 / snr, float(h.get("level", 0))]


def score(events, population):
    """Add ``anomaly`` (RMS robust z over FEATURES) to each event, relative to the hit population."""
    if not events:
        return events
    P = np.array([features(h) for h in population]) if population else np.zeros((0, len(FEATURES)))
    E = np.array([features(e) for e in events])
    if len(P) < 20:              # too few hits to describe the local RFI: compare events with each other
        P = E
    med = np.median(P, axis=0)
    mad = 1.4826 * np.median(np.abs(P - med), axis=0)
    floor = np.array([0.1, 0.2, 5.0, 0.1, 0.5])   # avoid huge z when the population is very uniform
    z = (E - med) / np.maximum(mad, floor)
    for e, zi in zip(events, z):
        e["anomaly"] = round(float(np.sqrt(np.mean(zi ** 2))), 3)
    return events
