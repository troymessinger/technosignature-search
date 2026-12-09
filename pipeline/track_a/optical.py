"""Optical-deficit check: stars that are too faint for their colour (below the main sequence).

A grey swarm covering a fraction f of the star dims it by dM = -2.5 log10(1 - f) magnitudes at every
wavelength, so the star keeps its colour but sits below the main sequence in a Gaia colour-magnitude
diagram.  The main sequence is calibrated per work unit as a running median of absolute G magnitude
against BP-RP (3-sigma clipped), so no external isochrones are needed.

Natural causes of the same thing, which vetting has to rule out: metal-poor subdwarfs, unresolved
star+white-dwarf pairs, edge-on disks, extinction (small within 300 pc), and bad parallaxes.
White dwarfs (several magnitudes below) are excluded with the dM upper bound.
"""
from __future__ import annotations

import numpy as np
import pandas as pd

from pipeline.track_a.analysis import _running_median

DM_MIN, DM_MAX, NSIG = 0.75, 3.0, 4.0


def deficit(df: pd.DataFrame) -> pd.DataFrame:
    """Return source_id, M_G, dM (positive = fainter than the main sequence), significance and f_opt."""
    d = df[["source_id", "phot_g_mean_mag", "bp_rp", "parallax"]].dropna().copy()
    d["M_G"] = d["phot_g_mean_mag"] + 5 * np.log10(d["parallax"] / 100.0)
    x, y = d["bp_rp"].to_numpy(), d["M_G"].to_numpy()
    keep = np.ones(len(d), bool)
    for _ in range(4):
        med_f, sig_f = _running_median(x[keep], y[keep], nbins=20)
        s = np.maximum(sig_f(x), 0.15)
        keep = np.abs(y - med_f(x)) < 3 * s
    med_f, sig_f = _running_median(x[keep], y[keep], nbins=20)
    d["dM"] = y - med_f(x)
    d["dM_sig"] = d["dM"] / np.maximum(sig_f(x), 0.15)
    d["f_opt"] = 1 - 10 ** (-0.4 * d["dM"].clip(lower=0))
    return d


def run(df: pd.DataFrame) -> tuple[dict, pd.DataFrame]:
    d = deficit(df)
    out = d[(d["dM"] > DM_MIN) & (d["dM"] < DM_MAX) & (d["dM_sig"] > NSIG)]
    cols = ["source_id", "bp_rp", "M_G", "dM", "dM_sig", "f_opt"]
    summary = {
        "n_stars": int(len(d)), "criteria": {"dM_min": DM_MIN, "dM_max": DM_MAX, "nsig": NSIG},
        "n_underluminous": int(len(out)),
        "underluminous": [{k: (int(v) if k == "source_id" else round(float(v), 4)) for k, v in r.items()}
                          for r in out[cols].to_dict("records")],
    }
    return summary, d
