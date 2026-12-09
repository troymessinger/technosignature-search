"""Injection-recovery test: add swarm excesses to real stars and check how often the pipeline flags them.

Injected stars are a random subsample (default 10 %) so the photosphere calibration, which uses the
unit's own stars, is not swamped.  Recovery means chi >= 5 in W3 or W4, the same threshold used for
candidates.
"""
from __future__ import annotations

import numpy as np
import pandas as pd

from pipeline import physics as ph
from pipeline.track_a import analysis as an

F_INJECT = np.array([1e-3, 3e-3, 1e-2, 3e-2, 1e-1])


def run(clean: pd.DataFrame, frac=0.1, T_arr=250.0, seed=0, eta=ph.ETA_DEFAULT) -> dict:
    rng = np.random.default_rng(seed)
    base = an.photosphere(clean)
    n_inj = max(5, int(frac * len(clean)))
    out = []
    for Tr in an.T_RAD_GRID:
        row = []
        for f in F_INJECT:
            idx = rng.choice(len(clean), size=min(n_inj, len(clean)), replace=False)
            df = clean.copy()
            fb = base["fbol_obs_wm2"].to_numpy()[idx]
            for band, col in (("W2", "w2mpro"), ("W3", "w3mpro"), ("W4", "w4mpro")):
                obs = ph.mag_to_jy(df[col].to_numpy()[idx], band)
                add = ph.swarm_excess_jy(band, f, Tr, T_arr, fb, eta)
                df.iloc[idx, df.columns.get_loc(col)] = -2.5 * np.log10((obs + add) / ph.BANDS[band]["zp_jy"])
            p = an.photosphere(df)
            rec = ((p["chi_W3"].to_numpy()[idx] >= 5) | (p["chi_W4"].to_numpy()[idx] >= 5)).mean()
            row.append(float(rec))
        out.append(row)
    return {"T_arr_K": T_arr, "f_injected": F_INJECT.tolist(), "T_rad_grid_K": an.T_RAD_GRID.tolist(),
            "recovered_fraction": out, "n_injected_per_cell": int(n_inj)}
