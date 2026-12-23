"""Track A: infrared excess with an energy-balanced compute-swarm template.

Input: a table of nearby stars with Gaia, 2MASS and AllWISE photometry (see query.py for columns).
Output: a JSON-serialisable dict with quality-cut counts, candidates (with every rejection flag) and
per-star upper limits on the swarm covering fraction, aggregated so that results from many work units
can simply be added together.

Approach
1. Quality cuts on WISE W3/W4 (clean cc_flags, no extended source, ph_qual A/B, S/N > 5 in W3 or W4)
   and on 2MASS Ks (ph_qual A/B/C; added 2026-12-23, units run before that lack the count ks_ph_qual_ABC).
2. Photosphere: the expected Ks-W3 and Ks-W4 colours are calibrated empirically from the unit's own stars
   as a running median in Gaia BP-RP, with a robust scatter added to the error budget.  This avoids
   relying on stellar-atmosphere models for M dwarfs.
3. Excess significance in W3 and W4.
4. For every star and every (T_rad, T_arr) on a grid, the largest covering fraction f still allowed at
   3 sigma by W3 and W4 (the upper limit).  These are counted in f bins so units combine additively.
5. Stars with a >= 5 sigma excess are fitted with (a) the swarm model, (b) single-temperature dust, and
   flagged for known contaminant signatures.  Nothing is called a detection: see docs/cautions.md.
"""
from __future__ import annotations

import numpy as np
import pandas as pd
from scipy.optimize import minimize_scalar

from pipeline import physics as ph

T_RAD_GRID = np.array([300.0, 320.0, 340.0, 360.0, 380.0])
T_ARR_GRID = np.array([150.0, 250.0, 350.0, 500.0])
F_BINS = np.array([1e-4, 3e-4, 1e-3, 3e-3, 1e-2, 3e-2, 1e-1, 3e-1])  # count stars with f_max below each
L_SUN_W = 3.828e26
PC_M = 3.0857e16
KG_PER_W_COMPUTE = 17e-3  # ~17 kg per kW of orbital compute, from the orbital data center model (H4)


def quality_cuts(df: pd.DataFrame) -> tuple[pd.DataFrame, dict]:
    n0 = len(df)
    counts = {"input": n0}
    m = df["ks_m"].notna() & df["w3mpro"].notna() & df["w4mpro"].notna() & df["bp_rp"].notna()
    counts["has_photometry"] = int(m.sum())
    cc = df["cc_flags"].fillna("????").astype(str).str.pad(4, fillchar="?")
    m &= (cc.str[2] == "0") & (cc.str[3] == "0")
    counts["clean_cc_flags_w3w4"] = int(m.sum())
    m &= df["ext_flg"].fillna(9).astype(int) == 0
    counts["point_source"] = int(m.sum())
    pq = df["ph_qual"].fillna("XXXX").astype(str).str.pad(4, fillchar="X")
    m &= pq.str[2].isin(["A", "B"])
    counts["w3_ph_qual_AB"] = int(m.sum())
    if "tmass_ph_qual" in df:  # Ks predicts the star's W3 and W4: a failed Ks (D, E, F, U, X) invents or hides an excess
        m &= df["tmass_ph_qual"].fillna("XXX").astype(str).str.pad(3, fillchar="X").str[2].isin(["A", "B", "C"])
        counts["ks_ph_qual_ABC"] = int(m.sum())
    snr3 = 1.0857 / df["w3mpro_error"]
    snr4 = 1.0857 / df["w4mpro_error"]
    m &= (snr3 > 5) | (snr4 > 5)
    counts["snr_gt5_w3_or_w4"] = int(m.sum())
    return df[m].copy(), counts


def _running_median(x, y, nbins=None, min_per_bin=15):
    """Running median and robust sigma of y in quantile bins of x; returns interpolators.

    Bins scale with sample size (about 60 stars each, 12-40 bins) so steep colour trends at the red end
    are followed, and the trend is extrapolated linearly beyond the outermost bin centres instead of
    being clamped flat (v0.1 clamped, which made the reddest M dwarfs look like they had an excess).
    """
    if nbins is None:
        nbins = int(np.clip(len(x) // 60, 12, 40))
    qs = np.unique(np.quantile(x, np.linspace(0, 1, nbins + 1)))
    centres, med, sig = [], [], []
    for lo, hi in zip(qs[:-1], qs[1:]):
        sel = (x >= lo) & (x <= hi)
        if sel.sum() < min_per_bin:
            continue
        yy = y[sel]
        mm = np.median(yy)
        centres.append(np.median(x[sel]))
        med.append(mm)
        sig.append(1.4826 * np.median(np.abs(yy - mm)))
    if len(centres) < 2:
        mm = np.median(y)
        s = 1.4826 * np.median(np.abs(y - mm))
        return (lambda z: np.full_like(np.asarray(z, float), mm)), (lambda z: np.full_like(np.asarray(z, float), s))
    centres, med, sig = map(np.asarray, (centres, med, sig))

    def interp_lin(z, yv):
        z = np.asarray(z, float)
        out = np.interp(z, centres, yv)
        lo_slope = (yv[1] - yv[0]) / max(centres[1] - centres[0], 1e-6)
        hi_slope = (yv[-1] - yv[-2]) / max(centres[-1] - centres[-2], 1e-6)
        out = np.where(z < centres[0], yv[0] + lo_slope * (z - centres[0]), out)
        return np.where(z > centres[-1], yv[-1] + hi_slope * (z - centres[-1]), out)

    return (lambda z: interp_lin(z, med)), (lambda z: np.maximum(interp_lin(z, sig), np.min(sig)))


def photosphere(df: pd.DataFrame) -> pd.DataFrame:
    """Predict photospheric W2/W3/W4 fluxes from Ks with colours calibrated on the unit itself."""
    out = df.copy()
    x = out["bp_rp"].to_numpy()
    for band, col in (("W2", "w2mpro"), ("W3", "w3mpro"), ("W4", "w4mpro")):
        colour = (out["ks_m"] - out[col]).to_numpy()
        ok = np.isfinite(colour)
        # Calibrate on the bulk, iteratively clipping stars with large excess so they don't bias the trend.
        keep = ok.copy()
        for _ in range(3):
            med_f, sig_f = _running_median(x[keep], colour[keep])
            resid = colour - med_f(x)
            s = np.maximum(sig_f(x), 0.02)
            keep = ok & (np.abs(resid) < 3 * s)
        med_f, sig_f = _running_median(x[keep], colour[keep])
        pred_mag = out["ks_m"] - med_f(x)
        out[f"phot_{band}_jy"] = ph.mag_to_jy(pred_mag, band)
        out[f"phot_{band}_sig_mag"] = np.maximum(sig_f(x), 0.02)
        obs = ph.mag_to_jy(out[col], band)
        obs_err = ph.mag_err_to_jy_err(out[col], out[f"{col}_error"], band)
        calib_err = out[f"phot_{band}_jy"] * out[f"phot_{band}_sig_mag"] * np.log(10) / 2.5
        out[f"exc_{band}_jy"] = obs - out[f"phot_{band}_jy"]
        out[f"exc_{band}_err_jy"] = np.hypot(obs_err, calib_err)
        out[f"chi_{band}"] = out[f"exc_{band}_jy"] / out[f"exc_{band}_err_jy"]
    teff = out["teff_gspphot"].where(out["teff_gspphot"].notna(), _teff_from_bprp(out["bp_rp"]))
    out["teff_used"] = teff
    out["fbol_obs_wm2"] = ph.fbol_from_ks(ph.mag_to_jy(out["ks_m"], "Ks"), teff)
    d_m = 1000.0 / out["parallax"] * PC_M
    out["L_star_W"] = 4 * np.pi * d_m**2 * out["fbol_obs_wm2"]
    return out


def _teff_from_bprp(bp_rp):
    """Rough main-sequence Teff from Gaia BP-RP (Mamajek table, interpolated); used only when GSP-Phot is missing."""
    bprp = np.array([-0.1, 0.4, 0.6, 0.82, 1.0, 1.4, 1.8, 2.2, 2.6, 3.0, 3.6, 4.2, 5.0])
    teff = np.array([10000, 6900, 6100, 5770, 5300, 4500, 3950, 3650, 3450, 3300, 3100, 2900, 2600])
    return np.interp(np.asarray(bp_rp, float), bprp, teff)


def f_upper_limits(df: pd.DataFrame, nsig=3.0, eta=ph.ETA_DEFAULT) -> np.ndarray:
    """Array [star, T_rad, T_arr] of the largest covering fraction allowed by W3 and W4 at nsig."""
    fb = df["fbol_obs_wm2"].to_numpy()[:, None, None]
    lims = np.full((len(df), len(T_RAD_GRID), len(T_ARR_GRID)), np.inf)
    Tr = T_RAD_GRID[None, :, None]
    Ta = T_ARR_GRID[None, None, :]
    for band in ("W3", "W4"):
        # excess per unit g where g = f / (1 - f)
        k = ph.swarm_excess_jy(band, 0.5, Tr, Ta, fb, eta)  # f=0.5 -> g=1
        exc = df[f"exc_{band}_jy"].to_numpy()
        err = df[f"exc_{band}_err_jy"].to_numpy()
        # AllWISE gives no error when the magnitude is a 95 % upper limit: then the whole flux is the limit.
        upper = np.isnan(err)
        allowed = np.where(upper, exc + df[f"phot_{band}_jy"].to_numpy(), np.maximum(exc, 0.0) + nsig * err)
        allowed = np.where(np.isfinite(allowed), allowed, np.inf)
        g = allowed[:, None, None] / k
        lims = np.minimum(lims, g / (1.0 + g))
    return lims


def _fit_swarm(row, eta=ph.ETA_DEFAULT):
    """Best swarm fit over the (T_rad, T_arr) grid, free covering fraction; chi2 over W2, W3, W4 excess."""
    best = (np.inf, None)
    for Tr in T_RAD_GRID:
        for Ta in T_ARR_GRID:
            def chi2(lg):
                f = 10.0**lg
                s = 0.0
                for b in ("W2", "W3", "W4"):
                    if not np.isfinite(row[f"exc_{b}_err_jy"]):
                        continue
                    m = ph.swarm_excess_jy(b, f, Tr, Ta, row["fbol_obs_wm2"], eta)
                    s += ((row[f"exc_{b}_jy"] - m) / row[f"exc_{b}_err_jy"]) ** 2
                return s
            r = minimize_scalar(chi2, bounds=(-7, np.log10(0.9)), method="bounded")
            if r.fun < best[0]:
                best = (r.fun, {"f": 10.0**r.x, "T_rad_K": Tr, "T_arr_K": Ta})
    return best


def _fit_dust(row):
    best = (np.inf, None)
    for Td in np.geomspace(60, 1500, 40):
        def chi2(lg):
            s = 0.0
            for b in ("W2", "W3", "W4"):
                if not np.isfinite(row[f"exc_{b}_err_jy"]):
                    continue
                m = ph.dust_excess_jy(b, Td, 10.0**lg, row["fbol_obs_wm2"])
                s += ((row[f"exc_{b}_jy"] - m) / row[f"exc_{b}_err_jy"]) ** 2
            return s
        r = minimize_scalar(chi2, bounds=(-8, 0), method="bounded")
        if r.fun < best[0]:
            best = (r.fun, {"L_ir_over_L": 10.0**r.x, "T_dust_K": float(Td)})
    return best


def _r(v):
    return None if v is None or not np.isfinite(v) else round(float(v), 4)


def _balance(dM, f_ir):
    """Compare the covering fraction implied by the optical deficit with the one from the infrared excess.

    A swarm needs both, roughly equal.  Dust around a normal star gives infrared excess with no deficit.
    """
    if dM is None or not np.isfinite(dM):
        return None
    f_opt = 1 - 10 ** (-0.4 * max(dM, 0.0))
    ratio = f_opt / f_ir if f_ir > 0 else np.inf
    return {"f_opt": round(f_opt, 4), "f_ir": round(float(f_ir), 4), "ratio": round(float(ratio), 3),
            "consistent_within_3x": bool(1 / 3 <= ratio <= 3)}


def contaminant_flags(row) -> list[str]:
    flags = []
    if row.get("w1mpro") is not None and row.get("w2mpro") is not None and (row["w1mpro"] - row["w2mpro"]) > 0.8:
        flags.append("agn_like_w1w2_colour")
    if (row.get("allwise_neighbours") or 1) > 1:
        flags.append("multiple_gaia_sources_in_wise_match")
    if row.get("ruwe", 1.0) > 1.2:
        flags.append("elevated_ruwe_possible_binary")
    if row.get("var_flg") not in (None, "", "nnnn") and str(row.get("var_flg", "nnnn"))[2:4].strip("n0") != "":
        flags.append("wise_variability_w3w4")
    return flags


def run(df: pd.DataFrame, unit_id: str, eta=ph.ETA_DEFAULT) -> dict:
    from pipeline.track_a import optical
    opt_summary, opt = optical.run(df)
    dm = dict(zip(opt["source_id"], opt["dM"]))
    clean, counts = quality_cuts(df)
    res = {"unit_id": unit_id, "track": "A", "counts": counts, "eta": eta,
           "T_rad_grid_K": T_RAD_GRID.tolist(), "T_arr_grid_K": T_ARR_GRID.tolist(), "f_bins": F_BINS.tolist()}
    res["optical_deficit"] = opt_summary
    if len(clean) < 20:
        res.update({"status": "too_few_clean_stars", "candidates": [], "limits": None})
        return res
    ps = photosphere(clean)
    lims = f_upper_limits(ps, eta=eta)
    worst_over_arr = lims.max(axis=2)  # conservative: the T_arr that is hardest to detect
    # Number of stars whose 3-sigma limit is below each f bin, per T_rad -> sensitivity counts.
    sens = [[int((worst_over_arr[:, i] < fb).sum()) for fb in F_BINS] for i in range(len(T_RAD_GRID))]
    res["limits"] = {
        "n_stars": int(len(ps)),
        "n_sensitive_by_Trad_and_f": sens,
        "median_f_max_by_Trad": np.nanmedian(np.where(np.isfinite(worst_over_arr), worst_over_arr, np.nan), axis=0).tolist(),
    }
    sig = ps[(ps["chi_W3"].fillna(0) >= 5) | (ps["chi_W4"].fillna(0) >= 5)]
    cands = []
    for _, row in sig.iterrows():
        chi_s, p_s = _fit_swarm(row, eta)
        chi_d, p_d = _fit_dust(row)
        f = p_s["f"]
        cands.append({
            "source_id": int(row["source_id"]), "ra": float(row["ra"]), "dec": float(row["dec"]),
            "dist_pc": float(1000.0 / row["parallax"]), "bp_rp": float(row["bp_rp"]), "teff_K": float(row["teff_used"]),
            "chi_W2": _r(row.get("chi_W2")), "chi_W3": float(row["chi_W3"]), "chi_W4": float(row["chi_W4"]),
            "swarm_fit": {**{k: float(v) for k, v in p_s.items()}, "chi2": float(chi_s),
                          "compute_TW": float(eta * f / (1 - f) * row["L_star_W"] / 1e12),
                          "mass_kg": float(KG_PER_W_COMPUTE * eta * f / (1 - f) * row["L_star_W"])},
            "dust_fit": {**p_d, "chi2": float(chi_d)},
            "prefers_swarm_template": bool(chi_s + 2.0 < chi_d),
            "flags": contaminant_flags(row),
            "optical_dM": _r(dm.get(row["source_id"])),
            "energy_balance": _balance(dm.get(row["source_id"]), f),
            "status": "unvetted",  # image, SPHEREx and literature checks happen in vetting, not here
        })
    res["candidates"] = cands
    res["status"] = "ok"
    return res
