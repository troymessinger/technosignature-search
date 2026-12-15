"""Galaxy waste-heat analysis: luminosities, conservative waste-heat limits, and "twin" expectations.

Two independent tests on each galaxy:

1. **Upper limit (G-HAT style).** Treat *all* W3 and W4 light as waste heat from a blackbody at T and ask
   what fraction f of the galaxy's power that could be: f_max(T) = L_waste / (L_waste + L_star). This needs
   no model of natural emission, so it is a hard limit, but it says nothing about galaxies with dusty
   star formation.
2. **Excess over twins (new).** Predict each galaxy's W3/W4 luminosity from the median of its nearest
   neighbours in (stellar mass, star formation rate, redshift, colour, bulge fraction), and its optical
   luminosity from its neighbours in (velocity dispersion, half-light size, redshift, bulge fraction).
   A civilisation that captures starlight shows a mid-infrared excess *and* an optical deficit, and the
   power missing from the optical should roughly equal the extra infrared power.
"""
from __future__ import annotations

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

C = 2.99792458e10          # cm/s
H, KB, SIGMA_SB = 6.62607015e-27, 1.380649e-16, 5.670374e-5
L_SUN = 3.828e33           # erg/s
MPC = 3.0857e24            # cm
JY = 1e-23
# WISE Vega zero points (Jy) and effective wavelengths (um), Wright et al. 2010 / Jarrett et al. 2011
WISE_F0 = {"w1": 309.540, "w2": 171.787, "w3": 31.674, "w4": 8.363}
WISE_LAM = {"w1": 3.368, "w2": 4.618, "w3": 12.082, "w4": 22.194}
R_LAM = 0.6166             # SDSS r effective wavelength (um)
BOL_PER_NU_LNU_R = 2.5     # L_star,bol / nuL_nu(r): ~1.6 for a Sun-like star, ~2-3 for galaxies (+-50%)
TEMPS = (150, 200, 300, 450, 600)
AGN_BPT = (3, 4, 5)        # MPA-JHU bptclass: 3 composite, 4 AGN, 5 low-S/N LINER
W12_AGN = 0.5              # Vega W1-W2 above this: possible AGN (stricter than Stern+2012's 0.8)
K = 50                     # neighbours per twin estimate


def lum_dist_cm(z: np.ndarray, h0: float = 70.0, om: float = 0.3) -> np.ndarray:
    """Flat LCDM luminosity distance (numerical integral; fine for z < 1)."""
    z = np.asarray(z, float)
    grid = np.linspace(0, max(1e-6, float(np.nanmax(z)) if z.size else 1e-6), 2001)
    ez = 1 / np.sqrt(om * (1 + grid) ** 3 + 1 - om)
    dc = np.concatenate([[0], np.cumsum((ez[1:] + ez[:-1]) / 2 * np.diff(grid))])
    return (1 + z) * np.interp(z, grid, dc) * (C / 1e5 / h0) * MPC


def nu_l_nu(mag_vega: np.ndarray, band: str, dl_cm: np.ndarray) -> np.ndarray:
    fnu = WISE_F0[band] * JY * 10 ** (-0.4 * np.asarray(mag_vega, float))
    return 4 * np.pi * dl_cm ** 2 * (C / (WISE_LAM[band] * 1e-4)) * fnu


def band_fraction(lam_um: float, t: float) -> float:
    """nu B_nu(T) * pi / (sigma T^4): the fraction of a blackbody's power per ln(nu) at lam."""
    nu = C / (lam_um * 1e-4)
    x = H * nu / (KB * t)
    return float(15 / np.pi ** 4 * x ** 4 / np.expm1(x))


def derive(df: pd.DataFrame) -> pd.DataFrame:
    """Add luminosities, colours, quality flags and conservative waste-heat limits."""
    d = df.copy()
    d["petroR50_r"] = d.petroR50_r.where(d.petroR50_r > 0)
    # AllWISE profile-fit (mpro) magnitudes miss flux from galaxies in the 2MASS extended source catalogue;
    # use the elliptical-aperture (gmag) magnitudes there when they exist.
    ext = d.get("ext_flg", pd.Series(0, index=d.index)).fillna(0).astype(int) > 0
    for b in ("w1", "w2", "w3", "w4"):
        g = d.get(f"{b}gmag", pd.Series(np.nan, index=d.index))
        d[f"{b}_used_gmag"] = ext & g.notna()
        d[f"{b}mpro"] = np.where(d[f"{b}_used_gmag"], g, d[f"{b}mpro"])
    d["dl_cm"] = lum_dist_cm(d.z.values)
    da_kpc = d.dl_cm / (1 + d.z) ** 2 / MPC * 1e3
    r0 = d.petroMag_r - d.extinction_r
    d["log_nuLr"] = np.log10(4 * np.pi * d.dl_cm ** 2 * (C / (R_LAM * 1e-4)) * 3631 * JY * 10 ** (-0.4 * r0) / L_SUN)
    d["gr0"] = (d.modelMag_g - d.extinction_g) - (d.modelMag_r - d.extinction_r)
    d["log_r50_kpc"] = np.log10(np.clip(d.petroR50_r * da_kpc / 206264.806, 1e-3, None))
    d["log_sigma"] = np.log10(np.clip(d.veldisp, 1, None))
    for b in ("w1", "w2", "w3", "w4"):
        d[f"log_nuL{b}"] = np.log10(nu_l_nu(d[f"{b}mpro"], b, d.dl_cm) / L_SUN)
    d["w12"] = d.w1mpro - d.w2mpro
    d["w3_det"] = d.w3snr >= 5
    d["w4_det"] = d.w4snr >= 3
    cc = d.cc_flags.fillna("????").astype(str)
    d["wise_clean"] = d.wise_cntr.notna() & (cc.str[:4] == "0000") & (d.nb.fillna(9) == 1)
    d["wise_extended"] = ext & ~d.w3_used_gmag   # extended, and no aperture photometry to fall back on
    d["agn_bpt"] = d.bptclass.isin(AGN_BPT)
    d["agn_wise"] = d.w12 > W12_AGN
    d["has_mass_sfr"] = (d.lgm_tot_p50 > 6) & (d.sfr_tot_p50 > -90)
    d["sigma_ok"] = (d.veldisp > 70) & (d.veldisp < 420) & (d.veldispErr > 0) & (d.veldispErr < 0.2 * d.veldisp)
    d["log_Lstar"] = d.log_nuLr + np.log10(BOL_PER_NU_LNU_R)
    # Photometry sanity: SDSS sometimes splits a big galaxy into pieces ("shredding"), and the spectrum is
    # then attached to a piece whose r magnitude is far too faint. WISE W1 (3.4 um, 6" beam) still sees
    # the whole galaxy's stars, so a shred has an extreme r - W1 colour. Starlight capture would dim both
    # r and W1 (W1 is stellar light too), so a normal r - W1 colour is kept as required.
    d["r_w1"] = r0 - (d.w1mpro + 2.699)
    zbin = np.clip((d.z / 0.01).astype(int), 0, 20)
    med = d.groupby(zbin).r_w1.transform("median")
    mad = d.groupby(zbin).r_w1.transform(lambda x: 1.4826 * (x - x.median()).abs().median())
    d["phot_ok"] = (d.r_w1 - med).abs().lt(4 * mad) & d.petroR50_r.notna() & (r0 < 18.0)
    # f_max(T): if every W3/W4 photon were waste heat at T, the most power it could be. Both bands must fit,
    # so the limit is the smaller of the two; W3/W4 non-detections give allsky 95% upper-limit magnitudes.
    worst = np.zeros(len(d))
    for t in TEMPS:
        lw = np.fmin(10 ** d.log_nuLw3 / band_fraction(WISE_LAM["w3"], t),
                     10 ** d.log_nuLw4 / band_fraction(WISE_LAM["w4"], t))
        f = lw / (lw + 10 ** d.log_Lstar)
        d[f"fmax_{t}K"] = f
        worst = np.fmax(worst, np.nan_to_num(f.values, nan=0.0))
    d["fmax_any"] = np.where(d.wise_cntr.notna(), worst, np.nan)
    return d


def _standardise(x: np.ndarray) -> np.ndarray:
    med = np.nanmedian(x, axis=0)
    s = 1.4826 * np.nanmedian(np.abs(x - med), axis=0)
    return (x - med) / np.where(s > 0, s, 1)


def twins(d: pd.DataFrame, mask: pd.Series, features: list[str], target: str, k: int = K) -> pd.DataFrame:
    """Median and robust scatter of `target` over each galaxy's k nearest neighbours (itself excluded)."""
    sub = d.loc[mask, features + [target]].dropna()
    out = pd.DataFrame(index=d.index, columns=["pred", "scatter"], dtype=float)
    if len(sub) <= k + 1:
        return out
    x = _standardise(sub[features].values)
    _, idx = cKDTree(x).query(x, k=k + 1)
    nb = sub[target].values[idx[:, 1:]]
    med = np.median(nb, axis=1)
    out.loc[sub.index, "pred"] = med
    out.loc[sub.index, "scatter"] = 1.4826 * np.median(np.abs(nb - med[:, None]), axis=1)
    return out


MIR_FEATURES = ["lgm_tot_p50", "sfr_tot_p50", "z", "gr0", "fracDeV_r"]
OPT_FEATURES = ["log_sigma", "log_r50_kpc", "z", "fracDeV_r"]


def excesses(d: pd.DataFrame) -> pd.DataFrame:
    """Twin-based W3/W4 excess (dex and z-score), optical deficit, and the energy balance between them."""
    d = d.copy()
    base = d.has_mass_sfr & d.wise_clean
    for b, det in (("w3", "w3_det"), ("w4", "w4_det")):
        t = twins(d, base & d[det], MIR_FEATURES, f"log_nuL{b}")
        d[f"{b}_pred"] = t.pred
        d[f"{b}_excess_dex"] = d[f"log_nuL{b}"] - t.pred
        d[f"{b}_z"] = d[f"{b}_excess_dex"] / np.clip(t.scatter, 0.05, None)
    t = twins(d, d.sigma_ok, OPT_FEATURES, "log_nuLr")
    d["r_pred"] = t.pred
    d["r_deficit_dex"] = d.log_nuLr - t.pred          # negative: fainter than its dynamical twins
    d["r_z"] = d.r_deficit_dex / np.clip(t.scatter, 0.03, None)
    # Power balance: extra mid-IR power (as a 300 K blackbody) vs starlight missing from the optical.
    extra_ir = (10 ** d.log_nuLw3 - 10 ** d.w3_pred) / band_fraction(WISE_LAM["w3"], 300)
    missing = 10 ** (d.r_pred + np.log10(BOL_PER_NU_LNU_R)) - 10 ** d.log_Lstar
    d["f_waste_w3"] = extra_ir / (extra_ir + 10 ** d.log_Lstar)
    d["ir_over_missing"] = np.where(missing > 0, extra_ir / missing, np.nan)
    return d


def select(d: pd.DataFrame, z_ir: float = 3.0, z_opt: float = -2.0) -> pd.DataFrame:
    """Candidates: clean, non-AGN, W3 excess (W4 not contradicting) plus an optical deficit."""
    ok = d.wise_clean & d.phot_ok & ~d.wise_extended & ~d.agn_bpt & ~d.agn_wise & d.w3_det
    ir = (d.w3_z > z_ir) & ~(d.w4_z < 0)
    opt = d.r_z < z_opt
    d = d.copy()
    d["flag_ir"] = ok & ir
    d["flag_both"] = ok & ir & opt
    d["balance_ok"] = d.flag_both & d.ir_over_missing.between(1 / 3, 3)
    return d


def summary(d: pd.DataFrame, headline: bool = True) -> dict:
    w = d.wise_cntr.notna()
    if headline:  # limits quoted from galaxies with clean WISE and sane SDSS photometry
        out = summary(d[d.wise_clean & d.phot_ok], headline=False)
        out["all_matched"] = summary(d, headline=False)
        out["all_matched"].pop("flag_ir", None)
        return out
    lim = d.loc[w, "fmax_any"]
    lim300 = d.loc[w, "fmax_300K"]
    det = d.w3_det & w
    return {
        "galaxies": int(len(d)), "with_wise": int(w.sum()), "w3_detected_snr5": int(det.sum()),
        "wise_clean": int(d.wise_clean.sum()), "phot_ok": int(d.phot_ok.sum()), "agn_bpt": int(d.agn_bpt.sum()), "agn_wise": int((d.agn_wise & w).sum()),
        "sigma_ok": int(d.sigma_ok.sum()),
        "fmax_any_quantiles": {q: round(float(lim.quantile(q)), 4) for q in (0.01, 0.1, 0.5, 0.9, 0.99)} if len(lim) else {},
        "count_fmax_any_below": {str(x): int((lim < x).sum()) for x in (0.01, 0.05, 0.1, 0.25, 0.5)},
        "count_fmax_300K_above": {str(x): int((lim300 > x).sum()) for x in (0.25, 0.5, 0.75, 0.85)},
        "flag_ir": int(d.get("flag_ir", pd.Series(False)).sum()),
        "flag_both": int(d.get("flag_both", pd.Series(False)).sum()),
        "balance_ok": int(d.get("balance_ok", pd.Series(False)).sum()),
    }


CANDIDATE_COLS = ["specObjID", "objID", "ra", "dec", "z", "bptclass", "lgm_tot_p50", "sfr_tot_p50", "veldisp",
                  "fracDeV_r", "gr0", "w12", "w3snr", "w4snr", "log_nuLr", "log_nuLw3", "w3_pred", "w3_excess_dex",
                  "w3_z", "w4_excess_dex", "w4_z", "r_deficit_dex", "r_z", "f_waste_w3", "ir_over_missing",
                  "fmax_300K", "fmax_any", "r_w1", "phot_ok", "wise_clean", "flag_both", "balance_ok"]


def candidates(d: pd.DataFrame, n: int = 200) -> pd.DataFrame:
    c = d[d.flag_ir].copy()
    c["rank_key"] = c.flag_both.astype(int) * 100 + c.w3_z.clip(upper=50) - c.r_z.clip(lower=-20).fillna(0)
    return c.sort_values("rank_key", ascending=False)[CANDIDATE_COLS].head(n).reset_index(drop=True)


def high_fmax(d: pd.DataFrame, n: int = 100) -> pd.DataFrame:
    """Galaxies whose W3/W4 could hide the largest share of their power (clean WISE, sane photometry)."""
    c = d[d.wise_clean & d.phot_ok].sort_values("fmax_300K", ascending=False)
    return c[CANDIDATE_COLS].head(n).reset_index(drop=True)
