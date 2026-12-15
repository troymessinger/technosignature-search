"""White dwarf photospheres, infrared excess, waste-heat sensitivity and ZTF dips (pure numpy, testable offline).

Photosphere.  A blackbody at the catalogue Teff (pure-H solution; pure-He when H is missing), scaled to the
Gaia BP, G and RP fluxes.  In the near/mid-infrared a white dwarf is on its Rayleigh-Jeans tail, where a
blackbody is good to ~10-15 % for DA and DB atmospheres hotter than ~5000 K (cooler H-rich WDs have
collision-induced absorption, which lowers the infrared flux and so can only hide an excess).  A 15 % model
floor is added in quadrature.

Excess.  A band counts when it is a real detection (ph_qual A/B, W3/W4 also S/N >= 5), observed/predicted
>= 1.3 and chi = (obs - pred) / sigma >= 3.  A source has an excess with >= 2 such bands, or one mid-infrared
band at chi >= 5 (a 300 K structure shows only in W3/W4).  The excess (obs - pred) is fitted with one
blackbody, 150-3000 K, non-detections as upper limits.

Classes.  T_ex >= 1800 K looks like a cool companion (M/L dwarf) or a blended star; 700-1800 K is the regime of
the known natural dusty debris disks (inner edge at the dust sublimation temperature); T_ex < 700 K is where
waste heat from a structure around the white dwarf would sit (Track A/D reasoning: chips and radiators run at
~300-400 K).  A class is a description of the spectrum, never a verdict.
"""
from __future__ import annotations

import math

import numpy as np
import pandas as pd

from pipeline import physics as ph

# Gaia DR3 Vega zero points and effective wavelengths (SVO Filter Profile Service, GAIA3.*).
GAIA = {"BP": (0.503575, 3552.01), "G": (0.582239, 3228.75), "RP": (0.761996, 2554.95)}
IR = [("J", "j_m_2mass", "j_msig_2mass"), ("H", "h_m_2mass", "h_msig_2mass"), ("Ks", "k_m_2mass", "k_msig_2mass"),
      ("W1", "w1mpro", "w1sigmpro"), ("W2", "w2mpro", "w2sigmpro"), ("W3", "w3mpro", "w3sigmpro"), ("W4", "w4mpro", "w4sigmpro")]
NU_IR = np.array([ph.nu_hz(b) for b, _, _ in IR])
MODEL_FLOOR = 0.15
GAIA_FLOOR = 0.03
CAL_FLOOR = 0.05
MATCH_ARCSEC = 2.0
SENS_5SIG_MJY = {"W1": 0.054, "W2": 0.071, "W3": 0.73, "W4": 5.0}   # AllWISE typical 5-sigma (Cutri et al. 2013)
TMASS_LIMITS = {"J": 16.9, "H": 16.0, "Ks": 15.3}
T_EX_GRID = np.unique(np.round(np.geomspace(150.0, 3000.0, 60)))
WASTE_HEAT_T = (300.0, 500.0, 700.0, 1000.0)
F_LEVELS = (0.01, 0.1, 0.5, 0.9)


def _f(x):
    try:
        x = float(x)
    except (TypeError, ValueError):
        return np.nan
    return x


def teff(row) -> tuple[float, str]:
    th, the = _f(row.get("TeffH")), _f(row.get("TeffHe"))
    if np.isfinite(th):
        return th, "H"
    if np.isfinite(the):
        return the, "He"
    return np.nan, ""


def photosphere(row):
    """(Teff, solid angle [sr], predicted Jy in J..W4, bolometric flux W m^-2) or None."""
    T, atm = teff(row)
    if not np.isfinite(T) or T <= 0:
        return None
    fl, er, sh = [], [], []
    for b, (lam, zp) in GAIA.items():
        m, e = _f(row.get(f"{b}mag" if b != "G" else "Gmag")), _f(row.get(f"e_{b}mag" if b != "G" else "e_Gmag"))
        if not np.isfinite(m):
            continue
        F = zp * 10 ** (-0.4 * m)
        fl.append(F)
        er.append(F * math.hypot(np.nan_to_num(e, nan=0.02) * math.log(10) / 2.5, GAIA_FLOOR))
        sh.append(ph.planck_nu(ph.C / (lam * 1e-6), T) / ph.JY)
    if not fl:
        return None
    fl, er, sh = map(np.array, (fl, er, sh))
    w = 1 / er**2
    omega = float(np.sum(w * fl * sh) / np.sum(w * sh**2))
    pred = omega * ph.planck_nu(NU_IR, T) / ph.JY
    fbol = omega * ph.SIGMA_SB * T**4 / math.pi
    return T, atm, omega, pred, fbol


def ir_photometry(row):
    """Observed Jy, error Jy, detected mask, S/N for J..W4.  Non-detections: flux = 95 % upper limit."""
    f, e, det, snr = np.zeros(7), np.zeros(7), np.zeros(7, bool), np.zeros(7)
    q = str(row.get("ph_qual") or "UUUU")
    for i, (b, mc, ec) in enumerate(IR):
        m, s = _f(row.get(mc)), _f(row.get(ec))
        if i < 3:
            if not np.isfinite(m):
                f[i] = ph.mag_to_jy(TMASS_LIMITS[b], b)
                continue
            det[i] = np.isfinite(s)
        else:
            if not np.isfinite(m):
                f[i] = SENS_5SIG_MJY[b] * 1e-3
                continue
            sn = _f(row.get(f"w{i - 2}snr"))
            snr[i] = sn if np.isfinite(sn) else 0
            det[i] = len(q) == 4 and q[i - 3] in "AB" and np.isfinite(s) and (i < 5 or snr[i] >= 5)
        f[i] = ph.mag_to_jy(m, b)
        if det[i]:
            e[i] = ph.mag_err_to_jy_err(m, s, b)
    e = np.sqrt(e**2 + (CAL_FLOOR * f) ** 2)
    return f, e, det, snr


SHAPES = np.pi * ph.planck_nu(NU_IR[None, :], T_EX_GRID[:, None]) / (ph.SIGMA_SB * T_EX_GRID[:, None] ** 4) / ph.JY


def fit_excess(resid, err, det, ulim):
    """One blackbody to the excess.  `ulim` = upper limit on excess for undetected bands."""
    best = (np.inf, np.nan, 0.0)
    if det.sum() == 0:
        return {"chi2": None, "T_K": None, "F_bol_wm2": 0.0}
    for k, s in enumerate(SHAPES):
        w = 1 / err[det] ** 2
        a = max(float(np.sum(w * resid[det] * s[det]) / np.sum(w * s[det] ** 2)), 0.0)
        m = a * s
        c = float(np.sum(((resid[det] - m[det]) / err[det]) ** 2))
        over = (~det) & (m > ulim) & (ulim > 0)
        c += float(np.sum(((m[over] - ulim[over]) / (0.5 * ulim[over])) ** 2))
        if c < best[0]:
            best = (c, float(T_EX_GRID[k]), a)
    return {"chi2": round(best[0], 2), "T_K": best[1], "F_bol_wm2": float(f"{best[2]:.4g}")}


def excess_class(T):
    if T is None or not np.isfinite(T):
        return "unfit"
    if T >= 1800:
        return "companion_like"
    if T >= 700:
        return "warm_dust_like"
    return "waste_heat_compatible"


def f_min(thr_jy: dict, fbol: float, T: float) -> float:
    """Smallest covering fraction f whose energy-balanced re-emission at T (all intercepted power) would exceed
    the detection threshold in at least one WISE band.  Excess = greybody(T, f/(1-f) * F_obs)."""
    best = 1.0
    for b, thr in thr_jy.items():
        per = ph.greybody_fnu_jy(b, T, fbol)   # Jy per unit (f / (1 - f))
        if per <= 0:
            continue
        q = thr / per
        best = min(best, q / (1 + q))
    return best


def thresholds(pred, f, e, det, matched):
    """Excess needed for a detection in each WISE band: the 5-sigma survey limit, or (when the WD itself is
    detected) the larger of 3 sigma (W1/W2; 5 sigma in W3/W4) and 30 % of the photosphere, as in `analyse`."""
    out = {}
    for i, b in enumerate(("W1", "W2", "W3", "W4"), start=3):
        s = SENS_5SIG_MJY[b] * 1e-3
        if matched and det[i]:
            k = 3.0 if i < 5 else 5.0
            s = max(s, k * math.hypot(e[i], MODEL_FLOOR * pred[i]), 0.3 * pred[i])
        out[b] = s
    return out


def neighbour_flags(g_wd, nbrs: pd.DataFrame | None, n_wise_6: int, wise) -> list[str]:
    flags = []
    if nbrs is not None and len(nbrs):
        near = nbrs[nbrs.sep_arcsec < 6.0]
        if len(near[near.phot_g_mean_mag < g_wd + 2.0]) or len(near[near.sep_arcsec < 3.0]):
            flags.append("gaia_neighbour_within_6arcsec")
    if n_wise_6 > 1:
        flags.append("second_wise_source_within_6arcsec")
    if wise is not None:
        if int(_f(wise.get("nb")) or 1) > 1:
            flags.append("wise_blended")
        cc = str(wise.get("cc_flags") or "0000")
        if cc.strip("0") != "":
            flags.append("wise_artefact_flag")
        if int(np.nan_to_num(_f(wise.get("ext_flg")))) > 0:
            flags.append("wise_extended")
        ml = str(wise.get("moon_lev") or "0000")
        if len(ml) == 4 and any(ch.isdigit() and int(ch) >= 5 for ch in ml):
            flags.append("moon_contamination_possible")
    return flags


REJECT = {"gaia_neighbour_within_6arcsec", "second_wise_source_within_6arcsec", "wise_blended", "wise_artefact_flag",
          "wise_extended"}


def tier(flags) -> str:
    s = set(flags)
    if s & REJECT:
        return "rejected"
    return "flagged" if s else "clean"


def wise_density_per_arcsec2(wise: pd.DataFrame, n_wd: int, radius_arcsec: float = 6.0) -> float:
    """Surface density of AllWISE sources around the targets, from a (control) 6-arcsec cone table."""
    return float(len(wise)) / (max(n_wd, 1) * math.pi * radius_arcsec**2)


def analyse(wd: pd.DataFrame, wise: pd.DataFrame, nbrs: pd.DataFrame | None = None, density: float | None = None):
    """Return (excess sources, sensitivity counts, stats).  `density` (AllWISE sources per arcsec^2, from the
    offset control) gives each source the chance that an unrelated AllWISE source lies as close as the match."""
    if len(wise):
        wise = wise.sort_values("sep_arcsec")
        n6 = wise.groupby("wid").size()
        best = wise[wise.sep_arcsec <= MATCH_ARCSEC].drop_duplicates("wid").set_index("wid")
    else:
        n6, best = pd.Series(dtype=int), pd.DataFrame()
    nb_groups = dict(tuple(nbrs.groupby("wid"))) if nbrs is not None and len(nbrs) else {}
    sens = {f"{int(T)}K": {f"f<={fl}": 0 for fl in F_LEVELS} for T in WASTE_HEAT_T}
    stats = {"white_dwarfs": int(len(wd)), "no_teff": 0, "allwise_matched": 0, "excess": 0}
    out = []
    for _, row in wd.iterrows():
        p = photosphere(row)
        if p is None:
            stats["no_teff"] += 1
            continue
        T, atm, omega, pred, fbol = p
        wid = int(row["GaiaEDR3"])
        matched = wid in best.index
        w = best.loc[wid] if matched else None
        if matched:
            stats["allwise_matched"] += 1
            f, e, det, snr = ir_photometry(w)
        else:
            f = np.array([ph.mag_to_jy(TMASS_LIMITS[b], b) for b in ("J", "H", "Ks")] +
                         [SENS_5SIG_MJY[b] * 1e-3 for b in ("W1", "W2", "W3", "W4")])
            e, det, snr = np.zeros(7), np.zeros(7, bool), np.zeros(7)
        thr = thresholds(pred, f, e, det, matched)
        for Tw in WASTE_HEAT_T:
            fm = f_min(thr, fbol, Tw)
            for fl in F_LEVELS:
                if fm <= fl:
                    sens[f"{int(Tw)}K"][f"f<={fl}"] += 1
        if not matched:
            continue
        sig = np.sqrt(e**2 + (MODEL_FLOOR * pred) ** 2)
        chi = (f - pred) / sig
        ratio = f / pred
        exb = [IR[i][0] for i in range(7) if det[i] and chi[i] >= 3 and ratio[i] >= 1.3]
        mid = [IR[i][0] for i in (5, 6) if det[i] and chi[i] >= 5 and ratio[i] >= 1.3]
        if not (len(exb) >= 2 or mid):
            continue
        stats["excess"] += 1
        resid = f - pred
        ulim = np.where(det, 0.0, np.maximum(f - pred, 0.0))
        fit = fit_excess(resid, sig, det, ulim)
        cls = excess_class(fit["T_K"])
        flags = neighbour_flags(_f(row.get("Gmag")), nb_groups.get(wid), int(n6.get(wid, 0)), w)
        if len(exb) < 2:
            flags.append("single_band_excess")
        if abs(_f(row.get("GLAT"))) < 10:
            flags.append("galactic_plane")
        plx, eplx = _f(row.get("Plx")), _f(row.get("e_Plx"))
        if not (np.isfinite(plx) and np.isfinite(eplx) and plx / eplx >= 5):
            flags.append("parallax_snr_below_5")
        if _f(row.get("Pwd")) < 0.9:
            flags.append("pwd_below_0.9")
        if T < 5000:
            flags.append("cool_wd_model_uncertain")
        if pred[3] < SENS_5SIG_MJY["W1"] * 1e-3 and pred[4] < SENS_5SIG_MJY["W2"] * 1e-3:
            flags.append("photosphere_below_wise_limit")   # WISE cannot see the WD itself: a chance match fits too
        p_chance = None
        if density is not None:
            p_chance = 1 - math.exp(-math.pi * float(w["sep_arcsec"]) ** 2 * density)
            if p_chance > 0.01:
                flags.append("chance_alignment_possible")
        out.append({
            "gaia_id": str(wid), "wdj": str(row.get("WDJname", "")), "ra": round(_f(row["RAdeg"]), 6),
            "dec": round(_f(row["DEdeg"]), 6), "pmra": _r(row.get("pmRA")), "pmdec": _r(row.get("pmDE")), "glat": round(_f(row.get("GLAT")), 3), "G": _r(row.get("Gmag")),
            "plx_mas": _r(plx), "dist_pc": _r(1000 / plx) if plx > 0 else None, "pwd": _r(row.get("Pwd")),
            "teff_K": round(T), "atm": atm, "allwise": str(w["designation"]), "wise_sep_arcsec": _r(w["sep_arcsec"]),
            "p_chance": None if p_chance is None else round(p_chance, 4),
            "ph_qual": str(w["ph_qual"]), "excess_bands": exb,
            "obs_over_pred": {IR[i][0]: _r(ratio[i]) for i in range(7) if det[i]},
            "chi": {IR[i][0]: _r(chi[i]) for i in range(7) if det[i]},
            "excess_fit": fit, "L_ex_over_L_wd": _r(fit["F_bol_wm2"] / fbol) if fbol > 0 else None,
            "class": cls, "flags": flags, "tier": tier(flags),
        })
    return out, sens, stats


def _r(x, n=3):
    x = _f(x)
    return None if not np.isfinite(x) else round(x, n)


# ---------- ZTF dips ----------

DIP_MIN_MAG = 0.15     # 13 % flux drop
DIP_SIGMA = 5.0


def dips(lc: pd.DataFrame) -> dict:
    """Deep faint-going outliers per ZTF object (oid).  A structure transiting a white dwarf (radius ~ Earth)
    would block a large fraction of its light; debris transits (WD 1145+017) and eclipsing binaries do too."""
    res = {"n_points": int(len(lc)), "objects": []}
    if lc.empty:
        return res
    for (oid, filt), g in lc.groupby(["oid", "filtercode"]):
        if len(g) < 20:
            continue
        m = g["mag"].to_numpy(float)
        e = g["magerr"].to_numpy(float)
        t = g["mjd"].to_numpy(float)
        med = float(np.median(m))
        mad = 1.4826 * float(np.median(np.abs(m - med)))
        dm = m - med
        thr = np.maximum(DIP_MIN_MAG, DIP_SIGMA * np.sqrt(e**2 + mad**2))
        d = dm > thr
        nights = np.unique(np.floor(t[d]))
        res["objects"].append({"oid": int(oid), "filter": str(filt), "n": int(len(g)), "median_mag": round(med, 3),
                               "mad_mag": round(mad, 4), "n_dip": int(d.sum()), "dip_nights": int(len(nights)),
                               "max_depth_frac": round(float(1 - 10 ** (-0.4 * dm.max())), 3) if len(dm) else None,
                               "dip_mjd": [round(x, 4) for x in t[d][:20]]})
    return res


def dip_flags(res: dict) -> list[str]:
    objs = res["objects"]
    rep = [o for o in objs if o["n_dip"] >= 3 and o["dip_nights"] >= 2 and o["n_dip"] <= 0.3 * o["n"]]
    flags = []
    if rep:
        flags.append("repeated_deep_dips")
        if len({o["filter"] for o in rep}) >= 2:
            flags.append("dips_in_two_filters")
        if all(o["median_mag"] > 19.5 for o in rep):
            flags.append("near_ztf_limit")
    if any(o["mad_mag"] > 0.1 for o in objs):
        flags.append("high_scatter")
    return flags
