"""Blackbody fits and mimic checks for Track D sources (pure numpy, testable offline).

Model.  A near-complete swarm re-emits all of the star's power from its outermost layer, so the
spectrum is close to one blackbody at 200-600 K, possibly two (e.g. radiators plus arrays, or two
Matrioshka layers).  We fit one and two blackbodies with 150 K <= T <= 700 K to 2MASS J,H,Ks and WISE W1-W4,
using non-detections as 95 % upper limits.  A source passes when the best cool fit is statistically
acceptable.  Natural mimics usually fail it: dusty AGB/post-AGB stars and YSOs have hot (>= 1000 K) dust
or a stellar photosphere that shows in 2MASS/W1/W2; AGN have power-law spectra rising into W1/W2.
Power-law fits are recorded for comparison.
"""
from __future__ import annotations

import itertools
import math

import numpy as np
import pandas as pd

from pipeline import physics as ph

BANDS = [("J", "j_m_2mass", "j_msig_2mass"), ("H", "h_m_2mass", "h_msig_2mass"), ("Ks", "k_m_2mass", "k_msig_2mass"),
         ("W1", "w1mpro", "w1sigmpro"), ("W2", "w2mpro", "w2sigmpro"), ("W3", "w3mpro", "w3sigmpro"),
         ("W4", "w4mpro", "w4sigmpro")]
NU = np.array([ph.nu_hz(b) for b, _, _ in BANDS])
T_GRID = np.arange(150.0, 701.0, 10.0)
CAL_FLOOR = 0.05          # fractional calibration error added in quadrature
TMASS_LIMITS = {"J": 16.9, "H": 16.0, "Ks": 15.3}  # approx. 2MASS PSC 95 % completeness (Skrutskie et al. 2006)
AT_WISE_5SIG_MJY = {"W3": 0.73, "W4": 5.0}          # AllWISE typical 5-sigma point-source sensitivity (Cutri et al. 2013)


def photometry(row) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Return flux (Jy), error (Jy) and a detected mask for J,H,Ks,W1..W4.  Undetected: flux = 95 % upper limit."""
    f, e, det = np.zeros(7), np.zeros(7), np.zeros(7, bool)
    ph_qual = str(row.get("ph_qual", "UUUU"))
    for i, (b, mcol, ecol) in enumerate(BANDS):
        m, s = row.get(mcol), row.get(ecol)
        if i < 3:  # 2MASS: missing means not detected; use the survey limit
            if m is None or not np.isfinite(m):
                f[i] = ph.mag_to_jy(TMASS_LIMITS[b], b)
                continue
            det[i] = s is not None and np.isfinite(s)
        else:
            q = ph_qual[i - 3] if len(ph_qual) == 4 else "U"
            det[i] = q in "ABC" and s is not None and np.isfinite(s)
        f[i] = ph.mag_to_jy(m, b)
        e[i] = ph.mag_err_to_jy_err(m, s, b) if det[i] else 0.0
    e = np.sqrt(e**2 + (CAL_FLOOR * f) ** 2)
    return f, e, det


def _chi2(model, f, e, det):
    c = np.sum(((f[det] - model[det]) / e[det]) ** 2)
    over = (~det) & (model > f)   # upper limit is ~2 sigma: penalise exceedance in units of f/2
    c += np.sum(((model[over] - f[over]) / (0.5 * f[over])) ** 2)
    return float(c)


def _bb_shapes(T):
    return np.pi * ph.planck_nu(NU[None, :], np.atleast_1d(T)[:, None]) / (ph.SIGMA_SB * np.atleast_1d(T)[:, None] ** 4) / ph.JY


SHAPES = _bb_shapes(T_GRID)   # flux in Jy per W m^-2 of bolometric flux, shape (nT, 7)


def _amp(shape, f, e, det):
    w = 1.0 / e[det] ** 2
    a = np.sum(w * f[det] * shape[det]) / np.sum(w * shape[det] ** 2)
    return max(a, 0.0)


def fit_one_bb(f, e, det):
    best = (np.inf, None, None)
    for k, s in enumerate(SHAPES):
        a = _amp(s, f, e, det)
        c = _chi2(a * s, f, e, det)
        if c < best[0]:
            best = (c, T_GRID[k], a)
    return {"chi2": best[0], "T_K": float(best[1]), "F_bol_wm2": float(best[2])}


def fit_two_bb(f, e, det):
    best = (np.inf, None)
    idx = range(0, len(T_GRID), 2)
    for i, j in itertools.combinations(idx, 2):
        A = np.stack([SHAPES[i][det], SHAPES[j][det]], 1) / e[det][:, None]
        a, *_ = np.linalg.lstsq(A, f[det] / e[det], rcond=None)
        a = np.clip(a, 0, None)
        c = _chi2(a[0] * SHAPES[i] + a[1] * SHAPES[j], f, e, det)
        if c < best[0]:
            best = (c, (T_GRID[i], T_GRID[j], a[0], a[1]))
    t1, t2, a1, a2 = best[1]
    return {"chi2": best[0], "T1_K": float(t1), "T2_K": float(t2), "F_bol_wm2": float(a1 + a2)}


def fit_power_law(f, e, det):
    """F_nu proportional to nu^-alpha through the WISE bands (AGN-like)."""
    best = (np.inf, None)
    for alpha in np.arange(0.0, 6.01, 0.1):
        s = (NU / NU[5]) ** (-alpha)
        a = _amp(s, f, e, det)
        c = _chi2(a * s, f, e, det)
        if c < best[0]:
            best = (c, alpha)
    return {"chi2": best[0], "alpha": round(float(best[1]), 2)}


def chi2_threshold(dof: int) -> float:
    """About a 3-sigma (p ~ 0.003) acceptance threshold for chi2 with dof degrees of freedom."""
    dof = max(dof, 1)
    return dof + 3.0 * math.sqrt(2.0 * dof) + 2.0


def hot_dog_colours(row) -> bool:
    """Eisenhardt et al. 2012 'W1W2-dropout' colours of hot dust-obscured galaxies (Vega)."""
    w1, w2, w3, w4 = (row[c] for c in ("w1mpro", "w2mpro", "w3mpro", "w4mpro"))
    return bool(w1 > 17.4 and ((w4 < 7.7 and w2 - w4 > 8.2) or (w3 < 10.6 and w2 - w4 > 6.5)))


def analyse(df: pd.DataFrame, gaia: pd.DataFrame, cluster_radius_arcmin: float = 10.0) -> list[dict]:
    """Fit every pre-selected source and attach mimic flags.  Returns one dict per source."""
    near = gaia.groupby("cntr")["sep_arcsec"].min() if len(gaia) else pd.Series(dtype=float)
    out = []
    ra, dec = np.radians(df["ra"].to_numpy()), np.radians(df["dec"].to_numpy())
    for k, (_, row) in enumerate(df.iterrows()):
        f, e, det = photometry(row)
        ndet = int(det.sum())
        one, two, pl = fit_one_bb(f, e, det), fit_two_bb(f, e, det), fit_power_law(f, e, det)
        cool_ok = min(one["chi2"] - chi2_threshold(ndet - 2), two["chi2"] - chi2_threshold(ndet - 4)) <= 0
        # neighbours in the same colour selection (young clusters, star-forming regions)
        cosd = (np.sin(dec[k]) * np.sin(dec) + np.cos(dec[k]) * np.cos(dec) * np.cos(ra - ra[k]))
        n_cluster = int(np.sum(np.degrees(np.arccos(np.clip(cosd, -1, 1))) * 60 < cluster_radius_arcmin)) - 1
        g_sep = float(near.get(row["cntr"], np.nan))
        flags = []
        if np.isfinite(g_sep) and g_sep < 3.0:
            flags.append("gaia_within_3arcsec")
        if any(det[:3]):
            flags.append("2mass_detected")
        if not cool_ok:
            flags.append("not_cool_blackbody")
        if abs(row["glat"]) < 5:
            flags.append("galactic_plane")
        if n_cluster >= 2:
            flags.append("clustered")
        vf = str(row.get("var_flg", "nnnn"))
        if any(ch.isdigit() and int(ch) >= 6 for ch in vf[:2]):
            flags.append("wise_variable")
        if int(row.get("nb", 1) or 1) > 1:
            flags.append("blended")
        if (row.get("w3rchi2", 0) or 0) > 3 or (row.get("w4rchi2", 0) or 0) > 3:
            flags.append("poor_psf_fit")
        ml = str(row.get("moon_lev", "0000"))
        if len(ml) == 4 and any(ch.isdigit() and int(ch) >= 5 for ch in ml[2:]):
            flags.append("moon_contamination_possible")
        if hot_dog_colours(row):
            flags.append("hot_dog_colours")
        if pl["chi2"] + 2 < min(one["chi2"], two["chi2"]):
            flags.append("power_law_preferred")
        out.append({
            "designation": str(row["designation"]), "cntr": int(row["cntr"]),
            "ra": float(row["ra"]), "dec": float(row["dec"]), "glon": float(row["glon"]), "glat": float(row["glat"]),
            "W1": _r(row["w1mpro"]), "W2": _r(row["w2mpro"]), "W3": _r(row["w3mpro"]), "W4": _r(row["w4mpro"]),
            "ph_qual": str(row["ph_qual"]), "n_det": ndet,
            "bb1": _rd(one), "bb2": _rd(two), "power_law": _rd(pl),
            "gaia_nearest_arcsec": None if not np.isfinite(g_sep) else round(g_sep, 2),
            "n_cluster_10arcmin": n_cluster, "flags": flags, "tier": tier(flags),
        })
    return out


REJECT = {"gaia_within_3arcsec", "not_cool_blackbody", "2mass_detected"}
CAUTION = {"galactic_plane", "clustered", "wise_variable", "blended", "poor_psf_fit", "moon_contamination_possible",
           "power_law_preferred"}


def tier(flags) -> str:
    """'rejected': fails the physical definition (optical/near-IR counterpart or not a cool blackbody).
    'flagged': passes but sits where natural mimics dominate.  'clean': passes every automatic check
    (still almost certainly natural or extragalactic; see docs/cautions.md)."""
    s = set(flags)
    if s & REJECT:
        return "rejected"
    if s & CAUTION:
        return "flagged"
    return "clean"


def _r(x):
    return None if x is None or not np.isfinite(x) else round(float(x), 3)


def _rd(d):
    return {k: (round(v, 3) if isinstance(v, float) and k != "F_bol_wm2" else (float(f"{v:.4g}") if k == "F_bol_wm2" else v))
            for k, v in d.items()}
