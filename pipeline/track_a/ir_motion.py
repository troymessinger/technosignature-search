"""Infrared proper-motion check: does the WISE source move with the Gaia star?

A background dusty galaxy or AGN that happens to sit behind a star stays put, while the star moves.
CatWISE2020 measured positions and proper motions from W1/W2 images spanning 2010-2018 (positions at
epoch MJD 57170, 2015.4). If the CatWISE source moves like the Gaia star and sits where the star was in
2015.4, the W1/W2 light comes from the star.

What it can and cannot tell:
  * It tests the excess only when the excess shows in W1/W2 (chi_W2 >= 3). For an excess in W3/W4 only,
    W1/W2 are dominated by the star's photosphere, so co-motion is expected either way and the test is
    "uninformative" for the excess (it still catches a wrong cross-match).
  * It needs the star to move: when the Gaia motion over 2010-2018 is small compared with the CatWISE
    errors, a stationary background source looks the same ("star_too_slow").
  * CatWISE motions carry systematic errors of several mas/yr (Marocco et al. 2021), so a floor of
    SYS_MASYR is added per axis.
"""
from __future__ import annotations

import math

CATWISE_EPOCH_YR = 2015.4  # MJD 57170
GAIA_EPOCH_YR = 2016.0  # DR3
SYS_MASYR = 10.0  # per-axis systematic floor for CatWISE proper motions
MAX_OFFSET_ARCSEC = 1.0


def assess(gaia: dict, catwise: dict | None, chi_w2: float | None = None) -> dict:
    """gaia: ra, dec (deg, epoch 2016.0), pmra, pmdec, pmra_error, pmdec_error (mas/yr).
    catwise: ra, dec (deg, epoch 2015.4), pmra, pmdec, sigpmra, sigpmdec (arcsec/yr, as IRSA serves them).
    Returns a dict with the measured differences and a verdict."""
    out = {"chi_W2": chi_w2}
    if not catwise:
        out["verdict"] = "no_catwise_source"
        return out
    dt = CATWISE_EPOCH_YR - GAIA_EPOCH_YR
    cosd = math.cos(math.radians(gaia["dec"]))
    # Gaia position moved back to the CatWISE epoch, then the offset of the CatWISE source from it.
    ra_g = gaia["ra"] + gaia["pmra"] * dt / 3.6e6 / cosd
    dec_g = gaia["dec"] + gaia["pmdec"] * dt / 3.6e6
    dx = (catwise["ra"] - ra_g) * cosd * 3600.0
    dy = (catwise["dec"] - dec_g) * 3600.0
    offset = math.hypot(dx, dy)
    cw = (1000.0 * catwise["pmra"], 1000.0 * catwise["pmdec"])
    cw_err = (1000.0 * catwise["sigpmra"], 1000.0 * catwise["sigpmdec"])
    g = (gaia["pmra"], gaia["pmdec"])
    g_err = (gaia.get("pmra_error") or 0.0, gaia.get("pmdec_error") or 0.0)
    sig = [math.sqrt(cw_err[i] ** 2 + g_err[i] ** 2 + SYS_MASYR ** 2) for i in (0, 1)]
    dpm_sigma = math.hypot((cw[0] - g[0]) / sig[0], (cw[1] - g[1]) / sig[1])
    pm_g = math.hypot(*g)
    # kappa: fraction of the Gaia motion the WISE source shares (1 = moves with the star, 0 = stationary)
    kappa = (cw[0] * g[0] + cw[1] * g[1]) / pm_g**2 if pm_g > 0 else float("nan")
    # Can a stationary source be told apart? Compare the Gaia motion with the CatWISE error along it.
    stationary_sigma = math.hypot(g[0] / sig[0], g[1] / sig[1])
    out.update({
        "catwise_offset_arcsec": round(offset, 3),
        "catwise_pm_masyr": [round(v, 1) for v in cw], "catwise_pm_err_masyr": [round(v, 1) for v in cw_err],
        "gaia_pm_masyr": [round(v, 2) for v in g],
        "pm_difference_sigma": round(dpm_sigma, 2), "kappa": round(kappa, 3),
        "stationary_rejected_sigma": round(stationary_sigma, 2),
    })
    if offset > MAX_OFFSET_ARCSEC or dpm_sigma > 3.0:
        verdict = "mismatch"
    elif stationary_sigma < 3.0:
        verdict = "star_too_slow"
    else:
        verdict = "comoving"
    out["verdict"] = verdict
    out["tests_excess"] = bool(chi_w2 is not None and chi_w2 >= 3.0)
    if verdict == "comoving" and not out["tests_excess"]:
        out["note"] = ("W1/W2 source moves with the star, but the excess is not seen in W1/W2 "
                       "(or chi_W2 unknown), so this does not rule out a background source in W3/W4.")
    return out


def catwise_query(ra: float, dec: float, radius_arcsec: float = 5.0) -> str:
    return ("SELECT source_name, ra, dec, pmra, pmdec, sigpmra, sigpmdec, w1mpro, w2mpro, ab_flags, cc_flags "
            "FROM catwise_2020 WHERE CONTAINS(POINT('ICRS', ra, dec), "
            f"CIRCLE('ICRS', {ra:.6f}, {dec:.6f}, {radius_arcsec / 3600:.6f})) = 1")


def allwise_profile_query(ra: float, dec: float, radius_arcsec: float = 3.0) -> str:
    """Profile-fit reduced chi2 per band: values well above ~1-2 in W3/W4 hint that the source there is
    extended or blended, as a background galaxy would be."""
    return ("SELECT designation, ra, dec, w1rchi2, w2rchi2, w3rchi2, w4rchi2, nb, na, ext_flg "
            "FROM allwise_p3as_psd WHERE CONTAINS(POINT('ICRS', ra, dec), "
            f"CIRCLE('ICRS', {ra:.6f}, {dec:.6f}, {radius_arcsec / 3600:.6f})) = 1")
