"""Offline tests for Track D (fully covered Dyson spheres)."""
import numpy as np
import pandas as pd

from pipeline import physics as ph
from pipeline.track_d import analysis, limits, query

NAN = np.nan


def _row(fluxes_jy, name="J000000.00+000000.0", cntr=1, ra=10.0, dec=10.0, glat=40.0, snr_floor=5.0):
    """Build an AllWISE-like row from model flux densities.  WISE bands below 0.06/0.08 mJy -> upper limits."""
    lim = {"W1": 17.1, "W2": 15.7}
    row = {"designation": name, "cntr": cntr, "ra": ra, "dec": dec, "glon": 100.0, "glat": glat, "nb": 1, "na": 0,
           "cc_flags": "0000", "ext_flg": 0, "var_flg": "nnnn", "moon_lev": "0000", "w3rchi2": 1.0, "w4rchi2": 1.0}
    q = ""
    for b, mcol, ecol in analysis.BANDS:
        m = -2.5 * np.log10(fluxes_jy[b] / ph.BANDS[b]["zp_jy"])
        if b in ("J", "H", "Ks"):
            det = m < analysis.TMASS_LIMITS[b]
            row[mcol], row[ecol] = (m, 0.03) if det else (NAN, NAN)
            continue
        det = m < lim.get(b, 99)
        q += "A" if det else "U"
        row[mcol], row[ecol] = (m, 0.03) if det else (lim[b], NAN)
        row[f"w{b[1]}snr"] = 30 if det else 1
    row["ph_qual"] = q
    return row


def _bb(T, fbol):
    return {b: float(ph.greybody_fnu_jy(b, T, fbol)) for b, _, _ in analysis.BANDS}


def test_cool_blackbody_passes_and_hot_dust_star_fails():
    sphere = _bb(300, 3e-13)                                   # fully enclosed star, ~300 K
    agb = {b: _bb(300, 3e-13)[b] + _bb(1000, 3e-13)[b] + _bb(3000, 1e-12)[b] for b in sphere}  # photosphere + hot dust
    df = pd.DataFrame([_row(sphere, cntr=1), _row(agb, cntr=2, ra=50.0)])
    out = analysis.analyse(df, pd.DataFrame(columns=["cntr", "sep_arcsec"]))
    assert out[0]["tier"] == "clean", out[0]
    assert abs(out[0]["bb1"]["T_K"] - 300) <= 20
    assert out[1]["tier"] == "rejected"
    assert "2mass_detected" in out[1]["flags"] or "not_cool_blackbody" in out[1]["flags"]


def test_gaia_counterpart_rejects():
    df = pd.DataFrame([_row(_bb(300, 3e-13))])
    gaia = pd.DataFrame({"cntr": [1], "sep_arcsec": [0.8]})
    assert analysis.analyse(df, gaia)[0]["tier"] == "rejected"


def test_units_cover_sky():
    us = query.units()
    assert len(us) == 112 and abs(sum(query.area_deg2(u) for u in us) - 41253) < 1


def test_limits_reach_and_scaling():
    assert 3000 < limits.reach_pc(1.0, 300) < 6000      # Sun-like star, 300 K: a few kpc
    assert limits.reach_pc(0.02, 300) < limits.reach_pc(1.0, 300)
    assert abs(limits.poisson_upper_95(0) - 3.0) < 0.01
    n = limits.stars_within(10.0, 0.1)
    assert abs(n - 0.1 * 4 / 3 * np.pi * 1000) / n < 0.1   # nearly uniform inside 10 pc


def test_followup_season_and_aperture():
    import numpy as np
    import pandas as pd
    from pipeline.track_d import followup as f
    df = pd.DataFrame({"mjd": [0, 1, 2, 200, 201], "w1mpro": [15, 15.1, 14.9, 14.0, 14.0],
                       "w2mpro": [12, 12, 12, 12, 12]})
    s = f.season_stats(df)
    assert [r["n"] for r in s] == [3, 2] and s[1]["w1"] == 14.0
    img = np.zeros((21, 21)); img[10, 10] = 5.0
    flux, err, fl = f.aperture(img, np.ones_like(img), np.zeros((21, 21), int), 10.0, 10.0)
    assert abs(flux - 5.0) < 1e-9 and fl == 0
    b = f.bin_spectrum([{"lam_um": 3.3, "flux_mJy_raw": 1.0, "err_mJy_raw": 0.5, "ap_flags": 1 << 21},
                        {"lam_um": 3.31, "flux_mJy_raw": 3.0, "err_mJy_raw": 0.5, "ap_flags": 0}])
    assert b[0]["flux_mJy_raw"] == 2.0


def test_centroid_finds_offset_background_source():
    from pipeline.track_d import centroid as cen
    rng = np.random.default_rng(3)
    img = rng.normal(0, 1.0, (200, 200))
    s3 = cen.FWHM_ARCSEC[3] / cen.PIX_ARCSEC / 2.3548
    star = (100.0, 100.0)
    on_star = img + cen.gauss(img.shape, *star, 20.0, s3)
    off = img + cen.gauss(img.shape, 102.0, 100.0, 20.0, s3)  # 2 px = 2.75 arcsec off the star
    f_on, f_off = cen.fit_psf(on_star, *star, cen.FWHM_ARCSEC[3]), cen.fit_psf(off, *star, cen.FWHM_ARCSEC[3])
    err = cen.injection_errors(img, 20.0, cen.FWHM_ARCSEC[3], star, n=60)
    assert abs(f_on["x"] - 100) < 4 * err["sx_pix"] and abs(f_off["x"] - 102) < 4 * err["sx_pix"]
    assert 0.02 < err["sx_pix"] < 0.5 and err["n"] == 60
    d = cen.band_offsets({1: f_on, 3: f_off}, {1: star, 3: star})
    assert abs(d[3]["dx_minus_w1_arcsec"] - 2.75) < 1.0
