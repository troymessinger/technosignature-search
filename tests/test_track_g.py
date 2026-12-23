"""Track G (galaxy waste heat): offline tests with a synthetic galaxy population."""
import numpy as np
import pandas as pd
import pytest

from pipeline.track_g import analysis as an
from pipeline.track_g import fetch, run


def test_blackbody_band_fraction_peaks_near_12um_at_300K():
    assert an.band_fraction(12.2, 300) == pytest.approx(0.736, abs=0.01)
    assert an.band_fraction(12.0, 150) < an.band_fraction(12.0, 300)


def test_luminosity_distance():
    assert an.lum_dist_cm(np.array([0.1]))[0] / an.MPC == pytest.approx(460, rel=0.02)


def test_sql_slices():
    q = fetch.sql_for_slice(36)
    assert "s.ra >= 180.0 AND s.ra < 185.0" in q and "{" not in q
    assert run.parse_slices("0-2,5") == [0, 1, 2, 5]


def population(n=3000, seed=1):
    rng = np.random.default_rng(seed)
    z = rng.uniform(0.02, 0.12, n)
    lgm = rng.uniform(9.5, 11.5, n)
    sfr = 0.8 * (lgm - 10) + rng.normal(0, 0.3, n)
    sigma = 10 ** (2.0 + 0.3 * (lgm - 10) + rng.normal(0, 0.03, n))
    r50 = rng.uniform(2, 6, n)
    dl = an.lum_dist_cm(z)
    # optical: luminosity tied to sigma and size (a fundamental-plane-like law), small scatter
    log_lr = 10.0 + 2.0 * (np.log10(sigma) - 2) + rng.normal(0, 0.05, n)
    r_ab = -2.5 * np.log10(10 ** log_lr * an.L_SUN / (4 * np.pi * dl ** 2 * an.C / (an.R_LAM * 1e-4) * 3631 * an.JY))
    da_kpc = dl / (1 + z) ** 2 / an.MPC * 1e3
    def wmag(log_l, band):
        f = 10 ** log_l * an.L_SUN / (4 * np.pi * dl ** 2 * an.C / (an.WISE_LAM[band] * 1e-4))
        return -2.5 * np.log10(f / (an.WISE_F0[band] * an.JY))
    log_w3 = 8.6 + 0.9 * sfr + rng.normal(0, 0.1, n)
    log_w4 = log_w3 + 0.1 + rng.normal(0, 0.1, n)
    df = pd.DataFrame({
        "specObjID": [str(i) for i in range(n)], "objID": [str(10 ** 6 + i) for i in range(n)],
        "ra": rng.uniform(180, 185, n), "dec": rng.uniform(0, 5, n), "z": z,
        "veldisp": sigma, "veldispErr": 0.05 * sigma, "petroR50_r": r50 / da_kpc * 206264.806,
        "petroMag_r": r_ab, "petroMagErr_r": 0.01, "extinction_r": 0.0, "modelMag_g": r_ab + 0.7,
        "modelMag_r": r_ab, "extinction_g": 0.0, "fracDeV_r": rng.uniform(0, 1, n),
        "lgm_tot_p50": lgm, "sfr_tot_p50": sfr, "sfr_tot_p16": sfr - 0.2, "sfr_tot_p84": sfr + 0.2,
        "bptclass": 1, "h_alpha_flux": 100.0, "h_alpha_flux_err": 5.0, "h_beta_flux": 30.0, "h_beta_flux_err": 3.0,
        "match_dist": 0.5, "wise_cntr": np.arange(n) + 1.0, "w1mpro": r_ab - 3.7 + rng.normal(0, 0.1, n), "w1sigmpro": 0.03, "w2mpro": 13.0,
        "w2sigmpro": 0.03, "w3mpro": wmag(log_w3, "w3"), "w3sigmpro": 0.05, "w3snr": 20.0,
        "w4mpro": wmag(log_w4, "w4"), "w4sigmpro": 0.1, "w4snr": 8.0, "cc_flags": "0000", "ext_flg": 0, "nb": 1,
    })
    return df, wmag


def test_injected_starlight_capture_is_flagged_and_balances():
    df, wmag = population()
    d0 = an.derive(df)
    i = 7
    # Capture 60% of the starlight: optical down by 0.4 dex, re-emit it at 300 K in W3/W4.
    lstar = 10 ** d0.log_Lstar[i]
    f = 0.6
    waste = f * lstar  # captured power = f x the original starlight
    df.loc[i, "petroMag_r"] += -2.5 * np.log10(1 - f)
    df.loc[i, "w1mpro"] += -2.5 * np.log10(1 - f)  # W1 is starlight too
    # A shredded SDSS photometric object: r far too faint while W1 still sees the whole galaxy.
    k = 23
    df.loc[k, "petroMag_r"] += 2.5
    df.loc[k, "w3mpro"] -= 1.0
    w3 = 10 ** d0.log_nuLw3[i] + waste * an.band_fraction(an.WISE_LAM["w3"], 300)
    w4 = 10 ** d0.log_nuLw4[i] + waste * an.band_fraction(an.WISE_LAM["w4"], 300)
    df.loc[i, "w3mpro"] = wmag(np.log10(w3), "w3")[i]
    df.loc[i, "w4mpro"] = wmag(np.log10(w4), "w4")[i]
    # And an AGN with the same infrared excess must not be a candidate.
    j = 11
    df.loc[j, "w3mpro"] = df.loc[i, "w3mpro"] - 0.5
    df.loc[j, "bptclass"] = 4
    d = an.select(an.excesses(an.derive(df)))
    assert d.flag_both[i] and d.balance_ok[i]
    before = an.excesses(d0).r_deficit_dex[i]
    assert d.r_deficit_dex[i] - before == pytest.approx(np.log10(1 - f), abs=0.05)
    assert not d.flag_ir[j]
    assert not d.phot_ok[k] and not d.flag_ir[k]
    assert d.flag_both.sum() <= 3  # the injected galaxy, plus at most a couple of noise outliers
    c = an.candidates(d)
    assert c.specObjID.iloc[0] == str(i)
    s = an.summary(d)
    assert s["all_matched"]["galaxies"] == len(df) and s["galaxies"] < len(df) and s["balance_ok"] >= 1


def test_fmax_is_a_hard_upper_bound():
    df, _ = population(500)
    d = an.derive(df)
    assert ((d.fmax_any >= d.fmax_300K - 1e-12) & (d.fmax_any < 1)).all()


def test_saved_positions_keep_full_precision(tmp_path):
    df = pd.DataFrame({"specObjID": ["1"], "ra": [139.335095], "dec": [-8.391493], "z": [0.1419999]})
    run.save_table(df, tmp_path / "t.csv")
    back = pd.read_csv(tmp_path / "t.csv")
    assert back.ra[0] == pytest.approx(139.335095, abs=1e-6) and back.dec[0] == pytest.approx(-8.391493, abs=1e-6)
    assert back.z[0] == pytest.approx(0.142)
