"""Offline tests with a synthetic star sample (no network)."""
import numpy as np
import pandas as pd

from pipeline import physics as ph
from pipeline.track_a import analysis, injection


def synthetic(n=600, seed=1):
    rng = np.random.default_rng(seed)
    bp_rp = rng.uniform(0.5, 3.5, n)
    ks = rng.uniform(5, 9, n)
    err = lambda m, a: a * 10 ** (0.2 * (m - 6))
    w1, w2 = ks - 0.03 - 0.02 * bp_rp, ks - 0.05 - 0.03 * bp_rp
    w3, w4 = ks - 0.05 - 0.05 * bp_rp, ks - 0.08 - 0.06 * bp_rp
    df = pd.DataFrame({
        "source_id": np.arange(n) + 10**15, "ra": rng.uniform(0, 10, n), "dec": rng.uniform(0, 10, n),
        "parallax": rng.uniform(4, 50, n), "parallax_over_error": 50, "ruwe": 1.0, "phot_g_mean_mag": ks + 2,
        "bp_rp": bp_rp, "teff_gspphot": np.nan, "ks_m": ks,
        "w1mpro": w1, "w1mpro_error": 0.02, "w2mpro": w2, "w2mpro_error": 0.02,
        "w3mpro": w3 + rng.normal(0, err(w3, 0.015)), "w3mpro_error": err(w3, 0.015),
        "w4mpro": w4 + rng.normal(0, err(w4, 0.04)), "w4mpro_error": err(w4, 0.04),
        "ph_qual": "AAAB", "cc_flags": "0000", "ext_flg": 0, "var_flg": "nnnn", "allwise_neighbours": 1,
    })
    return df


def test_clean_sample_has_no_candidates_and_sane_limits():
    res = analysis.run(synthetic(), "A-TEST")
    assert res["status"] == "ok"
    assert len(res["candidates"]) <= 2  # Gaussian noise can give rare 5-sigma outliers
    med = res["limits"]["median_f_max_by_Trad"]
    assert all(1e-4 < m < 0.5 for m in med)


def test_injected_swarm_is_found_and_prefers_swarm_template():
    df = synthetic()
    teff = analysis._teff_from_bprp(df.loc[0, "bp_rp"])
    fb = ph.fbol_from_ks(ph.mag_to_jy(df.loc[0, "ks_m"], "Ks"), teff)
    for band, col in (("W2", "w2mpro"), ("W3", "w3mpro"), ("W4", "w4mpro")):
        obs = ph.mag_to_jy(df.loc[0, col], band) + ph.swarm_excess_jy(band, 0.05, 340.0, 250.0, fb)
        df.loc[0, col] = -2.5 * np.log10(obs / ph.BANDS[band]["zp_jy"])
    res = analysis.run(df, "A-TEST")
    c = [c for c in res["candidates"] if c["source_id"] == df.loc[0, "source_id"]]
    assert c, "injected swarm not flagged"
    assert 0.01 < c[0]["swarm_fit"]["f"] < 0.2


def test_injection_recovery_increases_with_f():
    clean, _ = analysis.quality_cuts(synthetic())
    rec = np.array(injection.run(clean)["recovered_fraction"])
    assert (np.diff(rec, axis=1) >= -0.15).all() and rec[:, -1].min() > 0.8


def test_array_temperature_earth_orbit():
    assert 250 < ph.array_temperature_k(1.0, 1.0) < 330


def test_w4_upper_limits_do_not_break_limits():
    df = synthetic()
    df.loc[:200, "w4mpro_error"] = np.nan  # AllWISE upper limits
    res = analysis.run(df, "A-TEST")
    med = res["limits"]["median_f_max_by_Trad"]
    assert all(np.isfinite(m) for m in med)
    assert res["limits"]["n_sensitive_by_Trad_and_f"][0][-1] > 500


def test_optical_deficit_finds_dimmed_star():
    from pipeline.track_a import optical
    df = synthetic()
    # main sequence: M_G = 2 + 3 * bp_rp with 0.2 mag scatter
    rng = np.random.default_rng(3)
    mg = 2 + 3 * df["bp_rp"] + rng.normal(0, 0.2, len(df))
    df["phot_g_mean_mag"] = mg - 5 * np.log10(df["parallax"] / 100)
    df.loc[5, "phot_g_mean_mag"] += 1.5  # a star dimmed by a swarm with f ~ 0.75
    summary, d = optical.run(df)
    ids = [u["source_id"] for u in summary["underluminous"]]
    assert int(df.loc[5, "source_id"]) in ids
    assert summary["n_underluminous"] <= 3


def test_dipper_selection():
    from pipeline.track_c import dippers
    df = pd.DataFrame({"skewness_mag_g_fov": [0.2, 2.0, 2.0], "trimmed_range_mag_g_fov": [0.2, 0.2, 0.01],
                       "std_dev_over_rms_err_mag_g_fov": [10, 10, 10]})
    assert list(dippers.select(df).index) == [1]


def test_steep_red_trend_does_not_create_excess():
    """Real M dwarfs get steeply redder in Ks-W3 at the red end; the calibration must follow it."""
    df = synthetic(n=1500)
    tail = synthetic(n=80, seed=7)
    tail["bp_rp"] = np.linspace(3.5, 5.0, 80)
    tail["source_id"] += 10**6
    df = pd.concat([df, tail], ignore_index=True)
    red = np.clip(df["bp_rp"] - 2.5, 0, None)
    df["w3mpro"] = df["w3mpro"] - 0.4 * red**2
    df["w4mpro"] = df["w4mpro"] - 0.5 * red**2
    res = analysis.run(df, "A-TEST")
    reds = [c for c in res["candidates"] if c["bp_rp"] > 3.0]
    assert len(reds) <= 1
