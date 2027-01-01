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


def test_star_with_a_failed_ks_is_left_out():
    df = synthetic().assign(tmass_ph_qual="AAA")
    df.loc[0, ["ks_m", "tmass_ph_qual"]] = [df.loc[0, "ks_m"] + 2, "AAU"]  # too faint a Ks makes a bare star look hot
    df.loc[1, "tmass_ph_qual"] = np.nan
    clean, counts = analysis.quality_cuts(df)
    assert not {0, 1} & set(clean.index) and counts["ks_ph_qual_ABC"] == counts["w3_ph_qual_AB"] - 2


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


# ---- infrared proper-motion check (pipeline/track_a/ir_motion.py)
from pipeline.track_a import ir_motion  # noqa: E402

# ELG-1 (Gaia DR3/DR4 1382999264817481088): numbers from the public CatWISE2020 and Gaia catalogues
_G = {"ra": 238.40761531, "dec": 40.47921642, "pmra": -54.80, "pmdec": 40.28, "pmra_error": 0.03, "pmdec_error": 0.03}


def _cw(pmra, pmdec, dra_arcsec=0.0, ddec_arcsec=0.0, err=0.0038):
    dt = ir_motion.CATWISE_EPOCH_YR - ir_motion.GAIA_EPOCH_YR
    cosd = np.cos(np.radians(_G["dec"]))
    return {"ra": _G["ra"] + (_G["pmra"] * dt / 3.6e6 + dra_arcsec / 3600) / cosd,
            "dec": _G["dec"] + _G["pmdec"] * dt / 3.6e6 + ddec_arcsec / 3600,
            "pmra": pmra, "pmdec": pmdec, "sigpmra": err, "sigpmdec": err}


def test_ir_motion_comoving_with_w2_excess_tests_the_excess():
    r = ir_motion.assess(_G, _cw(-0.07024, 0.04642), chi_w2=8.0)
    assert r["verdict"] == "comoving" and r["tests_excess"]
    assert 0.9 < r["kappa"] < 1.4


def test_ir_motion_w3_only_excess_is_flagged_uninformative():
    r = ir_motion.assess(_G, _cw(-0.055, 0.040), chi_w2=0.5)
    assert r["verdict"] == "comoving" and not r["tests_excess"] and "note" in r


def test_ir_motion_stationary_background_is_a_mismatch():
    r = ir_motion.assess(_G, _cw(0.0, 0.0), chi_w2=8.0)
    assert r["verdict"] == "mismatch" and abs(r["kappa"]) < 0.1


def test_ir_motion_offset_source_is_a_mismatch():
    r = ir_motion.assess(_G, _cw(-0.055, 0.040, dra_arcsec=1.5), chi_w2=8.0)
    assert r["verdict"] == "mismatch" and r["catwise_offset_arcsec"] > 1.0


def test_ir_motion_slow_star_cannot_be_tested():
    g = {**_G, "pmra": 3.0, "pmdec": -2.0}
    cw = _cw(0.0, 0.0)
    cw["ra"], cw["dec"] = g["ra"], g["dec"]
    assert ir_motion.assess(g, cw)["verdict"] == "star_too_slow"


def test_ir_motion_no_catwise_source():
    assert ir_motion.assess(_G, None)["verdict"] == "no_catwise_source"


def test_vet_ir_motion_check_with_fake_archives():
    from pipeline import vet

    def fake_tap(url, q=None):
        q = url if q is None else q
        if "gaiadr3" in q:
            return pd.DataFrame([{k: _G[k] for k in ("ra", "dec", "pmra", "pmdec", "pmra_error", "pmdec_error")}])
        if "catwise_2020" in q:
            return pd.DataFrame([{**_cw(-0.07024, 0.04642), "source_name": "J155337.84+402845.0"}])
        return pd.DataFrame([{"designation": "J155337.86+402844.9", "w3rchi2": 1.1, "w4rchi2": 0.9}])

    r = vet.ir_motion_check({"ra": _G["ra"], "dec": _G["dec"], "source_id": 1382999264817481088, "chi_W2": 8.0},
                            tap_fn=fake_tap, irsa_fn=fake_tap)
    assert r["verdict"] == "comoving" and r["catwise_source"].startswith("J1553")
    assert r["allwise_profile"][0]["w3rchi2"] == 1.1


def test_candidates_report_chi_w2():
    df = synthetic()
    df.loc[0, "w3mpro"] -= 1.5
    res = analysis.run(df, "A-TEST")
    assert res["candidates"] and all("chi_W2" in c for c in res["candidates"])


def test_next_unit_skips_failed_units(monkeypatch, capsys, tmp_path):
    """A unit that failed earlier in a run is skipped, so `next` moves on instead of retrying it."""
    from pipeline import next_unit
    (tmp_path / "work_units").mkdir()
    (tmp_path / "work_units" / "track_a_units.csv").write_text("unit_id\nA-0001\nA-0002\nA-0003\n")
    (tmp_path / "results" / "units").mkdir(parents=True)
    (tmp_path / "results" / "units" / "A-0001.json").write_text("{}")
    monkeypatch.setattr(next_unit, "ROOT", tmp_path)  # not the real units: those run out as the search finishes
    monkeypatch.setattr(next_unit, "claimed", lambda: set())
    for skip, expected in ([], "A-0002"), (["A-0002"], "A-0003"), (["A-0002", "A-0003"], "ALL_DONE"):
        next_unit.main(["--list", "1", "--skip", *skip])
        assert capsys.readouterr().out.split() == [expected]
