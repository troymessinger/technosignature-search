import numpy as np
import pandas as pd

from pipeline.cross import combine, scores


def _parent(n=60000, seed=1, link=0.0):
    r = np.random.default_rng(seed)
    col = r.uniform(0.5, 3.5, n)
    # both kinds of oddness are commoner in red stars, so an unmatched estimate would be too low
    pr = 0.002 + 0.03 * (col > 2.5)
    ir = r.random(n) < pr
    dip = (r.random(n) < pr) | (ir & (r.random(n) < link))
    return combine.add_channels(pd.DataFrame({
        "source_id": np.arange(1, n + 1), "source_id_dr4": np.arange(1, n + 1), "unit_id": [f"A-{i % 20:04d}" for i in range(n)],
        "bp_rp": col, "phot_g_mean_mag": r.uniform(8, 16, n), "chi_W3": np.where(ir, r.uniform(5, 9, n), r.normal(0, 1, n)),
        "chi_W4": np.nan, "chi_W2": 0.0, "dM": r.normal(0, 0.2, n), "dM_sig": r.normal(0, 1, n), "ir_tested": True,
        "dip_tested": True, "dip_flags": "", "skew": np.where(dip, r.uniform(1.1, 4, n), r.normal(0, 0.2, n)),
        "range": np.where(dip, 0.2, 0.01), "scatter": np.where(dip, 9.0, 1.0)}))


def test_matched_chance_explains_shared_colour_trend():
    s, _ = combine.pair_table(_parent(), "IR", "DIP")
    lv = s["levels"]["strong_IR+strong_DIP"]
    assert lv["expected_unmatched"] < 0.6 * lv["expected_matched_type"]
    assert abs(lv["observed"] - lv["expected_matched_type"]) < 4 * lv["sd_matched_type"]


def test_real_link_stands_out_and_ranks_first():
    s, rows = combine.pair_table(_parent(link=0.3), "IR", "DIP")
    lv = s["levels"]["strong_IR+strong_DIP"]
    assert lv["observed"] > lv["expected_matched_type"] + 8 * lv["sd_matched_type"]
    assert rows.sort_values("expected_by_chance").iloc[0][["strong_IR", "strong_DIP"]].all()


def test_rank_is_calibrated_when_independent(monkeypatch):
    monkeypatch.setattr(combine, "N_SHUFFLES", 40)
    s, _ = combine.pair_table(_parent(seed=5), "IR", "DIP")
    assert 60 < s["observed_at_expected"]["100"] < 140


def test_eclipsing_binaries_are_not_dippers():
    t = _parent(2000)
    t["dip_flags"] = "gaia_eclipsing_binary"
    assert not combine.add_channels(t)["strong_DIP"].any()


def test_match_dr4_by_id_then_moved_position():
    a = pd.DataFrame({"source_id": [10, 20], "ra": [50.0, 60.0], "dec": [0.0, 60.0], "phot_g_mean_mag": [12.0, 13.0]})
    # star 20 was renumbered and moves 1"/yr east
    c = pd.DataFrame({"source_id": [10, 99, 98], "ra": [50.0, 60.0 + 1.5 / 3600 / 0.5, 60.0], "dec": [0.0, 60.0, 61.0],
                      "pmra": [0.0, 1000.0, 0.0], "pmdec": [0.0, 0.0, 0.0], "phot_g_mean_mag": [12.0, 13.1, 13.0]})
    assert list(scores.match_dr4(a, c)) == [10, 20, 0]


def test_dr4_query_gets_proper_motion():
    assert "g.pmra, g.pmdec" in scores.DR4_ADQL


def test_colour_test_clears_white_dwarf_plus_red_dwarf():
    from pipeline.cross import followup
    r = np.random.default_rng(3)
    n = 3000
    c = r.uniform(1.0, 3.2, n)
    mg = 4 + 2.9 * c + r.normal(0, 0.15, n)
    gk = 1.1 + 1.05 * c + r.normal(0, 0.03, n)
    ks = mg - gk + 5  # 100 pc
    star = pd.DataFrame({"source_id": np.arange(n), "parallax": 10.0, "bp_rp": c, "phot_g_mean_mag": mg + 5, "ks_m": ks,
                         "w2mpro": ks - 0.15 * c, "w2mpro_error": 0.02, "w3mpro": ks - 0.2 * c, "w3mpro_error": 0.03,
                         "w4mpro": ks - 0.2 * c, "w4mpro_error": 0.15, "teff_gspphot": 3500.0, "cc_flags": "0000",
                         "ext_flg": 0, "ph_qual": "AAAB"})
    t = star[star["bp_rp"].between(3.0, 3.1)].head(1).copy()
    t["source_id"], t["bp_rp"] = 10**6, 2.2  # blue light from a white dwarf
    o = followup.colour_test(star, t).iloc[0]
    assert o["dM_sig_bprp"] > 4 and o["chi_W3_bprp"] > 3
    assert abs(o["dM_sig_gk"]) < 3 and o["chi_W3_gk"] < 3


def test_period_needs_two_filters_and_no_daily_alias():
    from pipeline.cross.rank import common_period
    ok = {"zr": {"period_d": 0.0581, "power": 0.64}, "zi": {"period_d": 0.0581, "power": 0.87}}
    assert common_period(ok) == 0.0581
    assert common_period({"zr": ok["zr"], "zi": {"period_d": 0.1162, "power": 0.5}}) == 0.1162
    assert common_period({"zr": ok["zr"]}) is None
    assert common_period({"zr": {"period_d": 0.4994, "power": 0.6}, "zi": {"period_d": 0.4994, "power": 0.6}}) is None
