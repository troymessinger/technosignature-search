"""Track S (stellar engines): offline tests of the physics and the classification."""
import numpy as np
import pandas as pd
import pytest

from pipeline.track_s import analysis as A, fetch, physics as P


def test_thrust_ceilings_match_published_designs():
    # Shkadov thruster on the Sun: L/(2 c M) ~ 3e-13 m/s^2 (Forgan 2013)
    assert P.A_SHKADOV_SUN == pytest.approx(3.2e-13, rel=0.05)
    # Caplan thruster: 50 light-years in 1 Myr from rest
    assert P.A_CAPLAN_SUN == pytest.approx(9.5e-10, rel=0.02)
    # an A star (2 Msun, 16 Lsun) can be pushed 8x harder than the Sun
    assert P.ceiling_accel(2.0) / P.ceiling_accel(1.0) == pytest.approx(8.0, rel=0.02)


def test_accel_from_pma():
    # 1 mas/yr at 10 pc is 47.4 m/s; spread over half the 24.75-yr baseline
    a = P.accel_from_pma(1.0, 10.0)
    assert a == pytest.approx(47.4047 / (12.375 * P.YR), rel=1e-4)


def test_min_companion_mass_jupiter():
    # Jupiter pulls the Sun with G M_J / (5.2 au)^2 = 2.2e-7 m/s^2; at P >= 11.86 yr the minimum is Jupiter's mass
    a = P.G * 1.898e27 / (5.2 * P.AU) ** 2
    m2 = P.min_companion_mass(a, 1.0, p_min_yr=11.86)
    assert m2 == pytest.approx(1.898e27 / P.MSUN, rel=0.02)
    # a longer minimum period means a wider orbit and more mass
    assert P.min_companion_mass(a, 1.0, p_min_yr=50) > 3 * m2


def test_galactocentric_and_escape():
    pos, vel = P.galactocentric(np.array([10.0]), np.array([20.0]), np.array([1e6]), np.array([0.0]),
                                np.array([0.0]), np.array([0.0]))
    assert pos[0] == pytest.approx([-P.R0_KPC, 0, P.Z0_KPC], abs=1e-4)
    assert vel[0] == pytest.approx(P.VSUN_KMS)
    gc, _ = P.galactocentric(np.array([266.405]), np.array([-28.936]), np.array([1 / P.R0_KPC]), np.zeros(1),
                             np.zeros(1), np.zeros(1))
    assert np.linalg.norm(gc[0]) < 0.05
    assert 500 < P.v_escape([[-P.R0_KPC, 0, 0]])[0] < 580
    # circular speed calibration
    assert np.sqrt(P._vc2(P.R0_KPC, P.HALO_M)) / 1e3 == pytest.approx(229, abs=0.5)


def test_circular_orbit_is_stable():
    t, o = P.integrate_back([[-P.R0_KPC, 0, 0]], [[0, 229, 0]], 250)
    r = np.linalg.norm(o[:, 0], axis=1)
    assert r.max() - r.min() < 0.01


def hg_row(hip, plx, dpm, e=0.02, chi2=None):
    return {"HIP": hip, "Gaia": str(1000 + hip), "RA_ICRS": 10.0 + hip, "DE_ICRS": 5.0, "RV": np.nan, "e_RV": np.nan,
            "plx": plx, "e_plx": plx / 200, "pmRA": 100.0 + dpm, "pmDE": -50.0, "e_pmRA": e, "e_pmDE": e,
            "pmRAhg": 100.0, "pmDEhg": -50.0, "e_pmRAhg": e, "e_pmDEhg": e,
            "chi2": chi2 if chi2 is not None else (dpm / (e * np.sqrt(2))) ** 2}


def kv_row(hip, m1=1.0, sptype="G2V", ruwe=1.0, L=0, B=0, gmag=6.0):
    return {"HIP": hip, "Name": f"HD {hip}", "Vmag": gmag, "Gmag": gmag, "Kmag": gmag - 1.5, "SpType": sptype,
            "PlxG3": np.nan, "RUWE": ruwe, "snrPMaH2EG3b": np.nan, "dVt": np.nan, "e_dVt": np.nan, "M1": m1,
            "M25au": np.nan, "L": L, "B": B}


def scene():
    hg = pd.DataFrame([hg_row(1, 300.0, 0.0),        # A star at 3.3 pc, no anomaly: thruster limit
                       hg_row(2, 20.0, 1.0),         # modest anomaly at 50 pc: a small companion will do
                       hg_row(3, 2.0, 30.0, e=0.5),  # 500 pc, 30 mas/yr: needs a huge dark mass
                       hg_row(4, 2.0, 30.0, e=0.5),  # same, but a resolved companion is known
                       hg_row(5, 2.0, 30.0, e=0.5),  # same, but spectral type says double-lined binary
                       hg_row(6, 600.0, 0.3, e=0.02)])  # 1.7 pc, tiny but significant: thruster range for an A star
    kv = pd.DataFrame([kv_row(1, m1=2.0, sptype="A1V"), kv_row(2), kv_row(3), kv_row(4, B=1), kv_row(5, sptype="G2V+K0V"),
                       kv_row(6, m1=2.0, sptype="A0V")])
    return hg, kv


def test_pma_classes():
    hg, kv = scene()
    t = A.pma_table(hg, kv).set_index("hip")
    assert t.loc[1, "cls"] == "no_anomaly" and bool(t.loc[1, "caplan_sensitive"])
    assert t.loc[2, "cls"] == "companion_possible"
    assert t.loc[3, "cls"] == "dark_massive_needed"
    assert t.loc[6, "cls"] == "thruster_range"
    u = A.unexplained(t.reset_index())
    assert set(u["hip"]) == {3, 6}  # 4 has a resolved companion, 5 is a known double-lined binary


def test_ir_excess_needs_snr_and_colour():
    hg, kv = scene()
    t = A.pma_table(hg, kv).head(3)
    w = pd.DataFrame({"key": ["1", "2", "3"], "designation": ["J1", "J2", "J3"],
                      "w3mpro": [t.kmag[0], t.kmag[1] - 1.0, t.kmag[2] - 1.0], "w3snr": [50, 50, 2],
                      "w4mpro": [t.kmag[0], t.kmag[1] - 1.5, t.kmag[2] - 2.0], "w4snr": [20, 20, 3]})
    m = A.ir_excess(t, w).set_index("hip")
    assert list(m["ir_excess"]) == [False, True, False]


def test_gaia_accel_dark_companion():
    g = pd.DataFrame({"source_id": ["a", "b"], "nss_solution_type": ["Acceleration7"] * 2, "parallax": [10.0, 10.0],
                      "parallax_error": [0.05, 0.05], "accel_ra": [0.5, 200.0], "accel_ra_error": [0.05, 1.0],
                      "accel_dec": [0.0, 0.0], "accel_dec_error": [0.05, 1.0], "significance": [30, 300],
                      "ra": [1.0, 2.0], "dec": [3.0, 4.0], "phot_g_mean_mag": [9.7, 9.7], "bp_rp": [0.82, 0.82],
                      "ruwe": [2.0, 3.0], "radial_velocity": [np.nan, np.nan], "non_single_star": [2, 2]})
    o = A.gaia_accel_table(g).set_index("source_id")
    assert bool(o.loc["a", "main_sequence"])
    assert not o.loc["a", "dark_massive_needed"]
    assert bool(o.loc["b", "dark_massive_needed"])
    assert not o["thruster_range"].any()  # Gaia's 34-month accelerations are far above any thruster


def hvs_frame(rows):
    base = {"parallax_error": 0.02, "pmra_error": 0.02, "pmdec_error": 0.02, "radial_velocity_error": 1.0,
            "phot_g_mean_mag": 12.0, "bp_rp": 1.0, "ruwe": 1.0, "rv_nb_transits": 20}
    return pd.DataFrame([{**base, **r} for r in rows])


def test_hvs_speeds_and_origin():
    # star 1: at rest relative to the Sun (bound, disc).  star 2: 1 kpc away towards the north Galactic pole
    # with a huge radial velocity straight away from the plane: unbound, and its past crosses the disc.
    h = hvs_frame([{"source_id": "1", "ra": 10.0, "dec": 20.0, "parallax": 100.0, "pmra": 0.0, "pmdec": 0.0,
                    "radial_velocity": 0.0},
                   {"source_id": "2", "ra": 192.86, "dec": 27.13, "parallax": 1.0, "pmra": 0.0, "pmdec": 0.0,
                    "radial_velocity": 800.0}])
    v = A.hvs_speeds(h, n=50)
    assert v["p_unbound"].tolist()[0] == 0.0
    assert v["p_unbound"].tolist()[1] == 1.0
    o = A.origins(v.iloc[[1]], n=5, t_cap_myr=50)
    assert o["p_disc"].iloc[0] == 1.0 and o["p_none"].iloc[0] == 0.0


def test_parse_tsv_rejects_html():
    with pytest.raises(RuntimeError):
        fetch.parse_tsv("<!doctype html><title>Page unavailable</title>")
    txt = "#c\nHIP\tchi2\n \t \n---\t---\n1\t2.5\n"
    df = fetch.numeric(fetch.parse_tsv(txt))
    assert df["chi2"].iloc[0] == 2.5


def test_hgca_like_removes_frame_rotation_and_finds_acceleration():
    rng = np.random.default_rng(0)
    n = 3000
    ra, dec = rng.uniform(0, 360, n), np.degrees(np.arcsin(rng.uniform(-1, 1, n)))
    w = np.array([0.08, -0.05, 0.1])  # mas/yr frame spin of Hipparcos relative to Gaia
    ba, bd = A.rotation_basis(ra, dec)
    pmra, pmdec = rng.normal(0, 50, n), rng.normal(0, 50, n)
    # long-baseline proper motion = Gaia proper motion - spin - noise; star 0 accelerates by 2 mas/yr
    hra = pmra - ba @ w + rng.normal(0, 0.03, n)
    hde = pmdec - bd @ w + rng.normal(0, 0.03, n)
    hra[0] -= 2.0
    T = P.BASELINE_YR
    x = pd.DataFrame({"hip": np.arange(n) + 1, "source_id": [str(i) for i in range(n)], "ra": ra, "dec": dec,
                      "ra_hip": ra - hra * T / 3.6e6 / np.cos(np.radians(dec)), "dec_hip": dec - hde * T / 3.6e6,
                      "e_ra_hip": 0.5, "e_dec_hip": 0.5, "ra_error": 0.02, "dec_error": 0.02, "parallax": 20.0,
                      "parallax_error": 0.05, "pmra": pmra, "pmdec": pmdec, "pmra_error": 0.02, "pmdec_error": 0.02,
                      "phot_g_mean_mag": 8.0, "ruwe": 1.0})
    hg, kv, info = A.hgca_like(x)
    assert info["rotation_masyr"]["G-9-9"] == pytest.approx(list(w), abs=0.01)
    assert 0.7 < info["error_scale"] < 1.6
    chi = hg["chi2"].to_numpy()
    assert chi[0] > 1000 and np.median(chi[1:]) < 3
    t = A.pma_table(hg, kv)
    assert t["significant"].sum() < 0.01 * n + 1 and bool(t["significant"].iloc[0])


def test_simbad_flags():
    t = pd.DataFrame({"hip": [1, 2, 3], "sptype": [None, "G2V", None]})
    sb = pd.DataFrame({"hip": [1, 2], "main_id": ["* a", "* b"], "otype": ["*", "SB*"], "sp_type": ["K0V", "G2V"],
                       "otypes": ["*|PM*", "SB*|*"]})
    m = A.simbad_flags(t, sb).set_index("hip")
    assert m.loc[1, "known_multiple"] == False and m.loc[2, "known_multiple"] == True  # noqa: E712
    assert m.loc[1, "sptype"] == "K0V"
