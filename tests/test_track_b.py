"""Offline tests for Track B (Clarke-belt shoulders)."""
import numpy as np
import pytest

from pipeline.track_b import model as M
from pipeline.track_b import search as S


def test_earth_clarke_radius():
    r = M.clarke_radius(M.M_EARTH, 86164.1)            # sidereal day
    assert r == pytest.approx(42164e3, rel=2e-3)
    assert M.rotation_period(M.M_EARTH, r) == pytest.approx(86164.1, rel=1e-9)


def test_locked_planet_belt_is_outside_hill_sphere():
    # synchronous rotation puts the geosynchronous radius at 3^(1/3) Hill radii: no stable belt
    a, mp, ms = 0.05 * 1.496e11, 1.898e27, M.M_SUN
    p_orb = 2 * np.pi * np.sqrt(a ** 3 / (M.G * (ms + mp)))
    assert M.clarke_radius(mp, p_orb) / M.hill_radius(a, mp, ms) == pytest.approx(3 ** (1 / 3), rel=1e-3)


def test_tidal_lock_ordering():
    close = M.tidal_lock_time_yr(0.05 * 1.496e11, M.M_EARTH, M.R_EARTH, M.M_SUN)
    far = M.tidal_lock_time_yr(1.0 * 1.496e11, M.M_EARTH, M.R_EARTH, M.M_SUN)
    assert close < 1e9 < far


def test_mass_radius():
    assert M.mass_from_radius(1.0) == pytest.approx(1.0)
    assert M.mass_from_radius(11.2) == 318.0


def test_planet_depth_uniform_star():
    p = 0.1
    d = 1 - M.transit_model(np.array([0.0]), 10.0, p, 20.0, 0.0, 0.0, 0.0)[0]
    assert d == pytest.approx(p * p, rel=1e-3)


def test_belt_on_uniform_star_covers_s():
    # a belt fully in front of a uniform star blocks s times the fraction of it not hidden by the planet
    r, p = 0.3, 0.02
    d = -M.belt_column(np.array([0.0]), 10.0, p, 20.0, 0.0, 0.0, 0.0, r)[0]
    assert d == pytest.approx(1 - 2 / np.pi * np.arcsin(p / r), rel=1e-2)


def test_belt_shoulders_start_before_planet():
    period, p, a_r, b, r = 30.0, 0.05, 40.0, 0.2, 0.5
    v = 2 * np.pi * a_r / period
    t_planet_first = (1 + p) / v
    tau = np.array([-(t_planet_first + 0.5 * r / v)])         # planet off the disk, belt on it
    assert M.transit_model(tau, period, p, a_r, b, 0.4, 0.2)[0] == 1.0
    assert M.belt_column(tau, period, p, a_r, b, 0.4, 0.2, r)[0] < 0


def _system():
    rstar = M.R_SUN
    p, a_r, period, b = 0.08, 40.0, 30.0, 0.3
    rp = p * rstar
    mp = M.mass_from_radius(rp / M.R_EARTH) * M.M_EARTH
    v = 2 * np.pi * a_r / period
    return {"period": period, "t0": 2455000.0, "t14": 2 * np.sqrt((1 + p) ** 2 - b * b) / v, "p": p, "a_r": a_r,
            "b": b, "rp_m": rp, "mp_kg": float(mp), "rstar_m": rstar, "mstar_kg": M.M_SUN, "a_m": a_r * rstar}


def _lightcurve(pl, s=0.0, r=None, noise=2e-4, seed=1):
    rng = np.random.default_rng(seed)
    exp = 0.0204
    t = np.arange(pl["t0"] - 5, pl["t0"] + 600, exp)
    tau = (t - pl["t0"] + pl["period"] / 2) % pl["period"] - pl["period"] / 2
    near = np.abs(tau) < 2
    f = np.ones_like(t)
    f[near] = M.transit_model(tau[near], pl["period"], pl["p"], pl["a_r"], pl["b"], 0.4, 0.25,
                              s=s, r=r, exp_days=exp, nsub=7)
    f *= 1 + 1e-3 * np.sin(2 * np.pi * t / 7.3)            # slow stellar variability
    return t, f + rng.normal(0, noise, len(t)), np.full(len(t), noise), exp


@pytest.fixture(scope="module")
def null_result():
    pl = _system()
    t, f, e, exp = _lightcurve(pl)
    return pl, S.analyse(t, f, e, pl, exp)


def test_null_light_curve_gives_limits_not_flags(null_result):
    pl, res = null_result
    assert res["status"] == "ok" and res["flag"] == "none"
    assert res["planet_fit"]["p"] == pytest.approx(pl["p"], rel=0.03)
    assert all(abs(r["snr"]) < 4 for r in res["scan"])
    assert res["best_limit_km2"] > 0


def test_injection_recovered(null_result):
    inj = null_result[1]["injection"]
    assert inj["recovered_fraction"] == pytest.approx(1.0, abs=0.4)
    assert inj["recovered_snr"] > 3


def test_strong_belt_is_flagged():
    pl = _system()
    grid = S.radius_grid(pl)
    t, f, e, exp = _lightcurve(pl, s=2e-3, r=grid[6], seed=2)
    res = S.analyse(t, f, e, pl, exp)
    assert res["flag"] == "shoulder_candidate"
    best = max(res["scan"], key=lambda x: x["snr"])
    assert abs(np.log(best["r_star"] / grid[6])) < 0.5


def _row(**kw):
    r = {"pl_name": "Test b", "hostname": "Test", "tic_id": "TIC 123", "disc_facility": "Kepler", "ra": "290.0",
         "dec": "44.0", "pl_orbper": "60.0", "pl_tranmid": "2455000.0", "pl_trandur": "6.0", "pl_rade": "11.0",
         "pl_bmasse": "", "pl_orbsmax": "", "pl_ratdor": "", "pl_ratror": "", "pl_imppar": "0.2", "st_rad": "1.0",
         "st_mass": "1.0", "sy_kepmag": "12.0", "sy_tmag": ""}
    r.update(kw)
    return r


def test_targets_keep_temperate_giant_drop_hot_jupiter():
    from pipeline.track_b.targets import row_to_target
    t = row_to_target(_row())
    assert t is not None and t["tic_id"] == "123" and t["mass_source"] == "chen_kipping_2017"
    assert t["a_r"] == pytest.approx(66, rel=0.05)
    assert row_to_target(_row(pl_orbper="3.0")) is None          # tidally locked


def test_read_light_curve_without_quality_column(tmp_path):
    from astropy.io import fits
    from pipeline.track_b.fetch import _read
    n = 100
    cols = [fits.Column(name="TIME", format="D", array=np.arange(n) * 0.01),
            fits.Column(name="PDCSAP_FLUX", format="E", array=np.full(n, 500.0)),
            fits.Column(name="PDCSAP_FLUX_ERR", format="E", array=np.full(n, 0.5))]
    path = tmp_path / "lc.fits"
    fits.HDUList([fits.PrimaryHDU(), fits.BinTableHDU.from_columns(cols)]).writeto(path)
    t, f, e, _ = _read(path)
    assert len(t) == n and f[0] == pytest.approx(1.0)
    cols[1] = fits.Column(name="SAP_FLUX", format="E", array=np.full(n, 500.0))
    fits.HDUList([fits.PrimaryHDU(), fits.BinTableHDU.from_columns(cols)]).writeto(tmp_path / "b.fits")
    assert _read(tmp_path / "b.fits") is None


def test_injection_follows_corrected_ephemeris():
    # archive period slightly off: transits drift by ~40 min over the light curve, so the injected
    # belt must be placed at the measured transit times, not the archive ephemeris
    pl = _system()
    t, f, e, exp = _lightcurve(pl, seed=3)
    pl["period"] += 0.0015
    res = S.analyse(t, f, e, pl, exp)
    assert res["timing"]["mode"] != "fixed"
    assert res["injection"]["recovered_fraction"] == pytest.approx(1.0, abs=0.4)


def test_sibling_transits_masked():
    t = np.arange(0, 20, 0.01)
    bad = S.sibling_mask(t, [(5.0, 1.0, 0.2)])
    assert bad[np.argmin(abs(t - 6.0))] and not bad[np.argmin(abs(t - 3.5))]
    from pipeline.track_b.run import target
    row = {k: "1" for k in ("ra", "dec", "period", "t0", "t14", "p", "a_r", "b", "rp_m", "mp_kg", "rstar_m",
                            "mstar_kg", "a_m", "t_lock_yr", "mag")}
    assert target({**row, "others": "5.0:1.0:0.2;7.5:2.0:0.1"})["others"] == [(5.0, 1.0, 0.2), (7.5, 2.0, 0.1)]


def test_errors_never_collapse(null_result):
    # every valid radius has a positive error at least the white-noise floor
    rows = [r for r in null_result[1]["scan"] if r["valid"]]
    assert rows and all(r["sigma"] > 0 for r in rows)
    sig = np.array([r["sigma"] for r in rows])
    assert np.all(sig[1:] / sig[:-1] < 5) and np.all(sig[1:] / sig[:-1] > 0.2)   # smooth across radius


def test_archive_ephemeris_off_by_hours():
    pl = _system()
    t, f, e, exp = _lightcurve(pl, seed=4)
    pl["t0"] += 3 / 24                                        # archive mid-transit time 3 hours late
    res = S.analyse(t, f, e, pl, exp)
    assert res["status"] == "ok" and res["flag"] == "none"
    assert res["t0_offset_days"] == pytest.approx(-3 / 24, abs=0.02)
    assert res["planet_fit"]["p"] == pytest.approx(0.08, rel=0.05)


def test_vet_time_slides_and_per_transit_on_white_noise():
    """Vetting helpers on a synthetic light curve with a planet and no belt: fake transits run, and the
    per-transit belt estimates are consistent with zero."""
    from pipeline.track_b import vet as V
    rng = np.random.default_rng(3)
    P, t0 = 40.0, 5.0
    pl = {"period": P, "t0": t0, "t14": 0.3, "p": 0.08, "a_r": 60.0, "b": 0.2, "rp_m": 0.08 * 7e8,
          "rstar_m": 7e8, "mp_kg": 1e26, "mstar_kg": 2e30, "a_m": 60 * 7e8, "others": []}
    t = np.arange(0, 200, 0.02)
    tau = (t - t0 + P / 2) % P - P / 2
    f = M.transit_model(tau, P, 0.08, 60.0, 0.2, 0.4, 0.25) + rng.normal(0, 3e-4, len(t))
    e = np.full(len(t), 3e-4)
    grid = S.radius_grid(pl)
    m = S.measure(t, f, e, pl, grid, 0.0, {"p": 0.08, "a_r": 60.0, "b": 0.2})
    d = V._prepared(t, f, e, pl, m)
    pt = V.per_transit(d, pl, m, grid[5], 0.0)
    assert abs(pt["all"]["snr_white"]) < 4 and len(pt["epochs"]) == m["n_transits"]
    sl = V.time_slides(t, f, e, pl, m, grid, 0.0, 3, 600)
    assert len(sl) >= 1 and all(abs(s["max_snr"]) < 6 for s in sl)
