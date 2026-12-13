"""Offline tests of the transit-anomaly shape search with synthetic light curves (no network)."""
import numpy as np

from pipeline.transits import shapes

RNG = np.random.default_rng(7)


def base(days=80.0, cadence=0.0208, noise=3e-4, seed=0):
    rng = np.random.default_rng(seed)
    t = np.arange(0, days, cadence)
    t = t[~((t > 39) & (t < 40.5))]           # a mid-sector gap, as in TESS
    return t, 1 + rng.normal(0, noise, len(t))


def box(t, f, P, t0, dur, depth):
    ph = ((t - t0 + 0.5 * P) % P) - 0.5 * P
    f = f.copy()
    f[np.abs(ph) < dur / 2] -= depth
    return f


def test_noise_only_is_quiet():
    t, f = base()
    res = shapes.analyse(t, f)
    assert res["label"] == "quiet"
    assert res["anomaly_score"] == 0


def test_planet_like_transits_are_regular():
    t, f = base()
    f = box(t, f, P=5.3, t0=2.1, dur=0.15, depth=0.004)
    res = shapes.analyse(t, f)
    assert "periodic" in res
    assert abs(res["periodic"]["period_d"] - 5.3) < 0.02
    assert res["label"] == "periodic_regular"
    assert res["anomaly_score"] == 0


def test_eb_with_unequal_eclipses_is_flagged_eb_like():
    t, f = base()
    f = box(t, f, P=6.0, t0=1.0, dur=0.15, depth=0.01)
    f = box(t, f, P=12.0, t0=1.0, dur=0.15, depth=-0.005)   # every second eclipse shallower
    res = shapes.analyse(t, f)
    assert "odd_even_mismatch_eb_like" in res["flags"]


def test_variable_depth_is_flagged():
    t, f = base()
    for k, d in enumerate([0.002, 0.009, 0.004, 0.012, 0.001, 0.007, 0.010, 0.003, 0.008, 0.005, 0.011, 0.006, 0.002]):
        f = box(t, f, P=1000, t0=2.0 + 6.1 * k, dur=0.15, depth=d)
    res = shapes.analyse(t, f)
    assert "periodic_variable_depth" in res["flags"]
    assert res["anomaly_score"] > 0


def test_asymmetric_dips_are_flagged():
    t, f = base()
    P, t0 = 4.7, 1.3
    ph = ((t - t0 + 0.5 * P) % P) - 0.5 * P
    # sharp ingress, slow exponential egress (comet-tail-like)
    prof = np.where(ph >= 0, 0.006 * np.exp(-ph / 0.12), 0.0) * (ph < 0.6)
    res = shapes.analyse(t, f - prof)
    assert "periodic" in res
    assert "periodic_asymmetric" in res["flags"]


def test_boyajian_like_aperiodic_deep_dips():
    t, f = base()
    for tc, d, w in [(12.3, 0.15, 0.8), (31.7, 0.04, 1.5), (58.2, 0.08, 0.6)]:
        f = f - d * np.exp(-0.5 * ((t - tc) / (w / 2.5)) ** 2)
    res = shapes.analyse(t, f)
    assert "aperiodic_deep_dips" in res["flags"]
    assert res["aperiodic_max_depth"] > 0.1
    assert res["anomaly_score"] > 2


def test_common_mode_dips_are_found_and_removed():
    stars = []
    for s in range(30):
        t, f = base(seed=s)
        if s < 20:
            f = f - 0.004 * (np.abs(t - 22.0) < 0.1)     # instrumental dip shared by most stars
        stars.append((t, f))
    first = [shapes.analyse(t, f) for t, f in stars]
    bad = shapes.common_mode_times(first)
    assert bad and abs(bad[0] - 22.0) < 0.2
    again = shapes.analyse(*stars[0], exclude_times=bad)
    assert again["n_events"] == 0 and again["label"] == "quiet"


def test_eb_secondary_eclipses_are_not_aperiodic():
    t, f = base()
    f = box(t, f, P=7.3, t0=1.0, dur=0.2, depth=0.03)
    f = box(t, f, P=7.3, t0=1.0 + 0.37 * 7.3, dur=0.2, depth=0.012)   # eccentric secondary
    res = shapes.analyse(t, f)
    assert "aperiodic_deep_dips" not in res["flags"]
    assert res["n_aperiodic"] <= 1


def test_variable_star_wiggles_are_not_deep_dips():
    t, f = base()
    rng = np.random.default_rng(3)
    # red-giant-like variability: 0.5 % wiggles on 1-3 day time-scales
    for _ in range(40):
        f = f + 0.005 * rng.normal() * np.exp(-0.5 * ((t - rng.uniform(0, 80)) / rng.uniform(0.3, 1.0)) ** 2)
    res = shapes.analyse(t, f)
    assert "aperiodic_deep_dips" not in res["flags"]


def test_dips_missing_from_raw_flux_are_set_aside():
    t, f = base()
    raw = f.copy()
    for tc, d, w in [(12.3, 0.15, 0.8), (31.7, 0.04, 1.5), (58.2, 0.08, 0.6)]:
        f = f - d * np.exp(-0.5 * ((t - tc) / (w / 2.5)) ** 2)     # dips only in the corrected flux
    res = shapes.analyse(t, f, f_raw=raw)
    assert res["n_events_pdc_only"] >= 3
    assert "aperiodic_deep_dips" not in res["flags"]
    both = shapes.analyse(t, f, f_raw=f * (1 + 0.002 * np.sin(t / 5)))   # real dips survive a raw-flux trend
    assert "aperiodic_deep_dips" in both["flags"]
