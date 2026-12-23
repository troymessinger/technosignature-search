"""Offline tests for the white dwarf dip vetting."""
import numpy as np
import pandas as pd

from pipeline.track_w import dip_vet as dv


def _star(oid, t, mag, seed=0, noise=0.02):
    r = np.random.default_rng(seed)
    n = len(t)
    return pd.DataFrame({"oid": oid, "expid": np.arange(n), "hjd": t + 2450000.0, "mjd": t, "mag": mag + r.normal(0, noise, n),
                         "magerr": noise, "catflags": 0, "filtercode": "zr", "ra": 10 + r.normal(0, 1e-5, n),
                         "dec": 20 + r.normal(0, 1e-5, n), "chi": 1 + r.normal(0, .05, n), "sharp": r.normal(0, .05, n)})


def _times(n=700, seed=3):
    r = np.random.default_rng(seed)
    return np.sort(r.choice(np.arange(8300, 9800), n, replace=False) + r.uniform(0.1, 0.5, n))


def _mark(lc, comp):
    return dv.mark_epochs(lc.merge(dv.comparison_fade(comp, [1]), on=["expid", "filtercode"], how="left"))


def test_eclipse_period_recovered():
    t, P = _times(), 0.31234567
    inecl = np.mod(t / P, 1) < 0.02
    lc = _star(1, t, np.where(inecl, 18.0, 17.0))
    comp = pd.concat([_star(10 + i, t, 16.0, seed=10 + i) for i in range(8)])
    e = _mark(lc, comp)
    assert (e[e.dip].quality == "clean").mean() > 0.8
    p = dv.period_search(e, n_null=4)
    assert p["eclipse_like"] and min(abs(p["period_d"] / P - k) for k in (1, 0.5, 2)) < 1e-4


def test_bad_exposures_caught_by_comparison_stars():
    t = _times()
    fade = np.zeros(len(t))
    fade[[50, 200, 350, 500]] = 0.5
    lc = _star(1, t, 17.0 + fade)
    comp = pd.concat([_star(10 + i, t, 16.0 + fade, seed=10 + i) for i in range(8)])
    e = _mark(lc, comp)
    assert set(e[e.dip].quality) == {"bad_exposure"} and e.dip.sum() == 4


def test_random_dips_have_no_period():
    t = _times()
    fade = np.zeros(len(t))
    fade[np.random.default_rng(7).choice(len(t), 8, replace=False)] = 0.6
    e = _mark(_star(1, t, 17.0 + fade), pd.concat([_star(10 + i, t, 16.0, seed=10 + i) for i in range(8)]))
    p = dv.period_search(e, n_null=8)
    assert not p["eclipse_like"]


def test_distorted_and_shallow_epochs_are_not_clean():
    t = _times()
    fade = np.zeros(len(t))
    fade[[50, 200, 350, 500]] = 0.5
    lc = _star(1, t, 17.0 + fade).assign(limitmag=20.5)
    lc.loc[[50, 200], "chi"] = 8.0
    lc.loc[350, "limitmag"] = 17.6
    lc.loc[500, "ra"] += 1.0 / 3600
    e = _mark(lc, pd.concat([_star(10 + i, t, 16.0, seed=10 + i) for i in range(8)]))
    assert e[e.dip].quality.value_counts().to_dict() == {"suspect_psf": 3, "shallow_exposure": 1}


def test_exposure_ids_join_stars_in_one_exposure():
    from pipeline.track_w.ztf_s3 import exposure_ids
    ids = exposure_ids(np.array([5, 5, 5, 6]), np.array([100.00001, 100.00002, 100.001, 100.00001]))
    assert ids[0] == ids[1] and len(set(ids)) == 3
