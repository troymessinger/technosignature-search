"""Offline tests of the ON/OFF swap test (synthetic data, no network)."""
import json

import numpy as np
import pytest

from pipeline.track_r import core, onoff, onoff_stats as st
from tests.test_track_r import F0, FOFF, ON, TSAMP, TSTARTS, add, cadence


def test_one_scan_tones_go_to_the_right_role_and_on_role_matches_the_normal_search():
    raws = cadence(seed=11)
    add(raws, -0.3, 6000, 40, [2])                 # one ON scan
    add(raws, -0.3, 12000, 40, [3])                # one OFF scan
    add(raws, 0.2, 18000, 40, [0, 2, 4])           # all ON scans: not a one-scan signal
    add(raws, 0.0, 24000, 40, range(6))            # interference in every scan
    ev, info = onoff.process_channel(raws, TSTARTS, ON, FOFF, TSAMP, F0)
    assert not info["dense"]
    one = {r: [e["seed_scan"] for e in v if onoff.is_one_scan(e)] for r, v in ev.items()}
    assert one == {"on": [2], "off": [3]}
    normal, _ = core.process_channel(raws, TSTARTS, ON, FOFF, TSAMP, F0)
    assert sorted(e["f_mhz"] for e in normal) == sorted(e["f_mhz"] for e in ev["on"])


def test_injection_recovers_both_roles_equally():
    r = onoff.one_scan_recovery(cadence(nf=2 ** 17, seed=4), TSTARTS, ON, FOFF, TSAMP, F0, seed=1)
    assert r["found"]["scan_long_snr25"] == [1] * 6
    assert r["found"]["two_integrations_snr25"] == [1] * 6


def test_contrast_ignores_level_and_trend_and_mirrors():
    assert st.X_DETREND @ np.ones(6) == pytest.approx(0)
    assert st.X_DETREND @ np.arange(6) == pytest.approx(0)
    assert np.allclose(st.X_DETREND[::-1], -st.X_DETREND)
    edge = np.array([1.6, 1, 1, 1, 1, 1.6])                     # weaker veto in the first and last scan
    assert st.X_INNER @ (edge * (1 + 0.3 * np.arange(6))) == pytest.approx(0)
    assert np.allclose(st.X_INNER[::-1], -st.X_INNER)


def _null(rng, n=166, slope=0.0):
    level = rng.lognormal(0, 1.5, (n, 1))                       # very uneven sessions
    trend = 1 + slope * rng.uniform(0, 1, (n, 1)) * np.arange(6)
    return rng.poisson(level * trend * np.array([1.6, 1, 1, 1, 1, 1.6])).astype(float)


def test_false_alarm_rate_is_nominal_and_an_excess_is_found():
    rng = np.random.default_rng(2)
    p = [st.flip_test(_null(rng), seed=k, n_flip=2000)[1] for k in range(300)]
    assert np.mean(np.array(p) < 0.1) == pytest.approx(0.1, abs=0.05)
    q = [st.flip_test(_null(rng, slope=0.5), st.X_INNER, seed=k, n_flip=2000)[1] for k in range(300)]
    assert np.mean(np.array(q) < 0.1) == pytest.approx(0.1, abs=0.05)
    n = _null(rng)
    n[:, ::2] += rng.poisson(1.0, (166, 3))
    assert st.flip_test(n)[1] < 0.001


def test_one_noisy_cadence_cannot_make_a_hint():
    n = np.zeros((100, 6))
    n[0, 0] = 5000
    assert st.flip_test(n)[1] > 0.3


def test_limit_covers_a_known_rate():
    rng = np.random.default_rng(6)
    lim = st.excess_limit(_null(rng), n_sim=300)
    assert 0 < lim < 3


def _unit(k, events, source="X_OFF", dense=()):
    return {"unit": f"R-9{k:03d}", "target": f"S{k}", "on_mask": ON,
            "scans": [{"source": f"S{k}" if o else source} for o in ON],
            "coarse": [{"coarse": c, "dense": c in dense, "events": {"on": 0, "off": 0}} for c in (1, 2)],
            "event_fields": list(onoff.FIELDS), "one_scan_injection": None,
            "events": [[r, s, c, f, 0.1, "intermittent", True, "sum", 0, 12, 5, 1, 1, 1] for r, s, c, f in events],
            "provenance": {"track_r_version": "x"}}


def test_cuts_apply_to_both_roles():
    us = [_unit(0, [("on", 0, 1, 1401.0), ("off", 1, 2, 1402.0), ("off", 3, 1, 1410.0)], dense=(2,)),
          _unit(1, [("on", 2, 1, 1410.0005)]), _unit(2, [("on", 4, 1, 1410.001)], source="HIP1")]
    rec = st.recurrent(us)
    assert rec == {(0, 2), (1, 0), (2, 0)}
    assert st.counts(us, rec).sum(axis=0).tolist() == [1, 0, 0, 0, 0, 0]
    assert [st.off_kind(u) for u in us] == ["blank", "blank", "star"]


def test_analysis_runs_end_to_end():
    us = [_unit(k, [("on", 0, 1, 1401.0 + k), ("off", 3, 1, 1401.5 + k)]) for k in range(12)]
    s = st.analyse(us)
    assert s["primary"]["on_events"] == s["primary"]["off_events"] == 12 and not s["hint"]
    json.dumps(s)


def test_output_is_valid_json():
    u = _unit(0, [("on", 0, 1, 1401.0), ("off", 1, 2, 1402.0)])
    assert json.loads(onoff.dumps(u)) == u
    assert json.loads(onoff.dumps({**u, "events": []}))["events"] == []
