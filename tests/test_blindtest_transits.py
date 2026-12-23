"""Blind test of the transit search: planting, bookkeeping and the review pack (offline)."""
import numpy as np
import pytest

from pipeline.blindtest import artificial as A
from pipeline.blindtest import transits as B
from pipeline.transits import shapes


@pytest.mark.parametrize("kind", A.KINDS)
def test_dips_have_the_drawn_depth_and_stay_inside_the_star(kind):
    t = np.arange(0, 1400, 0.0204)
    for seed in range(5):
        p = A.draw(kind, 0.0, 1400.0, np.random.default_rng(seed))
        d = A.dip(t, p, 0.0204)
        assert d.min() >= 0 and d.max() <= 0.95
        if kind != "swarm":                                  # swarm dips can overlap
            assert d.max() <= 1.01 * p["depth"]


def test_wedge_is_lopsided_and_a_round_object_is_not():
    for kind, lopsided in (("wedge", True), ("round", False)):
        x, y = A.profile(kind, 1.5, 0.0, np.random.default_rng(1))
        assert (np.abs(y - y[::-1]).max() > 0.1) == lopsided


def test_neighbour_light_makes_the_raw_dip_shallower():
    t = np.arange(0, 100, 0.0204)
    p = A.draw("wedge", 0.0, 100.0, np.random.default_rng(3), period_range=(5, 6))
    one = np.ones(len(t))
    f, raw, d = A.plant(t, one, one, 0.6 * one, p, 0.0204)
    assert np.allclose(1 - raw, 0.6 * (1 - f))


def _star(events, score=0.0):
    return {"events": events, "anomaly_score": score}


def test_outcomes():
    p = {"events": [(10.0, 0.4, 0.01)], "full_width": 1.0}
    hit = {"t_start": 9.8, "duration_d": 0.4, "near_gap": False, "pdc_only": False}
    other = dict(hit, t_start=50.0)
    assert B.outcome(_star([other]), _star([other]), p, False) == "no_dip_found"
    assert B.outcome(_star([hit]), _star([hit]), p, False) == "called_ordinary"
    assert B.outcome(_star([]), _star([hit]), p, False) == "dips_set_aside"
    assert B.outcome(_star([dict(hit, pdc_only=True)]), _star([hit]), p, False) == "dips_set_aside"
    assert B.outcome(_star([hit], 1.0), _star([hit]), p, True) == "known_binary_list"
    assert B.outcome(_star([hit], 1.0), _star([hit]), p, False) is None


def test_pack_entry_hides_the_star_and_giveaways_are_found():
    t = np.arange(0, 80, 0.0208)
    f = 1 + np.random.default_rng(0).normal(0, 3e-4, len(t))
    f[(t % 6) < 0.2] -= 0.01
    s = dict(shapes.analyse(t, f, f_raw=f), id=8462852, unit="K-0099", mission="Kepler", known="", target_share=0.9)
    text = str(B.pack_entry(s))
    assert "8462852" not in text and "K-0099" not in text and "t0" not in text
    pack = {f"x{i}": {"a": 1.25 if i < 3 else 2.0 + i} for i in range(6)}
    assert B.giveaways(pack, {"x0", "x1", "x2"}) and not B.giveaways(pack, {"x0", "x1", "x4"})
    assert not B.giveaways(pack, {"x0", "x1", "x2"}, natural=[{"a": 1.25}])
