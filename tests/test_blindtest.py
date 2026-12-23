"""Blind signal test: planting physics, bookkeeping, and the wall that keeps fakes out of real results (offline)."""
import json

import numpy as np
import pytest

from pipeline import physics as ph
from pipeline.blindtest import core
from pipeline.blindtest import track_a as T
from pipeline.track_a import autovet
from tests.test_autovet import _ev
from tests.test_track_a import synthetic


def test_signal_conserves_energy():
    """The heat over all wavelengths equals the starlight caught."""
    rng = np.random.default_rng(0)
    for _ in range(20):
        s = T.draw_signal(rng)
        assert abs(sum(w for _, w in s["components_T_K_and_share"]) - 1) < 1e-9
    nu = np.geomspace(1e10, 1e15, 20000)
    T_K = 320.0
    total = np.trapezoid(np.pi * ph.planck_nu(nu, T_K) / (ph.SIGMA_SB * T_K**4), nu)
    assert abs(total - 1) < 1e-3


def test_plant_changes_only_hosts_and_dims_the_star():
    df = synthetic()
    out, plants = T.plant(df, np.random.default_rng(3), 30)
    hosts = {p["source_id"] for p in plants}
    same = ~df["source_id"].isin(hosts)
    assert len(hosts) == 30
    assert df[same].equals(out[same])
    d = (out["phot_g_mean_mag"] - df["phot_g_mean_mag"])[~same]
    assert (d > 0).all()


def test_big_template_swarms_are_flagged_and_tiny_ones_are_not(monkeypatch):
    df = synthetic()
    for f, lo, hi in ((0.2, 0.9, 1.0), (1e-7, 0.0, 0.1)):
        monkeypatch.setattr(T, "draw_signal", lambda rng, f=f: {
            "kind": "template", "f": f, "components_T_K_and_share": [[340.0, 0.25], [250.0, 0.75]]})
        got = T.search(df, "A-TEST", np.random.default_rng(1), 20)
        assert lo <= np.mean([p["candidate"] is not None for p in got]) <= hi


def test_undetected_host_can_become_a_detection(monkeypatch):
    df = synthetic()
    df.loc[:50, "w3mpro_error"] = np.nan
    df.loc[:50, "ph_qual"] = "AAUU"
    df.loc[51:80, ["w3mpro_error", "w4mpro_error"]] = 0.3  # faint detections that set the noise level
    monkeypatch.setattr(T, "draw_signal", lambda rng: {"kind": "hot", "f": 0.3, "components_T_K_and_share": [[600.0, 1.0]]})
    out, plants = T.plant(df, np.random.default_rng(1), 20, exclude=df["source_id"][51:])
    q = out.set_index("source_id").loc[[p["source_id"] for p in plants], "ph_qual"]
    assert (q.str[2] == "A").all()


def test_signal_reaches_the_vetting_evidence():
    p = {"w1mpro": 9.0, "w2mpro": 8.0, "w3snr": 30.0, "w4snr": 9.0}
    ev = T.with_signal(_ev(), p)
    v = autovet.assess({"source_id": 1234, "ra": 10.0, "dec": 20.0}, ev)
    assert v["status"] == "pass" and v["warnings"]


def test_pack_entry_hides_identity():
    df = synthetic()
    p = next(p for p in T.search(df, "A-TEST", np.random.default_rng(1), 60) if p["candidate"])
    ev = _ev()
    ev["gaia"][0]["source_id"] = p["source_id"]
    text = json.dumps(T.pack_entry(p["candidate"], ev))
    assert str(p["source_id"]) not in text and core.MARK not in text and '"ra"' not in text and "designation" not in text


def test_funnel_adds_up():
    f = core.funnel([{"died_at": d} for d in ("quality_cuts", "five_sigma", "vetting_rules", None, None)], T.STAGES)
    assert f["survived"]["k"] == 2 and [s["entered"] for s in f["stages"]] == [5, 4, 3]


def test_output_cannot_go_into_real_results():
    for d in core.PROTECTED:
        with pytest.raises(SystemExit):
            core.check_out_dir(core.ROOT / d / "x")


def test_no_planted_signal_in_real_results():
    for d in ("results", "work_units", "skydex"):
        for p in (core.ROOT / d).rglob("*"):
            if p.suffix in (".json", ".jsonl", ".csv", ".md"):
                t = p.read_text(errors="ignore")
                assert f'"kind": "{core.MARK}"' not in t and "BT1-" not in t and "BT2-" not in t, p


def test_workflow_cannot_commit_real_results():
    t = (core.ROOT / ".github" / "workflows" / "blind-test.yml").read_text()
    adds = [line.strip() for line in t.splitlines() if "git add" in line]
    assert adds and all(a.startswith('git add "blind_tests/') for a in adds)
