"""Bulk vetting rules and the vetted upper limits, with no network access."""
import math

from pipeline.track_a import autovet as A
from pipeline.track_a import limits as L

SID = 1234


def _ev(**kw):
    ev = {"gaia": [{"source_id": SID, "sep": 0.0, "g_mag": 12.0, "gal_label": None, "qso_label": None, "vari_class": None}],
          "gaia_labels_checked": True,
          "allwise": [{"designation": "J0", "sep": 0.2, "w1mpro": 8.0, "w2mpro": 7.9, "w3rchi2": 1.0, "w4rchi2": 0.9, "nb": 1}],
          "xsc": [], "catwise": [], "milliquas": [],
          "optical": {"catalogue": "ps1_dr2", "sources": []},
          "ir_motion": {"verdict": "comoving"}}
    ev.update(kw)
    return ev


T = {"source_id": SID, "ra": 10.0, "dec": 20.0}


def test_isolated_star_passes():
    v = A.assess(T, _ev())
    assert v["status"] == "pass" and not v["failed"]


def test_each_rule_fails():
    gaia = _ev()["gaia"]
    cases = {
        "gaia_neighbour": _ev(gaia=gaia + [{"source_id": 9, "sep": 4.4, "g_mag": 20.5}]),
        "crowded": _ev(gaia=gaia + [{"source_id": i, "sep": 8.0 + i, "g_mag": 19.0} for i in range(3)]),
        "ir_neighbour": _ev(allwise=_ev()["allwise"] + [{"designation": "J1", "sep": 9.0}]),
        "galaxy_in_beam": _ev(optical={"catalogue": "ps1_dr2", "sources": [
                                                                            {"sep": 7.0, "type": "EXP"}]}),
        "known_object": _ev(milliquas=[{"name": "Q", "type": "Q", "sep": 2.0}]),
        "poor_psf_fit": _ev(allwise=[{"designation": "J0", "sep": 0.2, "w1mpro": 8, "w2mpro": 8, "w3rchi2": 5.0, "nb": 1}]),
        "ir_position": _ev(ir_motion={"verdict": "mismatch", "catwise_offset_arcsec": 3.0}),
    }
    for rule, ev in cases.items():
        v = A.assess(T, ev)
        assert v["status"] == "fail" and rule in v["failed"], (rule, v)
        assert all(r for r in v["reasons"])
    yso = _ev(gaia=[dict(gaia[0], vari_class="YSO")])
    assert "known_object" in A.assess(T, yso)["failed"]
    gal = _ev(gaia=gaia + [{"source_id": 7, "sep": 10.0, "g_mag": 20.0, "gal_label": "galaxy"}])
    assert "galaxy_in_beam" in A.assess(T, gal)["failed"]


def test_red_w1w2_colour_warns_but_does_not_reject():
    v = A.assess(T, _ev(allwise=[{"designation": "J0", "sep": 0.2, "w1mpro": 9.0, "w2mpro": 8.0, "nb": 1}]))
    assert v["status"] == "pass" and v["warnings"] and "Warning" in A.reason_text(v, "ps1_dr2")


def test_reassess_uses_saved_evidence_and_leaves_pending_alone():
    old = {"source_id": SID, "version": 3, "status": "fail", "failed": ["agn_colour"], "missing": [], "reasons": ["x"],
           "evidence": _ev(allwise=[{"designation": "J0", "sep": 0.2, "w1mpro": 9.0, "w2mpro": 8.0, "nb": 1}])}
    pend = dict(old, status="pending", missing=["gaia"])
    assert A.reassess({1: old, 2: pend}) == 1
    assert old["status"] == "pass" and old["version"] == A.VERSION and pend["version"] == 3


def test_bulk_pass_still_waits_for_review():
    from pipeline.vet import awaiting_review as w
    auto = "pipeline.track_a.autovet v4"
    assert w(None) and w({"status": "needs_followup", "checked_by": auto})
    assert not w({"status": "rejected", "checked_by": auto}) and not w({"status": "needs_followup", "checked_by": "Claude"})


def test_outage_means_pending_not_pass():
    assert A.assess(T, _ev(gaia="error: HTTP 500"))["status"] == "pending"
    assert A.assess(T, _ev(milliquas="error: timeout"))["status"] == "pending"
    assert A.assess(T, _ev(gaia_labels_checked=False))["status"] == "pending"
    # a clear failure is still recorded even if another check is missing
    assert A.assess(T, _ev(milliquas="error: x", ir_motion={"verdict": "mismatch", "catwise_offset_arcsec": 3.0}))["status"] == "fail"


def test_no_optical_coverage_is_not_missing():
    v = A.assess(T, _ev(optical={"catalogue": "none", "sources": []}))
    assert v["status"] == "pass"


def test_poisson_and_wilson():
    assert math.isclose(L.poisson_upper(0), 2.9957, rel_tol=1e-3)
    assert math.isclose(L.poisson_upper(3), 7.7537, rel_tol=1e-3)
    assert 0 < L.wilson_lower(50, 100) < 0.5


def _unit(uid, cands):
    return {"unit_id": uid, "status": "ok", "limits": {"n_stars": 1000},
            "injection_recovery": {"f_injected": [0.01, 0.1], "T_rad_grid_K": [300.0], "T_arr_K": 250.0,
                                   "recovered_fraction": [[0.5, 1.0]]},
            "candidates": [{"source_id": s, "swarm_fit": {"f": f}} for s, f in cands]}


def test_limits_count_unrejected_candidates_and_control_pass_rate():
    units = [_unit("A-0001", [(1, 0.02), (2, 0.002)]), _unit("A-0002", [(3, 0.05)])]
    checks = {1: {"kind": "candidate", "unit": "A-0001", "status": "pass"},
              2: {"kind": "candidate", "unit": "A-0001", "status": "fail"}}
    # candidate 3 has no check yet: counts as a possible host
    for i in range(100):
        checks[1000 + i] = {"kind": "control", "unit": "A-0001" if i < 50 else "A-0002",
                            "status": "pass" if i % 2 else "fail"}
    r = L.compute(units, checks)
    assert r["candidates_rejected_auto"] == 1 and r["candidates_pending"] == 1
    # f=0.01: candidates 1 (0.02) and 3 (0.05); f=0.1: only 3 f_fit >= 0.1 counts -> candidate 3
    assert r["k_possible_hosts_by_Trad_and_f"] == [[2, 1]]
    lo = L.wilson_lower(50, 100)
    n_eff = 2 * 1000 * 0.5 * lo
    assert math.isclose(r["n_effective_by_Trad_and_f"][0][0], round(n_eff, 1), rel_tol=1e-3)
    assert math.isclose(r["hosting_fraction_95pct_upper_limit_by_Trad_and_f"][0][0], L.poisson_upper(2) / n_eff,
                        rel_tol=1e-3)


def test_units_without_checked_controls_add_no_sensitivity():
    units = [_unit("A-0001", []), _unit("A-0002", [])]
    checks = {10: {"kind": "control", "unit": "A-0001", "status": "pass"}}
    r = L.compute(units, checks)
    assert r["units_with_checked_controls"] == 1
    assert r["n_detectable_before_vetting_by_Trad_and_f"][0] == [1000, 2000]


def test_ir_position_needs_offset_or_stationary_source():
    # a pm difference alone (CatWISE systematics on a bright star at the same position) is not a failure
    same = {"verdict": "mismatch", "catwise_offset_arcsec": 0.09, "kappa": 1.5, "stationary_rejected_sigma": 4.7}
    assert A.assess(T, _ev(ir_motion=same))["status"] == "pass"
    off = dict(same, catwise_offset_arcsec=2.4)
    assert "ir_position" in A.assess(T, _ev(ir_motion=off))["failed"]
    still = dict(same, kappa=0.1)
    assert "ir_position" in A.assess(T, _ev(ir_motion=still))["failed"]


def test_fast_star_is_not_its_own_neighbour():
    t = {"source_id": 1037131492704550656, "ra": 134.4900, "dec": 57.145750}  # moves 0.56"/yr
    pm = [-403.0, -387.62]
    ra10 = t["ra"] - 5.5 * pm[0] / 3.6e6 / math.cos(math.radians(t["dec"]))
    dec10 = t["dec"] - 5.5 * pm[1] / 3.6e6
    h, m, a = ra10 / 15, ra10 / 15 % 1 * 60, dec10 % 1 * 60
    star = {"designation": f"J{int(h):02d}{int(m):02d}{m % 1 * 60:05.2f}+{int(dec10):02d}{int(a):02d}{a % 1 * 60:04.1f}", "sep": 3.1}
    assert A.allwise_sep(t, star, {"gaia_pm_masyr": pm}) < 0.3
    assert A.allwise_sep(t, star, None) == 3.1
