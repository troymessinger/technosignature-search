"""Offline tests for the Gaia dipper light-curve checks: a failed lookup must never count as a result."""
import json

import pytest
import requests

from pipeline.track_c import lightcurves as lc

IDS = ["4600805393095156224", "2278977993075266816", "5391045153257715201"]   # none survives a trip through float


def star(**kw):
    return {"verdict": "multi_dip", "dips_confirmed_in_bp_or_rp": 5, **kw}


class Reply:
    def __init__(self, text, status=200):
        self.text, self.status_code, self.ok = text, status, status < 400


def csv_reply(rows):
    head = ("source_id,ipd_frac_multi_peak,ipd_gof_harmonic_amplitude,phot_g_mean_flux,phot_bp_mean_flux,"
            "phot_rp_mean_flux,bp_rp")
    return Reply("\n".join([head] + [",".join(map(str, r)) for r in rows]))


@pytest.fixture(autouse=True)
def no_sleep(monkeypatch):
    monkeypatch.setattr(lc.time, "sleep", lambda s: None)


def test_failed_lookup_leaves_star_untested(monkeypatch):
    monkeypatch.setattr(requests, "post", lambda *a, **k: Reply("<html>down</html>", 503))
    done = {IDS[0]: star(), IDS[1]: {"verdict": "rejected_too_few_dips"}}
    lc.reassess(done)
    assert done[IDS[0]]["verdict"] == lc.UNTESTED
    assert done[IDS[1]]["verdict"] == "rejected_too_few_dips"


def test_old_failed_lookups_are_repaired_and_graded(monkeypatch):
    old = {"verdict": lc.ARTEFACT, "dips_confirmed_in_bp_or_rp": 4, "artefact_flags": ["not_found"]}
    done = {i: dict(old) for i in IDS}
    # clean star, double-peaked star, star with too much BP+RP light for its colour
    monkeypatch.setattr(requests, "post", lambda *a, **k: csv_reply([
        (IDS[0], 0, 0.02, 100, 60, 61, 1.0), (IDS[1], 9, 0.02, 100, 60, 61, 1.0), (IDS[2], 0, 0.02, 100, 90, 90, 1.0)]))
    lc.reassess(done)
    assert [done[i]["verdict"] for i in IDS] == ["multi_dip", lc.ARTEFACT, lc.ARTEFACT]
    assert [done[i]["artefact_flags"] for i in IDS] == [[], ["multi_peak"], ["bp_rp_flux_excess"]]


def test_rejected_query_is_loud(monkeypatch):
    monkeypatch.setattr(requests, "post", lambda *a, **k: Reply("<VOTABLE>Cannot parse query: unknown column", 400))
    with pytest.raises(RuntimeError, match="rejected by the archive"):
        lc.artefact_metrics(IDS)


def test_download_failure_is_not_a_result(monkeypatch):
    def load(ids, attempts):
        if int(IDS[1]) in ids:
            raise RuntimeError("HTTP 500")
        return {"x": list(ids[:1])}
    monkeypatch.setattr(lc, "_load", load)
    monkeypatch.setattr(lc, "_tables", lambda res: ((i, i) for i in res["x"]))
    monkeypatch.setattr(lc, "assess", lambda tab: {"verdict": "multi_dip"})
    got = lc.fetch_and_assess(IDS)
    assert got == {IDS[0]: {"verdict": "multi_dip"}, IDS[2]: {"verdict": "multi_dip"}}   # the failed star is absent


def test_main_retries_failed_downloads_and_stops_when_archive_is_down(monkeypatch, tmp_path):
    (tmp_path / "results" / "catalogue").mkdir(parents=True)
    ids = [str(5 * 10 ** 18 + i) for i in range(lc.BATCH * 5)]
    (tmp_path / "results/catalogue/dippers.csv").write_text("source_id_dr4,flags\n" + "\n".join(f"{i}," for i in ids))
    out = tmp_path / "results/dippers_lc.json"
    out.write_text(json.dumps({ids[0]: {"verdict": "no_light_curve"},
                               ids[1]: {"verdict": "no_light_curve", "archive_answered": True}}))
    asked = []
    monkeypatch.setattr(lc, "ROOT", tmp_path)
    monkeypatch.setattr(lc, "fetch_and_assess", lambda batch: asked.append(batch) or {})
    lc.main([])
    assert ids[0] in asked[0] and ids[1] not in asked[0]
    assert len(asked) == lc.MAX_FAILED_BATCHES
    assert list(json.loads(out.read_text())) == [ids[1]]
