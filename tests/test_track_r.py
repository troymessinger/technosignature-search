"""Offline tests of the Track R radio search with synthetic dynamic spectra (no network)."""
import math

import numpy as np
import pytest

from pipeline.track_r import anomaly, core, dedoppler as dd, injection

FOFF, TSAMP, F0 = -2.7939677238464355, 18.253611008, 1420.0e6
TSTARTS = [60000 + i * 330 / 86400 for i in range(6)]
ON = [True, False] * 3


def cadence(nf=2 ** 15, seed=0):
    rng = np.random.default_rng(seed)
    bp = 1e9 * (1 + 0.3 * np.sin(np.linspace(0, 3, nf)))
    return [(bp * (1 + rng.normal(0, 0.05, (16, nf)))).astype(np.float32) for _ in range(6)]


def add(raws, drift, chan_ref, snr, which):
    tsec = [(t - TSTARTS[0]) * 86400 for t in TSTARTS]
    for i in which:
        scale = dd.normalise(raws[i], dc_blank=False)[1]
        injection.add_tone(raws[i], scale, chan_ref + drift * tsec[i] / FOFF, drift / FOFF * TSAMP, snr / 4)


def freq(chan):
    return (F0 + chan * FOFF) / 1e6


def test_noise_only_gives_no_events():
    ev, counts = core.process_channel(cadence(seed=3), TSTARTS, ON, FOFF, TSAMP, F0)
    assert ev == [] and counts["hits"] == 0


def test_on_only_tones_survive_and_rfi_is_rejected():
    raws = cadence()
    add(raws, -0.4, 8000, 40, [0, 2, 4])           # slow drift, ON only
    add(raws, 3.0, 16000, 120, [0, 2, 4])          # faster than a typical +-4 Hz/s search can follow well
    add(raws, 0.0, 12000, 40, range(6))            # interference: in every scan
    add(raws, 0.25, 24000, 40, range(6))           # drifting interference
    ev, counts = core.process_channel(raws, TSTARTS, ON, FOFF, TSAMP, F0)
    found = {(round(e["f_mhz"], 3), e["class"]) for e in ev}
    assert (round(freq(8000), 3), "continuous") in found
    assert (round(freq(16000), 3), "continuous") in found
    assert len(ev) == 2
    assert counts["rejected_off"] >= 2
    for e in ev:
        assert e["off_max_snr"] < 5


def test_very_fast_drift_is_found():
    raws = cadence(nf=2 ** 16, seed=5)
    add(raws, 60.0, 40000, 4000, [0, 2, 4])        # 60 Hz/s: ~390 channels per integration
    ev, _ = core.process_channel(raws, TSTARTS, ON, FOFF, TSAMP, F0)
    assert len(ev) == 1
    assert ev[0]["drift_hz_s"] == pytest.approx(60.0, rel=0.1)
    assert ev[0]["level"] >= 8


def test_intermittent_tone_found_by_top_two_statistic():
    raws = cadence(seed=7)
    rng = np.random.default_rng(1)
    tsec = [(t - TSTARTS[0]) * 86400 for t in TSTARTS]
    for i in (0, 2, 4):
        scale = dd.normalise(raws[i], dc_blank=False)[1]
        rows = set(rng.choice(16, 2, replace=False).tolist())
        injection.add_tone(raws[i], scale, 10000 - 0.1 * tsec[i] / FOFF, -0.1 / FOFF * TSAMP, 14, rows)
    ev, _ = core.process_channel(raws, TSTARTS, ON, FOFF, TSAMP, F0)
    assert len(ev) == 1
    e = ev[0]
    assert e["f_mhz"] == pytest.approx(freq(10000), abs=1e-4)
    assert e["duty"] <= 0.25


def test_levels_cover_requested_drift():
    for mdr in (0.5, 4, 50, 300):
        cpi = mdr * TSAMP / abs(FOFF)
        L = dd.levels_for(cpi)[-1]
        s, w, kmin, kmax = dd.level_geometry(L, 16)
        assert kmax * s / 15 >= cpi or L == 0


def test_anomaly_scores_unusual_event_higher():
    pop = [{"snr": 12 + i % 5, "top2": 5, "drift_hz_s": 0.01 * (i % 7), "f_start_mhz": 1420.0, "level": 0}
           for i in range(100)]
    evs = [{"max_on_snr": 13, "max_on_top2": 5, "drift_hz_s": 0.02, "f_mhz": 1420.0, "level": 0},
           {"max_on_snr": 40, "max_on_top2": 30, "drift_hz_s": 50.0, "f_mhz": 1420.0, "level": 8}]
    anomaly.score(evs, pop)
    assert evs[1]["anomaly"] > 3 * evs[0]["anomaly"]


def test_hdf5_unit_end_to_end(tmp_path):
    h5py = pytest.importorskip("h5py")
    from pipeline.track_r import run
    nfpc, ncoarse = 2 ** 14, 2
    raws = cadence(nf=nfpc * ncoarse, seed=11)
    add(raws, 0.5, nfpc + 5000, 40, [0, 2, 4])
    scans = []
    for i, x in enumerate(raws):
        p = tmp_path / f"scan{i}.h5"
        with h5py.File(p, "w") as h:
            d = h.create_dataset("data", data=x[:, None, :], chunks=(16, 1, nfpc))
            for k, v in {"fch1": F0 / 1e6, "foff": FOFF / 1e6, "tsamp": TSAMP, "tstart": TSTARTS[i],
                         "source_name": "STAR" if ON[i] else f"OFF{i}", "nfpc": nfpc}.items():
                d.attrs[k] = v
        scans.append({"url": str(p), "on": ON[i]})
    lo = freq(nfpc * ncoarse) - 0.01
    unit = {"unit": "R-TEST", "target": "STAR", "band_mhz": [lo, F0 / 1e6 + 0.01], "scans": scans}
    res = run.run_unit(unit, n_inject=0, log=lambda *a: None)
    assert res["counts"]["coarse_channels"] == 2
    assert [e["coarse"] for e in res["events"]] == [1]
    assert res["events"][0]["class"] == "continuous"


def test_wandering_interference_in_off_scans_is_rejected():
    """R-0004 lesson: a tone whose drift changes between scans must not slip past the OFF test."""
    raws = cadence(seed=13)
    tsec = [(t - TSTARTS[0]) * 86400 for t in TSTARTS]
    rng = np.random.default_rng(3)
    for i in range(6):                              # same tone in every scan, random drift each scan
        d = float(rng.choice([-0.2, 0.1, 0.35, -0.1, 0.3, 1.2]))
        scale = dd.normalise(raws[i], dc_blank=False)[1]
        injection.add_tone(raws[i], scale, 12000 + 20 * rng.standard_normal(), d / FOFF * TSAMP, 200 / 4)
    ev, counts = core.process_channel(raws, TSTARTS, ON, FOFF, TSAMP, F0)
    assert ev == []


def test_limits_helpers():
    from pipeline.track_r import limits
    assert limits.hip_of("HIP105769") == 105769 and limits.hip_of("GJ699") == 87937
    comp = {"continuous_snr10_drift0-1": {"fraction": 0.1}, "continuous_snr10_drift1-10": {"fraction": 0.5},
            "continuous_snr15_drift0-1": {"fraction": 1.0}, "continuous_snr15_drift1-10": {"fraction": 0.95}}
    assert limits.snr_at(comp) == 15


def test_expected_sky_drift_near_meridian():
    from pipeline.track_r import skydrift
    # a source on the meridian at dec 0: about -0.12 Hz/s at 1.42 GHz
    mjd = 60000.0
    ra = math.degrees(skydrift.gmst_rad(mjd)) + skydrift.GBT_LON_DEG
    d, ha = skydrift.expected_drift(1420.0, ra % 360, 0.0, mjd)
    assert d == pytest.approx(-0.124, abs=0.003) and min(ha, 360 - ha) < 1e-6
