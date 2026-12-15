"""Offline tests for Track W (white dwarfs)."""
import numpy as np
import pandas as pd

from pipeline import physics as ph
from pipeline.track_w import analysis as an, fetch, units


def _wd(teff=12000.0, g=15.0):
    # Gaia mags of a blackbody normalised to G
    T = teff
    s = {b: ph.planck_nu(ph.C / (lam * 1e-6), T) / ph.JY for b, (lam, zp) in an.GAIA.items()}
    k = an.GAIA["G"][1] * 10 ** (-0.4 * g) / s["G"]
    mags = {b: -2.5 * np.log10(k * s[b] / an.GAIA[b][1]) for b in s}
    return {"GaiaEDR3": 1, "WDJname": "WDJ000000.00+000000.00", "RAdeg": 10.0, "DEdeg": 40.0, "Plx": 50.0,
            "e_Plx": 0.1, "pmRA": 100.0, "pmDE": -50.0, "Pwd": 0.99, "Gmag": mags["G"], "e_Gmag": 0.001,
            "BPmag": mags["BP"], "e_BPmag": 0.005, "RPmag": mags["RP"], "e_RPmag": 0.005, "TeffH": teff,
            "TeffHe": np.nan, "GLAT": 40.0}


def _wise(row, extra=None):
    T, atm, om, pred, fbol = an.photosphere(row)
    f = pred.copy()
    if extra is not None:
        f = f + extra(fbol)
    mags = [-2.5 * np.log10(f[i] / ph.BANDS[b]["zp_jy"]) for i, (b, _, _) in enumerate(an.IR)]
    w = {"wid": 1, "designation": "J000000.00+000000.0", "sep_arcsec": 0.3, "ph_qual": "AAAA", "nb": 1,
         "cc_flags": "0000", "ext_flg": 0, "moon_lev": "0000"}
    for i, (b, mc, ec) in enumerate(an.IR):
        w[mc], w[ec] = mags[i], 0.02
    for i in range(1, 5):
        w[f"w{i}snr"] = 50.0
    return pd.DataFrame([w])


def test_units():
    us = units.units()
    assert len(us) == 112 and us[0]["id"] == "W-000" and us[-1]["id"] == "W-111"


def test_no_excess_for_bare_photosphere():
    row = _wd()
    rows, sens, stats = an.analyse(pd.DataFrame([row]), _wise(row))
    assert stats["allwise_matched"] == 1 and rows == []


def _ex(T, tau):
    return lambda fbol: np.array([ph.greybody_fnu_jy(b, T, tau * fbol) for b, _, _ in an.IR])


def test_waste_heat_excess_classified():
    row = _wd()
    rows, _, _ = an.analyse(pd.DataFrame([row]), _wise(row, _ex(350.0, 0.3)))
    assert len(rows) == 1 and rows[0]["class"] == "waste_heat_compatible"
    assert 250 <= rows[0]["excess_fit"]["T_K"] <= 500
    assert rows[0]["tier"] == "clean"


def test_warm_dust_classified():
    row = _wd()
    rows, _, _ = an.analyse(pd.DataFrame([row]), _wise(row, _ex(1200.0, 0.01)))
    assert len(rows) == 1 and rows[0]["class"] == "warm_dust_like"


def test_blend_rejected():
    row = _wd()
    nb = pd.DataFrame([{"wid": 1, "source_id": 2, "phot_g_mean_mag": 16.0, "phot_rp_mean_mag": 15.0, "sep_arcsec": 2.5}])
    rows, _, _ = an.analyse(pd.DataFrame([row]), _wise(row, _ex(1200.0, 0.01)), nb)
    assert rows[0]["tier"] == "rejected"


def test_f_min_monotonic_in_distance():
    near, far = _wd(g=13.0), _wd(g=18.0)
    f = []
    for r in (near, far):
        T, atm, om, pred, fbol = an.photosphere(r)
        thr = an.thresholds(pred, np.zeros(7), np.zeros(7), np.zeros(7, bool), False)
        f.append(an.f_min(thr, fbol, 300.0))
    assert f[0] < f[1] <= 1.0


def test_unmatched_counts_in_sensitivity():
    row = _wd(g=12.0)
    rows, sens, stats = an.analyse(pd.DataFrame([row]), pd.DataFrame())
    assert stats["allwise_matched"] == 0 and sens["1000K"]["f<=0.9"] == 1


def test_dips():
    rng = np.random.default_rng(1)
    n = 200
    mag = 17 + rng.normal(0, 0.02, n)
    mag[[10, 50, 120]] += 0.6
    lc = pd.DataFrame({"oid": 1, "filtercode": "zr", "mag": mag, "magerr": 0.02, "mjd": 58000 + np.arange(n) * 1.3})
    r = an.dips(lc)
    assert r["objects"][0]["n_dip"] == 3 and "repeated_deep_dips" in an.dip_flags(r)
    lc["mag"] = 17 + rng.normal(0, 0.02, n)
    assert "repeated_deep_dips" not in an.dip_flags(an.dips(lc))


def test_vizier_tsv_parse():
    txt = "#comment\n\nGaiaEDR3\tRAdeg\n\tdeg\n---\t---\n123\t1.5\n456\t2.5\n"
    df = fetch._vizier_tsv(txt)
    assert list(df.GaiaEDR3) == ["123", "456"]


def test_propagate():
    df = pd.DataFrame({"RAdeg": [10.0], "DEdeg": [0.0], "pmRA": [3600.0], "pmDE": [0.0]})
    ra, dec = fetch.propagate(df, 2017.0)
    assert abs(ra[0] - 10.001) < 1e-9


def test_covering_cone_contains_box():
    for u in units.units():
        ra, de, r = fetch.covering_cone(u)
        for a in np.linspace(u["ra0"], u["ra1"], 7):
            for d in np.linspace(u["dec0"], u["dec1"], 7):
                assert fetch.sep_arcsec(ra, de, a, d) / 3600 <= r
        assert r < 40


def test_catalogue_fixed_width_parse():
    import io
    from pipeline.track_w import catalogue as cat
    line = [" "] * 1436
    def put(label, text):
        a, b = cat.SPECS[label]
        t = text.rjust(b - a + 1)
        line[a - 1:b] = list(t)
    put("WDJname", "WDJ000000.00+000000.00"); put("GaiaEDR3", "1234567890123456789")
    put("RAdeg", "10.12345678901"); put("DEdeg", "-5.00000000000"); put("Pwd", "0.990000"); put("Gmag", "17.1234")
    put("TeffH", "12000.00"); put("TeffHe", "-")
    low = line.copy(); a, b = cat.SPECS["Pwd"]; low[a - 1:b] = list("0.100000")
    df = cat.parse(io.StringIO("".join(line) + "\n" + "".join(low) + "\n"))
    assert len(df) == 1 and int(df.GaiaEDR3[0]) == 1234567890123456789 and abs(df.RAdeg[0] - 10.12345678901) < 1e-9
    assert np.isnan(df.TeffHe[0])


def test_aggregate_runs(tmp_path, monkeypatch):
    import json
    from pipeline.track_w import aggregate
    row = _wd()
    rows, sens, stats = an.analyse(pd.DataFrame([row]), _wise(row, _ex(350.0, 0.3)), None, 1e-4)
    (tmp_path / "units").mkdir()
    (tmp_path / "ztf").mkdir()
    unit = {"unit_id": "W-000", "area_deg2": 400.0, "counts": dict(stats, rejected=0, flagged=0, clean=1),
            "class_counts": {"waste_heat_compatible|clean": 1}, "flag_counts": {}, "sensitivity": sens,
            "control": {"excess_not_rejected_by_class": {"companion_like": 2}}, "ztf_targets": [["1", 10.0, 40.0, 15.0]],
            "sources": rows}
    (tmp_path / "units" / "W-000.json").write_text(json.dumps(unit))
    (tmp_path / "ztf" / "shard-0.json").write_text(json.dumps({"n_targets": 1, "done": 1, "no_data": 0, "errors": 0, "flagged": []}))
    monkeypatch.setattr(aggregate, "D", tmp_path)
    aggregate.main()
    s = json.loads((tmp_path / "summary.json").read_text())
    assert s["unexplained_by_class"] == {"waste_heat_compatible": 1}
    assert "chance control" in (tmp_path / "SUMMARY.md").read_text()
