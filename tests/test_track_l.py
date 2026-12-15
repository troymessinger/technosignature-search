"""Track L (star lifting): offline tests with synthetic catalogues."""
import numpy as np
import pandas as pd

from pipeline.track_l import analysis as A
from pipeline.track_v.fetch import parse_tsv  # noqa: F401  (shared VizieR parser)

rng = np.random.default_rng(1)


def abund(n, feh_sigma=0.0):
    ids = [str(10_000 + i) for i in range(2 * n)]
    feh = np.repeat(rng.normal(0, 0.3, n), 2) + rng.normal(0, 0.03, 2 * n) + rng.normal(0, feh_sigma, 2 * n)
    return pd.DataFrame({"source_id": ids, "teff": 5800 + rng.normal(0, 50, 2 * n), "e_teff": 50,
                         "logg": 4.4, "feh": feh, "e_feh": 0.03, "ali": np.repeat(rng.normal(2.2, 0.3, n), 2)
                         + rng.normal(0, 0.05, 2 * n), "e_ali": 0.05, "ali_limit": False, "rv": 0.0, "vsini": 3.0,
                         "snr": 100})


def pairs_for(ab):
    ids = ab["source_id"].tolist()
    n = len(ids) // 2
    return pd.DataFrame({"id1": ids[0::2], "id2": ids[1::2], "sep_au": 1000.0, "r_chance": 0.001,
                         "bintype": "MSMS", "plx1": 10.0, "plx2": 10.0, "gmag1": 9.0, "gmag2": 9.5,
                         "bpmag1": 9.4, "bpmag2": 9.9, "rpmag1": 8.6, "rpmag2": 9.1})[:n]


def test_pair_feh_flags_only_the_planted_outlier():
    ab = abund(400)
    ab.loc[1, "feh"] = ab.loc[0, "feh"] - 0.6  # pair 0: star 2 has lost metals
    st, rows = A.pair_feh(A.join_pairs(pairs_for(ab), ab), "galah")
    assert st["n_twins"] == 400 and st["n_flagged"] == 1
    assert rows[0]["id1"] == "10000" and abs(rows[0]["delta"] - 0.6) < 0.01
    assert 0.9 < st["error_scale"] < 1.6


def test_pair_feh_error_scale_absorbs_underestimated_errors():
    ab = abund(400, feh_sigma=0.08)  # true scatter far above the quoted 0.03
    st, rows = A.pair_feh(A.join_pairs(pairs_for(ab), ab), "apogee")
    assert st["error_scale"] > 2 and st["n_flagged"] == 0


def test_pair_feh_skips_non_twins():
    ab = abund(200)
    ab.loc[1, "feh"] -= 0.8
    ab.loc[1, "teff"] = ab.loc[0, "teff"] - 900  # different Teff: systematics, not a twin
    st, rows = A.pair_feh(A.join_pairs(pairs_for(ab), ab), "galah")
    assert st["n_flagged"] == 0


def test_pair_li_detection_vs_limit():
    ab = abund(300)
    ab.loc[3, ["ali", "ali_limit"]] = [0.6, True]  # pair 1: companion's Li gone (upper limit 0.6)
    ab.loc[2, "ali"] = 2.5
    ab.loc[4, ["ali", "ali_limit"]] = [3.5, True]  # an upper limit that is high says nothing
    st, rows = A.pair_li(A.join_pairs(pairs_for(ab), ab), "galah")
    assert [r["id1"] for r in rows] == ["10002"] and rows[0]["delta"] >= 1.0


def members_for(ab, n_per=20):
    m = ab[["source_id"]].copy()
    m["cluster"] = [f"C{i // n_per}" for i in range(len(m))]
    m["prob"] = 0.9
    return m


def test_cluster_feh_outlier_and_rv_offset():
    ab = abund(100)
    ab["feh"] = np.repeat([0.0, -0.2, 0.1, 0.3, -0.1], 40)[: len(ab)] + rng.normal(0, 0.03, len(ab))
    ab.loc[5, ["feh", "rv"]] = [-0.6, 30.0]
    # cool dwarfs that all come out 0.4 dex low (a survey systematic) are compared with each other: no flag
    ab.loc[40:49, "teff"] = 3900.0
    ab.loc[40:49, "feh"] -= 0.4
    st, rows = A.cluster_feh(members_for(ab, 40), ab, "galah")
    assert st["n_clusters"] == 5 and [r["source_id"] for r in rows] == ["10005"]
    assert rows[0]["rv_offset"] == 30.0 and A.mimics(rows[0]) == ["rv_mismatch"]


def test_cluster_li_poor_sibling():
    ab = abund(50)
    ab["ali"] = 2.6 + rng.normal(0, 0.05, len(ab))
    ab.loc[7, ["ali", "ali_limit"]] = [1.0, True]
    st, rows = A.cluster_li(members_for(ab, 25), ab, "galah")
    assert [r["source_id"] for r in rows] == ["10007"] and rows[0]["upper_limit"]


def test_ms_ridge_and_inverted_pairs():
    # main sequence M_G = 4.7 + 4.5 (c - 0.82) for many pairs, plus one subgiant whose companion is bluer & brighter
    n = 3000
    c1 = rng.uniform(0.4, 2.5, n)
    c2 = rng.uniform(0.4, 2.5, n)
    plx = 10.0
    def g(c):
        return 4.7 + 4.5 * (c - 0.82) - 5 * np.log10(plx / 100) + rng.normal(0, 0.1, len(c))
    p = pd.DataFrame({"id1": [f"a{i}" for i in range(n)], "id2": [f"b{i}" for i in range(n)], "plx1": plx,
                      "plx2": plx, "gmag1": g(c1), "gmag2": g(c2), "bpmag1": c1 + 10, "rpmag1": 10.0,
                      "bpmag2": c2 + 10, "rpmag2": 10.0, "sep_au": 500.0, "r_chance": 0.01, "bintype": "MSMS"})
    # pair 0: subgiant at c=1.0, M_G=3.5 (2.1 mag above ridge); companion on the MS at c=0.5 (M_G~3.26)
    # pair 1: subgiant with a normal (redder, fainter) MS companion
    dm = - 5 * np.log10(plx / 100)
    for i, (cs, ms_c) in enumerate([(1.0, 0.5), (1.0, 1.2)]):
        p.loc[i, ["bpmag1", "gmag1"]] = [cs + 10, 3.5 + dm]
        p.loc[i, ["bpmag2", "gmag2"]] = [ms_c + 10, 4.7 + 4.5 * (ms_c - 0.82) + dm - 0.4]
    rc, rm = A.ms_ridge(np.r_[p["bpmag1"] - p["rpmag1"]], np.r_[p["gmag1"] + 5 * np.log10(plx / 100)])
    assert abs(np.interp(0.82, rc, rm) - 4.7) < 0.1
    st, rows = A.inverted_pairs(p)
    assert st["n_subgiant_plus_ms"] == 2
    assert [r["evolved_id"] for r in rows] == ["a0"]


def test_fits_columns_reads_big_endian_and_missing(tmp_path):
    from astropy.io import fits
    from pipeline.track_l import fetch as F
    cols = [fits.Column(name="GAIAEDR3_SOURCE_ID", format="K", array=np.array([5, 7])),
            fits.Column(name="FE_H", format="E", array=np.array([0.1, -0.2])),
            fits.Column(name="APOGEE_ID", format="10A", array=np.array(["2M1", "2M2"]))]
    p = tmp_path / "t.fits"
    fits.BinTableHDU.from_columns(cols).writeto(p)
    df, names = F._fits_columns(p, {"source_id": ["gaiaedr3_source_id"], "feh": ["FE_H"], "id": ["APOGEE_ID"],
                                    "vsini": ["VSINI"]})
    assert df["source_id"].tolist() == [5, 7] and df["id"].tolist() == ["2M1", "2M2"]
    assert (df["feh"] * 2).round(3).tolist() == [0.2, -0.4] and df["vsini"].isna().all()


def test_attach_gaia_adds_ruwe(monkeypatch):
    from pipeline.track_l import fetch as F, run
    monkeypatch.setattr(F, "gaia_info", lambda ids: pd.DataFrame(
        {"source_id": ["11", "22"], "ruwe": [1.0, 3.2], "phot_variable_flag": ["NOT_AVAILABLE", "VARIABLE"]}))
    rows, errors = [{"test": "binary_feh", "id1": "11", "id2": "22"}], {}
    run.attach_gaia(rows, errors)
    assert rows[0]["gaia_id2"]["ruwe"] == 3.2 and rows[0]["gaia_id1"]["phot_variable_flag"] == "NOT_AVAILABLE"
