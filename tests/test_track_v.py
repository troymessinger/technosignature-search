"""Track V (vanishing POSS-I sources): offline tests with synthetic catalogues."""
import json

import numpy as np
import pandas as pd
import pytest

from pipeline.track_v import analysis, fetch, units

RA, DEC = 192.9, 27.5  # inside V-19876 (near the north Galactic pole)


def usno_row(i, ra, dec, b1=18.0, r1=17.0, pmra=0.0, pmdec=0.0, **kw):
    return {"id": f"1175-{i:07d}", "ra": ra, "dec": dec, "b1": b1, "r1": r1, "pmra": pmra, "pmdec": pmdec,
            "b2": np.nan, "r2": np.nan, "i2": np.nan, "flags": kw.pop("flags", ""), **kw}


def gaia_row(ra, dec, g=17.0, pmra=0.0, pmdec=0.0, sid="1"):
    return {"source_id": sid, "ra": ra, "dec": dec, "g": g, "pmra": pmra, "pmdec": pmdec}


def ps1_field(extra=()):
    """Sparse PS1 background (every 0.1 deg, offset 0.05 deg) so the footprint test passes."""
    g = [{"ra": RA + x, "dec": DEC + y} for x in np.arange(-0.55, 0.6, 0.1) for y in np.arange(-0.55, 0.6, 0.1)]
    return pd.DataFrame(g + list(extra))


def scene():
    a = 1 / 3600.0
    us = [usno_row(0, RA, DEC),                                  # 0: ordinary star, in Gaia
          usno_row(1, RA + 0.2, DEC + 0.1),                      # 1: vanished, nothing nearby
          usno_row(2, RA - 0.2, DEC - 0.2, pmdec=2000.0),        # 2: high-PM star (2"/yr)
          usno_row(3, RA + 0.3, DEC - 0.3),                      # 3: in PS1 only
          usno_row(4, RA - 0.3, DEC + 0.3 + 40 * a),             # 4: 40" from a G=8 star (halo)
          usno_row(5, RA + 0.1, DEC + 0.35, b1=np.nan),          # 5: one POSS-I plate only -> not selected
          usno_row(6, RA - 0.1, DEC - 0.35, r1=20.5)]            # 6: too faint -> not selected
    # Gaia positions are at 2016; the high-PM star moved 2"/yr * 16 yr = 32" north of its J2000 position
    ga = [gaia_row(RA, DEC + 0.5 * a), gaia_row(RA - 0.2, DEC - 0.2 + 32 * a, pmdec=2000.0, sid="2"),
          gaia_row(RA - 0.3, DEC + 0.3, g=8.0, sid="3")]
    ps = ps1_field([{"ra": RA + 0.3, "dec": DEC - 0.3 + a}, {"ra": RA, "dec": DEC}])
    return pd.DataFrame(us), pd.DataFrame(ga), ps


def test_classification():
    us, ga, ps = scene()
    rows, c = analysis.analyse(us, ga, ps)
    assert c["selected"] == 5
    assert c["matched_gaia"] == 2          # ordinary + high-PM star
    assert c["matched_ps1_only"] == 1
    by = {r["usno_id"]: r for r in rows}
    assert set(by) == {"1175-0000001", "1175-0000004"}
    assert by["1175-0000001"]["tier"] == "candidate" and by["1175-0000001"]["flags"] == []
    assert "bright_star" in by["1175-0000004"]["flags"] and by["1175-0000004"]["tier"] == "flagged"


def test_high_pm_without_propagation_would_be_missed():
    us, ga, ps = scene()
    sep = analysis.gaia_match(us.iloc[[2]].assign(pmra=0.0, pmdec=0.0), ga.assign(pmra=0.0, pmdec=0.0))
    assert sep[0] > analysis.MATCH_R


def test_cluster_and_spike_and_poss2_flags():
    a = 1 / 3600.0
    us = pd.DataFrame([usno_row(i, RA + 0.4, DEC + 10 * i * a) for i in range(5)] +
                      [usno_row(9, RA - 0.4, DEC, flags="s"), usno_row(10, RA - 0.45, DEC - 0.4, r2=17.5)])
    rows, _ = analysis.analyse(us, pd.DataFrame([gaia_row(RA, DEC)]), ps1_field())
    by = {r["usno_id"]: r for r in rows}
    assert all("cluster" in by[f"1175-{i:07d}"]["flags"] for i in range(5))
    assert "spike" in by["1175-0000009"]["flags"]
    p2 = by["1175-0000010"]
    assert "poss2_seen" in p2["flags"] and p2["tier"] == "candidate"  # info flag only


def test_no_ps1_flag():
    us = pd.DataFrame([usno_row(1, RA, DEC)])
    rows, _ = analysis.analyse(us, pd.DataFrame([gaia_row(RA + 0.5, DEC)]), pd.DataFrame(columns=["ra", "dec"]))
    assert rows[0]["flags"] == ["no_ps1"]


def test_units_cover_poss1_sky_once():
    us = units.units()
    area = sum(units.area_deg2(u) for u in us)
    expect = np.degrees(2 * np.pi) * np.degrees(np.sin(np.radians(80)) - np.sin(np.radians(-30)))
    assert area == pytest.approx(expect, rel=1e-9)
    assert len({u["id"] for u in us}) == len(us)
    assert units.unit("V-19876")["dec0"] == 27.0
    assert units.order()[0] in {"V-00642", "V-19876"}  # Galactic poles first
    assert len(units.order()) == len(us)
    with pytest.raises(ValueError):
        units.unit("V-99999")


def test_galactic_pole():
    assert units.galactic(192.85948, 27.12825)[1] == pytest.approx(90, abs=0.01)


def test_parse_tsv_and_canon():
    tsv = ("#RESOURCE\n#INFO\tok\nUSNO-B1.0\tRAJ2000\tDEJ2000\tB1mag\tR1mag\tB2mag\tFlags\n"
           "\tdeg\tdeg\tmag\tmag\tmag\t\n----\t----\t----\t----\t----\t----\t----\n"
           "1175-0262871\t192.900000\t+27.500000\t18.10\t17.20\t     \t   \n")
    df = fetch.canon(fetch.parse_tsv(tsv), fetch.USNO_COLS, "usno")
    assert df.loc[0, "id"] == "1175-0262871" and df.loc[0, "r1"] == 17.2 and np.isnan(df.loc[0, "b2"])
    with pytest.raises(RuntimeError):
        fetch.parse_tsv("#INFO\tError: bad\n")
    with pytest.raises(RuntimeError):
        fetch.canon(pd.DataFrame({"x": ["1"]}), fetch.GAIA_COLS, "gaia")


def test_in_box_wraps_ra():
    u = {"ra0": 359.0, "ra1": 360.0, "dec0": 0.0, "dec1": 1.0}
    df = pd.DataFrame({"ra": [359.5, 0.05, 1.0], "dec": [0.5, 0.5, 0.5]})
    assert list(fetch.in_box(df, u, 0.1)) == [True, True, False]


def test_run_offline(tmp_path, monkeypatch):
    from pipeline.track_v import run
    us, ga, ps = scene()
    for n, d in (("u", us), ("g", ga), ("p", ps)):
        d.to_csv(tmp_path / f"{n}.csv", index=False)
    monkeypatch.setattr(run, "OUT", tmp_path / "out")
    run.main(["V-19876", "--usno", str(tmp_path / "u.csv"), "--gaia", str(tmp_path / "g.csv"),
              "--ps1", str(tmp_path / "p.csv")])
    res = json.loads((tmp_path / "out" / "V-19876.json").read_text())
    assert res["counts"]["candidate"] == 1 and res["track"] == "V"
    assert res["glat_centre"] > 85


def test_nonstellar_flag():
    us = pd.DataFrame([usno_row(1, RA, DEC, b1sg="2", r1sg="3"), usno_row(2, RA + 0.2, DEC, b1sg="11", r1sg="10")])
    rows, _ = analysis.analyse(us, pd.DataFrame([gaia_row(RA + 0.5, DEC)]), ps1_field())
    by = {r["usno_id"]: r for r in rows}
    assert by["1175-0000001"]["flags"] == ["nonstellar"] and by["1175-0000002"]["tier"] == "candidate"


@pytest.mark.parametrize("uid", ["V-19876", "V-00642", "V-30000", "V-00000"])
def test_ps1_cones_cover_padded_box(uid):
    u = units.unit(uid)
    cones = fetch.ps1_cones(u, fetch.PAD_DEG)
    assert all(r <= 0.5 for _, _, r in cones)
    rng = np.random.default_rng(1)
    pts = pd.DataFrame({"ra": rng.uniform(u["ra0"] - 1, u["ra1"] + 1, 4000) % 360,
                        "dec": rng.uniform(u["dec0"] - 0.3, u["dec1"] + 0.3, 4000)})
    pts = pts[fetch.in_box(pts, u, fetch.PAD_DEG)]
    best = np.min([analysis.nearest(pts.ra, pts.dec, [c[0]], [c[1]])[0] for c in cones], axis=0)
    assert (best <= 0.5 * 3600).all()


def test_ps1_loose_needs_a_bright_neighbour():
    a = 1 / 3600.0
    us = pd.DataFrame([usno_row(1, RA, DEC, r1=17.0), usno_row(2, RA + 0.2, DEC, r1=17.0)])
    ps = ps1_field([{"ra": RA, "dec": DEC + 9 * a, "r": 18.0}, {"ra": RA + 0.2, "dec": DEC + 9 * a, "r": 21.5}])
    rows, _ = analysis.analyse(us, pd.DataFrame([gaia_row(RA + 0.5, DEC)]), ps)
    by = {r["usno_id"]: r for r in rows}
    assert by["1175-0000001"]["flags"] == ["ps1_loose"] and by["1175-0000002"]["tier"] == "candidate"


def test_vet_stripes_and_galaxy_ellipse():
    from pipeline.track_v import vet
    a = 1 / 3600.0
    line = [{"usno_id": f"L{i}", "ra": 14.0 + 0.05 * i, "dec": -26.13 + (i % 2) * 2 * a} for i in range(5)]
    loose = [{"usno_id": f"X{i}", "ra": 14.0 + 0.1 * i, "dec": -26.5 + 0.1 * i} for i in range(4)]
    assert vet.stripes(line + loose) == {f"L{i}" for i in range(5)}
    gal = pd.DataFrame([{"PGC": 1, "ra": 10.0, "dec": 0.0, "logD25": 2.0, "logR25": 1.0, "PA": 90.0}])
    # D25 = 10', 1.5 x semi-major = 7.5' along PA 90 (east-west), minor 0.75'
    assert vet.in_galaxy(10.0 + 7.0 / 60, 0.0, gal) == "PGC 1"
    assert vet.in_galaxy(10.0, 0.0 + 2.0 / 60, gal) is None
