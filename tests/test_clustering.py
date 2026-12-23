import numpy as np
import pandas as pd
import pytest

from pipeline.clustering import run, searched, stats


def sky(rng, n=40000):
    """Searched stars covering only part of the sky, denser on one side."""
    v = rng.normal(size=(n * 3, 3))
    v /= np.linalg.norm(v, axis=1)[:, None]
    v = v[(v[:, 0] > -0.2) & (rng.random(len(v)) < 0.4 + 0.6 * (v[:, 2] > 0))][:n]
    return v * (300 * rng.random(len(v)) ** (1 / 3))[:, None]


def test_healpix_decoding():
    # Gaia DR3 candidates from A-0000 and their catalogue positions; level-12 pixels are 51" wide
    ra, dec = stats.nested_to_radec(np.array([155649614856576, 219563023736832]) >> 35, 12)
    assert np.allclose(ra, [45.784809, 45.356447], atol=0.02) and np.allclose(dec, [0.9119, 1.156174], atol=0.02)


def test_galactic_axes():
    xyz = stats.galactic_xyz([266.405, 192.859], [-28.936, 27.128], [10, 20])
    assert np.allclose(xyz, [[10, 0, 0], [0, 0, 20]], atol=0.01)


def test_pack_roundtrip(tmp_path, monkeypatch):
    monkeypatch.setattr(searched, "OUT", tmp_path)
    df = pd.DataFrame(dict(source_id=[5 * 10**18 + 1, 7], parallax=[4, 10.0], bp_rp=[1.234, np.nan], phot_g_mean_mag=[1, 2],
                           w3mpro=[3, 4], chi_W3=[1e9, -3], chi_W4=[np.nan, 2], pmra=[100, -9000.0], pmdec=[0, 1]))
    searched.save("A-0000", df, "x")
    d = searched.load("A-0000")
    assert d["source_id"].tolist() == [7, 5 * 10**18 + 1] and d["dist_pc"].tolist() == [100, 250]
    assert np.isnan(d["bp_rp"][0]) and np.isnan(d["chi_W4"][1]) and d["chi_W3"][1] > 3000


def test_probability_model_follows_covariate_and_total():
    rng = np.random.default_rng(0)
    x = rng.normal(size=60000)
    truth = 1 / (1 + np.exp(4 - x))
    m = rng.random(len(x)) < truth
    p = stats.fit_probability(m, stats.hinge_basis(x))
    assert p.sum() == pytest.approx(m.sum(), rel=1e-3)
    assert np.corrcoef(p, truth)[0, 1] > 0.98


def test_patchy_coverage_is_not_clustering_but_a_planted_patch_is():
    rng = np.random.default_rng(1)
    xyz = sky(rng)
    p = np.full(len(xyz), 0.01)
    sc = stats.Scan(xyz, p)
    null = np.sort([sc.best(stats.draw(p, rng)) for _ in range(40)])
    m = stats.draw(p, rng)
    exp = np.mean([stats.pairs(xyz[stats.draw(p, rng)]) for _ in range(100)], axis=0)
    assert abs(stats.pairs(xyz[m])[3] / exp[3] - 1) < 0.4
    assert sc.best(m) < null[-1] * 1.5
    c = np.array([80.0, 60.0, 100.0])
    near = np.flatnonzero(np.linalg.norm(xyz - c, axis=1) < 15)
    m[rng.choice(near, 12, replace=False)] = True
    found = sc.patches(m, null[-1])
    assert found and np.linalg.norm(found[0]["centre"] - c) < 15


def test_group_rate_absorbs_a_bad_unit():
    p = np.full(1000, 0.05)
    g = np.repeat([0, 1], 500)
    m = np.zeros(1000, bool)
    m[:80] = True
    q = stats.group_rate(m, p, g)
    assert q.sum() == pytest.approx(80) and q[:500].sum() > 65


def test_chance_model_does_not_use_the_excess_itself():
    """Marks set only by an extra-bright W3 must look random to the model; otherwise clustering is hidden."""
    rng = np.random.default_rng(2)
    n = 30000
    c = rng.uniform(0.5, 3, n)
    g = rng.uniform(8, 15, n)
    m = rng.random(n) < 0.02
    df = pd.DataFrame(dict(bp_rp=c, g=g, w3=g - 2 * c - 1 - 2.0 * m + rng.normal(0, 0.05, n), dist_pc=rng.uniform(20, 300, n),
                           ra=rng.uniform(0, 360, n), dec=rng.uniform(-80, 80, n), abs_b=np.nan, log_density=np.nan, log_a0=np.nan))
    p = run.chance_model(df, m)
    assert p[m].mean() < 0.05


def test_sky_matched_null_ignores_sightline_patches_but_sees_groups():
    rng = np.random.default_rng(4)
    xyz = sky(rng, 120000)
    p = np.full(len(xyz), 0.01)
    u = xyz / np.linalg.norm(xyz, axis=1)[:, None]
    m = stats.draw(p, rng)
    beam = np.flatnonzero(u @ (np.array([1, 0.3, 0.8]) / np.linalg.norm([1, 0.3, 0.8])) > np.cos(np.radians(4)))
    m[rng.choice(beam, 40, replace=False)] = True  # a bad patch of sky: marks at every distance

    def ratio(m, null, k=2):
        sim = np.mean([stats.pairs(xyz[null.draw(rng)])[k] for _ in range(60)])
        return stats.pairs(xyz[m])[k] / sim
    assert ratio(m, stats.Independent(p)) > 1.15
    null = stats.SkyMatched(xyz, m, p)
    assert abs(ratio(m, null) - 1) < 0.35
    assert null.draw(rng).sum() == m.sum()
    kept = np.mean([stats.sightline_pairs(xyz[null.draw(rng)])[3] for _ in range(30)])
    assert kept == pytest.approx(stats.sightline_pairs(xyz[m])[3], rel=0.15)
    # a real group shares a distance too: planted among fewer background marks so 14 stars stand out
    m = stats.draw(p * 0.3, rng)
    near = np.argsort(np.linalg.norm(xyz - np.array([120.0, 90.0, 60.0]), axis=1))[:14]
    m[near] = True
    assert ratio(m, stats.SkyMatched(xyz, m, p), 1) > 2
