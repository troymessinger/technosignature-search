"""Position check and second screen of Track A candidates (offline)."""
import numpy as np
import pandas as pd

from pipeline.track_a import centroid as C
from pipeline.track_a import hidden
from pipeline.track_a import screen as S

SCALE = 1.375


def _image(sources, noise=0.02, band=3, n=67, seed=0):
    """sources: (dx, dy in arcsec from the centre, peak)."""
    yy, xx = np.mgrid[:n, :n]
    c, s = n // 2, C.SIGMA[band] / SCALE
    img = np.random.default_rng(seed).normal(5.0, noise, (n, n))
    for dx, dy, p in sources:
        img += p * np.exp(-((xx - c - dx / SCALE) ** 2 + (yy - c - dy / SCALE) ** 2) / (2 * s**2))
    return img, c


def test_fit_finds_a_star_and_a_shift():
    for shift in (0.0, 2.0):
        img, c = _image([(shift, 0, 1.0)])
        f = C.fit(img, c, c, SCALE, 3)
        assert abs(f["dx"] * SCALE - shift) < 0.2 and abs(f["dy"]) * SCALE < 0.2 and 0.9 < f["width_ratio"] < 1.1


def test_blend_moves_by_the_excess_share():
    """Star with 30 % of the light plus a galaxy 4" away with 70 %: the fit moves by about 2.8"."""
    img, c = _image([(0, 0, 0.3), (4, 0, 0.7)])
    assert abs(C.fit(img, c, c, SCALE, 3)["dx"] * SCALE - 2.8) < 0.3


def test_error_model_and_places():
    rng = np.random.default_rng(1)
    snr = 10 ** rng.uniform(0.75, 1.9, 1500)
    d = rng.normal(0, np.hypot(5 / snr, 0.2)[:, None], (1500, 2))
    m = S.error_model(snr, d)
    assert abs(m[0] - 5) < 1.2 and abs(m[1] - 0.2) < 0.05
    out = [S.locate(*xy, s, 0.7, m)["place"] for xy, s in zip(d, snr)]
    assert out.count("off_star") / len(out) < 0.04  # a real swarm is at the star, so it survives
    assert S.locate(2.8, 0, 15, 0.7, m)["place"] == "off_star"
    assert S.locate(0.1, 0, 30, 0.9, m)["place"] == "on_star"
    assert S.locate(0.3, 0, 60, 0.05, m)["place"] == "unclear"  # tiny excess: the image can't tell


def test_excess_share():
    assert S.excess_share(5.0, 6.0) > 0.7
    assert S.excess_share(5.0, 60.0) < 0.3
    assert 0.8 < S.excess_share(65.0, 70.0) <= 1.0


def test_nearest_neighbour_ignores_the_star_itself():
    ev = {"gaia": [{"source_id": 1, "sep": 0.0}, {"source_id": 2, "sep": 9.0}], "allwise": [{"sep": 0.3}],
          "optical": {"sources": [{"sep": 0.1}, {"sep": 7.0}]}, "xsc": []}
    assert S.nearest_neighbour(ev, 1) == 7.0


def test_bad_ks_needs_a_failed_flag_and_bare_star_colours():
    p = pd.DataFrame({"ph_qual": ["UUD", "AAA", "AAU", "AAF"], "k_m": [13.2, 13.2, 14.1, 6.29],
                      "w2mpro": [9.26, 9.26, 13.6, 6.25], "w3mpro": [9.19, 9.19, 11.1, 6.35]})
    assert S.bad_ks(p).tolist() == [True, False, False, False]  # third: real excess in W3; fourth: Ks agrees with W2


def test_hidden_source_is_found_after_the_star_is_removed():
    yy, xx = np.mgrid[-hidden.R:hidden.R + 1, -hidden.R:hidden.R + 1]
    star = lambda x, y, s: np.exp(-((xx - x) ** 2 + (yy - y) ** 2) / 2 / s**2)
    psf = star(0, 0, 2.0) / star(0, 0, 2.0).sum()
    sky = np.random.default_rng(1).normal(0, 1, psf.shape)
    res, flux = hidden.subtract(1e5 * psf + 40 * star(0, 8, 2.5) + sky, psf, 1.0)
    assert abs(flux / 1e5 - 1) < 0.02
    assert res[hidden.R + 8, hidden.R] > 25 and abs(res[hidden.R - 8, hidden.R]) < 5
