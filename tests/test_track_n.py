"""Track N (odd elements): measurement and twin-comparison tests on synthetic spectra."""
import math

import numpy as np
import pandas as pd
import pytest

from pipeline.track_n import lines as L
from pipeline.track_n import measure as M
from pipeline.track_n import score as S
from pipeline.track_n import targets as T

WAVE = np.arange(3790.0, 6900.0, 0.01)
RNG = np.random.default_rng(1)
BLENDS = np.sort(RNG.uniform(3790, 6900, 2500))
BLEND_DEPTH = RNG.uniform(0.02, 0.5, len(BLENDS))
SIG_A = 0.035  # Gaussian sigma of every line, Angstrom


def add_line(flux, w0, depth, sig=SIG_A):
    a, b = np.searchsorted(WAVE, [w0 - 6 * sig, w0 + 6 * sig])
    flux[a:b] *= 1 - depth * np.exp(-0.5 * ((WAVE[a:b] - w0) / sig) ** 2)


def synth(metal=1.0, rv=0.0, inject=None, snr=200, seed=0):
    rng = np.random.default_rng(seed)
    f = np.ones_like(WAVE)
    z = 1 + rv / M.C_KMS
    for w, d in zip(BLENDS, BLEND_DEPTH):
        add_line(f, w * z, min(0.9, d * metal))
    for w in L.FE_I:
        add_line(f, w * z, min(0.9, 0.5 * metal))
    for w, d in (inject or {}).items():
        add_line(f, w * z, d)
    cont = 1000 * (1 + 0.3 * np.sin(WAVE / 400))
    return cont * f * (1 + rng.normal(0, 1 / snr, len(WAVE)))


def star(flux, bp_rp, abs_g, snr=200, sid="1"):
    rec = {"ra": 0.0, "dec": 0.0, "dp_id": f"x{sid}", "snr": snr, "target_name": "t",
           "gaia": {"bp_rp": bp_rp, "abs_g": abs_g, "source_id": sid}}
    rec.update(M.measure(WAVE, flux, snr))
    return rec


def test_control_wavelengths_avoid_listed_lines():
    listed = [w for _, w in L.all_lines()]
    assert len(M.CONTROL) >= 35
    assert all(min(abs(c - x) for x in listed) > 1.0 for c in M.CONTROL)


def test_rv_recovered():
    f = synth(rv=37.3)
    rv, fwhm, depth = M.ccf_rv(WAVE, f / M.coarse_continuum(WAVE, f))
    assert abs(rv - 37.3) < 0.5
    assert 2 < fwhm < 15 and depth > 0.05


def test_ew_limit_inverts_a_gaussian():
    w0 = 4262.27
    f = np.ones_like(WAVE)
    add_line(f, w0, 0.1)
    fwhm_kms = 2.3548 * SIG_A / w0 * M.C_KMS
    half = M.half_window(w0, fwhm_kms)
    d, _ = M.window_depth(WAVE, f, w0, half)
    ew_true = 1000 * 0.1 * SIG_A * math.sqrt(2 * math.pi)
    assert M.ew_limit_mA(d, w0, fwhm_kms, half) == pytest.approx(ew_true, rel=0.02)


@pytest.fixture(scope="module")
def population():
    stars = []
    for i in range(40):
        metal = 0.8 + 0.4 * (i % 10) / 9
        tc = {w: 0.25 for w in L.TARGET["Tc"]} if i == 7 else None
        stars.append(star(synth(metal=metal, rv=RNG.uniform(-50, 50), inject=tc, seed=i),
                          bp_rp=0.8 + 0.01 * i, abs_g=4.5, sid=str(i)))
    return stars


def test_injected_technetium_is_the_only_candidate(population):
    scored = S.score_all(population)
    tiers = [S.tier(sc) for _, sc in scored]
    assert tiers[7] == ("candidate", ["Tc"])
    assert all(t[0] == "none" for i, t in enumerate(tiers) if i != 7)
    sc7 = scored[7][1]
    assert sc7["elements"]["Tc"]["n_hit"] >= 3
    assert "odd_everywhere" not in sc7["flags"]


def test_natural_flags_block(population):
    scored = S.score_all(population)
    sc = scored[7][1]
    sc["flags"].append("luminous_cool_giant")  # Tc is natural in AGB stars
    assert S.tier(sc)[0] == "natural_or_unreliable"


def test_grouping_keeps_best_spectrum_per_star():
    spec = pd.DataFrame({"dp_id": ["a", "b", "c"], "target_name": ["x", "x", "y"],
                         "s_ra": [10.0, 10.0 + 5 / 3600, 50.0], "s_dec": [0.0, 0.0, 0.0],
                         "snr": [60.0, 120.0, 80.0], "t_min": [1, 2, 3]})
    g = T.group(spec)
    assert list(g.dp_id) == ["b", "c"] and list(g.n_spectra) == [2, 1]
    assert list(g.unit_id) == ["N-0000", "N-0000"]


def test_duplicate_gaia_source_keeps_best_spectrum():
    a = {"dp_id": "a", "snr": 100, "gaia": {"source_id": "5"}}
    b = {"dp_id": "b", "snr": 300, "gaia": {"source_id": "5"}}
    c = {"dp_id": "c", "snr": 50, "gaia": None}
    assert [s["dp_id"] for s in S.dedupe([a, b, c])] == ["b", "c"]


def test_solar_system_targets_dropped():
    assert T.solar_system("SUN") and T.solar_system("4 Vesta") and not T.solar_system("HD-101065")


def test_injection_recovery_grows_with_strength(population):
    scored = S.score_all(population)
    rec = np.array([sc["injection"]["Tc"] for i, (_, sc) in enumerate(scored) if i != 7])
    frac = rec.mean(axis=0)  # 10, 20, 40 mA
    assert frac[2] >= 0.9 and frac[2] >= frac[0]


def test_reference_rv_prefers_harps_pipeline():
    from pipeline.track_n.run import choose_reference_rv
    assert choose_reference_rv(12.3, 19.5) == (12.3, "harps_drs")
    assert choose_reference_rv(None, 19.5) == (19.5, "gaia")
    assert choose_reference_rv(None, None) == (None, None)
    hdr = {"HIERARCH ESO DRS CCF RVC": "12.41"}
    assert M.drs_rv(hdr) == pytest.approx(12.41)
