"""Measure line depths in one spectrum, in the star's rest frame.

Steps: coarse continuum, radial velocity by cross-correlation with Fe I lines, then for every listed line
a local straight-line continuum (upper envelope over +-4 A) and the mean depth inside +-h of the line
centre, plus the same at +-0.3 A beside it (so a broad blend or a bad continuum shows up as excess on the
sides too).  Depths are compared with the star's spectral twins later (score.py), never with a model.
"""
from __future__ import annotations

import math

import numpy as np

from pipeline.track_n import lines as L

C_KMS = 299792.458
SIDE_A = 0.30          # side windows, Angstrom from the line centre
CONT_HALF_A = 4.0      # local continuum half-width
MIN_HALF_A = 0.05      # smallest depth half-window (HARPS resolution element ~0.04 A at 4500 A)


def control_wavelengths() -> list[float]:
    """Fixed wavelengths that are not listed lines: how often does this star look 'odd' at random places?"""
    listed = [w for _, w in L.all_lines()]
    out, w = [], 3905.0
    while w < 6880:
        if min(abs(w - x) for x in listed) > 1.0:
            out.append(round(w, 2))
        w += 67.3
    return out


CONTROL = control_wavelengths()


def load_fits(path):
    from astropy.io import fits
    with fits.open(path, memmap=False) as h:
        d = h[1].data
        wave = np.asarray(d["WAVE"][0], dtype=float)
        flux = np.asarray(d["FLUX"][0], dtype=float)
        h0 = h[0].header
        hdr = {k: h0.get(k) for k in ("OBJECT", "SNR", "SPEC_RES", "SPECSYS", "MJD-OBS", "EXPTIME")}
        hdr["DRS_RV"] = drs_rv(h0)
    ok = np.isfinite(wave) & np.isfinite(flux)
    return wave[ok], flux[ok], hdr


def drs_rv(header):
    """Barycentric RV (km/s) from the HARPS pipeline's own CCF, when the Phase 3 header carries it."""
    for k in ("HIERARCH ESO DRS CCF RVC", "HIERARCH ESO DRS CCF RV", "ESO DRS CCF RVC", "ESO DRS CCF RV"):
        try:
            v = header.get(k)
        except Exception:  # noqa: BLE001
            v = None
        if v is not None:
            try:
                v = float(v)
            except (TypeError, ValueError):
                continue
            if math.isfinite(v) and abs(v) < 1000:
                return v
    return None


def coarse_continuum(wave, flux, bin_a=5.0, q=95):
    edges = np.arange(wave[0], wave[-1] + bin_a, bin_a)
    idx = np.searchsorted(wave, edges)
    xs, ys = [], []
    for a, b in zip(idx[:-1], idx[1:]):
        if b - a > 20:
            xs.append(wave[(a + b) // 2])
            ys.append(np.percentile(flux[a:b], q))
    ys = np.maximum(np.asarray(ys), 1e-12)
    return np.interp(wave, xs, ys)


def _ccf(wave, norm, lines, off, vs):
    lines = np.asarray([w for w in lines if wave[0] + 10 < w < wave[-1] - 10])
    out = np.empty(len(vs))
    for i, v in enumerate(vs):
        pos = (lines[:, None] * (1 + v / C_KMS) + off[None, :]).ravel()
        out[i] = 1 - np.interp(pos, wave, norm).mean()
    return out


def ccf_rv(wave, norm, lines=L.FE_I, vmax=400.0):
    """Radial velocity (km/s), CCF FWHM (km/s) and CCF depth.  Pass 1: strong lines plus Fe I with a wide
    (+-0.25 A) box over +-vmax; pass 2: Fe I with a narrow box within 30 km/s of pass 1."""
    v1 = np.arange(-vmax, vmax + 1, 2.0)
    c1 = _ccf(wave, norm, list(L.STRONG) + list(lines), np.linspace(-0.25, 0.25, 11), v1)
    v0 = v1[np.argmax(c1)]
    off = np.linspace(-0.04, 0.04, 9)
    v2 = np.arange(v0 - 30, v0 + 30.01, 0.25)
    c2 = _ccf(wave, norm, lines, off, v2)
    base = float(np.median(_ccf(wave, norm, lines, off, v1)))
    i = int(np.argmax(c2))
    rv = v2[i]
    if 0 < i < len(v2) - 1:
        a, b, c = c2[i - 1], c2[i], c2[i + 1]
        den = a - 2 * b + c
        if den < 0:
            rv = v2[i] + 0.25 * 0.5 * (a - c) / den
    half = base + (c2[i] - base) / 2
    above = np.where(c2 >= half)[0]
    fwhm = float(v2[above[-1]] - v2[above[0]]) if len(above) else float("nan")
    return float(rv), fwhm, float(c2[i] - base)


def local_norm(wave, flux, w0):
    """Straight-line upper envelope over +-CONT_HALF_A: 90th percentile in 0.5 A bins, low bins clipped."""
    a, b = np.searchsorted(wave, [w0 - CONT_HALF_A, w0 + CONT_HALF_A])
    x, y = wave[a:b], flux[a:b]
    if len(x) < 200:
        return None
    nb = int(2 * CONT_HALF_A / 0.5)
    bx, by = [], []
    for k in range(nb):
        m = (x >= w0 - CONT_HALF_A + 0.5 * k) & (x < w0 - CONT_HALF_A + 0.5 * (k + 1))
        if m.sum() > 10:
            bx.append(x[m].mean())
            by.append(np.percentile(y[m], 90))
    bx, by = np.asarray(bx), np.asarray(by)
    keep = np.ones(len(bx), bool)
    for _ in range(3):
        if keep.sum() < 4:
            return None
        p = np.polyfit(bx[keep] - w0, by[keep], 1)
        res = by - np.polyval(p, bx - w0)
        s = 1.4826 * np.median(np.abs(res[keep] - np.median(res[keep]))) + 1e-12
        keep = res > -1.5 * s
    cont = np.polyval(p, x - w0)
    if np.any(cont <= 0):
        return None
    return x, y / cont, float(np.polyval(p, 0.0))


def window_depth(x, f, centre, half):
    m = np.abs(x - centre) <= half
    return (float(1 - f[m].mean()), int(m.sum())) if m.sum() >= 3 else (float("nan"), 0)


def measure_line(wave_rest, flux, w0, half, sigma_pix_ref, flux_ref, sides=True):
    ln = local_norm(wave_rest, flux, w0)
    if ln is None:
        return None
    x, f, cont = ln
    d, n = window_depth(x, f, w0, half)
    if not n:
        return None
    sig_pix = sigma_pix_ref * math.sqrt(max(flux_ref, 1e-12) / max(cont, 1e-12))
    sig = sig_pix * math.sqrt(1.5 / n)  # 1.5: HARPS 1D resampling correlates neighbouring 0.01 A pixels
    out = [round(d, 5), round(sig, 5)]
    if sides:
        out += [round(window_depth(x, f, w0 - SIDE_A, half)[0], 5), round(window_depth(x, f, w0 + SIDE_A, half)[0], 5)]
    return out


def half_window(w0, fwhm_kms):
    """Depth window half-width: half the line FWHM (from the CCF), at least MIN_HALF_A, at most 0.25 A."""
    if not math.isfinite(fwhm_kms):
        return MIN_HALF_A
    return float(min(0.25, max(MIN_HALF_A, 0.5 * fwhm_kms / C_KMS * w0)))


def measure(wave, flux, snr, rv_force=None):
    """All measurements for one spectrum.  `snr` is the archive's S/N (per spectral bin).  `rv_force` sets
    the rest frame (km/s) instead of the CCF velocity (used when the CCF disagrees with Gaia DR3)."""
    norm0 = flux / coarse_continuum(wave, flux)
    rv, fwhm, ccf_depth = ccf_rv(wave, norm0)
    rv_ccf = rv
    if rv_force is not None:
        rv = float(rv_force)
    wr = wave / (1 + rv / C_KMS)
    snr = float(snr) if snr and math.isfinite(float(snr)) and snr > 0 else 50.0
    ref = float(np.median(coarse_continuum(wave, flux)))
    sigma_ref = 1.0 / snr
    res = {"rv_kms": round(rv, 3), "rv_ccf_kms": round(rv_ccf, 3), "ccf_fwhm_kms": round(fwhm, 2), "ccf_depth": round(ccf_depth, 4), "lines": {},
           "fe": {}, "control": {}}
    for el, w in L.all_lines():
        r = measure_line(wr, flux, w, half_window(w, fwhm), sigma_ref, ref)
        if r is not None:
            res["lines"][L.key(el, w)] = r
    res["injected"] = injection(wr, flux, fwhm, sigma_ref, ref)
    for w in L.FE_I:
        r = measure_line(wr, flux, w, half_window(w, fwhm), sigma_ref, ref, sides=False)
        if r is not None:
            res["fe"][f"{w:.2f}"] = r[0]
    for w in CONTROL:
        r = measure_line(wr, flux, w, half_window(w, fwhm), sigma_ref, ref, sides=False)
        if r is not None:
            res["control"][f"{w:.2f}"] = r
    fe = [v for v in res["fe"].values() if math.isfinite(v)]
    res["fe_index"] = round(float(np.median(fe)), 4) if fe else None
    return res


INJECT_EW_MA = (10.0, 20.0, 40.0)


def inject_line(wave_rest, flux, w0, ew_mA, fwhm_kms):
    """Copy of flux with one Gaussian absorption line of equivalent width ew_mA at w0 (rest frame)."""
    f = (fwhm_kms if math.isfinite(fwhm_kms) and fwhm_kms > 0 else 5.0) / C_KMS * w0
    s = f / 2.3548
    depth = ew_mA / 1000.0 / (s * math.sqrt(2 * math.pi))
    a, b = np.searchsorted(wave_rest, [w0 - 6 * s, w0 + 6 * s])
    out = flux.copy()
    out[a:b] *= 1 - min(depth, 0.95) * np.exp(-0.5 * ((wave_rest[a:b] - w0) / s) ** 2)
    return out


def injection(wave_rest, flux, fwhm, sigma_ref, ref):
    """Depths after injecting a line of each strength at every target line, one line at a time, so
    score.py can ask whether the search would have found it in this very spectrum."""
    out = {}
    for el, ws in L.TARGET.items():
        for w in ws:
            k = L.key(el, w)
            row = []
            for ew in INJECT_EW_MA:
                r = measure_line(wave_rest, inject_line(wave_rest, flux, w, ew, fwhm), w, half_window(w, fwhm),
                                 sigma_ref, ref)
                row.append(None if r is None else [r[0], r[2], r[3]])
            out[k] = row
    return out


def ew_limit_mA(mean_depth_limit, w0, fwhm_kms, half):
    """Equivalent width (mA) of a Gaussian line whose mean depth inside +-half equals the limit."""
    f = (fwhm_kms if math.isfinite(fwhm_kms) and fwhm_kms > 0 else 5.0) / C_KMS * w0
    s = f / 2.3548
    return 1000.0 * mean_depth_limit * 2 * half / math.erf(half / (s * math.sqrt(2)))
