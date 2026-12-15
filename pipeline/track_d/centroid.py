"""Where in a WISE image does the light come from?  Pure functions, no network (tests run them offline).

A background galaxy blended with a star inside the 6-12 arcsec W3/W4 beam shifts the W3/W4 centroid away from
the star, while W1/W2 (dominated by the star) stay on it.  We fit a Gaussian PSF with a free centre to each band
and compare the W3/W4 centre with the W1 centre, which cancels any offset between the image WCS and Gaia.
Centroid errors come from injecting the same PSF at random empty spots of the same image and refitting, so they
include correlated pixel noise and faint confusion, which a formal fit error ignores.
"""
from __future__ import annotations

import numpy as np
from scipy.optimize import least_squares

PIX_ARCSEC = 1.375  # AllWISE Atlas pixel
FWHM_ARCSEC = {1: 6.1, 2: 6.4, 3: 6.5, 4: 12.0}


def gauss(shape, x0, y0, amp, sigma_pix):
    y, x = np.indices(shape)
    return amp * np.exp(-((x - x0) ** 2 + (y - y0) ** 2) / (2 * sigma_pix ** 2))


def fit_psf(stamp, x0, y0, fwhm_arcsec, free=True, r_fit_pix=None):
    """Fit amp (+ centre if free) + flat background inside r_fit of (x0, y0).  Returns dict in pixel units."""
    s = fwhm_arcsec / PIX_ARCSEC / 2.3548
    r_fit = r_fit_pix or 2.0 * fwhm_arcsec / PIX_ARCSEC
    y, x = np.indices(stamp.shape)
    m = ((x - x0) ** 2 + (y - y0) ** 2 <= r_fit ** 2) & np.isfinite(stamp)
    bg0 = float(np.nanmedian(stamp[~m])) if (~m).sum() > 20 else float(np.nanmedian(stamp))
    amp0 = float(np.nanmax(stamp[m]) - bg0)

    def model(p):
        if free:
            amp, bg, xc, yc = p
        else:
            (amp, bg), xc, yc = p, x0, y0
        return gauss(stamp.shape, xc, yc, amp, s)[m] + bg

    p0 = [amp0, bg0, x0, y0] if free else [amp0, bg0]
    lo = [-np.inf, -np.inf, x0 - r_fit / 2, y0 - r_fit / 2] if free else [-np.inf, -np.inf]
    hi = [np.inf, np.inf, x0 + r_fit / 2, y0 + r_fit / 2] if free else [np.inf, np.inf]
    r = least_squares(lambda p: model(p) - stamp[m], p0, bounds=(lo, hi))
    out = {"amp": float(r.x[0]), "bg": float(r.x[1]), "rms_resid": float(np.std(r.fun))}
    out["x"], out["y"] = (float(r.x[2]), float(r.x[3])) if free else (float(x0), float(y0))
    return out


def injection_errors(image, flux_amp, fwhm_arcsec, avoid_xy, n=150, seed=1, half=12):
    """Inject a PSF of amplitude flux_amp at n random spots (away from avoid_xy and the edges) and refit.

    Returns the scatter (pixels) of fitted minus true centre in x and y, and the amplitude scatter."""
    rng = np.random.default_rng(seed)
    s = fwhm_arcsec / PIX_ARCSEC / 2.3548
    ny, nx = image.shape
    dx, dy, da = [], [], []
    tries = 0
    while len(dx) < n and tries < 20 * n:
        tries += 1
        xc, yc = rng.uniform(half, nx - half - 1), rng.uniform(half, ny - half - 1)
        if np.hypot(xc - avoid_xy[0], yc - avoid_xy[1]) < 3 * half:
            continue
        ix, iy = int(round(xc)), int(round(yc))
        cut = image[iy - half:iy + half + 1, ix - half:ix + half + 1].astype(float)
        if cut.shape != (2 * half + 1, 2 * half + 1) or not np.isfinite(cut).all():
            continue
        lx, ly = xc - (ix - half), yc - (iy - half)
        blank = fit_psf(cut, lx, ly, fwhm_arcsec, free=False)["amp"]  # light already there (another source?)
        if abs(blank) > 0.5 * abs(flux_amp):  # landed on a real source: skip, we want the noise
            continue
        f = fit_psf(cut + gauss(cut.shape, lx, ly, flux_amp, s), lx, ly, fwhm_arcsec)
        dx.append(f["x"] - lx)
        dy.append(f["y"] - ly)
        da.append(f["amp"] - flux_amp)
    dx, dy, da = map(np.asarray, (dx, dy, da))

    def rob(v):
        return float(1.4826 * np.median(np.abs(v - np.median(v)))) if len(v) else float("nan")
    return {"n": int(len(dx)), "sx_pix": rob(dx), "sy_pix": rob(dy), "s_amp": rob(da),
            "bias_x_pix": float(np.median(dx)) if len(dx) else float("nan"),
            "bias_y_pix": float(np.median(dy)) if len(dy) else float("nan")}


def band_offsets(fits_by_band, star_xy_by_band):
    """W3/W4 centre minus W1 centre, in arcsec (+x is the image x axis, i.e. roughly -RA)."""
    ref = fits_by_band.get(1)
    out = {}
    for b, f in fits_by_band.items():
        sx, sy = star_xy_by_band[b]
        d = {"dx_from_gaia_arcsec": (f["x"] - sx) * PIX_ARCSEC, "dy_from_gaia_arcsec": (f["y"] - sy) * PIX_ARCSEC}
        if ref is not None and b != 1:
            rx, ry = star_xy_by_band[1]
            d["dx_minus_w1_arcsec"] = ((f["x"] - sx) - (ref["x"] - rx)) * PIX_ARCSEC
            d["dy_minus_w1_arcsec"] = ((f["y"] - sy) - (ref["y"] - ry)) * PIX_ARCSEC
        out[b] = {k: round(float(v), 3) for k, v in d.items()}
    return out
