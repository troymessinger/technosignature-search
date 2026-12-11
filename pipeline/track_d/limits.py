"""How far away a fully enclosed star would still pass the Track D selection, and how many stars that covers.

Distance reach: the swarm radiates the star's whole luminosity L as a blackbody at T, so its flux in band b
is L / (4 pi d^2) * pi B_nu(T) / (sigma T^4).  It is selected when both W3 and W4 exceed the AllWISE
5-sigma point-source sensitivity (0.73 and 5.0 mJy; Cutri et al. 2013).  Mid-infrared extinction is ignored
(A_W3 ~ 0.05 A_V), which overstates the reach in the inner Galactic plane.

Star counts: a single exponential disc (scale height 300 pc, scale length 2.6 kpc, Sun at R = 8.2 kpc,
z = 20 pc) normalised to approximate local number densities by spectral class (from the 20 pc census,
Kirkpatrick et al. 2024; rounded).  These numbers are order-of-magnitude and are labelled as such in output.
"""
from __future__ import annotations

import math

import numpy as np

from pipeline import physics as ph

L_SUN = 3.828e26
PC = 3.0857e16
CLASSES = {  # name: (typical luminosity [L_sun], local number density [pc^-3])
    "M dwarf": (0.02, 0.055),
    "K dwarf": (0.3, 0.012),
    "G dwarf": (1.0, 0.005),
    "F dwarf": (3.5, 0.0025),
    "A star": (20.0, 0.0004),
}
H_Z, H_R, R_SUN, Z_SUN = 300.0, 2600.0, 8200.0, 20.0
SENS_MJY = {"W3": 0.73, "W4": 5.0}


def reach_pc(L_lsun: float, T: float) -> float:
    d = []
    for b, s in SENS_MJY.items():
        per_wm2 = ph.greybody_fnu_jy(b, T, 1.0)  # Jy per W m^-2 of bolometric flux
        d.append(math.sqrt(per_wm2 * L_lsun * L_SUN / (4 * math.pi * s * 1e-3)) / PC)
    return min(d)


def _directions(n=4000):
    i = np.arange(n) + 0.5
    b = np.arcsin(1 - 2 * i / n)
    l = np.pi * (1 + 5 ** 0.5) * i
    return np.cos(b) * np.cos(l), np.cos(b) * np.sin(l), np.sin(b)


def stars_within(d_max: float, n0: float, n_dir: int = 4000, n_r: int = 400) -> float:
    """Number of disc stars within d_max of the Sun for local density n0 (pc^-3)."""
    x, y, z = _directions(n_dir)
    r = (np.arange(n_r) + 0.5) * d_max / n_r
    X = R_SUN - r[:, None] * x[None, :]
    Y = r[:, None] * y[None, :]
    Z = Z_SUN + r[:, None] * z[None, :]
    R = np.hypot(X, Y)
    rho = n0 * np.exp(-(R - R_SUN) / H_R) * np.exp(-(np.abs(Z) - Z_SUN) / H_Z)
    dV = 4 * np.pi * r[:, None] ** 2 * (d_max / n_r) / n_dir
    return float(np.sum(rho * dV))


def poisson_upper_95(k: int) -> float:
    """95 % one-sided upper limit on a Poisson mean given k observed events."""
    from scipy.stats import chi2
    return float(chi2.ppf(0.95, 2 * (k + 1)) / 2)


def table(n_unexplained: int, sky_fraction: float, temps=(200.0, 300.0, 400.0, 600.0)) -> list[dict]:
    """Upper limits on the fraction of stars that are fully enclosed, treating every unexplained source as
    possibly real (conservative)."""
    k95 = poisson_upper_95(n_unexplained)
    rows = []
    for name, (L, n0) in CLASSES.items():
        for T in temps:
            d = reach_pc(L, T)
            n = stars_within(d, n0) * sky_fraction
            rows.append({"class": name, "L_lsun": L, "T_K": T, "reach_pc": round(d), "N_stars_searched": float(f"{n:.3g}"),
                         "f_enclosed_95_upper": float(f"{min(1.0, k95 / n):.2g}") if n > 0 else None})
    return rows
