"""Physical constants, photometric zero points and the compute-swarm / dust SED models.

Everything here is pure numpy so it can be unit-tested without network access.

Model (from DYSON_SWARM_SEARCH_BRIEF.md, hypotheses H1-H2):
  A swarm intercepts a fraction f of the star's light.  The star appears dimmed by (1 - f) (grey).
  The intercepted power is re-radiated in two grey-body components:
    * compute radiators at T_rad (300-380 K, set by chip limits, not by orbital distance), carrying eta * f * L
    * solar-array waste heat at T_arr (set by orbital distance), carrying (1 - eta) * f * L
  so the total infrared excess equals the optical deficit (energy balance).
"""
from __future__ import annotations

import numpy as np

H = 6.62607015e-34
C = 2.99792458e8
K_B = 1.380649e-23
SIGMA_SB = 5.670374419e-8
JY = 1e-26  # W m^-2 Hz^-1

# Vega-system zero points (Jy) and isophotal wavelengths (micron).
# WISE: Jarrett et al. 2011, ApJ 735, 112.  2MASS: Cohen, Wheaton & Megeath 2003, AJ 126, 1090.
BANDS = {
    "J":  {"lam_um": 1.235, "zp_jy": 1594.0},
    "H":  {"lam_um": 1.662, "zp_jy": 1024.0},
    "Ks": {"lam_um": 2.159, "zp_jy": 666.7},
    "W1": {"lam_um": 3.368, "zp_jy": 309.540},
    "W2": {"lam_um": 4.618, "zp_jy": 171.787},
    "W3": {"lam_um": 12.082, "zp_jy": 31.674},
    "W4": {"lam_um": 22.194, "zp_jy": 8.363},
}

# Default model priors (re-derive from the orbital data center model before relying on them).
T_RAD_RANGE_K = (300.0, 380.0)
ETA_DEFAULT = 0.25  # fraction of captured power that becomes compute electricity (0.2-0.3 in the brief)


def nu_hz(band: str) -> float:
    return C / (BANDS[band]["lam_um"] * 1e-6)


def mag_to_jy(mag, band: str):
    return BANDS[band]["zp_jy"] * 10.0 ** (-0.4 * np.asarray(mag, dtype=float))


def mag_err_to_jy_err(mag, mag_err, band: str):
    return mag_to_jy(mag, band) * np.asarray(mag_err, dtype=float) * np.log(10.0) / 2.5


def planck_nu(nu, T):
    """B_nu(T) in W m^-2 Hz^-1 sr^-1.  Broadcasts over nu and T."""
    nu = np.asarray(nu, dtype=float)
    T = np.asarray(T, dtype=float)
    x = H * nu / (K_B * T)
    return 2.0 * H * nu**3 / C**2 / np.expm1(np.clip(x, 1e-12, 700.0))


def greybody_fnu_jy(band: str, T, F_bol_wm2):
    """Flux density (Jy) in `band` of a grey body at temperature T whose bolometric flux is F_bol (W m^-2)."""
    nu = nu_hz(band)
    T = np.asarray(T, dtype=float)
    return np.asarray(F_bol_wm2, dtype=float) * np.pi * planck_nu(nu, T) / (SIGMA_SB * T**4) / JY


def fbol_from_ks(ks_jy, teff_k):
    """Approximate bolometric flux (W m^-2) of a star from its Ks flux, treating it as a blackbody at Teff.

    Good to ~10-20 % for FGK stars, worse for M dwarfs; adequate for converting excess flux into a
    covering fraction at the order-of-magnitude level the swarm hypothesis needs.
    """
    return np.asarray(ks_jy) * JY * SIGMA_SB * np.asarray(teff_k) ** 4 / (np.pi * planck_nu(nu_hz("Ks"), teff_k))


def swarm_excess_jy(band: str, f, T_rad, T_arr, F_bol_obs, eta=ETA_DEFAULT):
    """Infrared excess (Jy) from an energy-balanced swarm with covering fraction f.

    F_bol_obs is the observed (already dimmed) stellar bolometric flux, so the intercepted flux is
    f / (1 - f) * F_bol_obs.
    """
    f = np.asarray(f, dtype=float)
    captured = f / (1.0 - f) * np.asarray(F_bol_obs, dtype=float)
    return greybody_fnu_jy(band, T_rad, eta * captured) + greybody_fnu_jy(band, T_arr, (1.0 - eta) * captured)


def dust_excess_jy(band: str, T_dust, L_ir_over_L, F_bol_obs):
    """Single-temperature blackbody dust with fractional luminosity L_ir/L*."""
    return greybody_fnu_jy(band, T_dust, np.asarray(L_ir_over_L) * np.asarray(F_bol_obs))


def array_temperature_k(L_star_lsun, r_au, absorptivity=0.9, emissivity=0.85, eta=ETA_DEFAULT):
    """Equilibrium temperature of a flat two-sided solar array facing the star.

    Absorbed: absorptivity * S, minus the fraction eta exported as electricity; radiated from both faces.
    """
    S = 1361.0 * L_star_lsun / r_au**2
    return ((absorptivity * (1.0 - eta)) * S / (2.0 * emissivity * SIGMA_SB)) ** 0.25
