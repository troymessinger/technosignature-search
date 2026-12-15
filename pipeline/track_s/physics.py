"""Physics for Track S: how hard a stellar engine can push a star, what a companion would need to fake it,
and orbits in a simple Milky Way potential for tracing hypervelocity stars back to where they started.

Units: SI unless the name says otherwise (_kms, _kpc, _myr, _masyr, _msun).
"""
from __future__ import annotations

import math

import numpy as np

G = 6.674e-11
C = 2.998e8
MSUN = 1.989e30
LSUN = 3.828e26
AU = 1.496e11
PC = 3.0857e16
KPC = 1e3 * PC
YR = 3.15576e7
MYR = 1e6 * YR
K_PM = 4.74047  # km/s per (arcsec/yr * pc)

# Hipparcos (1991.25) to Gaia DR3 (2016.0).  For a constant acceleration a, the Gaia proper motion minus the
# long-baseline (position difference) proper motion is a * (baseline / 2).
BASELINE_YR = 2016.0 - 1991.25
LEVER_YR = BASELINE_YR / 2

# Thrust ceilings, as accelerations of the Sun.  Shkadov (1987) thruster: a static half-shell mirror that
# reflects starlight; net thrust at most L/(2c).  Caplan (2019) thruster: mirrors drive a stellar wind into
# fusion jets; his design moves the Sun 50 light-years in 1 Myr from rest, a = 2x/t^2.
A_SHKADOV_SUN = LSUN / (2 * C * MSUN)
A_CAPLAN_SUN = 2 * 50 * 9.4607e15 / (1e6 * YR) ** 2


def luminosity_lsun(m_msun):
    """Rough main-sequence mass-luminosity relation (good to a factor ~2; only used for thrust ceilings)."""
    m = np.asarray(m_msun, dtype=float)
    return np.where(m < 0.43, 0.23 * m ** 2.3, np.where(m < 2, m ** 4, 1.4 * m ** 3.5))


def mass_from_mg(mg, bp_rp=None):
    """Main-sequence mass from absolute G magnitude (Pecaut & Mamajek 2013 table, interpolated).
    Giants and white dwarfs get wrong masses; callers flag stars off the main sequence."""
    mgs = np.array([-1.5, 0.0, 1.0, 2.0, 3.0, 4.0, 4.7, 5.5, 6.5, 7.5, 8.5, 9.5, 10.5, 11.5, 12.5, 14.0, 16.0])
    ms = np.array([6.0, 3.0, 2.2, 1.7, 1.35, 1.1, 1.0, 0.9, 0.78, 0.68, 0.6, 0.52, 0.44, 0.33, 0.24, 0.14, 0.09])
    return np.interp(np.asarray(mg, dtype=float), mgs, ms)


def ceiling_accel(m_msun, kind="caplan"):
    """Largest acceleration a thruster of this kind could give a main-sequence star (scales as L/M)."""
    base = A_CAPLAN_SUN if kind == "caplan" else A_SHKADOV_SUN
    m = np.asarray(m_msun, dtype=float)
    return base * luminosity_lsun(m) / m


def accel_from_pma(dpm_masyr, dist_pc):
    """Tangential acceleration (m/s^2) implied by a proper-motion anomaly (mas/yr), constant-acceleration case."""
    dv = np.asarray(dpm_masyr) * 1e-3 * K_PM * np.asarray(dist_pc) * 1e3  # m/s
    return dv / (LEVER_YR * YR)


def accel_from_gaia(acc_masyr2, dist_pc):
    """Acceleration (m/s^2) from a Gaia DR3 acceleration solution (mas/yr^2)."""
    return np.asarray(acc_masyr2) * 1e-3 * K_PM * np.asarray(dist_pc) * 1e3 / YR


def min_companion_mass(a_si, m1_msun, p_min_yr=BASELINE_YR):
    """Smallest companion mass (Msun) that can give acceleration a: G m2 / r^2 >= a, with the orbit at least
    p_min long (shorter orbits average out over the baseline and need even more mass).  Ignores projection,
    which only raises the true requirement, so this is a lower bound."""
    a = np.atleast_1d(np.asarray(a_si, dtype=float))
    m1 = np.broadcast_to(np.asarray(m1_msun, dtype=float), a.shape)
    m2 = np.zeros_like(a)
    for _ in range(30):  # r depends on the total mass through Kepler's law
        r = (G * (m1 + m2) * MSUN * (p_min_yr * YR) ** 2 / (4 * math.pi ** 2)) ** (1 / 3)
        m2 = a * r ** 2 / G / MSUN
    return m2 if np.ndim(a_si) else float(m2[0])


# ---------------------------------------------------------------- Milky Way potential (Bovy 2015 MWPotential2014-like)
# Hernquist bulge + Miyamoto-Nagai disc + NFW halo, halo scaled so v_c(R0) = 229 km/s (Eilers et al. 2019).
R0_KPC, Z0_KPC = 8.122, 0.0208
VSUN_KMS = np.array([12.9, 245.6, 7.78])  # Drimmel & Poggio 2018, Galactocentric (towards GC, rotation, NGP)
GK = G * MSUN / KPC  # G in kpc (m/s)^2 per Msun
BULGE = (0.5e10, 0.6)
DISC = (6.8e10, 3.0, 0.28)
HALO_RS = 16.0


def _phi_known(x, y, z):
    r = np.sqrt(x * x + y * y + z * z)
    R2 = x * x + y * y
    mb, ab = BULGE
    md, ad, bd = DISC
    return -GK * mb / (r + ab) - GK * md / np.sqrt(R2 + (ad + np.sqrt(z * z + bd * bd)) ** 2)


def _vc2(R, mhalo):
    h = 1e-4
    dphi = (_phi(R + h, 0, 0, mhalo) - _phi(R - h, 0, 0, mhalo)) / (2 * h)
    return R * dphi


def _phi(x, y, z, mhalo):
    r = np.maximum(np.sqrt(x * x + y * y + z * z), 1e-6)
    return _phi_known(x, y, z) - GK * mhalo * np.log1p(r / HALO_RS) / r


def _calibrate_halo(vc=229e3):
    lo, hi = 1e10, 1e13
    for _ in range(80):
        mid = math.sqrt(lo * hi)
        lo, hi = (mid, hi) if _vc2(R0_KPC, mid) < vc ** 2 else (lo, mid)
    return math.sqrt(lo * hi)


HALO_M = _calibrate_halo()


def phi(x, y, z):
    """Potential (m/s)^2 at Galactocentric x, y, z (kpc)."""
    return _phi(x, y, z, HALO_M)


def accel(pos):
    """-grad phi in (m/s)^2 per kpc (divide by KPC for m/s^2), by central differences; pos shape (n, 3) in kpc."""
    h = 1e-4
    out = np.empty_like(pos)
    for i in range(3):
        d = np.zeros(3)
        d[i] = h
        out[..., i] = -(phi(*(pos + d).T) - phi(*(pos - d).T)).T / (2 * h)
    return out


def v_escape(pos_kpc, r_out_kpc=1000.0):
    """Escape speed (km/s) to r_out.  538 km/s at the Sun, close to measured values (Deason et al. 2019: 528)."""
    p = np.atleast_2d(pos_kpc)
    dphi = phi(r_out_kpc, 0.0, 0.0) - phi(*p.T)
    return np.sqrt(np.maximum(2 * dphi, 0)) / 1e3


def galactocentric(ra, dec, plx_mas, pmra, pmdec, rv):
    """Heliocentric observables (deg, mas, mas/yr, km/s; arrays) -> Galactocentric position (kpc) and velocity
    (km/s), x towards the Galactic centre from the Sun's side, Sun at x = -R0."""
    ra, dec = np.radians(ra), np.radians(dec)
    d_kpc = 1.0 / np.asarray(plx_mas, dtype=float)
    # ICRS -> Galactic rotation matrix (Hipparcos convention)
    T = np.array([[-0.0548755604, -0.8734370902, -0.4838350155],
                  [0.4941094279, -0.4448296300, 0.7469822445],
                  [-0.8676661490, -0.1980763734, 0.4559837762]])
    cr, sr, cd, sd = np.cos(ra), np.sin(ra), np.cos(dec), np.sin(dec)
    xyz = np.stack([cd * cr, cd * sr, sd])  # unit vector
    e_ra = np.stack([-sr, cr, np.zeros_like(cr)])
    e_dec = np.stack([-sd * cr, -sd * sr, cd])
    vt_ra = K_PM * np.asarray(pmra) * d_kpc  # km/s (mas/yr * kpc = as/yr * pc)
    vt_dec = K_PM * np.asarray(pmdec) * d_kpc
    v_icrs = xyz * rv + e_ra * vt_ra + e_dec * vt_dec
    pos_g = T @ (xyz * d_kpc)
    vel_g = T @ v_icrs
    # Galactic heliocentric -> Galactocentric (ignore the small tilt from z0 in velocities)
    pos = np.stack([pos_g[0] - R0_KPC, pos_g[1], pos_g[2] + Z0_KPC]).T
    vel = (vel_g.T + VSUN_KMS)
    return pos, vel


LMC_OBS = dict(ra=80.894, dec=-69.756, plx=1 / 49.59, pmra=1.910, pmdec=0.229, rv=262.2)  # Kallivayalil 2013, Pietrzynski 2019


def integrate_back(pos_kpc, vel_kms, t_myr, dt_myr=0.5):
    """Leapfrog orbits backwards in time.  Returns times (Myr ago) and positions, shape (steps, n, 3) in kpc."""
    p = np.atleast_2d(np.array(pos_kpc, dtype=float))
    v = -np.atleast_2d(np.array(vel_kms, dtype=float)) * 1e3  # m/s, time reversed
    dt = dt_myr * MYR
    k = dt / KPC  # kpc per (m/s)
    n = int(math.ceil(t_myr / dt_myr))
    out = np.empty((n + 1,) + p.shape)
    out[0] = p
    a = accel(p)
    for i in range(n):
        v = v + 0.5 * dt * a / KPC  # accel() is (m/s)^2 per kpc; / KPC gives m/s^2
        p = p + k * v
        a = accel(p)
        v = v + 0.5 * dt * a / KPC
        out[i + 1] = p
    return np.arange(n + 1) * dt_myr, out
