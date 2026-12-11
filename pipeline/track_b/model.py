"""Track B physics: a transiting planet with an edge-on Clarke (geosynchronous) belt.

Socas-Navarro (2018, ApJ 855, 110) pointed out that a dense belt of geosynchronous satellites around an
exoplanet would add a faint, wide "shoulder" to the planet's transit: the belt starts to cover the star
before the planet does, and keeps covering it after the planet has left.

Units: lengths in stellar radii, times in days.  The sky plane has x along the planet's motion and y
across it; the star is the unit disk at the origin.

Belt model (edge-on limit).  A belt of total geometric cross-section S at radius r around the planet,
in the planet's equatorial plane, with that plane containing the line of sight and the direction of
motion (zero obliquity on a transiting orbit).  Seen edge-on, satellites at orbital angle phi project
to x = x_p + r cos(phi), y = y_p.  Satellites are spread evenly in phi; those that project onto the
planet disk add nothing (the planet already blocks that light).  The belt is described by

    s = S / (pi R*^2),

the fraction of a uniform stellar disk it would cover if the whole belt sat in front of the star.  A
tilted belt projects to a thin ellipse; its shoulders have the same length in time, so the limits
here are a fair guide for modest tilts, but the edge-on template is what is tested.
"""
from __future__ import annotations

import numpy as np

G = 6.674e-11
M_SUN, R_SUN = 1.989e30, 6.957e8
M_EARTH, R_EARTH = 5.972e24, 6.371e6
DAY = 86400.0


# ----------------------------------------------------------------------------------------- physics
def clarke_radius(m_planet_kg, p_rot_s):
    """Geosynchronous orbital radius (m) for a planet of mass m and sidereal rotation period p_rot."""
    return (G * m_planet_kg * p_rot_s ** 2 / (4 * np.pi ** 2)) ** (1 / 3)


def rotation_period(m_planet_kg, r_m):
    """Rotation period (s) whose geosynchronous radius is r."""
    return 2 * np.pi * np.sqrt(r_m ** 3 / (G * m_planet_kg))


def hill_radius(a_m, m_planet_kg, m_star_kg):
    return a_m * (m_planet_kg / (3 * m_star_kg)) ** (1 / 3)


def mass_from_radius(r_earth):
    """Chen & Kipping (2017) mean mass-radius relation, inverted (Earth masses).  Used only when the
    archive has no mass; the belt radius depends on mass as M^(1/3), so the error is modest."""
    r = np.asarray(r_earth, float)
    # R = M^0.279 (M < 2.04 Me);  R = 1.22 (M/2.04)^0.589 (2.04 Me < M < 132 Me);  ~flat above (giants)
    m = np.where(r < 1.22, r ** (1 / 0.279), 2.04 * (np.maximum(r, 1.22) / 1.22) ** (1 / 0.589))
    return np.where(r >= 11.0, 318.0, np.minimum(m, 132.0))   # giants: radius says little; use 1 MJ


def tidal_lock_time_yr(a_m, m_planet_kg, r_planet_m, m_star_kg, p0_h=10.0):
    """Gladman et al. (1996) despinning time (years) from an initial rotation period p0.

    Rocky planets (R < 1.6 Re): Q = 100, k2 = 0.3.  Larger planets: Q = 1e5, k2 = 0.5.  Moment of
    inertia 0.3 M R^2.  Order-of-magnitude only; used to drop planets that are almost surely locked
    (a locked planet's geosynchronous radius lies outside its Hill sphere, so it cannot hold a belt).
    """
    rocky = r_planet_m < 1.6 * R_EARTH
    q, k2 = np.where(rocky, 100.0, 1e5), np.where(rocky, 0.3, 0.5)
    w = 2 * np.pi / (p0_h * 3600)
    inertia = 0.3 * m_planet_kg * r_planet_m ** 2
    t = w * a_m ** 6 * inertia * q / (3 * G * m_star_kg ** 2 * k2 * r_planet_m ** 5)
    return t / (365.25 * DAY)


# ------------------------------------------------------------------------------------- photometry
def intensity(x, y, u1, u2):
    """Quadratic limb-darkened intensity at sky position (x, y); zero off the stellar disk."""
    r2 = x * x + y * y
    mu = np.sqrt(np.clip(1 - r2, 0, None))
    return np.where(r2 < 1, 1 - u1 * (1 - mu) - u2 * (1 - mu) ** 2, 0.0)


def total_flux(u1, u2):
    return np.pi * (1 - u1 / 3 - u2 / 6)


def sky_position(tau, period, a_r, b):
    """Planet centre on the sky for time tau (days) from mid-transit, circular orbit."""
    th = 2 * np.pi * tau / period
    return a_r * np.sin(th), b * np.cos(th), np.cos(th) > 0


_NR, _NT = 16, 32
_rr = (np.arange(_NR) + 0.5) / _NR
_tt = 2 * np.pi * (np.arange(_NT) + 0.5) / _NT
_PR, _PT = np.meshgrid(np.sqrt(_rr), _tt)          # equal-area rings
_PX, _PY = (_PR * np.cos(_PT)).ravel(), (_PR * np.sin(_PT)).ravel()
_EDGE = np.sqrt(np.pi / (_NR * _NT))                # sample spacing in planet radii


def planet_blocked(xp, yp, front, p, u1, u2):
    """Fraction of starlight blocked by an opaque disk of radius p at (xp, yp) (numerical, ~0.1 %)."""
    xp, yp = np.asarray(xp, float), np.asarray(yp, float)
    out = np.zeros(xp.shape)
    near = front & (np.hypot(xp, yp) < 1 + p)
    if near.any():
        x, y = xp[near, None] + p * _PX, yp[near, None] + p * _PY
        # soft stellar edge, one sample spacing wide, so the model is continuous in position and the
        # fitter's finite-difference derivatives are not dominated by samples popping across the limb
        edge = np.clip(0.5 + (1 - np.hypot(x, y)) / (p * _EDGE), 0, 1)
        r2 = np.minimum(x * x + y * y, 1.0)
        mu = np.sqrt(1 - r2)
        i = (1 - u1 * (1 - mu) - u2 * (1 - mu) ** 2) * edge
        out[near] = i.mean(axis=1) * np.pi * p * p / total_flux(u1, u2)
    return out


_NPHI = 256
_COS = np.cos(2 * np.pi * (np.arange(_NPHI) + 0.5) / _NPHI)


def belt_template(xp, yp, front, r, p, u1, u2):
    """Fraction of starlight blocked by a belt with s = 1 at radius r (stellar radii)."""
    xp, yp = np.asarray(xp, float), np.asarray(yp, float)
    out = np.zeros(xp.shape)
    near = front & (np.abs(xp) < 1 + r) & (np.abs(yp) < 1)
    if near.any():
        off = r * _COS
        vis = np.abs(off) >= p                     # satellites projected on the planet add nothing
        i = intensity(xp[near, None] + off[None, vis], yp[near, None], u1, u2)
        out[near] = i.sum(axis=1) / _NPHI * np.pi / total_flux(u1, u2)
    return out


def supersample(tau, exp_days, n):
    """Return (n*len(tau)) sample times spread over each exposure, for exposure smearing."""
    if n <= 1:
        return np.asarray(tau, float)
    off = (np.arange(n) + 0.5) / n - 0.5
    return (np.asarray(tau, float)[:, None] + exp_days * off[None, :]).ravel()


def transit_model(tau, period, p, a_r, b, u1, u2, s=0.0, r=None, exp_days=0.0, nsub=1):
    """Relative flux for times tau from mid-transit: planet, plus a belt (s, r) if r is given."""
    t = supersample(tau, exp_days, nsub)
    xp, yp, fr = sky_position(t, period, a_r, b)
    d = planet_blocked(xp, yp, fr, p, u1, u2)
    if r is not None and s:
        d = d + s * belt_template(xp, yp, fr, r, p, u1, u2)
    return 1 - d.reshape(len(tau), -1).mean(axis=1) if nsub > 1 else 1 - d


def belt_column(tau, period, p, a_r, b, u1, u2, r, exp_days=0.0, nsub=1):
    """d(flux)/ds: the belt's signal per unit s (negative: dimming)."""
    t = supersample(tau, exp_days, nsub)
    xp, yp, fr = sky_position(t, period, a_r, b)
    d = belt_template(xp, yp, fr, r, p, u1, u2)
    return -(d.reshape(len(tau), -1).mean(axis=1) if nsub > 1 else d)
