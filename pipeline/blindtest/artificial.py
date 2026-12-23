"""Light curves of artificial objects crossing a star (for the blind signal test; no network, pure numpy).

Six kinds, each after a published idea of what a built object could look like in transit:

  wedge    a triangular sheet: unequal ingress and egress (Arnold 2005, ApJ 627, 534)
  slats    a screen of parallel slats that get wider: a stepped, lopsided dip (Arnold 2005)
  changing one object whose depth changes on purpose from transit to transit: a structure being built, or
           shutters opened and closed in a pattern
  timed    equal, ordinary-looking dips whose spacing carries a pattern (prime-number gaps in one orbit, or a
           transit that comes early or late in a code) (Arnold 2005; Wright et al. 2016, ApJ 816, 17)
  swarm    many collectors in unrelated positions: irregular groups of dips with no period (Wright et al. 2016)
  slow     one to three smooth dips lasting days to weeks, as from a very large or very distant structure

An object that looks exactly like a planet cannot be told from one by any rule, so none is planted.
"""
from __future__ import annotations

import numpy as np

KINDS = ("wedge", "slats", "changing", "timed", "swarm", "slow")
R = 100                      # stellar radius in pixels
LD = (0.4, 0.25)             # quadratic limb darkening, Sun-like star
PRIMES = (2, 3, 5, 7, 11, 13)


def star_columns(b: float, height: float) -> np.ndarray:
    """Light in each pixel column of the star behind a horizontal strip of this height (stellar radii) at impact
    parameter b, as a fraction of all the star's light."""
    y, x = np.mgrid[-R:R + 1, -R:R + 1] / R
    r2 = x * x + y * y
    mu = np.sqrt(np.clip(1 - r2, 0, 1))
    light = np.where(r2 < 1, 1 - LD[0] * (1 - mu) - LD[1] * (1 - mu) ** 2, 0.0)
    # partial rows, so that thin objects do not jump in depth
    cover = np.clip((height / 2 - np.abs(y[:, 0] - b)) * R + 0.5, 0, 1)
    return (light * cover[:, None]).sum(0) / light.sum()


def crossing(columns: np.ndarray, opacity: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Dip against the position of the object's middle (stellar radii). opacity runs from leading to trailing edge."""
    dip = np.convolve(columns, opacity)
    x = (np.arange(len(dip)) - (len(dip) - 1) / 2) / R
    return x, dip


def profile(kind: str, length: float, b: float, rng) -> tuple[np.ndarray, np.ndarray]:
    """(position, dip) normalised to a deepest point of 1. length: the object's size along its path (stellar radii)."""
    n = max(3, int(round(length * R)))
    if kind == "wedge":
        op = np.linspace(1, 0, n)
    elif kind == "slats":
        k = int(rng.integers(3, 7))
        w = np.arange(1, k + 1, dtype=float)
        gap = 1.0
        edges = np.cumsum(np.concatenate([[0], np.column_stack([w, np.full(k, gap)]).ravel()]))[:-1]
        pos = (np.arange(n) + 0.5) / n * edges[-1]
        op = (np.searchsorted(edges, pos, side="right") % 2 == 1).astype(float)
    else:                                           # a round object
        op = np.sqrt(np.clip(1 - np.linspace(-1, 1, n) ** 2, 0, 1))
    if rng.random() < 0.5:
        op = op[::-1]
    x, dip = crossing(star_columns(b, 0.1), op)
    return x, dip / dip.max()


def _duration(period: float, b: float, rng) -> float:
    """Days for the object's middle to cross two stellar radii, for a roughly Sun-like star."""
    return 0.54 * (period / 365.25) ** (1 / 3) * rng.uniform(0.7, 1.5)


def draw(kind: str, t_start: float, t_end: float, rng, depth_range=(1e-3, 0.1), period_range=(1.0, 150.0)) -> dict:
    """Random parameters of one artificial object: a list of crossings (mid-time, duration, depth) and one profile."""
    lu = lambda a, b: float(np.exp(rng.uniform(np.log(a), np.log(b))))  # noqa: E731
    base = t_end - t_start
    depth, b = lu(*depth_range), float(rng.uniform(0, 0.7))
    p = {"kind": kind, "depth": depth, "b": b}
    if kind == "swarm":
        times, durs, depths = [], [], []
        for c in rng.uniform(t_start, t_end, int(rng.integers(1, 5))):
            for _ in range(int(rng.integers(1, 8))):
                times.append(c + rng.normal(0, rng.uniform(1, 15)))
                durs.append(lu(0.2, 3.0))
                depths.append(depth * lu(0.1, 1.0))
        depths = np.array(depths) * depth / max(depths)
        p.update(length=1.0, period=None)
        ev = sorted(zip(times, durs, depths.tolist()))
    elif kind == "slow":
        n = int(rng.integers(1, 4))
        ev = sorted((float(rng.uniform(t_start, t_end)), lu(3.0, min(60.0, base / 3)), depth) for _ in range(n))
        p.update(length=0.3, period=None)
    else:
        period = lu(period_range[0], min(period_range[1], base / 4))
        dur = min(_duration(period, b, rng), 0.2 * period)
        length = lu(0.3, 3.0) if kind in ("wedge", "slats") else lu(0.05, 0.5)
        t0 = t_start + rng.uniform(0, period)
        n = np.arange(0, int(base / period) + 2)
        times, depths = t0 + n * period, np.full(len(n), depth)
        p.update(length=length, period=period, t0=t0)
        if kind == "changing":
            if rng.random() < 0.5:
                p["pattern"] = "growing"
                depths = depth * np.clip((times - t_start) / base, 0, 1) ** rng.uniform(0.7, 2)
            else:
                p["pattern"] = "shutters"
                levels = np.sort(rng.uniform(0.1, 1, int(rng.integers(2, 5))))
                levels[-1] = 1.0
                word = rng.integers(0, len(levels), int(rng.integers(3, 12)))
                word[0] = len(levels) - 1
                word[1] = 0
                depths = depth * levels[word[n % len(word)]]
        elif kind == "timed":
            if rng.random() < 0.5:
                p["pattern"] = "prime gaps"
                k = int(rng.integers(3, 6))
                gaps = np.array(PRIMES[:k], float)
                offs = np.concatenate([[0], np.cumsum(gaps)]) / (gaps.sum() + 17) * period
                dur = min(dur, 0.5 * offs[1])
                times = (times[:, None] + offs[None, :]).ravel()
                depths = np.full(len(times), depth)
            else:
                p["pattern"] = "early-late code"
                word = rng.integers(0, 2, int(rng.integers(4, 12)))
                word[:2] = 0, 1
                shift = rng.uniform(0.02, 0.15) * period
                times = times + shift * word[n % len(word)]
                p["shift_d"] = float(shift)
        ev = [(float(a), float(dur), float(c)) for a, c in zip(times, depths)]
    x, y = profile(kind if kind in ("wedge", "slats") else "round", p["length"], b, rng)
    p["events"] = [e for e in ev if e[2] > 0]
    p["profile"] = (x, y)
    p["full_width"] = float(x[-1])          # half-width of the whole crossing in stellar radii
    return p


def dip(t: np.ndarray, p: dict, exposure: float) -> np.ndarray:
    """Fraction of the star's light hidden at each time, averaged over the exposure."""
    x, y = p["profile"]
    out = np.zeros(len(t))
    order = np.argsort(t)
    ts = t[order]
    sub = (np.arange(7) - 3) / 7 * exposure
    for mid, dur, depth in p["events"]:
        half = p["full_width"] * dur / 2 + exposure
        i, j = np.searchsorted(ts, [mid - half, mid + half])
        if j > i:
            pos = (ts[i:j, None] + sub[None, :] - mid) / (dur / 2)
            out[order[i:j]] += depth * np.interp(pos, x, y, left=0, right=0).mean(1)
    return np.clip(out, 0, 0.95)


def plant(t, f, raw, crowd, p, exposure):
    """Put the dip in both fluxes. PDCSAP flux is corrected for neighbours' light, raw (SAP) flux is not, so the
    dip in raw flux is shallower by the target's share of the aperture's light, as for a real dip."""
    d = dip(t, p, exposure)
    return f * (1 - d), raw * (1 - d * crowd), d
