"""Statistics for 'are the marked stars clumped, compared with the stars that were searched?'

Everything compares the observed marked stars with random draws from the searched stars, where star i is marked with
probability p_i.  The sky coverage, the shape of the sample and the fall-off with distance therefore cancel out.
"""
from __future__ import annotations

import numpy as np
from scipy import fft
from scipy.spatial import cKDTree

SHELLS_PC = np.array([1.0, 3.0, 10.0, 20.0, 40.0])  # pairs closer than 1 pc are mostly wide binaries: left out
SCAN_RADII_PC = (7.5, 15.0, 30.0)
VOXEL_PC = 5.0
HALF_PC = 300.0

_JRLL = np.array([2, 2, 2, 2, 3, 3, 3, 3, 4, 4, 4, 4])
_JPLL = np.array([1, 3, 5, 7, 0, 2, 4, 6, 1, 3, 5, 7])
# ICRS -> Galactic rotation (Hipparcos definition)
_GAL = np.array([[-0.0548755604, -0.8734370902, -0.4838350155],
                 [0.4941094279, -0.4448296300, 0.7469822445],
                 [-0.8676661490, -0.1980763734, 0.4559837762]])


def _compress(v):
    out = np.zeros_like(v)
    for k in range(16):
        out |= ((v >> (2 * k)) & 1) << k
    return out


def nested_to_radec(pix, level: int):
    """Centres of HEALPix nested pixels in degrees (Gorski et al. 2005)."""
    pix = np.asarray(pix, "int64")
    ns = 1 << level
    face, rest = pix >> (2 * level), pix & (ns * ns - 1)
    ix, iy = _compress(rest), _compress(rest >> 1)
    jr = _JRLL[face] * ns - ix - iy - 1
    north, south = jr < ns, jr > 3 * ns
    nr = np.where(north, jr, np.where(south, 4 * ns - jr, ns))
    z = np.where(north, 1 - nr**2 / (3.0 * ns**2), np.where(south, nr**2 / (3.0 * ns**2) - 1, (2 * ns - jr) * 2 / (3.0 * ns)))
    shift = np.where(north | south, 0, (jr - ns) & 1)
    jp = (_JPLL[face] * nr + ix - iy + 1 + shift) // 2
    jp = np.where(jp > 4 * nr, jp - 4 * nr, np.where(jp < 1, jp + 4 * nr, jp))
    phi = (jp - (shift + 1) * 0.5) * (np.pi / 2 / nr)
    return np.degrees(phi) % 360, np.degrees(np.arcsin(z))


def galactic_xyz(ra, dec, dist):
    a, d = np.radians(ra), np.radians(dec)
    v = np.stack([np.cos(d) * np.cos(a), np.cos(d) * np.sin(a), np.sin(d)])
    return (_GAL @ v).T * np.asarray(dist)[:, None]


# ------------------------------------------------------------------ chance model

def hinge_basis(x, n_knots=6):
    """Piecewise-linear basis in x with knots at quantiles; missing values take the median and get a flag column."""
    x = np.asarray(x, float)
    miss = ~np.isfinite(x)
    x = np.where(miss, np.nanmedian(x), x)
    k = np.unique(np.quantile(x, np.linspace(0, 1, n_knots + 2)[1:-1]))
    s = x.std() or 1.0
    cols = [(x - x.mean()) / s] + [np.maximum(x - q, 0) / s for q in k]
    if miss.any():
        cols.append(miss.astype(float))
    return np.stack(cols, 1)


def fit_probability(marked, X, ridge=1.0, iters=40):
    """Logistic regression by Newton steps; returns p_i, whose sum equals the number of marked stars."""
    A = np.hstack([np.ones((len(X), 1)), X])
    y = np.asarray(marked, float)
    w = np.zeros(A.shape[1])
    w[0] = np.log(y.mean() / (1 - y.mean()))
    pen = np.full(A.shape[1], ridge)
    pen[0] = 0

    def loss(w):
        e = A @ w
        return np.sum(np.logaddexp(0, e) - y * e) + 0.5 * np.sum(pen * w * w)
    cur = loss(w)
    for _ in range(iters):
        p = 1 / (1 + np.exp(-(A @ w)))
        g = A.T @ (p - y) + pen * w
        H = (A * (p * (1 - p))[:, None]).T @ A + np.diag(pen + 1e-9)
        step = np.linalg.solve(H, g)
        t = 1.0
        while (new := loss(w - t * step)) > cur and t > 1e-4:
            t /= 2
        w = w - t * step
        done = cur - new < 1e-7 * abs(cur)
        cur = new
        if done:
            break
    return 1 / (1 + np.exp(-(A @ w)))


def group_rate(marked, p, group, prior=3.0):
    """Shift p (in log-odds, one offset per group) so each sky unit's expected number follows its observed one, shrunk
    by `prior` stars towards the model.  Working in log-odds keeps p below 1 without losing any expected stars."""
    obs = np.bincount(group, weights=np.asarray(marked, float))
    exp = np.bincount(group, weights=p, minlength=len(obs))
    target = exp * (obs + prior) / (exp + prior)
    target *= np.sum(marked) / target.sum()
    p = np.clip(p, 1e-12, 1 - 1e-12)
    logit = np.log(p / (1 - p))
    lo, hi = np.full(len(obs), -30.0), np.full(len(obs), 30.0)
    for _ in range(50):  # bisection, all groups at once
        mid = (lo + hi) / 2
        q = 1 / (1 + np.exp(-(logit + mid[group])))
        low = np.bincount(group, weights=q, minlength=len(obs)) < target
        lo, hi = np.where(low, mid, lo), np.where(low, hi, mid)
    return q


# ------------------------------------------------------------------ pair counts

def pairs(xyz, edges=SHELLS_PC):
    t = cKDTree(xyz)
    return np.diff((t.count_neighbors(t, edges) - len(xyz)) / 2)


def local_counts(xyz, radius):
    """Number of other marked stars within radius of each marked star."""
    t = cKDTree(xyz)
    return t.query_ball_point(xyz, radius, return_length=True) - 1


# ------------------------------------------------------------------ patch scan

class Scan:
    """Look for spheres holding more marked stars than expected (Kulldorff Poisson statistic on a voxel grid)."""

    def __init__(self, xyz, p, radii=SCAN_RADII_PC, voxel=VOXEL_PC, half=HALF_PC, min_n=4):
        self.n = int(np.ceil(2 * half / voxel))
        self.voxel, self.half, self.radii, self.min_n = voxel, half, radii, min_n
        ijk = np.clip(((xyz + half) / voxel).astype(int), 0, self.n - 1)
        self.vox = np.ravel_multi_index(ijk.T, (self.n,) * 3)
        self.shape = (fft.next_fast_len(self.n + int(2 * max(radii) / voxel) + 2, real=True),) * 3
        self.kern = [self._kernel(r) for r in radii]
        self.total = p.sum()
        self.exp = [np.maximum(e, 1e-3) for e in self._smooth(p)]

    def _kernel(self, r):
        m = self.shape[0]
        d = np.minimum(np.arange(m), m - np.arange(m)) * self.voxel
        k = (d[:, None, None] ** 2 + d[None, :, None] ** 2 + d[None, None, :] ** 2 <= r * r).astype("f4")
        return fft.rfftn(k, workers=-1)

    def _smooth(self, w):
        g = np.zeros(self.shape, "f4")
        g[:self.n, :self.n, :self.n] = np.bincount(self.vox, weights=w, minlength=self.n**3).reshape((self.n,) * 3)
        F = fft.rfftn(g, workers=-1)
        return [fft.irfftn(F * k, self.shape, workers=-1)[:self.n, :self.n, :self.n] for k in self.kern]

    def llr(self, marked):
        out = []
        N = marked.sum()
        for c, e in zip(self._smooth(marked.astype("f4")), self.exp):
            c = np.rint(c)
            e = e * (N / self.total)
            ok = (c >= self.min_n) & (c > e)
            v = np.zeros(c.shape, "f4")
            co, eo = c[ok], e[ok]
            rest = np.maximum(N - co, 1e-9)
            v[ok] = co * np.log(co / eo) + rest * np.log(rest / np.maximum(N - eo, 1e-9))
            out.append(v)
        return out

    def best(self, marked):
        return max(float(v.max()) for v in self.llr(marked))

    def patches(self, marked, threshold, limit=40):
        """Strongest non-overlapping patches with statistic above threshold: centre, radius, statistic."""
        L = [v.copy() for v in self.llr(marked)]
        ax = (np.arange(self.n) + 0.5) * self.voxel - self.half
        out = []
        while len(out) < limit:
            k = int(np.argmax([v.max() for v in L]))
            i = np.unravel_index(np.argmax(L[k]), L[k].shape)
            s = float(L[k][i])
            if s <= threshold:
                break
            c = np.array([ax[j] for j in i])
            out.append({"centre": c, "radius": self.radii[k], "stat": s})
            d2 = (ax[:, None, None] - c[0]) ** 2 + (ax[None, :, None] - c[1]) ** 2 + (ax[None, None, :] - c[2]) ** 2
            for v, r in zip(L, self.radii):
                v[d2 <= (r + self.radii[k]) ** 2] = 0
        return out


def draw(p, rng):
    return rng.random(len(p)) < p


class Independent:
    """Chance draws in which star i is marked with probability p_i."""

    def __init__(self, p):
        self.p = p

    def draw(self, rng):
        return draw(self.p, rng)


class SkyMatched:
    """Chance draws that keep the pattern of marks on the sky but not in distance.

    Each marked star is replaced by a searched star (possibly itself) at most `deg` away on the sky, at any distance,
    with odds p_j.  Whatever sits along a line of sight (dust emission behind the stars, crowding, survey depth,
    calibration) is kept; a real group in space, which shares a distance as well as a direction, is not.
    """

    def __init__(self, xyz, marked, p, deg=1.0):
        u = xyz / np.linalg.norm(xyz, axis=1)[:, None]
        nb = cKDTree(u).query_ball_point(u[marked], 2 * np.sin(np.radians(deg) / 2))
        self.n = np.array([len(b) for b in nb])
        self.j = np.concatenate([np.asarray(b, int) for b in nb])
        self.start = np.concatenate([[0], np.cumsum(self.n)[:-1]])
        w = p[self.j] / (1 - np.minimum(p[self.j], 0.999))
        self.cum = np.cumsum(w)
        self.base = self.cum[self.start] - w[self.start]
        self.tot = np.add.reduceat(w, self.start)
        self.size = len(xyz)
        # expected number of marks landing on each star
        self.p = np.bincount(self.j, weights=w / np.repeat(self.tot, self.n), minlength=self.size)

    def draw(self, rng, rounds=60):
        """Without replacement: when two marks land on one star, the later one draws again.  (Letting them merge would
        thin out exactly the dense patches of sky this null has to keep.)"""
        m = np.zeros(self.size, bool)
        left = rng.permutation(len(self.n))
        for _ in range(rounds):
            k = np.searchsorted(self.cum, self.base[left] + rng.random(len(left)) * self.tot[left])
            j = self.j[np.clip(k, self.start[left], self.start[left] + self.n[left] - 1)]
            first = np.zeros(len(left), bool)
            first[np.unique(j, return_index=True)[1]] = True
            ok = first & ~m[j]
            m[j[ok]] = True
            left = left[~ok]
            if not len(left):
                return m
        for i in left:  # crowded out of the likely stars: any free star in the circle
            b = self.j[self.start[i]:self.start[i] + self.n[i]]
            b = b[~m[b]]
            if len(b):
                m[rng.choice(b)] = True
        return m


ANGLES_DEG = np.array([0.05, 0.5, 1.0, 2.0, 4.0])


def sightline_pairs(xyz, min_gap_pc=40.0, edges=ANGLES_DEG):
    """Pairs close on the sky but at least min_gap_pc apart in distance: unrelated stars seen through the same patch."""
    d = np.linalg.norm(xyz, axis=1)
    u = xyz / d[:, None]
    a, b = cKDTree(u).query_pairs(2 * np.sin(np.radians(edges[-1]) / 2), output_type="ndarray").T
    th = np.degrees(2 * np.arcsin(np.linalg.norm(u[a] - u[b], axis=1) / 2))
    return np.histogram(th[np.abs(d[a] - d[b]) > min_gap_pc], edges)[0]
