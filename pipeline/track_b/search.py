"""Track B search: fit a transiting planet, then test for Clarke-belt shoulders and set limits.

Steps for one planet (all on the star's own light curve):

 1. Belt radii to test: 10 values, log-spaced from 2 planet radii to the smaller of half the Hill
    radius (stability limit for prograde orbits) and the distance the planet moves in 1 day.
 2. Cut a window around every transit, mask the transit plus the widest shoulder, fit a quadratic to the
    rest of the window and divide it out.  Positive 5-sigma outliers (flares) are dropped.
 3. Fit the folded, binned transit with a planet-only model (Rp/R*, a/R*, b, quadratic limb darkening,
    a small time offset).  If single transits are strong (SNR >= 8), measure each transit time and
    correct the ephemeris; per-transit times are used only if the timing scatter is real (TTVs).
 4. For each belt radius, refit the planet and the belt amplitude s together (all planet parameters
    free), so a belt cannot be faked by, or hidden in, a slightly wrong planet model.  Its error is scaled up by
    the larger of sqrt(reduced chi^2) and the scatter of single-transit s estimates (red noise).
 5. 95 % upper limit s_up = max(s, 0) + 1.645 sigma, converted to a cross-section in km^2.
 6. Injection-recovery: add a belt of 5 sigma at the middle radius to the raw light curve and repeat.
    Limits are marked reliable only if 50-150 % of the injected belt comes back.  Transits of the star's
    other known planets are masked throughout.

A significance s/sigma >= 5 at any radius is flagged as a "shoulder_candidate" for vetting.  Shoulders
can also come from planetary rings, moons, trojan dust, spots, gravity darkening, bad limb darkening
or detrending; see docs/clarke.md.  A flag is never a detection.
"""
from __future__ import annotations

import numpy as np
from scipy.optimize import least_squares

from . import model as M

N_R = 10
FLAG_SNR = 5.0
Z95 = 1.645
MAX_SHOULDER_D = 1.0


# ------------------------------------------------------------------------------------------ setup
def radius_grid(pl):
    """Belt radii (stellar radii) to test, or empty if no stable belt fits."""
    p = pl["rp_m"] / pl["rstar_m"]
    v = 2 * np.pi * pl["a_r"] / pl["period"]               # stellar radii per day at conjunction
    r_hill = M.hill_radius(pl["a_m"], pl["mp_kg"], pl["mstar_kg"]) / pl["rstar_m"]
    r_max = min(0.5 * r_hill, v * MAX_SHOULDER_D)
    r_min = 2 * p
    if r_max < 1.2 * r_min:
        return np.array([])
    return np.geomspace(r_min, r_max, N_R)


def _ld(q1, q2):
    s = np.sqrt(q1)
    return 2 * s * q2, s * (1 - 2 * q2)


def sibling_mask(t, others):
    """True for points inside a transit of another planet of the same star (period, t0, duration)."""
    bad = np.zeros(len(t), bool)
    for P, t0, dur in others or []:
        ph = (t - t0 + P / 2) % P - P / 2
        bad |= np.abs(ph) < 0.6 * dur + 0.02
    return bad


def prepare(t, f, e, period, t0, mask, window, others=None, order=2):
    """Detrend each transit window (polynomial of this order, default quadratic), dropping other planets'
    transits.  Returns dict of per-point arrays (tau, flux, err, epoch)."""
    ok = ~sibling_mask(t, others)
    t, f, e = t[ok], f[ok], e[ok]
    n = np.round((t - t0) / period)
    tau = t - t0 - n * period
    sel = np.abs(tau) < window
    t, f, e, n, tau = t[sel], f[sel], e[sel], n[sel].astype(int), tau[sel]
    keep_tau, keep_f, keep_e, keep_n = [], [], [], []
    for ep in np.unique(n):
        i = n == ep
        out = i & (np.abs(tau) > mask)
        if (tau[out] < 0).sum() < 5 or (tau[out] > 0).sum() < 5:
            continue
        c = np.polyfit(tau[out], f[out], order, w=1 / e[out])
        trend = np.polyval(c, tau[i])
        ff, ee = f[i] / trend, e[i] / trend
        resid = ff[np.abs(tau[i]) > mask] - 1
        sig = 1.4826 * np.median(np.abs(resid - np.median(resid)))
        ok = ff < 1 + 5 * max(sig, 1e-6)
        keep_tau.append(tau[i][ok]); keep_f.append(ff[ok]); keep_e.append(ee[ok]); keep_n.append(n[i][ok])
    if not keep_tau:
        return None
    return {"tau": np.concatenate(keep_tau), "flux": np.concatenate(keep_f), "err": np.concatenate(keep_e),
            "epoch": np.concatenate(keep_n)}


def fold_bin(tau, flux, width, window, sigma_pt):
    """Bin the folded light curve.  Bin errors use the global per-point scatter sigma_pt / sqrt(n)
    (per-bin standard deviations from a handful of points are too noisy to weight with)."""
    edges = np.arange(-window, window + width, width)
    k = np.digitize(tau, edges) - 1
    cen, mean, err = [], [], []
    for j in np.unique(k):
        y = flux[k == j]
        if len(y) < 3:
            continue
        cen.append(tau[k == j].mean()); mean.append(y.mean()); err.append(sigma_pt / np.sqrt(len(y)))
    return np.array(cen), np.array(mean), np.array(err)


# --------------------------------------------------------------------------------------- fitting
def fit_best(x, y, err, period, starts, exp_days, nsub, r=None):
    """fit_planet from several starting points; keep the lowest chi^2 (avoids local minima, e.g. the
    impact parameter / limb-darkening degeneracy)."""
    fits = [fit_planet(x, y, err, period, st, exp_days, nsub, r=r) for st in starts]
    return min(fits, key=lambda f: f[1].cost)


def fit_planet(x, y, err, period, init, exp_days, nsub, r=None):
    """Least-squares fit of the folded transit: planet only, or planet plus a belt at radius r.

    Returns (params dict, scipy result).  With a belt, params also has s and its error sigma_s from the
    covariance at the joint optimum (all planet parameters free, so they cannot hide a belt)."""
    p0 = [0.0, init["p"], init["a_r"], min(init["b"], 0.95), init.get("q1", 0.36), init.get("q2", 0.3)]
    lo = [-0.05, 1e-3, 1.5, 0.0, 0.0, 0.0]
    hi = [0.05, 0.5, 1000.0, 1.0, 1.0, 1.0]
    sc = [0.01, 0.01, 1.0, 0.1, 0.1, 0.1]
    if r is not None:
        p0, lo, hi, sc = p0 + [init.get("s", 0.0)], lo + [-0.2], hi + [0.2], sc + [1e-4]
    p0 = np.clip(p0, np.array(lo) + 1e-9, np.array(hi) - 1e-9)

    def resid(v):
        u1, u2 = _ld(v[4], v[5])
        m = M.transit_model(x - v[0], period, v[1], v[2], v[3], u1, u2, s=v[6] if r is not None else 0.0, r=r,
                            exp_days=exp_days, nsub=nsub)
        return (m - y) / err

    res = least_squares(resid, p0, bounds=(lo, hi), x_scale=sc, diff_step=1e-4)
    u1, u2 = _ld(res.x[4], res.x[5])
    npar = len(p0)
    par = {"dt": res.x[0], "p": res.x[1], "a_r": res.x[2], "b": res.x[3], "u1": u1, "u2": u2,
           "q1": res.x[4], "q2": res.x[5], "chi2r": float(np.sum(res.fun ** 2) / max(len(y) - npar, 1))}
    if r is not None:
        cov = np.linalg.pinv(res.jac.T @ res.jac)
        par["s"], par["sigma_s"] = float(res.x[6]), float(np.sqrt(max(cov[6, 6], 0)))
    return par, res


def transit_times(d, period, par, exp_days, nsub):
    """Per-epoch time shifts (days), their errors and SNR, from a planet-template grid search."""
    out = {}
    dur = max(0.02, 2 * (1 + par["p"]) / (2 * np.pi * par["a_r"] / period))
    shifts = np.linspace(-0.15 * dur, 0.15 * dur, 31)
    for ep in np.unique(d["epoch"]):
        i = d["epoch"] == ep
        tau, y, e = d["tau"][i] - par["dt"], d["flux"][i], d["err"][i]
        chi = np.array([np.sum(((M.transit_model(tau - s, period, par["p"], par["a_r"], par["b"], par["u1"],
                                                 par["u2"], exp_days=exp_days, nsub=nsub) - y) / e) ** 2)
                        for s in shifts])
        chi0 = np.sum(((1 - y) / e) ** 2)
        snr = np.sqrt(max(chi0 - chi.min(), 0))
        j = int(np.clip(np.argmin(chi), 1, len(shifts) - 2))
        a = np.polyfit(shifts[j - 1:j + 2], chi[j - 1:j + 2], 2)[0]
        sig = np.sqrt(2 / a) if a > 0 else np.inf
        out[int(ep)] = (shifts[int(np.argmin(chi))], sig, snr)
    return out


def apply_timing(d, period, par, exp_days, nsub):
    """Correct the ephemeris from single-transit times when they are strong enough.  Returns info dict."""
    tt = transit_times(d, period, par, exp_days, nsub)
    eps = np.array(sorted(tt)); sh = np.array([tt[k][0] for k in eps]); sg = np.array([tt[k][1] for k in eps])
    snr = np.array([tt[k][2] for k in eps])
    info = {"median_single_snr": float(np.median(snr)) if len(snr) else 0.0, "mode": "fixed"}
    good = np.isfinite(sg) & (snr >= 8)
    if good.sum() < 3 or np.median(snr) < 8:
        return info
    c = np.polyfit(eps[good], sh[good], 1, w=1 / sg[good])
    lin = np.polyval(c, eps)
    z = (sh[good] - lin[good]) / sg[good]
    ttv = 1.4826 * np.median(np.abs(z)) > 2.0
    corr = {int(k): (sh[i] if (ttv and good[i]) else lin[i]) for i, k in enumerate(eps)}
    d["tau"] = d["tau"] - np.array([corr[int(k)] for k in d["epoch"]])
    d["shift"] = corr
    info.update({"mode": "per_transit" if ttv else "linear", "dP_days": float(c[0]), "dt0_days": float(c[1]),
                 "ttv_rms_min": float(np.std(sh[good] - lin[good]) * 1440)})
    return info


# ------------------------------------------------------------------------------------- belt test
def belt_scan(d, x, y, err, period, par, res, grid, exp_days, nsub, init):
    """Belt amplitude, error and limit at each radius (see module docstring, step 4)."""
    scale = np.sqrt(max(par["chi2r"], 1.0))
    tau_all = d["tau"] - par["dt"]
    planet_all = M.transit_model(tau_all, period, par["p"], par["a_r"], par["b"], par["u1"], par["u2"],
                                 exp_days=exp_days, nsub=nsub)
    out = []
    for r in grid:
        # starts: planet fit with s from a linear fit to its residuals, and the same from the input guess
        starts = []
        for st in (par, init):
            mod = M.transit_model(x - st.get("dt", 0.0), period, st["p"], st["a_r"], st["b"],
                                  *_ld(st.get("q1", 0.36), st.get("q2", 0.3)), exp_days=exp_days, nsub=nsub)
            col = M.belt_column(x - st.get("dt", 0.0), period, st["p"], st["a_r"], st["b"],
                                *_ld(st.get("q1", 0.36), st.get("q2", 0.3)), r, exp_days=exp_days, nsub=nsub)
            w = 1 / err ** 2
            s0 = float(np.sum(w * col * (y - mod)) / max(np.sum(w * col * col), 1e-30))
            starts += [{**st, "s": float(np.clip(s0, -0.19, 0.19))}, {**st, "s": 0.0}]
        jp, _ = fit_best(x, y, err, period, starts, exp_days, nsub, r=r)
        s = jp["s"]
        # error: the largest of (a) the joint-fit covariance, (b) the linearised error with all planet
        # parameters marginalised at the planet-only optimum, (c) the white-noise error with the planet
        # fixed.  (a) alone can collapse when a parameter sits on a bound (seen in the first full run).
        c0 = M.belt_column(x - par["dt"], period, par["p"], par["a_r"], par["b"], par["u1"], par["u2"], r,
                           exp_days=exp_days, nsub=nsub) / err
        info = float(np.sum(c0 * c0))
        if not info > 0:
            out.append({"r_star": float(r), "s": None, "sigma": None, "snr": 0.0, "s_up95": None,
                        "red_noise_factor": None, "valid": False})
            continue
        X = np.column_stack([c0, res.jac])
        sig_lin = float(np.sqrt(max(np.linalg.pinv(X.T @ X)[0, 0], 0)))
        sig = max(jp["sigma_s"], sig_lin, 1 / np.sqrt(info))
        # red noise: scatter of single-transit estimates around their mean, in units of their errors
        colu = M.belt_column(tau_all, period, par["p"], par["a_r"], par["b"], par["u1"], par["u2"], r,
                             exp_days=exp_days, nsub=nsub)
        z = []
        si = []
        for ep in np.unique(d["epoch"]):
            i = d["epoch"] == ep
            w = 1 / d["err"][i] ** 2
            den = np.sum(w * colu[i] ** 2)
            if den > 0:
                si.append((np.sum(w * colu[i] * (d["flux"][i] - planet_all[i])) / den, 1 / np.sqrt(den)))
        if len(si) >= 6:
            v = np.array(si)
            mu = np.average(v[:, 0], weights=1 / v[:, 1] ** 2)
            z = (v[:, 0] - mu) / v[:, 1]
            red = 1.4826 * np.median(np.abs(z - np.median(z)))
        else:
            red = 1.0
        sig *= max(scale, red, 1.0)
        out.append({"r_star": float(r), "s": s, "sigma": sig, "snr": s / sig if sig > 0 else 0.0,
                    "s_up95": max(s, 0.0) + Z95 * sig, "red_noise_factor": float(red), "valid": True})
    return out


def coarse_offset(d, period, init, half, mask, exp_days, nsub):
    """Offset (days) of the folded transit from the archive ephemeris, by a template grid search over
    +-min(mask, 0.5 d).  Returns 0 unless it improves chi^2 by more than 25 and exceeds 30 minutes."""
    width = max(min(2 * half / 15, 15 / 1440), 2 / 1440)
    x, y, _ = fold_bin(d["tau"], d["flux"], width, 3 * mask, 1.0)
    u1, u2 = _ld(init.get("q1", 0.36), init.get("q2", 0.3))
    oot = np.abs(x) > mask
    sig = np.std(y[oot]) if oot.sum() > 5 else np.std(y)
    span = min(mask, 0.5)
    shifts = np.arange(-span, span + width / 2, width / 2)
    chi = [np.sum((M.transit_model(x - s, period, init["p"], init["a_r"], init["b"], u1, u2, exp_days=exp_days,
                                   nsub=nsub) - y) ** 2) / sig ** 2 for s in shifts]
    j = int(np.argmin(chi))
    c0 = chi[int(np.argmin(np.abs(shifts)))]
    return float(shifts[j]) if c0 - chi[j] > 25 and abs(shifts[j]) > 30 / 1440 else 0.0


def measure(t, f, e, pl, grid, exp_days, init, order=2, window_factor=3.0):
    """Full measurement (steps 2-5) on one light curve.  Returns dict or None.  order and window_factor
    (detrending polynomial and window half-width in units of the mask) are varied only by vetting."""
    period = pl["period"]
    v = 2 * np.pi * init["a_r"] / period
    half = pl["t14"] / 2 if pl.get("t14") else (1 + init["p"]) / v
    mask = 1.15 * (half + grid[-1] / v) + 0.02
    window = window_factor * mask
    nsub = 7 if exp_days > 0.01 else 1
    d = prepare(t, f, e, period, pl["t0"], mask, window, pl.get("others"), order)
    if d is None or len(np.unique(d["epoch"])) < 2:
        return None
    t0 = pl["t0"]
    off = coarse_offset(d, period, init, half, mask, exp_days, nsub)
    if off:                                   # archive ephemeris is off: recentre the windows
        t0 = pl["t0"] + off
        d = prepare(t, f, e, period, t0, mask, window, pl.get("others"), order)
        if d is None or len(np.unique(d["epoch"])) < 2:
            return None
    width = max(min(2 * half / 15, 15 / 1440), 2 / 1440)
    oot = np.abs(d["tau"]) > mask
    sigma_pt = 1.4826 * np.median(np.abs(d["flux"][oot] - np.median(d["flux"][oot])))
    x, y, err = fold_bin(d["tau"], d["flux"], width, window, sigma_pt)
    starts = [init] + [{**init, "b": bb} for bb in (0.1, 0.5, 0.8) if abs(bb - init["b"]) > 0.15]
    par, res = fit_best(x, y, err, period, starts, exp_days, nsub)
    timing = apply_timing(d, period, par, exp_days, nsub)
    if timing["mode"] != "fixed":
        x, y, err = fold_bin(d["tau"], d["flux"], width, window, sigma_pt)
        par, res = fit_best(x, y, err, period, [par, *starts], exp_days, nsub)
    scan = belt_scan(d, x, y, err, period, par, res, grid, exp_days, nsub, init)
    return {"planet_fit": {k: float(v) for k, v in par.items()}, "timing": timing, "scan": scan,
            "n_transits": int(len(np.unique(d["epoch"]))), "n_points": int(len(d["tau"])),
            "window_days": float(window), "mask_days": float(mask), "bin_days": float(width),
            "epoch_shift": {int(k): float(v) + (t0 - pl["t0"]) for k, v in d.get("shift", {}).items()},
            "t0_offset_days": float(t0 - pl["t0"])}


def inject(t, f, pl, m, r, s, exp_days):
    """Multiply a belt signal (no planet) into the raw light curve at the measured transit times
    (archive ephemeris + timing correction + fitted offset), so it lands where the planet is."""
    par, period = m["planet_fit"], pl["period"]
    n = np.round((t - pl["t0"]) / period)
    shift = m.get("epoch_shift", {})
    tau = t - pl["t0"] - n * period - np.array([shift.get(int(k), m.get("t0_offset_days", 0.0)) for k in n]) - par["dt"]
    near = np.abs(tau) < 3
    out = f.copy()
    nsub = 7 if exp_days > 0.01 else 1
    out[near] *= 1 + s * M.belt_column(tau[near], period, par["p"], par["a_r"], par["b"], par["u1"], par["u2"],
                                       r, exp_days=exp_days, nsub=nsub)
    return out


def analyse(t, f, e, pl, exp_days):
    """Steps 1-6.  pl: period, t0 (BJD), t14 (days), p, a_r, b, rp_m, mp_kg, rstar_m, mstar_kg, a_m."""
    grid = radius_grid(pl)
    if len(grid) == 0:
        return {"status": "no_room", "note": "half the Hill radius is less than 2.4 planet radii"}
    init = {"p": pl["p"], "a_r": pl["a_r"], "b": pl["b"]}
    m = measure(t, f, e, pl, grid, exp_days, init)
    if m is None:
        return {"status": "insufficient_data", "note": "fewer than 2 usable transits"}
    par = m["planet_fit"]
    v = 2 * np.pi * par["a_r"] / pl["period"]
    for row in m["scan"]:
        r_m = row["r_star"] * pl["rstar_m"]
        if not row["valid"]:
            continue
        row.update({"r_planet_radii": r_m / pl["rp_m"], "r_km": r_m / 1e3,
                    "p_rot_hours": float(M.rotation_period(pl["mp_kg"], r_m) / 3600),
                    "shoulder_hours": float(row["r_star"] / v * 24),
                    "S_up95_km2": row["s_up95"] * np.pi * (pl["rstar_m"] / 1e3) ** 2})
        row["n_sat_10m2_up95"] = row["S_up95_km2"] / 1e-5
    if not any(r["valid"] for r in m["scan"]):
        return {"status": "insufficient_data", "note": "belt template never overlaps the data"}
    # injection-recovery at the valid radius nearest the middle of the grid
    k = min((i for i, r in enumerate(m["scan"]) if r["valid"]), key=lambda i: abs(i - len(grid) // 2))
    s_inj = 5 * m["scan"][k]["sigma"]
    f_inj = inject(t, f, pl, m, grid[k], s_inj, exp_days)
    mi = measure(t, f_inj, e, pl, grid, exp_days, {k: par[k] for k in ("p", "a_r", "b", "q1", "q2")})
    inj = None
    if mi is not None and mi["scan"][k]["valid"]:
        rec = mi["scan"][k]
        got = rec["s"] - m["scan"][k]["s"]                   # relative to the same data without injection
        inj = {"r_star": float(grid[k]), "s_injected": float(s_inj), "s_recovered": got, "sigma": rec["sigma"],
               "recovered_fraction": got / s_inj if s_inj else None,
               "recovered_snr": got / rec["sigma"] if rec["sigma"] > 0 else 0.0}
    # limits count as reliable only if the injection test recovers the injected belt (50-150 %)
    reliable = bool(inj and inj["recovered_fraction"] is not None and 0.5 <= inj["recovered_fraction"] <= 1.5)
    valid = [r for r in m["scan"] if r["valid"]]
    best = max(valid, key=lambda r: r["snr"])
    flag = "shoulder_candidate" if best["snr"] >= FLAG_SNR else "none"
    if abs(par["dt"]) >= 0.049 or par["b"] >= 0.99:    # time offset or impact parameter on its bound
        flag, reliable = ("fit_at_bound" if flag != "none" else flag), False
    return {"status": "ok", "flag": flag, "max_snr": best["snr"], "max_snr_r_planet_radii": best["r_planet_radii"],
            "best_limit_km2": min(r["S_up95_km2"] for r in valid), "limits_reliable": reliable, **m,
            "injection": inj}
