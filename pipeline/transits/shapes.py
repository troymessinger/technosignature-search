"""Find dips in one light curve and describe their shapes (no network; pure numpy).

The search looks for dips that an ordinary planet or eclipsing binary would not make:

  * aperiodic deep dips (Boyajian's star, KIC 8462852: 0.5-22 % dips lasting days, no period)
  * periodic dips whose depth changes a lot from one event to the next (disintegrating planets,
    or a swarm being built)
  * periodic dips whose folded shape is asymmetric or not U/box-shaped (comet tails, or the
    non-spherical "artificial transiter" shapes of Arnold 2005, ApJ 627, 534)

Steps for one star:
  1. bin to ~30 min, split into segments at gaps > 0.5 d, divide each segment by a running median
     (window LONG_WINDOW days, so dips of up to ~1 day survive and longer dips are only partly removed;
     a second pass with a 10-day window catches multi-day dips)
  2. events = runs of >= 2 binned points below -THRESH robust sigma; each gets depth, duration, SNR,
     asymmetry and a "near a gap" flag
  3. group events that line up on one period; measure depth scatter, odd/even difference and the
     asymmetry of the folded profile
  4. label the star and give it an anomaly score (only for ranking; it is not a probability)
"""
from __future__ import annotations

from bisect import bisect_left, insort

import numpy as np

VERSION = 3               # bump when results change; older unit files are re-run
BIN_DAYS = 0.0208          # 30 min
GAP_DAYS = 0.5
SHORT_WINDOW = 1.0         # days; running-median window for transit-length dips
LONG_WINDOW = 10.0         # days; second pass for multi-day dips
THRESH = 4.0               # robust sigma per binned point
MIN_SNR = 8.0              # event SNR = depth_sum / (sigma * sqrt(n))
RAW_MIN = 0.5              # a dip must keep >= half its depth in raw (SAP) flux
MAX_EVENTS = 40            # stored per star


def _bin(t, f, width=BIN_DAYS):
    if len(t) < 2:
        return t, f
    dt = np.median(np.diff(t))
    if dt >= 0.8 * width:
        return t, f
    k = np.floor((t - t[0]) / width).astype(int)
    uk, inv, cnt = np.unique(k, return_inverse=True, return_counts=True)
    tb = np.bincount(inv, t) / cnt
    fb = np.bincount(inv, f) / cnt
    keep = cnt >= max(2, int(0.5 * width / dt))
    return tb[keep], fb[keep]


def segments(t, gap=GAP_DAYS):
    edges = np.where(np.diff(t) > gap)[0] + 1
    return np.split(np.arange(len(t)), edges)


def _running_median(t, f, window, mask=None):
    """Running median over +-window/2, ignoring masked points (e.g. dips found in a first pass)."""
    use = np.ones(len(t), bool) if mask is None else ~mask
    tu, fu = t[use], f[use]
    out = np.full_like(f, np.nan)
    if len(tu) < 3:
        return out
    lo = np.searchsorted(tu, t - window / 2)
    hi = np.searchsorted(tu, t + window / 2, side="right")
    win, vals, a, b = [], fu.tolist(), 0, 0      # the window's values, kept sorted as it slides
    for i, (l, h) in enumerate(zip(lo.tolist(), hi.tolist())):
        while b < h:
            insort(win, vals[b])
            b += 1
        while a < l:
            del win[bisect_left(win, vals[a])]
            a += 1
        n = h - l
        if n >= 3:
            out[i] = win[n // 2] if n % 2 else (win[n // 2 - 1] + win[n // 2]) / 2
    bad = ~np.isfinite(out)
    if bad.any() and (~bad).sum() >= 2:
        out[bad] = np.interp(t[bad], t[~bad], out[~bad])
    return out


def detrend(t, f, window, mask=None):
    """Relative flux residual (f / trend - 1), trend fitted separately in each segment."""
    r = np.full_like(f, np.nan)
    for s in segments(t):
        if len(s) < 5:
            continue
        r[s] = f[s] / _running_median(t[s], f[s], window, None if mask is None else mask[s]) - 1.0
    return r


def _event_mask(t, events, pad=0.5):
    m = np.zeros(len(t), bool)
    for e in events:
        a, b = e["t_start"], e["t_start"] + e["duration_d"]
        w = pad * e["duration_d"] + BIN_DAYS
        m |= (t > a - w) & (t < b + w)
    return m


def _two_pass(t, f, window, min_duration=0.0):
    """Detrend, find dips, mask them, detrend again so the trend does not eat the dips."""
    r = detrend(t, f, window)
    sigma = robust_sigma(r)
    ev = find_events(t, r, sigma)
    if ev:
        r = detrend(t, f, window, _event_mask(t, ev))
        sigma = robust_sigma(r)
        ev = find_events(t, r, sigma)
    return r, sigma, [e for e in ev if e["duration_d"] > min_duration]


def robust_sigma(x):
    x = x[np.isfinite(x)]
    if len(x) == 0:
        return np.nan
    return 1.4826 * np.median(np.abs(x - np.median(x)))


def find_events(t, r, sigma, thresh=THRESH, min_snr=MIN_SNR):
    """Runs of consecutive low points. Returns list of event dicts sorted by time."""
    low = np.isfinite(r) & (r < -thresh * sigma)
    seg_id = np.zeros(len(t), int)
    seg_bounds = []
    for j, s in enumerate(segments(t)):
        seg_id[s] = j
        seg_bounds.append((t[s[0]], t[s[-1]]))
    events, i, n = [], 0, len(t)
    while i < n:
        if not low[i]:
            i += 1
            continue
        j = i
        # extend while points are low or only a single non-low point interrupts, inside one segment
        while j + 1 < n and seg_id[j + 1] == seg_id[i] and (low[j + 1] or (j + 2 < n and low[j + 2]
                                                                           and seg_id[j + 2] == seg_id[i])):
            j += 1
        idx = np.arange(i, j + 1)
        # widen to where the residual returns to within 1 sigma, to measure ingress/egress
        a, b = i, j
        while a - 1 >= 0 and seg_id[a - 1] == seg_id[i] and r[a - 1] < -sigma:
            a -= 1
        while b + 1 < n and seg_id[b + 1] == seg_id[i] and r[b + 1] < -sigma:
            b += 1
        w = np.arange(a, b + 1)
        depth = float(-np.nanmin(r[idx]))
        snr = float(-np.nansum(r[idx]) / (sigma * np.sqrt(len(idx))))
        if len(idx) >= 2 and snr >= min_snr:
            tw, dw = t[w], np.clip(-r[w], 0, None)
            t_min = float(t[idx][np.nanargmin(r[idx])])
            dur = float(tw[-1] - tw[0]) + BIN_DAYS
            # asymmetry: deficit-weighted time centroid relative to the event's midpoint, in units of duration
            centroid = float(np.sum(tw * dw) / np.sum(dw)) if dw.sum() > 0 else t_min
            asym = (centroid - 0.5 * (tw[0] + tw[-1])) / dur
            s0, s1 = seg_bounds[seg_id[i]]
            near_gap = bool(tw[0] - s0 < 0.25 or s1 - tw[-1] < 0.25)
            events.append({"t_min": round(t_min, 4), "t_start": round(float(tw[0]), 4),
                           "duration_d": round(dur, 4), "depth": round(depth, 6), "snr": round(snr, 1),
                           "n_points": int(len(w)), "asymmetry": round(float(asym), 3), "near_gap": near_gap})
        i = j + 1
    return events


def _merge(short, long_):
    """Add long-window events that are not already covered by a short-window event."""
    out = list(short)
    for e in long_:
        if not any(abs(e["t_min"] - s["t_min"]) < max(0.5 * e["duration_d"], 0.3) for s in short):
            out.append(dict(e, long_window=True))
    return sorted(out, key=lambda e: e["t_min"])


def _covered_epochs(t_data, P, t0, dur, stop=np.inf):
    """Number of predicted transit epochs that fall on data (>= 2 binned points within the transit window).
    Counting ends early once it passes `stop`."""
    half = min(max(dur / 2, BIN_DAYS), P / 2)
    first, last = round((t_data[0] - t0) / P), round((t_data[-1] - t0) / P)
    total = 0
    for k in range(first, last + 1, 256):
        c = t0 + P * np.arange(k, min(k + 256, last + 1))
        total += int((t_data.searchsorted(c + half) - t_data.searchsorted(c - half, side="right") >= 2).sum())
        if total > stop:
            break
    return total


def _phase_neighbours(times, P, tol):
    """For each time, how many of the times lie within tol of it once folded on period P (itself included)."""
    if 2 * tol >= P:
        return np.full(len(times), len(times))
    ph = times % P
    s = np.sort(ph)
    s = np.concatenate([s - P, s, s + P])
    return s.searchsorted(ph + tol) - s.searchsorted(ph - tol, side="right")


def find_period(times, durations, t_data=None, max_harmonic=8, min_hit=0.6):
    """Find a period that places >= 3 events on one ephemeris. Returns (P, t0, member_mask) or None.

    With t_data, a period is accepted only if events occur at >= min_hit of the predicted epochs that
    fall on data, so that a few unrelated dips cannot be fitted by a short period by chance.
    """
    times = np.asarray(times, float)
    if len(times) < 3:
        return None
    dur = float(np.median(durations))
    tol = max(0.1, 0.5 * dur)
    best, n_best = None, 0
    if t_data is not None:
        # stretches of unbroken data: whatever t0 is, at least floor(length / P) predicted epochs fall on each one,
        # so periods far too short for the number of events are skipped without testing every t0
        unbroken = np.split(t_data, np.where(np.diff(t_data) >= 0.99 * min(max(dur / 2, BIN_DAYS), 0.1))[0] + 1)
        unbroken = np.array([u[-1] - u[0] for u in unbroken])
    diffs = np.unique(np.round(np.abs(np.subtract.outer(times, times))[np.triu_indices(len(times), 1)], 4))
    for d in diffs[diffs > 0.2][:200]:
        for k in range(1, max_harmonic + 1):
            P = d / k
            if P < 0.2:
                break
            counts = _phase_neighbours(times, P, tol)
            if t_data is not None and counts.max() < min_hit * np.floor(unbroken / P).sum():
                continue
            for i in np.where(counts >= max(3, n_best))[0]:
                m, t0 = int(counts[i]), times[i]
                if m < n_best or (best is not None and m == n_best and P <= best[0]):
                    continue
                if t_data is not None and m < min_hit * _covered_epochs(t_data, P, t0, dur, stop=m / min_hit):
                    continue
                ph = (times - t0) / P
                best, n_best = (float(P), float(t0), np.abs(ph - np.round(ph)) * P < tol), m
    if best is None:
        return None
    # refine the ephemeris with a straight-line fit to event mid-times
    P, t0, member = best
    return P, t0, member


def refine_ephemeris(events, P, t0):
    mids = np.array([e["t_start"] + 0.5 * (e["duration_d"] - BIN_DAYS) for e in events])
    n = np.round((mids - t0) / P)
    if len(np.unique(n)) >= 2:
        P, t0 = np.polyfit(n, mids, 1)
    else:
        t0 = float(np.median(mids - n * P))
    return float(P), float(t0)


def _asym_chi2(x, r, dur, sigma, nb=10):
    edges = np.linspace(0, 1.5 * dur, nb + 1)
    chi, diff = [], []
    for a, b in zip(edges[:-1], edges[1:]):
        L = r[(x > -b) & (x <= -a)]
        R = r[(x >= a) & (x < b)]
        if len(L) >= 2 and len(R) >= 2:
            err = sigma * np.sqrt(1 / len(L) + 1 / len(R))
            chi.append(((np.mean(L) - np.mean(R)) / err) ** 2)
            diff.append(abs(np.mean(L) - np.mean(R)))
    if len(chi) < 3:
        return None, None
    return float(np.mean(chi)), float(np.max(diff))


def folded_asymmetry(t, r, P, t0, dur, sigma, depth):
    """Asymmetry of the folded profile: left half vs mirrored right half.

    Returns (chi2 per bin, largest |left-right| difference as a fraction of the depth), after re-centering
    within +-1 bin so that a slightly wrong mid-time does not count as asymmetry.
    ~1 and ~0 for a symmetric transit (planet, EB); larger for a skewed one (comet tail, ring, odd structure).
    """
    best = (None, None)
    for dt in np.linspace(-BIN_DAYS, BIN_DAYS, 21):
        x = ((t - t0 - dt + 0.5 * P) % P) - 0.5 * P
        win = np.abs(x) < 1.5 * dur
        if win.sum() < 10:
            continue
        c, d = _asym_chi2(x[win], r[win], dur, sigma)
        if c is not None and (best[0] is None or c < best[0]):
            best = (c, d)
    if best[0] is None:
        return None, None
    return round(best[0], 2), round(best[1] / depth, 3)


def raw_depth_ratio(t, r_raw, e):
    """Depth of an event in the raw (SAP) residual relative to its PDCSAP depth."""
    w = (t >= e["t_start"]) & (t <= e["t_start"] + e["duration_d"])
    if w.sum() < 1 or not np.isfinite(r_raw[w]).any():
        return None
    return float(-np.nanmin(r_raw[w]) / e["depth"])


def analyse(t, f, exclude_times=(), exclude_tol=0.15, f_raw=None):
    """Analyse one normalised light curve. t in days, f relative flux (median ~1). Returns a dict.

    exclude_times: times of common-mode (instrumental) dips found across a whole unit; events there are dropped.
    f_raw: the same cadences in raw (SAP) flux. A dip must also be at least RAW_MIN of its depth in raw flux;
    dips that exist only after the pipeline's systematics correction are set aside as "pdc_only".
    """
    t, f = np.asarray(t, float), np.asarray(f, float)
    fr = np.asarray(f_raw, float) if f_raw is not None else np.ones_like(f)
    ok = np.isfinite(t) & np.isfinite(f) & np.isfinite(fr)
    t, f, fr = t[ok], f[ok], fr[ok]
    order = np.argsort(t)
    t, f, fr = t[order], f[order], fr[order]
    if f_raw is not None:
        _, fr = _bin(t, fr)
    t, f = _bin(t, f)
    out = {"n_points": int(len(t)), "baseline_d": round(float(t[-1] - t[0]), 2) if len(t) else 0.0}
    if len(t) < 100:
        out["label"] = "insufficient_data"
        return out
    r, sigma, ev_short = _two_pass(t, f, SHORT_WINDOW)
    r_long, sigma_long, ev_long = _two_pass(t, f, LONG_WINDOW, min_duration=0.5)
    out.update({"sigma_ppm": round(float(sigma * 1e6)), "rms_long_ppm": round(float(sigma_long * 1e6))})
    ev = _merge(ev_short, ev_long)
    if len(exclude_times):
        n0 = len(ev)
        ev = [e for e in ev if np.min(np.abs(np.asarray(exclude_times) - e["t_min"])) > exclude_tol]
        out["n_common_mode_events_removed"] = n0 - len(ev)
    if f_raw is not None and ev:
        r_raw = detrend(t, fr, SHORT_WINDOW, _event_mask(t, ev))
        for e in ev:
            q = raw_depth_ratio(t, r_raw, e)
            e["raw_depth_ratio"] = None if q is None else round(q, 2)
            e["pdc_only"] = q is not None and q < RAW_MIN
        out["n_events_pdc_only"] = sum(e["pdc_only"] for e in ev)
    out["n_events"] = len(ev)
    clean = [e for e in ev if not e["near_gap"] and not e.get("pdc_only")]
    out["n_events_near_gap"] = sum(e["near_gap"] for e in ev)
    # stellar variability left after the 10-day detrend raises the bar for every test below
    sigma_eff = max(sigma, sigma_long)
    per = find_period([e["t_min"] for e in clean], [e["duration_d"] for e in clean], t) if len(clean) >= 3 else None
    periodic, aperiodic = [], clean
    if per:
        P, t0, member = per
        periodic = [e for e, m in zip(clean, member) if m]
        aperiodic = [e for e, m in zip(clean, member) if not m]
        P, t0 = refine_ephemeris(periodic, P, t0)
        # secondary eclipses and other periodic families: peel off up to two more periodic groups
        out["n_other_periodic_groups"] = 0
        for _ in range(2):
            more = find_period([e["t_min"] for e in aperiodic], [e["duration_d"] for e in aperiodic], t) \
                if len(aperiodic) >= 3 else None
            if not more:
                break
            aperiodic = [e for e, m in zip(aperiodic, more[2]) if not m]
            out["n_other_periodic_groups"] += 1
        depths = np.array([e["depth"] for e in periodic])
        dur = float(np.median([e["duration_d"] for e in periodic]))
        n = np.round((np.array([e["t_min"] for e in periodic]) - t0) / P).astype(int)
        odd, even = depths[n % 2 == 1], depths[n % 2 == 0]
        expected = sigma_eff / np.sqrt(max(dur / BIN_DAYS, 1))  # depth error of one event from white noise
        out["periodic"] = {
            "period_d": round(P, 5), "t0": round(t0, 4), "n_events": len(periodic),
            "duration_d": round(dur, 4), "depth_median": round(float(np.median(depths)), 6),
            "depth_cv": round(float(np.std(depths) / np.mean(depths)), 3),
            "depth_scatter_over_noise": round(float(np.std(depths) / max(sigma_eff, expected)), 2),
            "odd_even_ratio": round(float(np.mean(odd) / np.mean(even)), 3) if len(odd) and len(even) else None,
            }
        out["periodic"]["folded_asymmetry_chi2"], out["periodic"]["folded_asymmetry_frac"] = \
            folded_asymmetry(t, r, P, t0, dur, sigma_eff, float(np.median(depths)))
    deep_ap = [e for e in aperiodic if e["depth"] > max(0.005, 10 * sigma_eff)]
    long_ap = [e for e in aperiodic if e["duration_d"] > 0.5]
    out["n_aperiodic"] = len(aperiodic)
    out["aperiodic_max_depth"] = round(max((e["depth"] for e in aperiodic), default=0.0), 6)
    flags, score = [], 0.0
    if per:
        p = out["periodic"]
        if p["odd_even_ratio"] and (p["odd_even_ratio"] > 1.5 or p["odd_even_ratio"] < 0.67):
            flags.append("odd_even_mismatch_eb_like")
        if p["depth_scatter_over_noise"] > 3 and p["depth_cv"] > 0.25:
            flags.append("periodic_variable_depth")
            score += min(p["depth_cv"], 3.0)
        if p["folded_asymmetry_chi2"] and p["folded_asymmetry_chi2"] > 4 and p["folded_asymmetry_frac"] > 0.1:
            flags.append("periodic_asymmetric")
            score += min(np.log10(p["folded_asymmetry_chi2"]), 3.0)
    if len(deep_ap) >= 2:
        flags.append("aperiodic_deep_dips")
        score += 1.0 + np.log10(1 + len(deep_ap)) + min(out["aperiodic_max_depth"] / 0.01, 3.0)
    elif len(deep_ap) == 1:
        flags.append("single_deep_dip")
        score += 0.5
    if long_ap and deep_ap:
        flags.append("multi_day_dips")
        score += 0.5
    if sigma_long > 5 * sigma:
        flags.append("strong_stellar_variability")  # dips are harder to trust on a very variable star
        score *= 0.5
    if out["n_events_near_gap"] > len(clean):
        flags.append("mostly_near_gaps")
        score *= 0.5
    if not ev:
        label = "quiet"
    elif not flags:
        label = "periodic_regular" if per and not aperiodic else "few_dips"
    else:
        label = flags[0]
    out.update({"label": label, "flags": flags, "anomaly_score": round(float(score), 3),
                "events": ev[:MAX_EVENTS]})
    return out


def common_mode_times(results, frac=0.03, min_stars=4, tol=0.1):
    """Times where many stars of one unit dip together: spacecraft systematics, not stars."""
    times = np.sort(np.concatenate([[e["t_min"] for e in r.get("events", [])] for r in results] or [[]]))
    if len(times) == 0:
        return []
    need = max(min_stars, int(frac * len(results)))
    bad, i = [], 0
    while i < len(times):
        j = np.searchsorted(times, times[i] + tol, side="right")
        if j - i >= need:
            bad.append(round(float(np.median(times[i:j])), 3))
            i = j
        else:
            i += 1
    return bad
