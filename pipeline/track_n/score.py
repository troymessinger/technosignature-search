"""Compare every star with its spectral twins and flag excess absorption at odd-element lines.

Twins (peers) are the K stars nearest in (Gaia BP-RP, absolute G, Fe I index, log CCF width), each
feature scaled by its robust spread over the sample.  For each line:

    z = (depth - median(peer depths)) / sqrt(MAD-sigma(peer depths)^2 + photon sigma^2)

A line "hits" when z >= Z_LINE and the side windows (+-0.3 A) do not show comparable excess (a broad
blend, a bad continuum, or a wrong radial velocity would).  An element passes when >= MIN_LINES of its
lines hit and the mean z of its lines is >= Z_ELEMENT.  The same z test at ~40 fixed control wavelengths
measures how often the star looks odd at random places; a star odd everywhere (chemically peculiar,
double-lined binary, wrong twins) cannot make a candidate.
"""
from __future__ import annotations

import math

import numpy as np

from pipeline.track_n import lines as L
from pipeline.track_n import measure as M

K_PEERS = 30
Z_LINE = 4.0
Z_ELEMENT = 4.0
MIN_LINES = 2
SIDE_FRACTION = 0.5     # side-window z above this fraction of the centre z voids a hit
CONTROL_ODD_Z = 4.0
CONTROL_ODD_MAX = 0.10  # more than 10% of control wavelengths odd -> "odd_everywhere"
SPARSE_DIST = 1.5       # K-th peer further than this (scaled units) -> "sparse_peers"
HOT_BP_RP = 0.35        # bluer: A/B stars, where Ap/Am/HgMn peculiarity is common
AGB_ABS_G, AGB_BP_RP = 0.0, 1.5   # brighter and redder: luminous cool giants, where Tc is natural
LOW_SNR = 80


def robust_sigma(x):
    x = np.asarray(x, float)
    x = x[np.isfinite(x)]
    if len(x) < 5:
        return float("nan")
    return float(1.4826 * np.median(np.abs(x - np.median(x))))


def features(stars):
    """Feature matrix (n x 4) with NaN for missing values."""
    X = np.full((len(stars), 4), np.nan)
    for i, s in enumerate(stars):
        g = s.get("gaia") or {}
        X[i, 0] = g.get("bp_rp") if g.get("bp_rp") is not None else np.nan
        X[i, 1] = g.get("abs_g") if g.get("abs_g") is not None else np.nan
        X[i, 2] = s.get("fe_index") if s.get("fe_index") is not None else np.nan
        w = s.get("ccf_fwhm_kms")
        X[i, 3] = math.log10(w) if w and w > 0 and math.isfinite(w) else np.nan
    return X


def feature_scale(X):
    scale = np.array([robust_sigma(X[:, j]) for j in range(X.shape[1])])
    scale[~np.isfinite(scale) | (scale == 0)] = 1.0
    return scale


def peers(X, i, k=K_PEERS, scale=None):
    """Indices of the k nearest stars to star i over the features it has, and the k-th distance."""
    scale = feature_scale(X) if scale is None else scale
    have = np.isfinite(X[i])
    if not have.any():
        return np.array([], int), float("inf")
    D = (X[:, have] - X[i, have]) / scale[have]
    ok = np.all(np.isfinite(D), axis=1)
    ok[i] = False
    idx = np.where(ok)[0]
    if not len(idx):
        return idx, float("inf")
    d = np.sqrt((D[idx] ** 2).sum(1) / have.sum())
    order = np.argsort(d)[:k]
    return idx[order], float(d[order[-1]])


def z_line(stars, i, peer_idx, key, field="lines", pos=0):
    def get(s):
        v = (s.get(field) or {}).get(key)
        if v is None:
            return np.nan
        return v if isinstance(v, (int, float)) else (v[pos] if v[pos] is not None else np.nan)
    me = (stars[i].get(field) or {}).get(key)
    if me is None:
        return None
    d = get(stars[i])
    p = np.array([get(stars[j]) for j in peer_idx], float)
    p = p[np.isfinite(p)]
    if len(p) < 10 or not math.isfinite(d):
        return None
    s_peer = robust_sigma(p)
    s_phot = me[1] if not isinstance(me, (int, float)) else 0.0
    tot = math.sqrt(s_peer ** 2 + s_phot ** 2)
    if tot <= 0:
        return None
    return (d - float(np.median(p))) / tot, tot


def score_star(stars, X, i, scale=None):
    s = stars[i]
    pid, kdist = peers(X, i, scale=scale)
    out = {"n_peers": int(len(pid)), "peer_dist": round(kdist, 3) if math.isfinite(kdist) else None,
           "lines": {}, "elements": {}, "flags": []}
    if len(pid) < 10:
        out["flags"].append("no_peers")
        return out
    for el, w in L.all_lines():
        k = L.key(el, w)
        zc = z_line(stars, i, pid, k, pos=0)
        if zc is None:
            continue
        zl = z_line(stars, i, pid, k, pos=2)
        zr = z_line(stars, i, pid, k, pos=3)
        side = max(zl[0] if zl else 0.0, zr[0] if zr else 0.0)
        hit = zc[0] >= Z_LINE and side < SIDE_FRACTION * zc[0]
        half = M.half_window(w, s.get("ccf_fwhm_kms") or float("nan"))
        ew_lim = M.ew_limit_mA(5 * zc[1], w, s.get("ccf_fwhm_kms") or float("nan"), half)
        out["lines"][k] = {"z": round(zc[0], 2), "z_side": round(side, 2), "hit": bool(hit),
                           "ew5_mA": round(ew_lim, 1)}
    for el in list(L.TARGET) + list(L.TRACER):
        ls = [v for k, v in out["lines"].items() if k.startswith(el) and k[len(el)].isdigit()]
        if not ls:
            continue
        zs = [v["z"] for v in ls]
        n_hit = sum(v["hit"] for v in ls)
        out["elements"][el] = {"n_lines": len(ls), "n_hit": n_hit, "z_mean": round(float(np.mean(zs)), 2),
                               "z_max": round(float(np.max(zs)), 2),
                               "pass": bool(n_hit >= MIN_LINES and np.mean(zs) >= Z_ELEMENT),
                               "ew5_mA_best": round(min(v["ew5_mA"] for v in ls), 1)}
    zc_list = []
    for w in M.CONTROL:
        z = z_line(stars, i, pid, f"{w:.2f}", field="control")
        if z is not None:
            zc_list.append(z[0])
    frac = float(np.mean(np.array(zc_list) >= CONTROL_ODD_Z)) if zc_list else float("nan")
    out["control_odd_fraction"] = round(frac, 3) if math.isfinite(frac) else None
    g = s.get("gaia") or {}
    f = out["flags"]
    if not g:
        f.append("no_gaia")
    if math.isfinite(frac) and frac > CONTROL_ODD_MAX:
        f.append("odd_everywhere")
    if kdist > SPARSE_DIST:
        f.append("sparse_peers")
    if g.get("bp_rp") is not None and g["bp_rp"] < HOT_BP_RP:
        f.append("hot_star")
    if g.get("abs_g") is not None and g.get("bp_rp") is not None and g["abs_g"] < AGB_ABS_G and g["bp_rp"] > AGB_BP_RP:
        f.append("luminous_cool_giant")
    if s.get("rv_source"):
        f.append("rv_from_" + s["rv_source"])  # our CCF was > 5 km/s off; windows placed at the reference RV
    elif s.get("drs_rv_kms") is None and not g.get("gaia_rv"):
        f.append("rv_unchecked")  # no HARPS DRS or Gaia velocity to confirm the rest frame
    out["injection"] = injection_recovery(stars, i, pid, out)
    if s.get("snr", 0) < LOW_SNR:
        f.append("low_snr")
    if out["elements"].get("Eu", {}).get("pass"):
        f.append("r_process_enhanced")
    if out["elements"].get("Ba", {}).get("pass"):
        f.append("s_process_enhanced")
    return out


def _z_from(value, peer_vals, phot):
    p = np.asarray(peer_vals, float)
    p = p[np.isfinite(p)]
    if len(p) < 10 or value is None or not math.isfinite(value):
        return None
    tot = math.sqrt(robust_sigma(p) ** 2 + phot ** 2)
    return (value - float(np.median(p))) / tot if tot > 0 else None


def injection_recovery(stars, i, pid, out):
    """For each target element and injected strength: would the element test pass if a line of that
    equivalent width were in every listed line of this spectrum?  Peers stay un-injected."""
    from pipeline.track_n.measure import INJECT_EW_MA
    s = stars[i]
    inj = s.get("injected") or {}
    res = {}
    for el, ws in L.TARGET.items():
        rec = []
        for j, ew in enumerate(INJECT_EW_MA):
            zs, hits = [], 0
            for w in ws:
                k = L.key(el, w)
                row = inj.get(k)
                me = (s.get("lines") or {}).get(k)
                if not row or row[j] is None or me is None:
                    continue
                d, dl, dr = row[j]
                peer = lambda pos: [((stars[q].get("lines") or {}).get(k) or [np.nan] * 4)[pos] for q in pid]  # noqa: E731
                zc = _z_from(d, peer(0), me[1])
                if zc is None:
                    continue
                side = max(_z_from(dl, peer(2), me[1]) or 0.0, _z_from(dr, peer(3), me[1]) or 0.0)
                zs.append(zc)
                hits += zc >= Z_LINE and side < SIDE_FRACTION * zc
            rec.append(bool(zs) and hits >= MIN_LINES and float(np.mean(zs)) >= Z_ELEMENT)
        res[el] = rec
    return res


# Which flags block which element from being a candidate (natural explanation or unreliable test).
BLOCK_ALL = {"no_peers", "odd_everywhere", "sparse_peers", "no_gaia"}
BLOCK = {"Tc": BLOCK_ALL | {"luminous_cool_giant", "s_star", "carbon_star"},
         "Pm": BLOCK_ALL | {"hot_star", "cp_star"},
         "Th": BLOCK_ALL | {"r_process_enhanced", "hot_star", "cp_star"},
         "U": BLOCK_ALL | {"r_process_enhanced", "hot_star", "cp_star"}}


def tier(sc):
    passed = [el for el in L.CANDIDATE_ELEMENTS if sc["elements"].get(el, {}).get("pass")]
    if not passed:
        return "none", []
    clean = [el for el in passed if not (set(sc["flags"]) & BLOCK[el])]
    return ("candidate" if clean else "natural_or_unreliable"), passed


def dedupe(stars):
    """One record per Gaia source (pointing offsets can split a star into two targets), highest S/N kept,
    so a star is never its own twin."""
    best = {}
    for s in stars:
        sid = (s.get("gaia") or {}).get("source_id")
        if sid is None:
            best[("dp", s["dp_id"])] = s
        elif sid not in best or s["snr"] > best[sid]["snr"]:
            best[sid] = s
    return list(best.values())


def score_all(stars):
    stars = dedupe([s for s in stars if "error" not in s and s.get("lines")])
    X = features(stars)
    scale = feature_scale(X)
    out = []
    for i in range(len(stars)):
        sc = score_star(stars, X, i, scale)
        out.append((stars[i], sc))
    return out
