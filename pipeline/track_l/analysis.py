"""Track L tests.  Pure functions on pandas tables so they can be tested offline.

Abundance tables use the columns of fetch.ABUND_COLS (source_id, teff, logg, feh, e_feh, ali, e_ali, ali_limit,
rv, ...).  Pair tables have id1, id2, plx1, plx2, gmag1, gmag2, bpmag1, bpmag2, rpmag1, rpmag2, bintype, r_chance.
"""
from __future__ import annotations

import numpy as np
import pandas as pd

# Fe/H in wide binaries: twins must be close in Teff and logg so that analysis systematics cancel.
FEH_TWIN_TEFF, FEH_TWIN_LOGG = 300.0, 0.3
FEH_DMIN, FEH_ZMIN = 0.20, 5.0
# Lithium depends steeply on Teff (and rotation), so Li twins must be closer.
LI_TWIN_TEFF, LI_DMIN, LI_ZMIN = 150.0, 1.0, 4.0
LI_SYS = 0.10  # dex added in quadrature to Li errors
# Clusters
CL_MIN_N, CL_FEH_DMIN, CL_FEH_ZMIN, CL_FEH_FLOOR = 8, 0.25, 5.0, 0.03
CL_FEH_WINDOW, CL_FEH_LOGG, CL_FEH_MIN_SIB = 400.0, 0.5, 5
CL_LI_WINDOW, CL_LI_MIN_SIB = 150.0, 4
# Inverted-evolution pairs (Gaia photometry only)
PLX_MIN = 2.0          # mas: within 500 pc, so extinction is small
EVOLVED_DH = 1.0       # mag above the main-sequence ridge: more than any unresolved binary (0.75)
EVOLVED_COLOUR = (0.55, 1.30)
EVOLVED_MG = (1.5, 4.5)  # subgiant region; giants excluded
MS_DH = (-0.6, 0.8)
INVERT_DMAG, INVERT_DCOL = 0.5, 0.10


def robust_sigma(x) -> float:
    x = np.asarray(x, float)
    x = x[np.isfinite(x)]
    if len(x) < 3:
        return float("nan")
    return float(1.4826 * np.median(np.abs(x - np.median(x))))


def join_pairs(pairs: pd.DataFrame, ab: pd.DataFrame) -> pd.DataFrame:
    a = ab.drop_duplicates("source_id")
    a1 = a.add_suffix("_1").rename(columns={"source_id_1": "id1"})
    a2 = a.add_suffix("_2").rename(columns={"source_id_2": "id2"})
    return pairs.merge(a1, on="id1").merge(a2, on="id2")


def _q(x, qs=(50, 95, 99)):
    x = np.asarray(x, float)
    x = x[np.isfinite(x)]
    return {f"p{q}": round(float(np.percentile(x, q)), 4) for q in qs} if len(x) else {}


def pair_feh(pp: pd.DataFrame, survey: str):
    """Wide-binary [Fe/H] differences.  Errors are rescaled so that twins have unit robust scatter in
    z = d / s (this absorbs both under-estimated errors and real small-scale differences), then pairs
    with |z| >= FEH_ZMIN and |d| >= FEH_DMIN are flagged."""
    pp = pp[pp["feh_1"].notna() & pp["feh_2"].notna()].copy()
    if not len(pp):
        return {"n_pairs": 0}, []
    pp["d"] = pp["feh_1"] - pp["feh_2"]
    s = np.sqrt(pp["e_feh_1"].fillna(0.05) ** 2 + pp["e_feh_2"].fillna(0.05) ** 2).clip(lower=0.01)
    twin = ((pp["teff_1"] - pp["teff_2"]).abs() < FEH_TWIN_TEFF) & ((pp["logg_1"] - pp["logg_2"]).abs() < FEH_TWIN_LOGG)
    k = robust_sigma((pp["d"] / s)[twin])
    k = max(k, 1.0) if np.isfinite(k) else 1.0
    pp["z"] = pp["d"] / (s * k)
    flag = twin & (pp["z"].abs() >= FEH_ZMIN) & (pp["d"].abs() >= FEH_DMIN)
    stats = {"n_pairs": int(len(pp)), "n_twins": int(twin.sum()), "error_scale": round(k, 3),
             "robust_sigma_dfeh_twins": round(robust_sigma(pp["d"][twin]), 4),
             "abs_dfeh_twins": _q(pp["d"][twin].abs()), "n_flagged": int(flag.sum())}
    rows = [_pair_row(r, survey, "binary_feh", r["d"], r["z"]) for _, r in pp[flag].iterrows()]
    return stats, rows


def pair_li(pp: pd.DataFrame, survey: str):
    """Wide-binary lithium twins (|dTeff| < LI_TWIN_TEFF).  With one upper limit, d is the detection minus the
    limit (a lower bound on the difference)."""
    pp = pp[pp["ali_1"].notna() & pp["ali_2"].notna()].copy()
    pp = pp[~(pp["ali_limit_1"].astype(bool) & pp["ali_limit_2"].astype(bool))]
    twin = (pp["teff_1"] - pp["teff_2"]).abs() < LI_TWIN_TEFF
    pp = pp[twin].copy()
    if not len(pp):
        return {"n_twins": 0}, []
    # orient so that star 1 has the higher A(Li)
    swap = pp["ali_1"] < pp["ali_2"]
    for c in [c[:-2] for c in pp.columns if c.endswith("_1")]:
        a, b = pp[c + "_1"].copy(), pp[c + "_2"].copy()
        pp.loc[swap, c + "_1"], pp.loc[swap, c + "_2"] = b[swap], a[swap]
    pp.loc[swap, ["id1", "id2"]] = pp.loc[swap, ["id2", "id1"]].values
    pp["d"] = pp["ali_1"] - pp["ali_2"]
    hi_is_limit = pp["ali_limit_1"].astype(bool)
    e1 = pp["e_ali_1"].fillna(0.1)
    e2 = np.where(pp["ali_limit_2"].astype(bool), 0.0, pp["e_ali_2"].fillna(0.1))
    pp["z"] = pp["d"] / np.sqrt(e1 ** 2 + e2 ** 2 + 2 * LI_SYS ** 2)
    det = ~pp["ali_limit_1"].astype(bool) & ~pp["ali_limit_2"].astype(bool)
    flag = ~hi_is_limit & (pp["d"] >= LI_DMIN) & (pp["z"] >= LI_ZMIN)
    stats = {"n_twins": int(len(pp)), "n_both_detected": int(det.sum()),
             "robust_sigma_dli_both_detected": round(robust_sigma((pp["d"] * np.where(swap, -1, 1))[det]), 4),
             "abs_dli_both_detected": _q(pp["d"][det]), "n_flagged": int(flag.sum())}
    rows = [_pair_row(r, survey, "binary_li", r["d"], r["z"], li=True) for _, r in pp[flag].iterrows()]
    return stats, rows


def _f(x, nd=3):
    try:
        x = float(x)
    except (TypeError, ValueError):
        return None
    return round(x, nd) if np.isfinite(x) else None


def _pair_row(r, survey, test, d, z, li=False):
    row = {"test": test, "survey": survey, "id1": str(r["id1"]), "id2": str(r["id2"]), "delta": _f(d), "z": _f(z, 2),
           "sep_au": _f(r.get("sep_au"), 0), "r_chance": _f(r.get("r_chance"), 4), "bintype": r.get("bintype")}
    for i in ("1", "2"):
        for c in ("teff", "logg", "feh", "rv", "vsini"):
            row[f"{c}_{i}"] = _f(r.get(f"{c}_{i}"))
        if li:
            row[f"ali_{i}"] = _f(r.get(f"ali_{i}"))
            row[f"ali_limit_{i}"] = bool(r.get(f"ali_limit_{i}"))
    return row


def cluster_feh(mem: pd.DataFrame, ab: pd.DataFrame, survey: str):
    """[Fe/H] against siblings of similar Teff and logg in the same open cluster, so that the Teff-dependent
    systematics of each survey (cool dwarfs come out metal-poor in GALAH and APOGEE) cancel."""
    m = mem.merge(ab, on="source_id")
    m = m[m["feh"].notna() & m["teff"].notna() & m["logg"].notna()]
    rows, n_cl, n_tested, sig = [], 0, 0, []
    for cl, g in m.groupby("cluster"):
        if len(g) < CL_MIN_N:
            continue
        n_cl += 1
        rv_med = float(np.nanmedian(g["rv"])) if g["rv"].notna().sum() >= 3 else np.nan
        for _, r in g.iterrows():
            sib = g[(g["source_id"] != r["source_id"]) & ((g["teff"] - r["teff"]).abs() < CL_FEH_WINDOW)
                    & ((g["logg"] - r["logg"]).abs() < CL_FEH_LOGG)]
            if len(sib) < CL_FEH_MIN_SIB:
                continue
            n_tested += 1
            med = float(np.median(sib["feh"]))
            s = max(robust_sigma(sib["feh"]), CL_FEH_FLOOR)
            sig.append(s)
            d = float(r["feh"] - med)
            z = d / np.sqrt(s ** 2 + float(np.nan_to_num(r["e_feh"], nan=0.05)) ** 2)
            if abs(z) >= CL_FEH_ZMIN and abs(d) >= CL_FEH_DMIN:
                rows.append({"test": "cluster_feh", "survey": survey, "cluster": cl, "source_id": str(r["source_id"]),
                             "n_cluster": int(len(g)), "n_siblings": int(len(sib)), "sibling_median": _f(med),
                             "sibling_sigma": _f(s), "value": _f(r["feh"]), "delta": _f(d), "z": _f(z, 2),
                             "prob": _f(r["prob"]), "teff": _f(r["teff"]), "logg": _f(r["logg"]), "rv": _f(r["rv"]),
                             "rv_offset": _f(r["rv"] - rv_med, 2), "vsini": _f(r["vsini"])})
    return {"n_clusters": n_cl, "n_stars_tested": n_tested, "median_sibling_sigma": _f(np.median(sig)) if sig else None,
            "n_flagged": len(rows)}, rows


MIMIC_RULES = "rv_mismatch |rv_offset| > 5 km/s; ruwe > 1.4; gaia_binary non_single_star > 0; cool_star Teff < 4000 K; " \
              "fast_rotator vsini > 20 km/s"


def mimics(r: dict) -> list[str]:
    """Known non-technological explanations visible in the row itself (see docs/track_l.md)."""
    out = []
    if r.get("rv_offset") is not None and abs(r["rv_offset"]) > 5:
        out.append("rv_mismatch")
    for f in ("source_id", "id1", "id2", "evolved_id", "ms_id"):
        g = r.get(f"gaia_{f}") or {}
        if (g.get("ruwe") or 0) > 1.4 and "ruwe" not in out:
            out.append("ruwe")
        if (g.get("non_single_star") or 0) > 0 and "gaia_binary" not in out:
            out.append("gaia_binary")
    teffs = [r.get(k) for k in ("teff", "teff_1", "teff_2") if r.get(k) is not None]
    if teffs and min(teffs) < 4000:
        out.append("cool_star")
    vs = [r.get(k) for k in ("vsini", "vsini_1", "vsini_2") if r.get(k) is not None]
    if vs and max(vs) > 20:
        out.append("fast_rotator")
    return out


def cluster_li(mem: pd.DataFrame, ab: pd.DataFrame, survey: str):
    """Lithium against siblings of the same Teff (+-CL_LI_WINDOW) in the same cluster."""
    m = mem.merge(ab, on="source_id")
    m = m[m["ali"].notna() & m["teff"].notna()]
    rows, n_cl, n_tested = [], 0, 0
    for cl, g in m.groupby("cluster"):
        det = g[~g["ali_limit"].astype(bool)]
        if len(det) < CL_LI_MIN_SIB + 1:
            continue
        n_cl += 1
        rv_med = float(np.nanmedian(g["rv"])) if g["rv"].notna().sum() >= 3 else np.nan
        for _, r in g.iterrows():
            sib = det[(det["source_id"] != r["source_id"]) & ((det["teff"] - r["teff"]).abs() < CL_LI_WINDOW)]
            if len(sib) < CL_LI_MIN_SIB:
                continue
            n_tested += 1
            med = float(np.median(sib["ali"]))
            s = robust_sigma(sib["ali"])
            d = float(r["ali"] - med)
            lim = bool(r["ali_limit"])
            if lim and d > 0:
                continue  # an upper limit above the siblings says nothing
            z = d / np.sqrt(s ** 2 + (0 if lim else float(np.nan_to_num(r["e_ali"], nan=0.1))) ** 2 + LI_SYS ** 2)
            if abs(d) >= LI_DMIN and abs(z) >= LI_ZMIN:
                rows.append({"test": "cluster_li", "survey": survey, "cluster": cl, "source_id": str(r["source_id"]),
                             "n_siblings": int(len(sib)), "sibling_median": _f(med), "sibling_sigma": _f(s),
                             "value": _f(r["ali"]), "upper_limit": lim, "delta": _f(d), "z": _f(z, 2),
                             "prob": _f(r["prob"]), "teff": _f(r["teff"]), "logg": _f(r["logg"]), "rv": _f(r["rv"]),
                             "rv_offset": _f(r["rv"] - rv_med, 2), "vsini": _f(r["vsini"])})
    return {"n_clusters": n_cl, "n_stars_tested": n_tested, "n_flagged": len(rows)}, rows


def ms_ridge(colour, mg, lo=0.2, hi=3.2, step=0.1):
    """Empirical main-sequence ridge M_G(BP-RP): running median, refined once to within 1 mag of itself
    (the main sequence dominates any sample of nearby pairs)."""
    colour, mg = np.asarray(colour, float), np.asarray(mg, float)
    edges = np.arange(lo, hi + step / 2, step)
    mids = (edges[:-1] + edges[1:]) / 2
    ridge = np.full(len(mids), np.nan)
    for it in range(2):
        for i in range(len(mids)):
            sel = (colour >= edges[i]) & (colour < edges[i + 1]) & np.isfinite(mg)
            if it:
                ref = np.interp(colour, mids[np.isfinite(ridge)], ridge[np.isfinite(ridge)])
                sel &= np.abs(mg - ref) < 1.0
            if sel.sum() >= 20:
                ridge[i] = np.median(mg[sel])
    ok = np.isfinite(ridge)
    return mids[ok], ridge[ok]


def inverted_pairs(pairs: pd.DataFrame):
    """Pairs where one star is a subgiant and its main-sequence companion is brighter and bluer, i.e. more
    massive than the turn-off.  Normally the more massive star evolves first; a mined (lifted) star loses mass
    but keeps its evolved core, which produces exactly this.  So do blue stragglers."""
    p = pairs[~pairs["bintype"].astype(str).str.contains("WD")].copy()
    p["plx"] = np.where(p["gmag1"] < p["gmag2"], p["plx1"], p["plx2"])  # the brighter star's (more precise) parallax
    p = p[p["plx"] > PLX_MIN]
    for i in ("1", "2"):
        p["c" + i] = p["bpmag" + i] - p["rpmag" + i]
        p["mg" + i] = p["gmag" + i] + 5 * np.log10(p["plx"] / 100)
    p = p[p[["c1", "c2", "mg1", "mg2"]].notna().all(axis=1)]
    rc, rm = ms_ridge(np.r_[p["c1"], p["c2"]], np.r_[p["mg1"], p["mg2"]])
    for i in ("1", "2"):
        p["dh" + i] = np.interp(p["c" + i], rc, rm, left=np.nan, right=np.nan) - p["mg" + i]
    rows, n_evolved_ms = [], 0

    def evolved(i):
        return ((p["dh" + i] > EVOLVED_DH) & p["c" + i].between(*EVOLVED_COLOUR) & p["mg" + i].between(*EVOLVED_MG))

    def ms(i):
        return p["dh" + i].between(*MS_DH)

    for e, d in (("1", "2"), ("2", "1")):
        base = evolved(e) & ms(d)
        n_evolved_ms += int(base.sum())
        inv = base & (p["mg" + d] < p["mg" + e] - INVERT_DMAG) & (p["c" + d] < p["c" + e] - INVERT_DCOL)
        for _, r in p[inv].iterrows():
            rows.append({"test": "inverted_evolution", "survey": "gaia_phot", "evolved_id": str(r["id" + e]),
                         "ms_id": str(r["id" + d]), "evolved_mg": _f(r["mg" + e]), "evolved_bp_rp": _f(r["c" + e]),
                         "evolved_height": _f(r["dh" + e]), "ms_mg": _f(r["mg" + d]), "ms_bp_rp": _f(r["c" + d]),
                         "ms_height": _f(r["dh" + d]), "delta": _f(r["mg" + e] - r["mg" + d]), "plx": _f(r["plx"]),
                         "sep_au": _f(r["sep_au"], 0), "r_chance": _f(r["r_chance"], 4)})
    stats = {"n_pairs_within_500pc": int(len(p)), "n_subgiant_plus_ms": n_evolved_ms, "n_flagged": len(rows),
             "flagged_fraction": _f(len(rows) / n_evolved_ms, 4) if n_evolved_ms else None,
             "ridge": {"bp_rp": [round(float(x), 2) for x in rc], "mg": [round(float(x), 3) for x in rm]}}
    return stats, rows
