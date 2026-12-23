"""Cross-match, step 2: stars that are odd in more than one search, against the number chance would give.

Three searches share one parent sample (Gaia stars within 300 pc), so their overlaps can be counted exactly:
  IR    mid-infrared excess: larger of chi_W3 and chi_W4
  FAINT too faint for its colour: dM_sig, for 0 < dM < 3 mag
  DIP   Gaia DR4 brightness skewed towards dips; stars Gaia calls eclipsing binaries are left out

For each pair only stars tested in both count.  Oddness depends on colour, brightness and place (dusty young
regions, crowded plane), so the chance number is summed over cells of alike stars, n_a * n_b / n per cell:
  matched_type  cells of colour x G magnitude, whole sky
  matched_place cells of sky unit x colour x G magnitude, which also absorbs star-forming regions
The rank uses the product of tail fractions p_a * p_b inside the matched_type cell.  Shuffling one of the two
scores among the stars of each cell, many times, gives the number of stars that reach the same product or a
smaller one when the two searches are unrelated ("expected_by_chance").

The other searches cover few stars or other stars.  They are joined on Gaia source_id, and where they meet the
parent sample the expected overlap uses the same matched_type cells.

  python -m pipeline.cross.combine --scores scores/ [--no-vet]
"""
from __future__ import annotations

import argparse
import datetime as dt
import glob
import itertools
import json
import pathlib

import numpy as np
import pandas as pd

from pipeline.track_c import dippers

ROOT = pathlib.Path(__file__).resolve().parents[2]
R = ROOT / "results"
OUT = R / "cross"
PAIRS = [("IR", "FAINT"), ("IR", "DIP"), ("FAINT", "DIP")]
N_SHUFFLES = 200
LEVELS = ("strong", "weak")  # strong = the search's own threshold; weak = below it, includes strong


def add_channels(t: pd.DataFrame) -> pd.DataFrame:
    t = t.copy()
    ir = t[["chi_W3", "chi_W4"]].max(axis=1)
    eb = t["dip_flags"].fillna("").str.contains("eclipsing")
    t["T_IR"] = t["ir_tested"] & ir.notna()
    t["S_IR"] = ir
    t["T_FAINT"] = t["dM_sig"].notna() & (t["dM"] < 3.0)
    t["S_FAINT"] = t["dM_sig"]
    t["T_DIP"] = t["dip_tested"] & ~eb
    real = (t["range"] > 0.03) & (t["scatter"] > dippers.SIG_MIN)
    t["S_DIP"] = t["skew"].where(real, np.minimum(t["skew"], 0.0))
    t["strong_IR"] = t["T_IR"] & (ir >= 5)
    t["weak_IR"] = t["T_IR"] & (ir >= 3)
    t["strong_FAINT"] = t["T_FAINT"] & (t["dM"] > 0.75) & (t["dM_sig"] > 4)
    t["weak_FAINT"] = t["T_FAINT"] & (t["dM"] > 0.5) & (t["dM_sig"] > 3)
    t["strong_DIP"] = t["T_DIP"] & (t["skew"] > dippers.SKEW_MIN) & (t["range"] > dippers.RANGE_MIN) & (
        t["scatter"] > dippers.SIG_MIN)
    t["weak_DIP"] = t["T_DIP"] & (t["skew"] > 0.7) & real
    return t


def _qbin(x: pd.Series, n: int) -> np.ndarray:
    return np.minimum((x.rank(method="first", pct=True).to_numpy() * n).astype(int), n - 1)


def cells(d: pd.DataFrame, place: bool) -> pd.Series:
    """Cell label per star: colour quantiles, then G quantiles inside each colour bin (inside each unit if place)."""
    nc, ng = (3, 3) if place else (20, 10)
    base = d["unit_id"].astype(str) if place else pd.Series("sky", index=d.index)
    c = base + "|" + d.groupby(base)["bp_rp"].transform(lambda x: _qbin(x, nc)).astype(int).astype(str)
    return c + "|" + d.groupby(c)["phot_g_mean_mag"].transform(lambda x: _qbin(x, ng)).astype(int).astype(str)


def expected(cell: pd.Series, a: pd.Series, b: pd.Series) -> tuple[float, float]:
    """Mean and standard deviation of |A and B| if the two flags were independent inside each cell."""
    g = pd.DataFrame({"c": cell, "a": a.astype(int), "b": b.astype(int)}).groupby("c").agg(
        n=("a", "size"), a=("a", "sum"), b=("b", "sum"))
    mean = g.a * g.b / g.n
    var = np.where(g.n > 1, mean * (g.n - g.a) / g.n * (g.n - g.b) / np.maximum(g.n - 1, 1), 0)
    return float(mean.sum()), float(np.sqrt(np.sum(var)))


def tail_p(cell: pd.Series, s: pd.Series) -> pd.Series:
    """Fraction of the stars in the same cell that score at least this high (ties count, never 0)."""
    return s.groupby(cell).rank(method="max", ascending=False) / s.groupby(cell).transform("size")


def shuffled_counts(cell: pd.Series, pa: np.ndarray, pb: np.ndarray, q: np.ndarray) -> np.ndarray:
    """Mean number of stars with p_a * p_b <= q after shuffling p_b inside each cell."""
    rng = np.random.default_rng(20261223)
    code = pd.factorize(cell)[0]
    order = np.argsort(code, kind="stable")
    base, a, out = code[order], pa[order], np.zeros(len(q))
    for _ in range(N_SHUFFLES):
        b = pb[order][np.argsort(base + rng.random(len(base)), kind="stable")]
        out += np.searchsorted(np.sort(a * b), q * (1 + 1e-9), side="right")
    return out / N_SHUFFLES


def pair_table(t: pd.DataFrame, a: str, b: str) -> tuple[dict, pd.DataFrame]:
    d = t[t[f"T_{a}"] & t[f"T_{b}"] & t["bp_rp"].notna() & t["phot_g_mean_mag"].notna()].copy()
    ct, cp = cells(d, False), cells(d, True)
    res = {"pair": f"{a}+{b}", "tested_in_both": int(len(d)), "levels": {}}
    for la, lb in itertools.product(LEVELS, LEVELS):
        x, y = d[f"{la}_{a}"], d[f"{lb}_{b}"]
        e1, s1 = expected(ct, x, y)
        e2, s2 = expected(cp, x, y)
        n = max(len(d), 1)
        res["levels"][f"{la}_{a}+{lb}_{b}"] = {
            "n_a": int(x.sum()), "n_b": int(y.sum()), "observed": int((x & y).sum()),
            "expected_unmatched": round(float(x.sum()) * float(y.sum()) / n, 2),
            "expected_matched_type": round(e1, 2), "sd_matched_type": round(s1, 2),
            "expected_matched_place": round(e2, 2), "sd_matched_place": round(s2, 2)}
    pa, pb = (tail_p(ct, d[f"S_{k}"].fillna(-99)).to_numpy() for k in (a, b))
    d["expected_by_chance"] = shuffled_counts(ct, pa, pb, pa * pb)
    d["pair"] = f"{a}+{b}"
    both = d[f"weak_{a}"] & d[f"weak_{b}"]
    # observed number of stars at each expected_by_chance; equal numbers mean chance explains them
    res["observed_at_expected"] = {str(k): int((d["expected_by_chance"] <= k).sum()) for k in (0.1, 0.3, 1, 3, 10, 30, 100)}
    return res, d[both | (d["expected_by_chance"] <= 1)]


def triple(t: pd.DataFrame) -> dict:
    d = t[t["T_IR"] & t["T_FAINT"] & t["T_DIP"] & t["bp_rp"].notna()]
    c = cells(d, False)
    out = {"tested_in_all_three": int(len(d))}
    for lv in LEVELS:
        g = pd.DataFrame({"c": c, **{k: d[f"{lv}_{k}"].astype(int) for k in ("IR", "FAINT", "DIP")}}).groupby("c").agg(
            n=("IR", "size"), a=("IR", "sum"), b=("FAINT", "sum"), d=("DIP", "sum"))
        m = d[f"{lv}_IR"] & d[f"{lv}_FAINT"] & d[f"{lv}_DIP"]
        out[lv] = {"observed": int(m.sum()), "expected_matched_type": round(float((g.a * g.b * g.d / g.n**2).sum()), 4),
                   "source_ids": [str(int(i)) for i in d.loc[m, "source_id"]]}
    return out


# ---------------------------------------------------------------- the small searches

def small_lists() -> dict[str, dict]:
    """Gaia DR3 ids flagged (and, where recorded, tested) by the searches that do not share the parent sample."""
    s = {"source_id": str, "gaia_id": str, "id": str, "gaia_edr3": str}
    out = {}
    n = pd.read_csv(R / "track_n" / "scores.csv", dtype=s)
    n = n[n["id"].str.fullmatch(r"\d+", na=False)]
    out["HARPS odd elements (passed, all odd everywhere)"] = {"flagged": n.loc[n["passed"].notna(), "id"], "tested": n["id"]}
    out["fast stars (possibly unbound or > 350 km/s)"] = {
        "flagged": pd.read_csv(R / "track_s" / "hvs.csv", dtype=s)["source_id"]}
    out["unexplained Hipparcos-Gaia pull"] = {
        "flagged": pd.read_csv(R / "track_s" / "pma_unexplained.csv", dtype=s)["gaia_edr3"].dropna()}
    lift = pd.read_csv(R / "track_l" / "candidates.csv", dtype=str)
    ids = pd.concat([lift[c] for c in ("source_id", "id1", "id2", "evolved_id", "ms_id") if c in lift]).dropna()
    out["star lifting (chemistry or age unlike siblings)"] = {"flagged": ids.str.replace(r"\.0$", "", regex=True).drop_duplicates()}
    w = pd.read_csv(R / "track_w" / "candidates.csv", dtype=s)
    out["white dwarf infrared excess (not rejected)"] = {"flagged": w.loc[w["tier"] != "rejected", "gaia_id"]}
    z = [f["gaia_id"] for p in glob.glob(str(R / "track_w" / "ztf" / "*.json")) for f in json.loads(pathlib.Path(p).read_text())["flagged"]]
    out["white dwarf ZTF dips"] = {"flagged": pd.Series(z, dtype=str)}
    return out


def small_overlaps(t: pd.DataFrame, lists: dict[str, dict]) -> list[dict]:
    d = t[t["source_id"] > 0].copy()
    d["sid"] = d["source_id"].astype(str)
    out = []
    for ch in ("IR", "FAINT", "DIP"):
        e = d[d[f"T_{ch}"] & d["bp_rp"].notna()]
        c = cells(e, False)
        for lv in LEVELS:
            rate = e[f"{lv}_{ch}"].groupby(c).transform("mean")
            for name, l in lists.items():
                for kind, ids in l.items():
                    m = e["sid"].isin(set(ids))
                    if m.any():
                        hit = m & e[f"{lv}_{ch}"]
                        out.append({"list": name, "subset": kind, "channel": ch, "level": lv, "in_both_samples": int(m.sum()),
                                    "observed": int(hit.sum()), "expected_matched_type": round(float(rate[m].sum()), 3),
                                    "source_ids": sorted(e.loc[hit, "sid"])[:60]})
    for (a, la), (b, lb) in itertools.combinations(lists.items(), 2):
        both = set(la["flagged"]) & set(lb["flagged"])
        if both:
            out.append({"list": a, "subset": "flagged", "channel": b, "level": "flagged", "in_both_samples": None,
                        "observed": len(both), "expected_matched_type": None, "source_ids": sorted(both)[:60]})
    return out


# ---------------------------------------------------------------- ordinary explanations

def explain(p: pd.DataFrame) -> dict[str, dict]:
    """Archive checks per star: the fixed Track A vetting rules, Gaia variability class, and SIMBAD type."""
    from pipeline.track_a import autovet
    from pipeline.track_w import fetch as wfetch
    done = autovet.load_checks()
    todo = p[(p["source_id"] > 0) & ~p["source_id"].isin([k for k, v in done.items() if v.get("status") != "pending"])]
    recs = {}
    batch = pd.DataFrame({"source_id": todo["source_id"], "ra": todo["ra"], "dec": todo["dec"], "unit": todo["unit_id"],
                          "kind": "candidate", "chi_W2": todo["chi_W2"]})
    for i in range(0, len(batch), 200):
        try:
            for r in autovet.run_batch(batch.iloc[i:i + 200].reset_index(drop=True)):
                recs[int(r["source_id"])] = r
        except Exception as e:
            print(f"::warning::vetting batch {i} failed: {e}")
    out, simbad_fail = {}, 0
    for r in p.to_dict("records"):
        sid = int(r["source_id"])
        v = recs.get(sid) or done.get(sid) or {}
        ev = v.get("evidence", {})
        me = [g for g in ev.get("gaia", []) if isinstance(g, dict) and int(g["source_id"]) == sid] \
            if isinstance(ev.get("gaia"), list) else []
        e = {"auto_vetting": v.get("status"), "auto_vetting_reasons": v.get("reasons") or v.get("failed"),
             "auto_vetting_missing": v.get("missing"), "gaia_vari_class": me[0].get("vari_class") if me else None}
        if simbad_fail < 5:
            try:
                s = wfetch.simbad_cone(r["ra"], r["dec"], 5.0)
                e["simbad"] = s if not isinstance(s, dict) else (s.get("rows") if "rows" in s else s)
                simbad_fail = simbad_fail + 1 if isinstance(s, dict) and s.get("error") else 0
            except Exception as x:
                simbad_fail += 1
                e["simbad"] = f"unavailable: {str(x)[:100]}"
        out[str(sid) if sid else f"dr4:{r['source_id_dr4']}"] = e
    return out


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--scores", default="scores")
    ap.add_argument("--no-vet", action="store_true")
    a = ap.parse_args(argv)
    files = sorted(pathlib.Path(a.scores).rglob("A-*.csv.gz"))
    t = add_channels(pd.concat([pd.read_csv(f, low_memory=False) for f in files], ignore_index=True))
    t["source_id"] = t["source_id"].astype("int64")
    checks = pd.DataFrame([json.loads(f.read_text()) for f in sorted(pathlib.Path(a.scores).rglob("A-*.json"))])
    OUT.mkdir(parents=True, exist_ok=True)
    res = {"date": dt.datetime.now(dt.timezone.utc).isoformat(timespec="seconds"), "units": len(files), "stars": int(len(t)),
           "rerun_vs_committed": {k: int(checks[k].sum()) for k in checks.columns if k != "unit_id"},
           "tested": {k: int(t[f"T_{k}"].sum()) for k in ("IR", "FAINT", "DIP")}, "pairs": [], "triple": triple(t)}
    rows = []
    for x, y in PAIRS:
        s, d = pair_table(t, x, y)
        res["pairs"].append(s)
        rows.append(d)
        print(json.dumps(s), flush=True)
    res["other_searches"] = small_overlaps(t, small_lists())
    p = pd.concat(rows, ignore_index=True)
    cols = ["pair", "expected_by_chance", "source_id", "source_id_dr4", "unit_id", "ra", "dec", "parallax", "ruwe",
            "phot_g_mean_mag", "bp_rp", "ks_m", "chi_W2", "chi_W3", "chi_W4", "dM", "dM_sig", "skew", "range", "scatter",
            "n_epochs", "dip_flags"] + [f"{lv}_{c}" for c in ("IR", "FAINT", "DIP") for lv in LEVELS]
    p = p[cols].sort_values("expected_by_chance")
    p["expected_by_chance"] = p["expected_by_chance"].map(lambda v: float(f"{v:.3g}"))
    p.to_csv(OUT / "pairs.csv", index=False)
    (OUT / "summary.json").write_text(json.dumps(res, indent=1) + "\n")
    print(json.dumps(res["triple"]), len(p), "pair rows")
    if not a.no_vet:
        ex = explain(p.drop_duplicates("source_id").head(1500))
        (OUT / "checks.json").write_text(json.dumps(ex, indent=0, default=str) + "\n")


if __name__ == "__main__":
    main()
