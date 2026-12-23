"""Cross-match, step 1: one row of scores for every star the nearby-star searches tested in a sky unit.

The committed unit files keep only the flagged stars.  To say how many overlaps chance would give we also need
the stars that were tested and found normal, and how close each came to being flagged.  This re-runs the same
queries and the same analysis code as Track A (infrared excess, too faint for its colour) and Track C (Gaia DR4
dips), and writes a compact table per unit.  Nothing here goes into results/units.

  python -m pipeline.cross.scores A-0123 A-0124 --out scores/
"""
from __future__ import annotations

import argparse
import json
import pathlib
import time

import numpy as np
import pandas as pd

from pipeline.track_a import analysis, optical, query
from pipeline.track_c import dippers

ROOT = pathlib.Path(__file__).resolve().parents[2]
DR4_ADQL = dippers.ADQL.replace("g.bp_rp,", "g.bp_rp, g.pmra, g.pmdec,", 1)
EPOCH_DR3, EPOCH_DR4 = 2016.0, 2017.5


def match_dr4(a: pd.DataFrame, c: pd.DataFrame, radius_arcsec: float = 0.7) -> pd.Series:
    """DR3 source_id for each DR4 row (0 = none): the same id where it still exists, else position and brightness.

    A few per cent of ids changed between the releases, so unmatched DR4 rows are moved back to the DR3 epoch
    with their proper motion and paired with the nearest unmatched DR3 star.
    """
    ids = set(a["source_id"])
    out = pd.Series([i if i in ids else 0 for i in c["source_id"]], index=c.index, dtype="int64")
    left = c[out == 0]
    free = a[~a["source_id"].isin(set(out))]
    if left.empty or free.empty:
        return out
    dt = EPOCH_DR4 - EPOCH_DR3
    dec = left["dec"] - left["pmdec"].fillna(0) * dt / 3.6e6
    ra = left["ra"] - left["pmra"].fillna(0) * dt / 3.6e6 / np.cos(np.radians(dec))
    fra, fdec = free["ra"].to_numpy(), free["dec"].to_numpy()
    fg, fid = free["phot_g_mean_mag"].to_numpy(), free["source_id"].to_numpy()
    for i, r, d, g in zip(left.index, ra, dec, left["phot_g_mean_mag"]):
        near = np.abs(fdec - d) < radius_arcsec / 3600
        if not near.any():
            continue
        dra = (fra[near] - r + 180) % 360 - 180
        sep = np.hypot(dra * np.cos(np.radians(d)), fdec[near] - d) * 3600
        k = int(np.argmin(sep))
        if sep[k] < radius_arcsec and abs(fg[near][k] - g) < 0.5:
            out.loc[i] = int(fid[near][k])
    return out


def score(a: pd.DataFrame, c: pd.DataFrame, unit: str) -> pd.DataFrame:
    """Merge Track A and Track C inputs of one unit into one scored row per star."""
    a = a.drop_duplicates("source_id")
    opt = optical.deficit(a)[["source_id", "dM", "dM_sig"]]
    clean, _ = analysis.quality_cuts(a)
    out = a[["source_id", "ra", "dec", "parallax", "ruwe", "phot_g_mean_mag", "bp_rp", "ks_m"]].merge(
        opt, on="source_id", how="left")
    if len(clean) >= 20:
        ps = analysis.photosphere(clean)[["source_id", "chi_W2", "chi_W3", "chi_W4"]].assign(ir_tested=True)
        out = out.merge(ps, on="source_id", how="left")
    for col in ("chi_W2", "chi_W3", "chi_W4"):
        out[col] = out.get(col, np.nan)
    out["ir_tested"] = out["ir_tested"].eq(True) if "ir_tested" in out else False
    d = pd.DataFrame({"source_id": match_dr4(a, c), "source_id_dr4": c["source_id"].astype("Int64"), "dr4_ra": c["ra"],
                      "dr4_dec": c["dec"], "dr4_plx": c["parallax"], "dr4_g": c["phot_g_mean_mag"],
                      "dr4_bp_rp": c["bp_rp"], "n_epochs": c["num_selected_g_fov"], "skew": c["skewness_mag_g_fov"],
                      "range": c["trimmed_range_mag_g_fov"], "scatter": c["std_dev_over_rms_err_mag_g_fov"],
                      "dip_flags": [";".join(dippers.flags(r)) for r in c.to_dict("records")]})
    hit = d[d["source_id"] != 0].drop_duplicates("source_id")
    out = out.merge(hit.drop(columns=["dr4_ra", "dr4_dec", "dr4_plx", "dr4_g", "dr4_bp_rp"]), on="source_id", how="left")
    # DR4-only stars (no DR3 row with WISE and 2MASS photometry) were tested for dips but for nothing else.
    only = d[d["source_id"] == 0].rename(columns={"dr4_ra": "ra", "dr4_dec": "dec", "dr4_plx": "parallax",
                                                  "dr4_g": "phot_g_mean_mag", "dr4_bp_rp": "bp_rp"})
    if len(only):
        out = pd.concat([out, only.assign(ir_tested=False)], ignore_index=True)
    out["source_id_dr4"] = out["source_id_dr4"].astype("Int64")
    out["dip_tested"] = out["skew"].notna()
    out["unit_id"] = unit
    return out


def compare(t: pd.DataFrame, unit: str) -> dict:
    """How well the re-run reproduces the committed flags of this unit."""
    res = {"unit_id": unit, "stars": int(len(t)), "ir_tested": int(t["ir_tested"].sum()),
           "dip_tested": int(t["dip_tested"].sum())}
    p = ROOT / "results" / "units" / f"{unit}.json"
    if p.exists():
        u = json.loads(p.read_text())
        old = {c["source_id"] for c in u.get("candidates", [])}
        new = set(t.loc[t["ir_tested"] & (t[["chi_W3", "chi_W4"]].max(axis=1) >= 5), "source_id"])
        res.update(ir_committed=len(old), ir_rerun=len(new), ir_same=len(old & new),
                   ir_tested_committed=(u.get("limits") or {}).get("n_stars"))
    p = ROOT / "results" / "dippers" / f"{unit}.json"
    if p.exists():
        u = json.loads(p.read_text())
        old = {c["source_id_dr4"] for c in u["dippers"]}
        sel = (t["skew"] > dippers.SKEW_MIN) & (t["range"] > dippers.RANGE_MIN) & (t["scatter"] > dippers.SIG_MIN)
        new = set(t.loc[sel, "source_id_dr4"].astype("int64"))
        res.update(dip_committed=len(old), dip_rerun=len(new), dip_same=len(old & new), dip_tested_committed=u["n_stars"])
    return res


def fetch_dr4(pixel: int) -> pd.DataFrame:
    keep, dippers.ADQL = dippers.ADQL, DR4_ADQL
    try:
        return dippers.fetch(pixel)
    finally:
        dippers.ADQL = keep


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("units", nargs="*")
    ap.add_argument("--shard", type=int)
    ap.add_argument("--of", type=int, default=1)
    ap.add_argument("--out", default="scores")
    ap.add_argument("--max-seconds", type=float, default=18000)
    a = ap.parse_args(argv)
    units = a.units or sorted(p.stem for p in (ROOT / "results" / "units").glob("A-*.json"))
    if a.shard is not None:
        units = units[a.shard::a.of]
    out = pathlib.Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    for u in units:
        if time.time() - t0 > a.max_seconds:
            print("::warning::out of time")
            break
        try:
            pixel = int(u.split("-")[1])
            t = score(query.fetch_unit(pixel), fetch_dr4(pixel), u)
        except Exception as e:  # one bad unit must not lose the shard
            print(f"::warning::{u} failed: {e}")
            continue
        t.round({"ra": 6, "dec": 6, "parallax": 3, "ruwe": 3, "phot_g_mean_mag": 3, "bp_rp": 4, "ks_m": 3, "dM": 4,
                 "dM_sig": 4, "chi_W2": 3, "chi_W3": 3, "chi_W4": 3, "skew": 3, "range": 4, "scatter": 2}).to_csv(
            out / f"{u}.csv.gz", index=False)
        c = compare(t, u)
        (out / f"{u}.json").write_text(json.dumps(c))
        print(f"{time.time() - t0:6.0f}s {c}", flush=True)


if __name__ == "__main__":
    main()
