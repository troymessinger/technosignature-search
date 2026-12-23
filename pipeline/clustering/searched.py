"""Save the list of stars Track A actually searched, one compact file per finished unit.

The unit results keep only counts and candidates, but a clustering test has to compare the candidates with every
star that could have become one.  This re-runs the unit's own Gaia query and quality cuts, recomputes the excess
significances with the unit pipeline, checks the star count and candidate list against results/units/<unit>.json,
and writes results/clustering/searched/<unit>.npz (about 20 bytes per star).

  python -m pipeline.clustering.searched --shard 0 --shards 6     # every finished unit without an up-to-date file
"""
from __future__ import annotations

import argparse
import json
import pathlib
import time

import numpy as np

ROOT = pathlib.Path(__file__).resolve().parents[2]
UNITS = ROOT / "results" / "units"
OUT = ROOT / "results" / "clustering" / "searched"
# name -> (dtype, scale): stored value = round(value * scale); the integer minimum marks a missing value
PACK = {"dist_pc": ("i2", 100), "bp_rp": ("i2", 100), "g": ("i2", 100), "w3": ("i2", 100),
        "chi_W3": ("i2", 10), "chi_W4": ("i2", 10), "pmra": ("i2", 5), "pmdec": ("i2", 5)}


def pack(v, dtype: str, scale: float) -> np.ndarray:
    v = np.asarray(v, float)
    lim = np.iinfo(dtype)
    q = np.clip(np.round(np.where(np.isfinite(v), v, 0) * scale), lim.min + 1, lim.max)
    return np.where(np.isfinite(v), q, lim.min).astype(dtype)


def unpack(q: np.ndarray, scale: float) -> np.ndarray:
    return np.where(q == np.iinfo(q.dtype).min, np.nan, q / scale)


def fetch(unit: str):
    from pipeline.track_a import analysis, query
    extra = "g.pmra, g.pmdec, g.ruwe,"
    old = query.ADQL
    query.ADQL = old.replace("g.ruwe,", extra, 1)
    try:
        df = query.fetch_unit(int(unit.split("-")[1]))
    finally:
        query.ADQL = old
    clean, _ = analysis.quality_cuts(df)
    return analysis.photosphere(clean) if len(clean) else clean


def compare(ps, res: dict) -> dict:
    """How well the re-fetched stars reproduce the committed unit result."""
    hit = ps[(ps["chi_W3"].fillna(0) >= 5) | (ps["chi_W4"].fillna(0) >= 5)]
    a, b = set(hit["source_id"].astype("int64")), {int(c["source_id"]) for c in res.get("candidates", [])}
    return {"n_stars": len(ps), "n_stars_unit": res["counts"]["snr_gt5_w3_or_w4"], "candidates_unit": len(b),
            "candidates_only_here": len(a - b), "candidates_only_unit": len(b - a)}


def save(unit: str, ps, version: str):
    ps = ps.sort_values("source_id")
    cols = {"dist_pc": 1000.0 / ps["parallax"], "bp_rp": ps["bp_rp"], "g": ps["phot_g_mean_mag"], "w3": ps["w3mpro"],
            "chi_W3": ps["chi_W3"], "chi_W4": ps["chi_W4"], "pmra": ps["pmra"], "pmdec": ps["pmdec"]}
    sid = ps["source_id"].to_numpy("int64")
    OUT.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(OUT / f"{unit}.npz", version=version, d_source_id=np.diff(sid, prepend=0),
                        **{k: pack(v, *PACK[k]) for k, v in cols.items()})


def load(unit: str) -> dict:
    with np.load(OUT / f"{unit}.npz") as z:
        d = {k: unpack(z[k], PACK[k][1]) for k in PACK}
        d["source_id"] = np.cumsum(z["d_source_id"])
        return d


def todo() -> list[str]:
    out = []
    for p in sorted(UNITS.glob("A-*.json")):
        v = json.loads(p.read_text())["provenance"]["pipeline_version"]
        f = OUT / f"{p.stem}.npz"
        if f.exists():
            with np.load(f) as z:
                if str(z["version"]) == v:
                    continue
        out.append(p.stem)
    return out


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--shard", type=int, default=0)
    ap.add_argument("--shards", type=int, default=1)
    ap.add_argument("--hours", type=float, default=5.0, help="start no new unit after this long")
    a = ap.parse_args(argv)
    t0 = time.time()
    mine = todo()[a.shard::a.shards]
    print(f"{len(mine)} units to fetch", flush=True)
    for u in mine:
        if time.time() - t0 > a.hours * 3600:
            print("time limit reached; the rest is left for the next run")
            break
        res = json.loads((UNITS / f"{u}.json").read_text())
        try:
            ps = fetch(u)
        except Exception as e:  # noqa: BLE001 - archive outage: leave the unit for the next run
            print(f"::warning::{u} failed: {str(e)[:200]}", flush=True)
            continue
        cmp = compare(ps, res)
        ok = cmp["n_stars"] == cmp["n_stars_unit"] and not cmp["candidates_only_here"] and not cmp["candidates_only_unit"]
        print(f"{'' if ok else '::warning::'}{u} {json.dumps(cmp)} {time.time() - t0:.0f}s", flush=True)
        if abs(cmp["n_stars"] - cmp["n_stars_unit"]) > 0.02 * max(cmp["n_stars_unit"], 1):
            continue  # not the sample the unit searched
        save(u, ps, res["provenance"]["pipeline_version"])


if __name__ == "__main__":
    main()
