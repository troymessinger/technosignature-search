"""Track N target list and units.

One spectrum per star: every public HARPS Phase 3 spectrum with S/N >= MIN_SNR, grouped into stars by
position (20" friends-of-friends on the pointing coordinates), keeping the highest-S/N spectrum.  Stars
are sorted by RA and cut into units of UNIT_SIZE: N-0000, N-0001, ...

  python -m pipeline.track_n.targets --build            # query ESO, write work_units/track_n_targets.csv
  python -m pipeline.track_n.targets --next 40 --shard 0 --of 4
  python -m pipeline.track_n.targets --find 174.406 -46.710   # unit holding a position
"""
from __future__ import annotations

import argparse
import functools
import pathlib

import numpy as np
import pandas as pd

ROOT = pathlib.Path(__file__).resolve().parents[2]
CSV = ROOT / "work_units" / "track_n_targets.csv"
DONE = ROOT / "results" / "track_n" / "units"
MIN_SNR = 50
UNIT_SIZE = 50
GROUP_ARCSEC = 20.0


def unitvec(ra, dec):
    ra, dec = np.radians(ra), np.radians(dec)
    return np.c_[np.cos(dec) * np.cos(ra), np.cos(dec) * np.sin(ra), np.sin(dec)]


def group(spec: pd.DataFrame) -> pd.DataFrame:
    """One row per star.  Spectra are first collapsed into ~3.6" cells (a planet-search star can have
    thousands of spectra, which would make all-pairs grouping quadratic), then cells within
    GROUP_ARCSEC are joined friends-of-friends."""
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import connected_components
    from scipy.spatial import cKDTree
    spec = spec.dropna(subset=["s_ra", "s_dec", "snr"]).reset_index(drop=True)
    cell = (spec.s_ra.round(3).astype(str) + "_" + spec.s_dec.round(3).astype(str)).values
    spec["cell"] = pd.factorize(cell)[0]
    cells = spec.groupby("cell")[["s_ra", "s_dec"]].mean()
    xyz = unitvec(cells.s_ra.values, cells.s_dec.values)
    pairs = cKDTree(xyz).query_pairs(np.radians(GROUP_ARCSEC / 3600), output_type="ndarray")
    n = len(cells)
    g = coo_matrix((np.ones(len(pairs)), (pairs[:, 0], pairs[:, 1])), shape=(n, n)) if len(pairs) else coo_matrix((n, n))
    _, lab = connected_components(g, directed=False)
    spec["grp"] = lab[spec.cell.values]
    best = spec.sort_values(["snr", "dp_id"], ascending=[False, True]).groupby("grp", sort=False)
    out = best.head(1).copy()
    out["n_spectra"] = best.size().reindex(out.grp).values
    out = out.sort_values("s_ra").reset_index(drop=True)
    out["unit_id"] = [f"N-{i // UNIT_SIZE:04d}" for i in range(len(out))]
    return out.rename(columns={"s_ra": "ra", "s_dec": "dec"})[
        ["unit_id", "target_name", "ra", "dec", "dp_id", "snr", "n_spectra", "t_min"]]


def build():
    from pipeline.track_n import fetch
    parts = []
    for ra0 in range(0, 360, 10):
        df = fetch.harps_spectra(ra0, ra0 + 10, MIN_SNR)
        print(f"RA {ra0}-{ra0 + 10}: {len(df)} spectra")
        parts.append(df)
    spec = pd.concat(parts, ignore_index=True)
    out = group(spec)
    CSV.parent.mkdir(parents=True, exist_ok=True)
    out.to_csv(CSV, index=False, float_format="%.6f")
    print(f"{len(spec)} spectra -> {len(out)} stars -> {out.unit_id.nunique()} units")


@functools.lru_cache(maxsize=1)
def table() -> pd.DataFrame:
    return pd.read_csv(CSV, dtype={"dp_id": str, "target_name": str, "unit_id": str})


def unit_rows(uid: str) -> pd.DataFrame:
    t = table()
    rows = t[t.unit_id == uid]
    if not len(rows):
        raise ValueError(f"unknown Track N unit {uid}")
    return rows


def find(ra: float, dec: float) -> str:
    t = table()
    d = np.degrees(np.arccos(np.clip(unitvec(t.ra.values, t.dec.values) @ unitvec([ra], [dec])[0], -1, 1))) * 3600
    i = int(np.argmin(d))
    return t.unit_id.iloc[i]


def todo(n: int, shard: int, of: int) -> list[str]:
    done = {p.stem for p in DONE.glob("N-*.json")}
    ids = [u for u in sorted(table().unit_id.unique()) if u not in done][:n]
    return ids[shard::of]


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--build", action="store_true")
    ap.add_argument("--next", type=int)
    ap.add_argument("--shard", type=int, default=0)
    ap.add_argument("--of", type=int, default=1)
    ap.add_argument("--find", nargs=2, type=float)
    a = ap.parse_args(argv)
    if a.build:
        build()
    elif a.find:
        print(find(*a.find))
    elif a.next is not None:
        print(" ".join(todo(a.next, a.shard, a.of)))


if __name__ == "__main__":
    main()
