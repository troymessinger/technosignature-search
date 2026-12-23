"""Maps and catalogues of things that can fake clustering: young stars and clusters, dust, and crowding.

Written to results/clustering/context.npz:
  young_<catalogue>     Gaia DR3 ids of known cluster members and young stars within about 350 pc
  gaia_counts           Gaia sources per HEALPix level-6 (nested) pixel, from a 0.5 % random sample
  a0                    total Galactic extinction A0 per level-6 pixel (Gaia DR3 map)

Catalogues: Hunt & Reffert 2023 (J/A+A/673/A114) cluster members; Kerr et al. 2021 (J/ApJ/917/23, SPYGLASS) young
stars within 333 pc; Zari et al. 2018 (J/A+A/620/A172) pre-main-sequence stars within 500 pc (Gaia DR2 ids, mapped
through gaiadr3.dr2_neighbourhood).  A catalogue that cannot be fetched is reported and left out, never assumed empty.
"""
from __future__ import annotations

import io
import json
import pathlib
import time

import numpy as np
import pandas as pd
import requests

from pipeline.track_a import query

ROOT = pathlib.Path(__file__).resolve().parents[2]
OUT = ROOT / "results" / "clustering"
MIRRORS = ["https://vizier.cfa.harvard.edu", "https://vizier.china-vo.org", "https://vizier.cds.unistra.fr"]
NPIX6 = 12 * 4**6


def gaia(q: str) -> pd.DataFrame:
    last = ""
    for attempt in range(4):
        try:
            r = requests.post(query.TAP_SYNC, data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q,
                                                    "MAXREC": 3000000}, timeout=1200)
            if r.ok and not r.text.lstrip().startswith("<"):
                return pd.read_csv(io.StringIO(r.text))
            last = r.text[-400:]
        except requests.RequestException as e:
            last = str(e)
        time.sleep(30 * (attempt + 1))
    raise RuntimeError(f"Gaia query failed: {last}")


def vizier(source: str, **cons) -> pd.DataFrame:
    from pipeline.track_v.fetch import parse_tsv
    errs = []
    for attempt in range(3):
        for m in MIRRORS:
            try:
                r = requests.get(f"{m}/viz-bin/asu-tsv", timeout=1200, headers={"User-Agent": "technosignature-search"},
                                 params={"-source": source, "-out.all": "", "-out.max": "unlimited", **cons})
                r.raise_for_status()
                if r.text.lstrip().startswith("<"):
                    raise RuntimeError("HTML page instead of a table")
                df = parse_tsv(r.text)
                if not len(df):
                    raise RuntimeError(f"no rows: {r.text[:300]}")
                print(f"{source}: {len(df)} rows from {m}; columns {list(df.columns)}", flush=True)
                return df
            except Exception as e:  # noqa: BLE001 - try the next mirror
                errs.append(f"{m}: {str(e)[:300]}")
        time.sleep(30)
    raise RuntimeError(f"{source}: {errs[-3:]}")


def _ids(df: pd.DataFrame, names: tuple[str, ...]) -> np.ndarray:
    col = next(c for c in names if c in df.columns)
    return pd.to_numeric(df[col].astype(str).str.extract(r"(\d{6,})")[0]).dropna().astype("int64").unique()


def dr2_to_dr3(ids: np.ndarray) -> np.ndarray:
    out = []
    for i in range(0, len(ids), 2000):
        q = ("SELECT dr3_source_id FROM gaiadr3.dr2_neighbourhood WHERE angular_distance < 500 AND "
             f"dr2_source_id IN ({','.join(map(str, ids[i:i + 2000]))})")
        out.append(gaia(q)["dr3_source_id"].to_numpy("int64"))
    return np.unique(np.concatenate(out))


def hunt():
    df = vizier("J/A+A/673/A114/members", Plx=">2.8", Prob=">=0.5")
    return _ids(df, ("GaiaDR3", "Source"))


def kerr():
    df = vizier("J/ApJ/917/23/table1")
    ids = _ids(df, ("GaiaDR3", "GaiaEDR3", "GaiaDR2", "Gaia", "Source"))
    return ids if "GaiaDR3" in df.columns or "GaiaEDR3" in df.columns else dr2_to_dr3(ids)


def zari():
    df = vizier("J/A+A/620/A172/pms")
    plx = pd.to_numeric(df.get("plx", df.get("Plx")), errors="coerce")
    return dr2_to_dr3(_ids(df[plx > 2.8], ("Source", "GaiaDR2")))


def counts_map():
    n = np.zeros(NPIX6, "i4")
    cut = int(0.005 * 1_811_709_771)
    df = gaia(f"SELECT source_id/{2**47} AS p, COUNT(*) AS n FROM gaiadr3.gaia_source WHERE random_index < {cut} "
              f"GROUP BY p")
    n[df["p"].to_numpy(int)] = df["n"]
    return n


def a0_map():
    df = gaia("SELECT healpix_id AS p, a0 FROM gaiadr3.total_galactic_extinction_map WHERE healpix_level = 6")
    a = np.full(NPIX6, np.nan, "f4")
    a[df["p"].to_numpy(int)] = df["a0"]
    return a


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    f = OUT / "context.npz"
    d = dict(np.load(f)) if f.exists() else {}
    status = {}
    for name, fn in (("gaia_counts", counts_map), ("a0", a0_map), ("young_hunt2023", hunt),
                     ("young_kerr2021", kerr), ("young_zari2018", zari)):
        if name in d:
            status[name] = "kept from an earlier run"
            continue
        try:
            d[name] = fn()
            status[name] = f"{len(d[name])} values"
        except Exception as e:  # noqa: BLE001 - report and go on with the others
            status[name] = f"FAILED: {str(e)[:500]}"
        print(name, status[name], flush=True)
    np.savez_compressed(f, **d)
    (OUT / "context.json").write_text(json.dumps(status, indent=1) + "\n")


if __name__ == "__main__":
    main()
