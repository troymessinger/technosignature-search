"""Track N target list and units.

One spectrum per star: every public HARPS Phase 3 spectrum with S/N >= MIN_SNR, grouped into stars by
position (20" friends-of-friends on the pointing coordinates), keeping the highest-S/N spectrum.  Stars
are sorted by RA and cut into units of UNIT_SIZE: N-0000, N-0001, ...

  python -m pipeline.track_n.targets --build            # query ESO, write work_units/track_n_targets.csv
  python -m pipeline.track_n.targets --gaia             # IRSA Gaia DR3 cross-match -> track_n_gaia.csv
  python -m pipeline.track_n.targets --next 40 --shard 0 --of 4
  python -m pipeline.track_n.targets --find 174.406 -46.710   # unit holding a position
"""
from __future__ import annotations

import argparse
import functools
import pathlib
import re

import numpy as np
import pandas as pd

ROOT = pathlib.Path(__file__).resolve().parents[2]
CSV = ROOT / "work_units" / "track_n_targets.csv"
GAIA_CSV = ROOT / "work_units" / "track_n_gaia.csv"
GAIA_R_ARCSEC = 60.0  # HARPS pointing coordinates can be ~40" off (HD 101065); take the brightest
GAIA_ESA_TAP = "https://gea.esac.esa.int/tap-server/tap"
GAIA_G_MAX = 15.0     # HARPS needs bright stars; fainter Gaia sources near the pointing are not the target
GAIA_XMATCH = """
SELECT u.cntr, g.source_id, g.ra, g.dec, g.phot_g_mean_mag AS g, g.bp_rp, g.parallax AS plx,
       g.parallax_error AS plx_err, g.ruwe, g.radial_velocity AS gaia_rv, g.teff_gspphot AS teff, g.logg_gspphot AS logg, g.mh_gspphot AS feh
FROM gaia_dr3_source AS g, TAP_UPLOAD.t AS u
WHERE CONTAINS(POINT('ICRS', g.ra, g.dec), CIRCLE('ICRS', u.ra, u.dec, {r_deg:.6f})) = 1
  AND g.phot_g_mean_mag < {g_max}
"""
DONE = ROOT / "results" / "track_n" / "units"
MIN_SNR = 50
UNIT_SIZE = 50
GROUP_ARCSEC = 20.0


def unitvec(ra, dec):
    ra, dec = np.radians(ra), np.radians(dec)
    return np.c_[np.cos(dec) * np.cos(ra), np.cos(dec) * np.sin(ra), np.sin(dec)]


SOLAR_SYSTEM = {"SUN", "SUNLIGHT", "SOLAR", "MOON", "SKY", "TWILIGHT", "MERCURY", "VENUS", "MARS", "JUPITER",
                "SATURN", "URANUS", "NEPTUNE", "IO", "EUROPA", "GANYMEDE", "CALLISTO", "TITAN", "ENCELADUS",
                "RHEA", "DIONE", "TETHYS", "IAPETUS", "CERES", "VESTA", "PALLAS", "JUNO", "HEBE", "IRIS", "FLORA",
                "METIS", "HYGIEA", "PARTHENOPE", "EUNOMIA", "MELPOMENE", "MASSALIA", "LUTETIA", "PSYCHE", "ASTEROID"}


def solar_system(name) -> bool:
    """Sunlight reflected by solar-system bodies (HARPS observes the Sun via asteroids and its solar feed)."""
    n = re.sub(r"[^A-Z]", " ", str(name).upper()).split()
    return bool(n) and (n[0] in SOLAR_SYSTEM or n[-1] in SOLAR_SYSTEM)


def group(spec: pd.DataFrame) -> pd.DataFrame:
    """One row per star.  Spectra are first collapsed into ~3.6" cells (a planet-search star can have
    thousands of spectra, which would make all-pairs grouping quadratic), then cells within
    GROUP_ARCSEC are joined friends-of-friends."""
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import connected_components
    from scipy.spatial import cKDTree
    spec = spec.dropna(subset=["s_ra", "s_dec", "snr"])
    spec = spec[~spec.target_name.map(solar_system)].reset_index(drop=True)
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


def gaia_build(chunk: int = 4000):
    """Gaia DR3 for every target in one IRSA TAP upload per chunk (VizieR cones were unreliable)."""
    from pipeline.track_d import tap
    tb = table()
    parts = []
    for a in range(0, len(tb), chunk):
        up = tb.iloc[a:a + chunk][["ra", "dec"]].reset_index(drop=True)
        up.insert(0, "cntr", np.arange(a, a + len(up), dtype=np.int64))  # IRSA rejects unicode upload columns
        q = GAIA_XMATCH.format(r_deg=GAIA_R_ARCSEC / 3600, g_max=GAIA_G_MAX)
        try:
            g = tap.query(q, upload=up)
        except Exception as e:  # noqa: BLE001 - IRSA unreachable: same query on the ESA Gaia archive
            print(f"IRSA failed ({str(e)[:120]}); trying the ESA Gaia archive", flush=True)
            g = tap.query(q.replace("FROM gaia_dr3_source AS g", "FROM gaiadr3.gaia_source AS g"), upload=up,
                          url=GAIA_ESA_TAP)
        g.columns = [c.lower() for c in g.columns]
        g["dp_id"] = tb.dp_id.values[g.cntr.astype(int).values]
        g = g.drop(columns="cntr")
        print(f"targets {a}-{a + len(up)}: {len(g)} Gaia rows", flush=True)
        parts.append(g)
    g = pd.concat(parts, ignore_index=True)
    g["source_id"] = g["source_id"].astype("Int64").astype(str)
    n_within = g.groupby("dp_id").size()
    g = g.sort_values("g").groupby("dp_id", as_index=False).head(1)
    g["n_within"] = g.dp_id.map(n_within).values
    g.to_csv(GAIA_CSV, index=False, float_format="%.6g")
    print(f"{g.dp_id.nunique()} of {len(tb)} targets have a Gaia DR3 source within {GAIA_R_ARCSEC}\"")


@functools.lru_cache(maxsize=1)
def gaia_table() -> dict:
    if not GAIA_CSV.exists():
        return {}
    g = pd.read_csv(GAIA_CSV, dtype={"dp_id": str, "source_id": str})
    out = {}
    for r in g.to_dict("records"):
        out[r["dp_id"]] = {k: (None if pd.isna(v) else (v if k == "source_id" else round(float(v), 4)))
                           for k, v in r.items() if k not in ("dp_id", "ra", "dec")}
    return out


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
    import json
    from pipeline.track_n import VERSION
    done = {p.stem for p in DONE.glob("N-*.json") if json.loads(p.read_text()).get("track_version") == VERSION}
    ids = [u for u in sorted(table().unit_id.unique()) if u not in done][:n]
    return ids[shard::of]


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--build", action="store_true")
    ap.add_argument("--gaia", action="store_true")
    ap.add_argument("--next", type=int)
    ap.add_argument("--shard", type=int, default=0)
    ap.add_argument("--of", type=int, default=1)
    ap.add_argument("--find", nargs=2, type=float)
    a = ap.parse_args(argv)
    if a.build:
        build()
    elif a.gaia:
        gaia_build()
    elif a.find:
        print(find(*a.find))
    elif a.next is not None:
        print(" ".join(todo(a.next, a.shard, a.of)))


if __name__ == "__main__":
    main()
