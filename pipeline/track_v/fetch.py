"""Catalogue access for Track V (runs from GitHub Actions; the dev container cannot reach archives).

Everything comes from VizieR box queries (CDS, then the CfA mirror), which have been reliable from
Actions.  Gaia DR3 falls back to IRSA TAP because the Gaia Archive itself is often down.

  USNO-B1.0 (I/284/out)   POSS-I O (B1) and E (R1) plates 1949-1958, POSS-II B2/R2/I, positions at J2000
  Gaia DR3 (I/355/gaiadr3) epoch 2016.0
  Pan-STARRS1 DR1 (II/349/ps1) mean epoch ~2011.5, depth r ~ 23
"""
from __future__ import annotations

import io
import math
import time

import numpy as np
import pandas as pd
import requests

MIRRORS = ["https://vizier.cds.unistra.fr", "https://vizier.cfa.harvard.edu"]
UA = {"User-Agent": "technosignature-search/track-v"}
PAD_DEG = 0.1  # modern catalogues are fetched this far past the unit edge (bright-star halos, high-PM stars)

# canonical name -> VizieR column names that may hold it
USNO_COLS = {"id": ["USNO-B1.0"], "ra": ["RAJ2000"], "dec": ["DEJ2000"], "epoch": ["Epoch"],
             "pmra": ["pmRA"], "pmdec": ["pmDE"], "ndet": ["Ndet"], "flags": ["Flags", "MsY"],
             "b1": ["B1mag"], "r1": ["R1mag"], "b2": ["B2mag"], "r2": ["R2mag"], "i2": ["Imag"],
             "b1sg": ["B1s/g"], "r1sg": ["R1s/g"]}
GAIA_COLS = {"source_id": ["Source"], "ra": ["RA_ICRS"], "dec": ["DE_ICRS"], "pmra": ["pmRA"], "pmdec": ["pmDE"],
             "g": ["Gmag"]}
PS1_COLS = {"objid": ["objID"], "ra": ["RAJ2000"], "dec": ["DEJ2000"], "nd": ["Nd"], "g": ["gmag"], "r": ["rmag"],
            "i": ["imag"]}
REQUIRED = {"usno": ["id", "ra", "dec", "b1", "r1"], "gaia": ["ra", "dec", "g"], "ps1": ["ra", "dec"]}


def parse_tsv(text: str) -> pd.DataFrame:
    """VizieR asu-tsv: '#' comments, header, units line, dashes line, then rows."""
    for ln in text.splitlines():
        if ln.startswith("#INFO") and "Error" in ln:
            raise RuntimeError(ln[:300])
    lines = [ln for ln in text.splitlines() if ln and not ln.startswith("#")]
    if not lines:
        return pd.DataFrame()
    hdr = lines[0].split("\t")
    body = [ln for ln in lines[3:] if not ln.startswith("--")]
    df = pd.read_csv(io.StringIO("\n".join(body)), sep="\t", names=hdr, header=None, dtype=str,
                     keep_default_na=False, quoting=3) if body else pd.DataFrame(columns=hdr)
    return df.apply(lambda c: c.str.strip())


def canon(df: pd.DataFrame, cols: dict, kind: str) -> pd.DataFrame:
    out = pd.DataFrame(index=df.index)
    for k, names in cols.items():
        hit = next((n for n in names if n in df.columns), None)
        if hit is None:
            continue
        v = df[hit]
        if k in ("id", "flags", "b1sg", "r1sg", "source_id", "objid"):
            out[k] = v.astype(str)
        else:
            out[k] = pd.to_numeric(v.replace("", np.nan), errors="coerce")
    missing = [k for k in REQUIRED[kind] if k not in out]
    if missing:
        raise RuntimeError(f"{kind}: VizieR columns missing for {missing}; got {list(df.columns)[:40]}")
    return out.reset_index(drop=True)


def box_params(u: dict, pad: float) -> tuple[str, str]:
    """Centre and size for -c.bd.  The RA size is the coordinate width at the highest |dec| in the box, which
    covers the unit whether VizieR reads the width as coordinate or great-circle degrees."""
    dmax = min(89.0, max(abs(u["dec0"] - pad), abs(u["dec1"] + pad)))
    w = (u["ra1"] - u["ra0"]) + 2 * pad / math.cos(math.radians(dmax))
    h = (u["dec1"] - u["dec0"]) + 2 * pad
    rac, decc = ((u["ra0"] + u["ra1"]) / 2) % 360, (u["dec0"] + u["dec1"]) / 2
    return f"{rac:.6f} {decc:+.6f}", f"{w:.5f}x{h:.5f}"


def vizier_box(cat: str, u: dict, pad: float, out_cols: list[str] | None) -> tuple[pd.DataFrame, str]:
    c, bd = box_params(u, pad)
    params = {"-source": cat, "-c": c, "-c.bd": bd, "-out.max": "unlimited", "-oc.form": "d"}
    if out_cols:
        params["-out"] = ",".join(out_cols)
    else:
        params["-out.all"] = ""
    errs = []
    for attempt in range(2):
        for m in MIRRORS:
            try:
                r = requests.get(f"{m}/viz-bin/asu-tsv", params=params, timeout=600, headers=UA)
                r.raise_for_status()
                return parse_tsv(r.text), m
            except Exception as e:  # noqa: BLE001 - try the next mirror
                errs.append(f"{m}: {str(e)[:200]}")
        time.sleep(30 * (attempt + 1))
    raise RuntimeError(f"VizieR {cat} failed: {errs}")


def in_box(df: pd.DataFrame, u: dict, pad: float = 0.0) -> pd.Series:
    cosd = np.cos(np.radians(np.clip(np.abs(df["dec"]), 0, 89)))
    dra = ((df["ra"] - u["ra0"] + 180) % 360) - 180  # wrap-safe offset from ra0
    width = u["ra1"] - u["ra0"]
    return ((dra >= -pad / cosd) & (dra < width + pad / cosd) &
            (df["dec"] >= u["dec0"] - pad) & (df["dec"] < u["dec1"] + pad))


def usno(u: dict) -> tuple[pd.DataFrame, dict]:
    raw, m = vizier_box("I/284/out", u, 0.0, None)  # all columns: names of the flag columns vary
    df = canon(raw, USNO_COLS, "usno") if len(raw) else pd.DataFrame(columns=list(USNO_COLS))
    df = df[in_box(df, u)].reset_index(drop=True) if len(df) else df
    return df, {"catalogue": "VizieR I/284/out", "mirror": m, "rows": int(len(raw)), "columns": list(raw.columns)}


def gaia(u: dict) -> tuple[pd.DataFrame, dict]:
    try:
        raw, m = vizier_box("I/355/gaiadr3", u, PAD_DEG, ["Source", "RA_ICRS", "DE_ICRS", "pmRA", "pmDE", "Gmag"])
        df = canon(raw, GAIA_COLS, "gaia")
        src = {"catalogue": "VizieR I/355/gaiadr3", "mirror": m}
    except Exception as e:  # noqa: BLE001
        from pipeline.track_d import tap
        dcos = PAD_DEG / math.cos(math.radians(min(89.0, max(abs(u["dec0"]), abs(u["dec1"])) + PAD_DEG)))
        lo, hi = u["ra0"] - dcos, u["ra1"] + dcos
        rac = f"(ra >= {lo % 360:.6f} OR ra < {hi % 360:.6f})" if lo < 0 or hi >= 360 else f"ra >= {lo:.6f} AND ra < {hi:.6f}"
        q = (f"SELECT source_id, ra, dec, pmra, pmdec, phot_g_mean_mag AS g FROM gaia_dr3_source "
             f"WHERE {rac} AND dec >= {u['dec0'] - PAD_DEG:.6f} AND dec < {u['dec1'] + PAD_DEG:.6f}")
        df = tap.query(q)
        df["source_id"] = df["source_id"].astype(str)
        src = {"catalogue": "IRSA gaia_dr3_source", "vizier_error": str(e)[:200]}
    df = df[in_box(df, u, PAD_DEG)].reset_index(drop=True)
    return df, {**src, "rows": int(len(df))}


def ps1(u: dict) -> tuple[pd.DataFrame, dict]:
    raw, m = vizier_box("II/349/ps1", u, PAD_DEG, ["objID", "RAJ2000", "DEJ2000", "Nd", "gmag", "rmag", "imag"])
    df = canon(raw, PS1_COLS, "ps1") if len(raw) else pd.DataFrame(columns=list(PS1_COLS))
    df = df[in_box(df, u, PAD_DEG)].reset_index(drop=True) if len(df) else df
    return df, {"catalogue": "VizieR II/349/ps1", "mirror": m, "rows": int(len(df))}
