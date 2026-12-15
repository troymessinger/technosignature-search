"""Archive access for Track N (runs from GitHub Actions; the dev container cannot reach archives).

  ESO archive TAP (ivoa.ObsCore)   HARPS Phase 3 1D spectra: 378-691 nm, R = 115,000, barycentric
  ESO data portal                   the spectrum files themselves (public, ~5 MB each)
  VizieR I/355/gaiadr3              colour, parallax and GSP-Phot parameters (CDS, then the CfA mirror)
  VizieR III/260, B/sstars, III/227 known chemically peculiar, S and carbon stars (natural look-alikes)
"""
from __future__ import annotations

import datetime as dt
import io
import time

import numpy as np
import pandas as pd
import requests

from pipeline.track_v.fetch import MIRRORS, parse_tsv

ESO_TAP = "https://archive.eso.org/tap_obs/sync"
ESO_FILE = "https://dataportal.eso.org/dataportal_new/file/{}"
UA = {"User-Agent": "technosignature-search/track-n"}


def eso_query(adql: str, maxrec: int = 1_000_000) -> pd.DataFrame:
    err = ""
    for attempt in range(4):
        try:
            r = requests.post(ESO_TAP, data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv",
                                             "MAXREC": maxrec, "QUERY": adql}, timeout=900, headers=UA)
            r.raise_for_status()
            if r.text.lstrip().startswith("<"):
                raise RuntimeError(r.text[-400:])
            return pd.read_csv(io.StringIO(r.text), dtype={"dp_id": str, "target_name": str})
        except (requests.RequestException, RuntimeError) as e:
            err = str(e)[:400]
            print(f"ESO TAP retry {attempt + 1}: {err}")
            time.sleep(30 * (attempt + 1))
    raise RuntimeError(f"ESO TAP failed: {err}")


def harps_spectra(ra0: float, ra1: float, min_snr: float) -> pd.DataFrame:
    return eso_query(
        "SELECT dp_id, target_name, s_ra, s_dec, snr, t_min FROM ivoa.ObsCore "
        f"WHERE obs_collection='HARPS' AND dataproduct_type='spectrum' AND snr >= {min_snr} "
        f"AND s_ra >= {ra0} AND s_ra < {ra1} AND (is_solar IS NULL OR is_solar = 0) "
        f"AND obs_release_date < '{dt.date.today().isoformat()}'")  # skip proprietary (HTTP 401)


def download(dp_id: str, path) -> int:
    err = ""
    for attempt in range(4):
        try:
            with requests.get(ESO_FILE.format(dp_id), timeout=300, headers=UA, stream=True) as r:
                r.raise_for_status()
                n = 0
                with open(path, "wb") as fh:
                    for chunk in r.iter_content(1 << 20):
                        fh.write(chunk)
                        n += len(chunk)
            with open(path, "rb") as fh:
                if not fh.read(6) == b"SIMPLE":
                    raise RuntimeError("not a FITS file")
            return n
        except (requests.RequestException, RuntimeError) as e:
            err = str(e)[:300]
            time.sleep(10 * (attempt + 1))
    raise RuntimeError(f"download {dp_id} failed: {err}")


def vizier(params: dict) -> tuple[pd.DataFrame, str]:
    errs = []
    for attempt in range(2):
        for m in MIRRORS:
            try:
                r = requests.get(f"{m}/viz-bin/asu-tsv", params=params, timeout=600, headers=UA)
                r.raise_for_status()
                return parse_tsv(r.text), m
            except Exception as e:  # noqa: BLE001 - try the next mirror
                errs.append(f"{m}: {str(e)[:200]}")
        time.sleep(20 * (attempt + 1))
    raise RuntimeError(f"VizieR failed: {errs}")


GAIA_OUT = ["Source", "RA_ICRS", "DE_ICRS", "Plx", "e_Plx", "Gmag", "BP-RP", "Teff", "logg", "[Fe/H]", "RUWE"]


def gaia_match(ra: float, dec: float, radius_arcsec: float = 10.0) -> dict | None:
    """Brightest Gaia DR3 source within the radius (HARPS targets are bright; pointing epochs vary)."""
    df, _ = vizier({"-source": "I/355/gaiadr3", "-c": f"{ra:.6f} {dec:+.6f}", "-c.rs": f"{radius_arcsec}",
                    "-out": ",".join(GAIA_OUT), "-out.max": "50", "-oc.form": "d"})
    if not len(df):
        return None
    for c in GAIA_OUT[1:]:
        if c in df:
            df[c] = pd.to_numeric(df[c].replace("", np.nan), errors="coerce")
    df = df.sort_values("Gmag")
    r = df.iloc[0]

    def f(c):
        v = r.get(c, np.nan)
        return None if pd.isna(v) else round(float(v), 4)
    return {"source_id": str(r["Source"]), "g": f("Gmag"), "bp_rp": f("BP-RP"), "plx": f("Plx"),
            "plx_err": f("e_Plx"), "teff": f("Teff"), "logg": f("logg"), "feh": f("[Fe/H]"), "ruwe": f("RUWE"),
            "n_within": int(len(df))}


# Known natural look-alikes.  Whole catalogues are small; fetched once by the aggregate step.
NATURAL_CATALOGUES = {
    "cp_star": ("III/260/catalog", "Renson & Manfroid 2009 catalogue of Ap, HgMn and Am stars"),
    "s_star": ("III/168/stars", "Stephenson 1984 General Catalogue of Galactic S stars"),
    "carbon_star": ("III/227/catalog", "Alksnis et al. 2001 General Catalog of Galactic Carbon Stars"),
}


def natural_catalogue(cat: str) -> tuple[pd.DataFrame, str]:
    df, m = vizier({"-source": cat, "-out.max": "unlimited", "-out.add": "_RAJ,_DEJ", "-oc.form": "d"})
    rc = next((c for c in df.columns if c.startswith("_RA")), None)
    dc = next((c for c in df.columns if c.startswith("_DE")), None)
    if rc is None or dc is None:
        raise RuntimeError(f"{cat}: no computed J2000 position; columns {list(df.columns)[:20]}")
    out = pd.DataFrame({"ra": pd.to_numeric(df[rc], errors="coerce"),
                        "dec": pd.to_numeric(df[dc], errors="coerce")}).dropna()
    return out, m
