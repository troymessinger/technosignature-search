"""SDSS DR17 SkyServer SQL (spectroscopic galaxies + MPA-JHU), then AllWISE at IRSA by TAP upload.

SkyServer's own wise_xmatch join is far too slow (a 0.5 x 5 deg box ran > 9 min), so WISE comes from IRSA."""
from __future__ import annotations

import io
import time

import numpy as np
import pandas as pd
import requests

SKYSERVER = "https://skyserver.sdss.org/dr17/SkyServerWS/SearchTools/SqlSearch"
Z_MIN, Z_MAX = 0.01, 0.15
SLICE_DEG = 5.0
SQL = """
SELECT s.specObjID, s.ra, s.dec, s.z, s.veldisp, s.veldispErr,
 p.objID, p.petroR50_r, p.petroMag_r, p.petroMagErr_r, p.extinction_r, p.modelMag_g, p.modelMag_r,
 p.extinction_g, p.fracDeV_r,
 e.lgm_tot_p50, e.sfr_tot_p50, e.sfr_tot_p16, e.sfr_tot_p84, e.bptclass,
 l.h_alpha_flux, l.h_alpha_flux_err, l.h_beta_flux, l.h_beta_flux_err
FROM SpecObj AS s
JOIN PhotoObj AS p ON p.objID = s.bestObjID
JOIN galSpecExtra AS e ON e.specObjID = s.specObjID
JOIN galSpecLine AS l ON l.specObjID = s.specObjID
WHERE s.class = 'GALAXY' AND s.zWarning = 0 AND s.z BETWEEN {zmin} AND {zmax}
 AND s.ra >= {ra0} AND s.ra < {ra1}
"""


def sql_for_slice(i: int, zmin: float = Z_MIN, zmax: float = Z_MAX, dec_range=None) -> str:
    ra0, ra1 = i * SLICE_DEG, (i + 1) * SLICE_DEG
    q = SQL.format(zmin=zmin, zmax=zmax, ra0=ra0, ra1=ra1)
    if dec_range:
        q += f" AND s.dec BETWEEN {dec_range[0]} AND {dec_range[1]}"
    return " ".join(q.split())


def skyserver(sql: str, tries: int = 4) -> pd.DataFrame:
    for attempt in range(tries):
        try:
            r = requests.get(SKYSERVER, params={"cmd": sql, "format": "csv"}, timeout=900)
            text = r.text
            if '"ErrorMessage"' in text[:400] and "Invalid" in text[:400]:
                raise ValueError(text[:600])  # SQL error: retrying will not help
            if r.status_code != 200 or text.lstrip().startswith("<") or "error" in text[:300].lower():
                raise RuntimeError(f"HTTP {r.status_code}: {text[:600]}")
            lines = text.splitlines()
            if lines and lines[0].startswith("#Table"):
                lines = lines[1:]
            if not lines:
                return pd.DataFrame()
            return pd.read_csv(io.StringIO("\n".join(lines)), dtype={"cc_flags": str, "ext_flg": "Int64",
                                                                    "specObjID": str, "objID": str})
        except (requests.RequestException, RuntimeError) as e:
            if attempt == tries - 1:
                raise
            print(f"SkyServer retry after: {str(e)[:300]}")
            time.sleep(30 * (attempt + 1))
    raise AssertionError


WISE_MATCH_ARCSEC = 3.0
ALLWISE_XMATCH = """
SELECT u.cntr AS row_id, a.cntr AS wise_cntr, a.ra AS w_ra, a.dec AS w_dec, a.w1mpro, a.w1sigmpro, a.w2mpro, a.w2sigmpro,
 a.w3mpro, a.w3sigmpro, a.w3snr, a.w4mpro, a.w4sigmpro, a.w4snr, a.cc_flags, a.ext_flg, a.nb,
 a.w1gmag, a.w2gmag, a.w3gmag, a.w4gmag
FROM allwise_p3as_psd AS a, TAP_UPLOAD.t AS u
WHERE CONTAINS(POINT('ICRS', a.ra, a.dec), CIRCLE('ICRS', u.ra, u.dec, {r_deg:.6f})) = 1
"""


def sdss_slice(i: int, **kw) -> pd.DataFrame:
    return skyserver(sql_for_slice(i, **kw))


def add_allwise(df: pd.DataFrame, chunk: int = 20000) -> pd.DataFrame:
    """Nearest AllWISE source within 3 arcsec of each galaxy (IRSA TAP upload; separations computed here)."""
    from pipeline.track_d import tap
    parts = []
    for k in range(0, len(df), chunk):
        # Upload an integer row id: IRSA rejects unicode columns and specObjID overflows int64.
        up = pd.DataFrame({"cntr": np.arange(k, min(k + chunk, len(df)), dtype=np.int64),
                           "ra": df.ra.values[k:k + chunk], "dec": df.dec.values[k:k + chunk]})
        parts.append(tap.query(ALLWISE_XMATCH.format(r_deg=WISE_MATCH_ARCSEC / 3600), upload=up))
    w = pd.concat(parts, ignore_index=True) if parts else pd.DataFrame()
    if w.empty:
        return df.assign(wise_cntr=np.nan)
    w["specObjID"] = df.specObjID.values[w.row_id.astype(int).values]
    w = w.drop(columns=["row_id"])
    m = w.merge(df[["specObjID", "ra", "dec"]], on="specObjID")
    dra = (m.w_ra - m.ra) * np.cos(np.radians(m.dec))
    m["match_dist"] = np.hypot(dra, m.w_dec - m.dec) * 3600
    m = m.sort_values("match_dist").drop_duplicates("specObjID")
    return df.merge(m.drop(columns=["ra", "dec", "w_ra", "w_dec"]), on="specObjID", how="left")


def fetch_slice(i: int, **kw) -> pd.DataFrame:
    """One 5-degree RA slice of SDSS galaxies with their nearest AllWISE match."""
    df = sdss_slice(i, **kw)
    if df.empty:
        return df
    df["specObjID"] = df.specObjID.astype(str)
    return add_allwise(df.drop_duplicates("specObjID").reset_index(drop=True))
