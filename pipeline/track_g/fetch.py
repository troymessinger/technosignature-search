"""SDSS DR17 SkyServer SQL: spectroscopic galaxies with MPA-JHU star formation and WISE photometry."""
from __future__ import annotations

import io
import time

import pandas as pd
import requests

SKYSERVER = "https://skyserver.sdss.org/dr17/SkyServerWS/SearchTools/SqlSearch"
Z_MIN, Z_MAX = 0.01, 0.15
SLICE_DEG = 5.0
# Names of the WISE contamination / extent / blend flags in SkyServer's wise_allsky (set after probing)
WISE_FLAGS = "w.cc_flags, w.ext_flg, w.nb"

SQL = """
SELECT s.specObjID, s.ra, s.dec, s.z, s.veldisp, s.veldispErr,
 p.objID, p.petroR50_r, p.petroMag_r, p.petroMagErr_r, p.extinction_r, p.modelMag_g, p.modelMag_r,
 p.extinction_g, p.fracDeV_r,
 e.lgm_tot_p50, e.sfr_tot_p50, e.sfr_tot_p16, e.sfr_tot_p84, e.bptclass,
 l.h_alpha_flux, l.h_alpha_flux_err, l.h_beta_flux, l.h_beta_flux_err,
 x.match_dist, w.cntr AS wise_cntr, w.w1mpro, w.w1sigmpro, w.w2mpro, w.w2sigmpro, w.w3mpro, w.w3sigmpro,
 w.w3snr, w.w4mpro, w.w4sigmpro, w.w4snr, {wise_flags}
FROM SpecObj AS s
JOIN PhotoObj AS p ON p.objID = s.bestObjID
JOIN galSpecExtra AS e ON e.specObjID = s.specObjID
JOIN galSpecLine AS l ON l.specObjID = s.specObjID
LEFT OUTER JOIN wise_xmatch AS x ON x.sdss_objid = s.bestObjID
LEFT OUTER JOIN wise_allsky AS w ON w.cntr = x.wise_cntr
WHERE s.class = 'GALAXY' AND s.zWarning = 0 AND s.z BETWEEN {zmin} AND {zmax}
 AND s.ra >= {ra0} AND s.ra < {ra1}
"""


def sql_for_slice(i: int, zmin: float = Z_MIN, zmax: float = Z_MAX, dec_range=None) -> str:
    ra0, ra1 = i * SLICE_DEG, (i + 1) * SLICE_DEG
    q = SQL.format(zmin=zmin, zmax=zmax, ra0=ra0, ra1=ra1, wise_flags=WISE_FLAGS)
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


def fetch_slice(i: int, **kw) -> pd.DataFrame:
    """One 5-degree RA slice; keep the nearest WISE match per spectrum (SkyServer may return several)."""
    df = skyserver(sql_for_slice(i, **kw))
    if df.empty:
        return df
    df = df.sort_values("match_dist", na_position="last").drop_duplicates("specObjID", keep="first")
    return df.reset_index(drop=True)
