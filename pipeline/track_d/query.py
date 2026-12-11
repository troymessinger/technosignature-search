"""Sky units and the AllWISE colour selection for Track D (runs against IRSA, which is reachable from Actions).

Units are RA x Dec boxes of roughly 400 deg^2: 18 declination bands of 10 deg, each cut into
ceil(9 cos(dec)) RA slices, 112 units in all (D-000 ... D-111).
"""
from __future__ import annotations

import math

import numpy as np
import pandas as pd

from pipeline.track_d import tap


def units() -> list[dict]:
    out = []
    for b in range(18):
        d0 = -90 + 10 * b
        d1 = d0 + 10
        n = max(1, math.ceil(9 * math.cos(math.radians(d0 + 5))))
        for i in range(n):
            out.append({"id": f"D-{len(out):03d}", "ra0": 360.0 * i / n, "ra1": 360.0 * (i + 1) / n,
                        "dec0": float(d0), "dec1": float(d1)})
    return out


def unit(uid: str) -> dict:
    for u in units():
        if u["id"] == uid:
            return u
    raise ValueError(f"unknown Track D unit {uid}")


def area_deg2(u: dict) -> float:
    return math.degrees(math.radians(u["ra1"] - u["ra0"])) * math.degrees(
        math.sin(math.radians(u["dec1"])) - math.sin(math.radians(u["dec0"])))


# Loose pre-selection; the blackbody fit in analysis.py does the real work.  A 200-600 K blackbody has
# W3-W4 = 0.74-2.45, W2-W3 = 2.3-9.2 and W1-W2 = 1.7-5.9 (Vega).  Non-detections in W1/W2 are kept: their
# w?mpro is a 95 % upper limit (fainter true flux only makes the colour redder).
SELECT = """
SELECT cntr, designation, ra, dec, glon, glat,
       w1mpro, w1sigmpro, w1snr, w2mpro, w2sigmpro, w2snr, w3mpro, w3sigmpro, w3snr, w4mpro, w4sigmpro, w4snr,
       w3rchi2, w4rchi2, nb, na, ph_qual, cc_flags, ext_flg, var_flg, moon_lev,
       j_m_2mass, j_msig_2mass, h_m_2mass, h_msig_2mass, k_m_2mass, k_msig_2mass
FROM allwise_p3as_psd
WHERE ra >= {ra0} AND ra < {ra1} AND dec >= {dec0} AND dec < {dec1}
  AND w3snr >= 5 AND w4snr >= 5
  AND w3mpro - w4mpro BETWEEN 0.6 AND 2.8
  AND w2mpro - w3mpro > 2.0
  AND w1mpro - w2mpro > 1.0
  AND ext_flg = 0
  AND cc_flags LIKE '__00'
"""

# IRSA rejects arithmetic inside CIRCLE and JOIN ... ON with CONTAINS, so use a WHERE join with a literal
# radius and compute separations locally.
GAIA_XMATCH = """
SELECT u.cntr, u.ra AS u_ra, u.dec AS u_dec, g.source_id, g.ra, g.dec, g.phot_g_mean_mag, g.parallax
FROM gaia_dr3_source AS g, TAP_UPLOAD.t AS u
WHERE CONTAINS(POINT('ICRS', g.ra, g.dec), CIRCLE('ICRS', u.ra, u.dec, {r_deg:.6f})) = 1
"""


def build_query(u: dict) -> str:
    return SELECT.format(**u)


def fetch(u: dict) -> pd.DataFrame:
    return tap.query(build_query(u))


def gaia_neighbours(df: pd.DataFrame, radius_arcsec: float = 10.0) -> pd.DataFrame:
    if df.empty:
        return pd.DataFrame(columns=["cntr", "source_id", "phot_g_mean_mag", "parallax", "sep_arcsec"])
    g = tap.query(GAIA_XMATCH.format(r_deg=radius_arcsec / 3600.0), upload=df[["cntr", "ra", "dec"]].reset_index(drop=True))
    if g.empty:
        return g.assign(sep_arcsec=[])
    d1, d2 = np.radians(g["u_dec"]), np.radians(g["dec"])
    cosd = np.sin(d1) * np.sin(d2) + np.cos(d1) * np.cos(d2) * np.cos(np.radians(g["ra"] - g["u_ra"]))
    g["sep_arcsec"] = np.degrees(np.arccos(np.clip(cosd, -1, 1))) * 3600.0
    return g
