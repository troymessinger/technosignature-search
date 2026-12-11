"""Fetch one Track A work unit (a HEALPix level-3 pixel) from the Gaia Archive in a single TAP query.

Gaia source_id encodes the HEALPix level-12 nested index in its top bits (source_id // 2**35), so a
level-3 pixel p covers source_id in [p * 2**53, (p + 1) * 2**53).  That gives 768 sky units that need
no extra libraries to select.

The Gaia Archive also hosts AllWISE and 2MASS with pre-computed best-neighbour cross-matches, so one
query returns everything Track A needs.  Set GAIA_RELEASE=gaiadr4 once the DR4 table and column names
have been checked (see docs/data.md); DR3 is the default because its schema is known.
"""
from __future__ import annotations

import io
import os
import time

import pandas as pd
import requests

TAP_SYNC = "https://gea.esac.esa.int/tap-server/tap/sync"
GAIA_RELEASE = os.environ.get("GAIA_RELEASE", "gaiadr3")
MAX_DIST_PC = 300.0

ADQL = """
SELECT g.source_id, g.ra, g.dec, g.parallax, g.parallax_over_error, g.ruwe,
       g.phot_g_mean_mag, g.bp_rp, g.teff_gspphot,
       aw.w1mpro, aw.w1mpro_error, aw.w2mpro, aw.w2mpro_error,
       aw.w3mpro, aw.w3mpro_error, aw.w4mpro, aw.w4mpro_error,
       aw.ph_qual, aw.cc_flags, aw.ext_flag AS ext_flg, aw.var_flag AS var_flg,
       awn.number_of_neighbours AS allwise_neighbours, awn.angular_distance AS allwise_sep_arcsec,
       tm.ks_m, tm.ks_msigcom, tm.ph_qual AS tmass_ph_qual
FROM {rel}.gaia_source AS g
JOIN {rel}.allwise_best_neighbour AS awn ON awn.source_id = g.source_id
JOIN gaiadr1.allwise_original_valid AS aw ON aw.allwise_oid = awn.allwise_oid
JOIN {rel}.tmass_psc_xsc_best_neighbour AS tmn ON tmn.source_id = g.source_id
JOIN {rel}.tmass_psc_xsc_join AS tmj ON tmj.clean_tmass_psc_xsc_oid = tmn.clean_tmass_psc_xsc_oid
JOIN gaiadr1.tmass_original_valid AS tm ON tm.designation = tmj.original_psc_source_id
WHERE g.source_id >= {lo} AND g.source_id < {hi}
  AND g.parallax > {min_plx} AND g.parallax_over_error > 10 AND g.ruwe < 1.4
"""


def unit_bounds(pixel: int) -> tuple[int, int]:
    if not 0 <= pixel < 768:
        raise ValueError("HEALPix level-3 pixel must be in 0..767")
    return pixel * 2**53, (pixel + 1) * 2**53


def build_query(pixel: int, release: str = GAIA_RELEASE, lo: int | None = None, hi: int | None = None) -> str:
    plo, phi = unit_bounds(pixel)
    return ADQL.format(rel=release, lo=plo if lo is None else lo, hi=phi if hi is None else hi,
                       min_plx=1000.0 / MAX_DIST_PC)


def _query_range(pixel, lo, hi, release, depth=0, retries=5):
    """Query one source_id range; on a server timeout split it in four (down to HEALPix level 7)."""
    q = build_query(pixel, release, lo, hi)
    r = None
    for attempt in range(retries):
        r = requests.post(TAP_SYNC, data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv",
                                          "QUERY": q, "MAXREC": 2000000}, timeout=900)
        if r.ok and not r.text.lstrip().startswith("<"):
            return pd.read_csv(io.StringIO(r.text), dtype={"ph_qual": str, "cc_flags": str, "var_flg": str,
                                                           "tmass_ph_qual": str})
        if r.status_code == 408 and depth < 4:
            step = (hi - lo) // 4
            parts = [_query_range(pixel, lo + i * step, lo + (i + 1) * step if i < 3 else hi, release, depth + 1)
                     for i in range(4)]
            return pd.concat(parts, ignore_index=True)
        time.sleep(60 * (attempt + 1))  # the archive returns 503 when busy; back off
    import re
    info = re.findall(r"<INFO[^>]*>(.*?)</INFO>", r.text, re.S)
    raise RuntimeError(f"Gaia TAP query failed for pixel {pixel} [{lo},{hi}): HTTP {r.status_code}: "
                       f"{' | '.join(info) or r.text[-800:]}")


def fetch_unit(pixel: int, release: str = GAIA_RELEASE) -> pd.DataFrame:
    lo, hi = unit_bounds(pixel)
    return _query_range(pixel, lo, hi, release)
