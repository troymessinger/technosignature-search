"""ZTF DR24 light curves from IRSA's public copy on AWS (HATS parquet, https://registry.opendata.aws/ztf/).

Much steadier than the IRSA light-curve service when that is overloaded, but it holds no detection shape (chi,
sharp), no per-epoch position and no exposure id.  `cone` returns the service's column names; expid is rebuilt from
the exposure time, and the missing columns are NaN.  Needs pyarrow, fsspec, aiohttp and astropy-healpix.
"""
from __future__ import annotations

import functools
import io
import re

import numpy as np
import pandas as pd
import requests

from pipeline.track_w import fetch

HOST = "https://ipac-irsa-ztf.s3.us-east-1.amazonaws.com/"
CAT = "ztf/enhanced/dr24/lc/hats/ztf_dr24_lc-hats/"
FILTERS = {1: "zg", 2: "zr", 3: "zi"}


def exposure_ids(field: np.ndarray, t: np.ndarray, gap_d: float = 1e-4) -> np.ndarray:
    """The same id for epochs of one field less than ~9 s apart (heliocentric times differ slightly by star)."""
    order = np.lexsort((t, field))
    new = np.r_[True, (np.diff(field[order]) != 0) | (np.diff(t[order]) > gap_d)]
    out = np.empty(len(t), dtype="int64")
    out[order] = np.cumsum(new)
    return out


@functools.lru_cache
def _partitions() -> set:
    r = requests.get(HOST + CAT + "partition_info.csv", timeout=60, headers=fetch.UA)
    r.raise_for_status()
    p = pd.read_csv(io.StringIO(r.text), comment="#")
    return set(zip(p.Norder, p.Npix))


def cone(ra: float, dec: float, r_arcsec: float) -> pd.DataFrame:
    import astropy.units as u
    import fsspec
    import pyarrow.compute as pc
    import pyarrow.parquet as pq
    from astropy_healpix import HEALPix

    parts = _partitions()
    tables = []
    seen = set()
    for o in range(3, 8):
        hp = HEALPix(nside=2**o, order="nested")
        for pix in hp.cone_search_lonlat(ra * u.deg, dec * u.deg, r_arcsec * u.arcsec):
            if (o, int(pix)) in parts:
                seen.add((o, int(pix)))
    fine = HEALPix(nside=2**14, order="nested").cone_search_lonlat(ra * u.deg, dec * u.deg, r_arcsec * u.arcsec)
    rng = [(int(p) << 30, (int(p) + 1) << 30) for p in fine]  # order 14 pixels in order 29 numbering
    fs = fsspec.filesystem("https", client_kwargs={"trust_env": True})
    for o, p in sorted(seen):
        pre = f"{CAT}dataset/Norder={o}/Dir={p // 10000 * 10000}/Npix={p}/"
        r = requests.get(HOST, params={"list-type": 2, "prefix": pre}, timeout=60, headers=fetch.UA)
        r.raise_for_status()
        for key in re.findall(r"<Key>(.*?\.parquet)</Key>", r.text):
            with fs.open(HOST + key, block_size=2**23) as fh:
                pf = pq.ParquetFile(fh)
                names = [pf.metadata.row_group(0).column(i).path_in_schema for i in range(pf.metadata.num_columns)]
                j = names.index("_healpix_29")
                for g in range(pf.metadata.num_row_groups):
                    s = pf.metadata.row_group(g).column(j).statistics
                    if any(a <= s.max and b > s.min for a, b in rng):
                        t = pf.read_row_group(g, columns=["_healpix_29", "objectid", "filterid", "fieldid", "objra",
                                                          "objdec", "lightcurve"])
                        h = t["_healpix_29"]
                        keep = functools.reduce(pc.or_, [pc.and_(pc.greater_equal(h, a), pc.less(h, b)) for a, b in rng])
                        tables.append(t.filter(keep).to_pandas())
    if not tables:
        return pd.DataFrame()
    d = pd.concat(tables, ignore_index=True)
    d = d[fetch.sep_arcsec(d.objra, d.objdec, ra, dec) < r_arcsec]
    out = [pd.DataFrame({"oid": x.objectid, "field": x.fieldid, "hjd": x.lightcurve["hmjd"], "mag": x.lightcurve["mag"],
                         "magerr": x.lightcurve["magerr"], "catflags": x.lightcurve["catflags"],
                         "filtercode": FILTERS[x.filterid], "ra": x.objra, "dec": x.objdec}) for x in d.itertuples()]
    e = pd.concat(out, ignore_index=True)
    e["expid"] = exposure_ids(e.field.to_numpy(), e.hjd.to_numpy(float))
    e["mjd"] = e.hjd                      # heliocentric, up to 8 min from the observatory time
    e["hjd"] = e.hjd + 2400000.5
    e["chi"] = e["sharp"] = np.nan
    return e
