"""Download Kepler and TESS light curves from MAST by plain HTTP (runs in GitHub Actions, not in the cloud container).

Target lists:
  * TESS: SPOC 2-minute light curves of one sector, from MAST's bulk-download script for that sector
  * Kepler: every target in the DR25 stellar table (NASA Exoplanet Archive), long cadence, all quarters
Known objects (flags only, never used to drop a star): Kepler KOIs and TESS TOIs.

Every reader returns (time_days, relative_flux, flux_err, raw_flux): PDCSAP flux, quality == 0, each quarter
or sector divided by its own median; raw_flux is SAP flux on the same cadences, normalised the same way.
"""
from __future__ import annotations

import io
import re
import threading
import time

import numpy as np
import requests

MAST_DL = "https://mast.stsci.edu/api/v0.1/Download/file?uri="
TESS_SCRIPT = "https://archive.stsci.edu/missions/tess/download_scripts/sector/tesscurl_sector_{s}_lc.sh"
KEPLER_DIR = "https://archive.stsci.edu/missions/kepler/lightcurves/{a}/{b}/"
EXOARCHIVE_TAP = "https://exoplanetarchive.ipac.caltech.edu/TAP/sync"
TOI_CSV = "https://exofop.ipac.caltech.edu/tess/download_toi.php?sort=toi&output=csv"
S3 = "https://stpubdata.s3.amazonaws.com/"        # MAST's own public copy on AWS; the same files, ~50x faster
UA = {"User-Agent": "technosignature-search (github.com/troymessinger/technosignature-search)"}

_local = threading.local()


def _sess() -> requests.Session:
    """One session per thread, so that parallel downloads reuse their connections safely."""
    if not hasattr(_local, "s"):
        _local.s = requests.Session()
        _local.s.headers.update(UA)
    return _local.s


def get(url, timeout=120, tries=4, **kw):
    err = None
    for k in range(tries):
        try:
            r = _sess().get(url, timeout=timeout, **kw)
            if r.status_code == 404:
                return r
            r.raise_for_status()
            return r
        except requests.RequestException as e:
            err = e
            time.sleep(5 * (k + 1))
    raise RuntimeError(f"{url}: {err}")


# ---------- target lists ----------

_TESS_RE = re.compile(r"(tess\d+-s(\d{4})-(\d{16})-\d{4}-[a-z]_lc\.fits)")


def tess_targets(sector: int) -> list[tuple[int, str]]:
    """Sorted [(tic_id, url)] of SPOC 2-min light curves in one sector; [] if the sector has none."""
    r = get(TESS_SCRIPT.format(s=sector))
    if r.status_code == 404:
        return []
    out = {}
    for line in r.text.splitlines():
        m = _TESS_RE.search(line)
        if m:
            out[int(m.group(3))] = line.split()[-1]
    return sorted(out.items())


def kepler_targets() -> list[int]:
    r = get(EXOARCHIVE_TAP, params={"query": "select distinct kepid from keplerstellar", "format": "csv"}, timeout=600)
    return sorted({int(x) for x in r.text.split()[1:] if x.strip().isdigit()})


def known_kois() -> dict[int, str]:
    """kepid -> worst-case-first disposition string (CONFIRMED, CANDIDATE, FALSE POSITIVE)."""
    try:
        r = get(EXOARCHIVE_TAP, params={"query": "select kepid,koi_disposition from cumulative", "format": "csv"})
        out = {}
        for line in r.text.splitlines()[1:]:
            k, d = line.split(",", 1)
            out.setdefault(int(k), set()).add(d.strip().strip('"'))
        return {k: ";".join(sorted(v)) for k, v in out.items()}
    except Exception as e:
        print(f"::warning::KOI table unavailable: {e}")
        return {}


def known_tois() -> dict[int, str]:
    try:
        import csv
        r = get(TOI_CSV)
        out = {}
        for row in csv.DictReader(io.StringIO(r.text)):
            tic = int(row.get("TIC ID") or 0)
            if tic:
                out[tic] = (row.get("TFOPWG Disposition") or "TOI").strip() or "TOI"
        return out
    except Exception as e:
        print(f"::warning::TOI table unavailable: {e}")
        return {}


# ---------- light curves ----------

def _read_fits(content: bytes, crowding: bool = False):
    """(t, flux, err, raw), or with crowding=True also the fraction of the aperture's light that is the target's."""
    from astropy.io import fits
    with fits.open(io.BytesIO(content), memmap=False) as h:
        d = h[1].data
        crowd = h[1].header.get("CROWDSAP")
        q = d["QUALITY"] if "QUALITY" in d.names else d["SAP_QUALITY"]
        t, f, e, s = (np.asarray(d[c], float) for c in ("TIME", "PDCSAP_FLUX", "PDCSAP_FLUX_ERR", "SAP_FLUX"))
    ok = (np.asarray(q) == 0) & np.isfinite(t) & np.isfinite(f) & (f > 0) & np.isfinite(s) & (s > 0)
    t, f, e, s = t[ok], f[ok], e[ok], s[ok]
    if len(f):
        med = np.median(f)
        f, e, s = f / med, e / med, s / np.median(s)
    if crowding:
        c = float(crowd) if isinstance(crowd, (int, float)) and 0 < crowd <= 1 else 1.0
        return t, f, e, s, np.full(len(t), c)
    return t, f, e, s


def _kepler_files(kepid: int) -> list[bytes]:
    """Contents of every long-cadence file of one star: from AWS, or from MAST when AWS has nothing or is down."""
    k = f"{kepid:09d}"
    path = f"kepler/public/lightcurves/{k[:4]}/{k}/"
    try:
        r = get(S3, params={"list-type": "2", "prefix": path}, timeout=60, tries=2)
        keys = sorted(set(re.findall(r"<Key>([^<]+_llc\.fits)</Key>", r.text)))
        if keys:
            out = [get(S3 + x, timeout=120, tries=2) for x in keys]
            if all(x.status_code == 200 for x in out):
                return [x.content for x in out]
    except RuntimeError:
        pass
    r = get(KEPLER_DIR.format(a=k[:4], b=k))
    if r.status_code == 404:
        return []
    names = sorted(set(re.findall(r"kplr\d{9}-\d{13}_llc\.fits", r.text)))
    return [get(KEPLER_DIR.format(a=k[:4], b=k) + fn, timeout=300).content for fn in names]


def _tess_file(url: str) -> bytes:
    m = re.search(r"tess\d+-s(\d{4})-(\d{16})-\d{4}-[a-z]_lc\.fits", url)
    if m:
        s, tic = m.group(1), m.group(2)
        try:
            r = get(f"{S3}tess/public/tid/s{s}/{tic[:4]}/{tic[4:8]}/{tic[8:12]}/{tic[12:]}/{m.group(0)}", tries=2)
            if r.status_code == 200:
                return r.content
        except RuntimeError:
            pass
    return get(url, timeout=300).content


def tess_lightcurve(url: str, crowding: bool = False):
    return _read_fits(_tess_file(url), crowding)


def kepler_lightcurve(kepid: int, crowding: bool = False):
    """All long-cadence quarters, stitched. Returns (t, f, e, raw, n_quarters), with crowding=True also the
    aperture's target fraction on every cadence before n_quarters."""
    parts = [_read_fits(c, crowding) for c in _kepler_files(kepid)]
    parts = [p for p in parts if len(p[0])]
    if not parts:
        return *(np.array([]) for _ in range(5 if crowding else 4)), 0
    cols = [np.concatenate(x) for x in zip(*parts)]
    o = np.argsort(cols[0])
    return *(c[o] for c in cols), len(parts)


def lightcurves_near(ra: float, dec: float, radius_arcsec: float = 8.0) -> list[dict]:
    """SPOC / TESS-SPOC / Kepler light-curve files within radius of a position (for the Gaia dipper cross-check)."""
    from astropy import units as u
    from astropy.coordinates import SkyCoord
    from astroquery.mast import Observations
    obs = Observations.query_criteria(coordinates=SkyCoord(ra, dec, unit="deg"), radius=radius_arcsec * u.arcsec,
                                      dataproduct_type="timeseries",
                                      provenance_name=["SPOC", "TESS-SPOC", "Kepler"])
    if len(obs) == 0:
        return []
    prods = Observations.get_product_list(obs)
    out = []
    for p in prods:
        fn = str(p["productFilename"])
        if fn.endswith("_lc.fits") or fn.endswith("llc.fits") or fn.endswith("_llc.fits"):
            out.append({"file": fn, "url": MAST_DL + str(p["dataURI"]), "mission": str(p["obs_collection"])})
    return out


def read_url(url: str):
    return _read_fits(get(url, timeout=300).content)
