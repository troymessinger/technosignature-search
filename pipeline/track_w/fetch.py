"""Archive access for Track W.  Works from GitHub Actions (VizieR CDS/CfA mirrors, IRSA TAP and the IRSA ZTF
light-curve service); the Claude cloud container cannot reach these hosts.
"""
from __future__ import annotations

import io
import time

import numpy as np
import pandas as pd
import requests

from pipeline.track_d import tap

UA = {"User-Agent": "technosignature-search/track-w"}
# CDS itself answers 404 from GitHub Actions and the CfA mirror's database drops out for hours, so try the
# other official VizieR mirrors too.
VIZIER_MIRRORS = ["https://vizier.cfa.harvard.edu", "https://vizier.iucaa.in", "https://vizier.nao.ac.jp",
                  "https://vizier.idia.ac.za", "http://vizier.china-vo.org", "https://vizier.cds.unistra.fr"]
WD_CAT = "J/MNRAS/508/3877/maincat"  # Gentile Fusillo et al. 2021, Gaia EDR3 white dwarfs
P_WD_MIN = 0.75                      # the authors' recommended high-confidence cut (~359k objects)
WD_COLS = ["GaiaEDR3", "WDJname", "RAdeg", "DEdeg", "Plx", "e_Plx", "pmRA", "pmDE", "Pwd", "Gmag", "e_Gmag",
           "BPmag", "e_BPmag", "RPmag", "e_RPmag", "TeffH", "e_TeffH", "loggH", "MassH", "chisqH", "TeffHe",
           "chisqHe", "GLON", "GLAT", "meanAV"]
ALIASES = {"RA_ICRS": "RAdeg", "DE_ICRS": "DEdeg", "RAJ2000": "RAJ2000_vizier", "DEJ2000": "DEJ2000_vizier", "Source": "GaiaEDR3", "EDR3": "GaiaEDR3", "WDJ": "WDJname"}
WISE_EPOCH = 2010.5   # AllWISE mean epoch (approximate; the survey ran 2010.0-2011.1)
GAIA_EPOCH = 2016.0
ZTF_EPOCH = 2021.5
ZTF_LC = "https://irsa.ipac.caltech.edu/cgi-bin/ZTF/nph_light_curves"
SIMBAD_TAPS = ["https://simbad.harvard.edu/simbad/sim-tap/sync", "https://simbad.cds.unistra.fr/simbad/sim-tap/sync"]


def _vizier_tsv(text: str) -> pd.DataFrame:
    lines = [ln for ln in text.splitlines() if ln.strip() and not ln.startswith("#")]
    if not lines:
        return pd.DataFrame()
    hdr = lines[0].split("\t")
    body = "\n".join(lines[3:])  # skip the units and dashes lines
    if not body:
        return pd.DataFrame(columns=hdr)
    df = pd.read_csv(io.StringIO(body), sep="\t", header=None, names=hdr, dtype=str)
    return df


def _numeric(df: pd.DataFrame, keep_str=("WDJname",)) -> pd.DataFrame:
    for c in df.columns:
        if c not in keep_str:
            df[c] = pd.to_numeric(df[c].str.strip() if df[c].dtype == object else df[c], errors="coerce")
    return df


def white_dwarfs(u: dict, catalogue: str | None = None) -> tuple[pd.DataFrame, str]:
    """All high-confidence white dwarfs in a unit box.  Returns (table, source used).  `catalogue` is a local
    copy written by pipeline.track_w.catalogue; without it, VizieR is queried."""
    if catalogue:
        df = pd.read_csv(catalogue, dtype={"WDJname": str})
        df = df[(df.RAdeg >= u["ra0"]) & (df.RAdeg < u["ra1"]) & (df.DEdeg >= u["dec0"]) & (df.DEdeg < u["dec1"])]
        df = df[df.Pwd >= P_WD_MIN].dropna(subset=["GaiaEDR3"])
        df["GaiaEDR3"] = df["GaiaEDR3"].astype("int64")
        return df.reset_index(drop=True), "CDS archive maincat.dat.gz"
    # Select by a cone that covers the box (VizieR's own positional search, independent of column names), then
    # cut to the half-open box locally.  RA_ICRS/DE_ICRS are how VizieR labels the catalogue's RAdeg/DEdeg.
    ra_c, de_c, r_deg = covering_cone(u)
    params = {"-source": WD_CAT, "-out": ",".join(WD_COLS + ["RA_ICRS", "DE_ICRS"]), "-out.max": "unlimited",
              "-c": f"{ra_c:.4f} {de_c:+.4f}", "-c.rd": f"{r_deg:.4f}", "Pwd": f">={P_WD_MIN}"}
    last = None
    for attempt in range(4):
        for m in VIZIER_MIRRORS:
            try:
                r = requests.get(f"{m}/viz-bin/asu-tsv", params=params, timeout=300, headers=UA)
                r.raise_for_status()
                bad = [ln for ln in r.text.splitlines() if ln.startswith("#INFO") and "Error" in ln]
                if bad:
                    raise RuntimeError("; ".join(bad)[:300])
                df = _vizier_tsv(r.text).rename(columns=lambda c: ALIASES.get(c.strip(), c.strip()))
                if df.empty or not {"GaiaEDR3", "RAdeg", "DEdeg"} <= set(df.columns):
                    head = [ln for ln in r.text.splitlines() if ln.strip() and not ln.startswith("#")][:2]
                    raise RuntimeError(f"{len(df)} rows, header {list(df.columns)[:30]}; first lines {head}")
                df = _numeric(df[[c for c in WD_COLS if c in df.columns]].copy())
                for c in WD_COLS:   # a column VizieR leaves out becomes NaN instead of a KeyError downstream
                    if c not in df.columns:
                        df[c] = np.nan
                # the boxes are half-open, as in Track D, so a WD on a boundary is counted once
                df = df[(df.RAdeg >= u["ra0"]) & (df.RAdeg < u["ra1"]) & (df.DEdeg >= u["dec0"]) & (df.DEdeg < u["dec1"])]
                df["GaiaEDR3"] = df["GaiaEDR3"].astype("int64")
                missing = [c for c in WD_COLS if c not in df.columns]
                if missing:
                    print(f"VizieR {m}: columns not returned: {missing}")
                if "GLAT" not in df.columns or df["GLAT"].isna().all():
                    from astropy.coordinates import SkyCoord
                    gal = SkyCoord(df.RAdeg.to_numpy(), df.DEdeg.to_numpy(), unit="deg").galactic
                    df["GLON"], df["GLAT"] = gal.l.deg, gal.b.deg
                return df.reset_index(drop=True), m
            except Exception as e:
                last = f"{m}: {e}"
                print(f"VizieR retry: {last[-300:]}")
        time.sleep(120 * (attempt + 1))
    raise RuntimeError(last)


def covering_cone(u: dict) -> tuple[float, float, float]:
    """Centre and radius (deg) of a cone that contains the RA x Dec box, with a 0.2 deg margin."""
    if u["dec1"] >= 90.0 and u["ra1"] - u["ra0"] >= 360.0:
        return 0.0, 90.0, 90.0 - u["dec0"] + 0.2
    if u["dec0"] <= -90.0 and u["ra1"] - u["ra0"] >= 360.0:
        return 0.0, -90.0, u["dec1"] + 90.0 + 0.2
    ra_c = 0.5 * (u["ra0"] + u["ra1"])
    de_c = 0.5 * (u["dec0"] + u["dec1"])
    ras = np.linspace(u["ra0"], u["ra1"], 41)
    pts = [(r, d) for r in ras for d in (u["dec0"], u["dec1"])] + [(u["ra0"], d) for d in np.linspace(u["dec0"], u["dec1"], 11)] \
        + [(u["ra1"], d) for d in np.linspace(u["dec0"], u["dec1"], 11)]
    r = max(float(sep_arcsec(ra_c, de_c, a, b)) / 3600.0 for a, b in pts)
    return ra_c, de_c, r + 0.2


def propagate(df: pd.DataFrame, epoch: float) -> tuple[np.ndarray, np.ndarray]:
    """Linear proper-motion propagation of the Gaia (2016.0) position to `epoch`."""
    dt = epoch - GAIA_EPOCH
    pmra = np.nan_to_num(df["pmRA"].to_numpy(float))
    pmde = np.nan_to_num(df["pmDE"].to_numpy(float))
    dec = df["DEdeg"].to_numpy(float) + pmde * dt / 3.6e6
    ra = df["RAdeg"].to_numpy(float) + pmra * dt / 3.6e6 / np.cos(np.radians(df["DEdeg"].to_numpy(float)))
    return np.mod(ra, 360.0), dec


ALLWISE_X = """
SELECT u.wid, u.ra AS u_ra, u.dec AS u_dec, w.designation, w.ra, w.dec,
       w.w1mpro, w.w1sigmpro, w.w1snr, w.w2mpro, w.w2sigmpro, w.w2snr, w.w3mpro, w.w3sigmpro, w.w3snr,
       w.w4mpro, w.w4sigmpro, w.w4snr, w.nb, w.na, w.ph_qual, w.cc_flags, w.ext_flg, w.moon_lev, w.var_flg,
       w.j_m_2mass, w.j_msig_2mass, w.h_m_2mass, w.h_msig_2mass, w.k_m_2mass, w.k_msig_2mass
FROM allwise_p3as_psd AS w, TAP_UPLOAD.t AS u
WHERE CONTAINS(POINT('ICRS', w.ra, w.dec), CIRCLE('ICRS', u.ra, u.dec, {r_deg:.6f})) = 1
"""

GAIA_X = """
SELECT u.wid, u.ra AS u_ra, u.dec AS u_dec, g.source_id, g.ra, g.dec, g.phot_g_mean_mag, g.phot_rp_mean_mag
FROM gaia_dr3_source AS g, TAP_UPLOAD.t AS u
WHERE CONTAINS(POINT('ICRS', g.ra, g.dec), CIRCLE('ICRS', u.ra, u.dec, {r_deg:.6f})) = 1
"""


def sep_arcsec(ra1, dec1, ra2, dec2):
    ra1, dec1, ra2, dec2 = (np.radians(np.asarray(x, float)) for x in (ra1, dec1, ra2, dec2))
    c = np.sin(dec1) * np.sin(dec2) + np.cos(dec1) * np.cos(dec2) * np.cos(ra1 - ra2)
    return np.degrees(np.arccos(np.clip(c, -1, 1))) * 3600.0


def _xmatch(adql: str, wd: pd.DataFrame, ra, dec, chunk=4000) -> pd.DataFrame:
    out = []
    for i in range(0, len(wd), chunk):
        up = pd.DataFrame({"wid": wd["GaiaEDR3"].to_numpy()[i:i + chunk], "ra": ra[i:i + chunk], "dec": dec[i:i + chunk]})
        out.append(tap.query(adql, upload=up, timeout_s=2400))
    df = pd.concat(out, ignore_index=True) if out else pd.DataFrame()
    if len(df):
        df["sep_arcsec"] = sep_arcsec(df.u_ra, df.u_dec, df.ra, df.dec)
    return df


def allwise(wd: pd.DataFrame, radius_arcsec: float = 6.0, offset_arcsec: float = 0.0) -> pd.DataFrame:
    """Every AllWISE source within `radius_arcsec` of each white dwarf's position at the AllWISE epoch.
    `offset_arcsec` shifts every position north: a control sample that measures chance alignments."""
    ra, dec = propagate(wd, WISE_EPOCH)
    dec = np.clip(dec + offset_arcsec / 3600.0, -90.0, 90.0)
    return _xmatch(ALLWISE_X.format(r_deg=radius_arcsec / 3600.0), wd, ra, dec)


def gaia_neighbours(wd: pd.DataFrame, radius_arcsec: float = 8.0) -> pd.DataFrame:
    """Gaia DR3 sources within `radius_arcsec` of each white dwarf (both at epoch 2016.0), the WD itself removed."""
    if wd.empty:
        return pd.DataFrame(columns=["wid", "source_id", "phot_g_mean_mag", "phot_rp_mean_mag", "sep_arcsec"])
    g = _xmatch(GAIA_X.format(r_deg=radius_arcsec / 3600.0), wd, wd["RAdeg"].to_numpy(float), wd["DEdeg"].to_numpy(float))
    if len(g):
        g = g[g.source_id.astype("int64") != g.wid.astype("int64")]
    return g


def ztf_lightcurve(ra: float, dec: float, radius_arcsec: float = 1.5) -> pd.DataFrame:
    """ZTF DR light curve (all filters) within `radius_arcsec`; good-quality epochs only (catflags == 0)."""
    params = {"POS": f"CIRCLE {ra:.6f} {dec:.6f} {radius_arcsec / 3600:.6f}", "FORMAT": "csv",
              "BAD_CATFLAGS_MASK": "65535"}
    last = None
    for attempt in range(3):
        try:
            r = requests.get(ZTF_LC, params=params, timeout=180, headers=UA)
            r.raise_for_status()
            if r.text.lstrip().startswith("<"):
                raise RuntimeError(r.text[:200])
            df = pd.read_csv(io.StringIO(r.text))
            return df
        except Exception as e:
            last = e
            time.sleep(10 * (attempt + 1))
    raise RuntimeError(f"ZTF light curve failed: {last}")


def simbad_cone(ra: float, dec: float, r_arcsec: float = 5.0) -> dict:
    q = ("SELECT basic.main_id, basic.otype, basic.sp_type, basic.nbref, "
         f"DISTANCE(POINT('ICRS', ra, dec), POINT('ICRS', {ra:.6f}, {dec:.6f})) * 3600 AS sep FROM basic "
         f"WHERE CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {ra:.6f}, {dec:.6f}, {r_arcsec / 3600:.6f})) = 1 "
         "ORDER BY sep")
    errs = {}
    for u in SIMBAD_TAPS:
        try:
            r = requests.post(u, data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q},
                              timeout=40, headers=UA)
            if not r.ok or r.text.lstrip().startswith("<"):
                raise RuntimeError(f"HTTP {r.status_code}: {r.text[-200:]}")
            df = pd.read_csv(io.StringIO(r.text))
            return {"rows": df.head(5).to_dict(orient="records")}
        except Exception as e:
            errs[u] = str(e)[-200:]
    return {"error": errs}


CONE_MIRRORS = ["https://vizier.cfa.harvard.edu", "http://vizier.china-vo.org"]  # the ones that answered from Actions


def vizier_cone(cat: str, ra: float, dec: float, r_arcsec: float) -> dict:
    last = None
    for m in CONE_MIRRORS:
        try:
            r = requests.get(f"{m}/viz-bin/asu-tsv", params={"-source": cat, "-c": f"{ra:.6f} {dec:+.6f}",
                             "-c.rs": r_arcsec, "-out.max": 5, "-out.add": "_r", "-sort": "_r"}, timeout=30, headers=UA)
            r.raise_for_status()
            bad = [ln for ln in r.text.splitlines() if ln.startswith("#INFO") and "Error" in ln]
            if bad:
                raise RuntimeError("; ".join(bad)[:200])
            df = _vizier_tsv(r.text)
            return {"n": len(df), "rows": df.head(2).to_dict(orient="records")}
        except Exception as e:
            last = f"{m}: {e}"
    return {"error": str(last)[-300:]}
