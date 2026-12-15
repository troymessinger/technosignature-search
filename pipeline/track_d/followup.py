"""Deep archival follow-up of one Track D source (run from GitHub Actions; the container can't reach archives).

Each check is independent and records either its result or the error, so one archive being down
never hides the others.  Output: results/track_d/followup/<designation>.json plus image cutouts.

  python -m pipeline.track_d.followup J093730.45+754515.7 --ra 144.376889 --dec 75.754386
"""
from __future__ import annotations

import argparse
import concurrent.futures as cf
import datetime as dt
import io
import json
import math
import pathlib
import time
import traceback

import numpy as np
import pandas as pd
import requests

from pipeline.track_d import tap

ROOT = pathlib.Path(__file__).resolve().parents[2]
OUT = ROOT / "results" / "track_d" / "followup"
UA = {"User-Agent": "technosignature-search/track-d-followup"}
DATALAB = "https://datalab.noirlab.edu/tap/sync"
SIMBAD_TAPS = ["https://simbad.cds.unistra.fr/simbad/sim-tap/sync", "https://simbad.harvard.edu/simbad/sim-tap/sync"]
VIZIER_MIRRORS = ["https://vizier.cds.unistra.fr", "https://vizier.cfa.harvard.edu"]
NED_TAP = "https://ned.ipac.caltech.edu/tap/sync"
PIX_SR = (6.15 / 206264.806) ** 2  # one SPHEREx pixel

# VizieR catalogues: (id, radius arcsec, what it tests)
VIZIER = [
    ("VIII/65/nvss", 30, "NVSS 1.4 GHz radio"), ("J/ApJS/255/30/comp", 10, "VLASS epoch 1 3 GHz radio"),
    ("VIII/62/wenss", 30, "WENSS 325 MHz radio"), ("J/A+A/598/A78/table3", 25, "TGSS 150 MHz radio"),
    ("J/A+A/659/A1/catalog", 10, "LoTSS DR2 144 MHz radio"), ("VII/294/catalog", 5, "Milliquas QSO/AGN"),
    ("II/349/ps1", 3, "Pan-STARRS1 DR1"), ("II/297/irc", 15, "AKARI IRC 9/18 um"), ("II/298/fis", 40, "AKARI FIS 65-160 um"),
    ("II/125/main", 60, "IRAS PSC"), ("II/156A/main", 60, "IRAS FSC"), ("J/A+A/588/A103/cat2rxs", 30, "ROSAT 2RXS X-ray"),
    ("J/MNRAS/458/3479/clasyso", 5, "Marton+2016 WISE YSO candidates"), ("J/ApJS/234/23/r90cat", 5, "Assef+2018 WISE AGN R90"),
    ("J/ApJS/253/7/table4", 3600, "Kirkpatrick+2021 nearby brown dwarfs (1 deg)"), ("II/365/catwise", 5, "CatWISE2020"),
    ("VIII/100/gleamegc", 120, "GLEAM radio"), ("J/A+A/657/A138/pccs2", 300, "Planck"),
    ("II/335/gal_ais", 5, "GALEX GR6/7 AIS UV (activity)"), ("J/A+A/682/A34/erass1-m", 30, "eROSITA eRASS1 X-ray (activity)"),
    ("II/319/las9", 5, "UKIDSS LAS DR9 near-IR"), ("V/154/sdss16", 5, "SDSS DR16 photometry/spectra"),
    ("II/363/unwise", 5, "unWISE catalogue W1/W2"),
]


def _csv(text):
    return pd.read_csv(io.StringIO(text))


def rows(df, n=20):
    return json.loads(df.head(n).to_json(orient="records"))


def irsa(adql):
    return tap.query(adql, timeout_s=900)


def cone(table, ra, dec, r_arcsec, cols="*", top=50):
    return irsa(f"SELECT TOP {top} {cols} FROM {table} WHERE CONTAINS(POINT('ICRS', ra, dec), "
                f"CIRCLE('ICRS', {ra:.6f}, {dec:.6f}, {r_arcsec / 3600:.6f})) = 1")


def sep_arcsec(ra1, dec1, ra2, dec2):
    ra1, dec1, ra2, dec2 = map(np.radians, (ra1, dec1, ra2, dec2))
    c = np.sin(dec1) * np.sin(dec2) + np.cos(dec1) * np.cos(dec2) * np.cos(ra1 - ra2)
    return np.degrees(np.arccos(np.clip(c, -1, 1))) * 3600


# ---------------------------------------------------------------- checks
def check_allwise(ra, dec):
    df = cone("allwise_p3as_psd", ra, dec, 15)
    df["sep"] = sep_arcsec(ra, dec, df.ra, df.dec)
    return {"n_within_15arcsec": len(df), "rows": rows(df.sort_values("sep"))}


def check_catwise_pm(ra, dec):
    df = cone("catwise_2020", ra, dec, 5)
    df["sep"] = sep_arcsec(ra, dec, df.ra, df.dec)
    out = {"rows": rows(df.sort_values("sep"))}
    # Control: WISE 0855-0714, the coldest known brown dwarf (~8"/yr); its CatWISE pm shows what a nearby cold BD looks like.
    ctl = cone("catwise_2020", 133.7865, -7.2440, 90, top=200)
    if len(ctl):
        ctl["w1w2"] = ctl.w1mpro - ctl.w2mpro
        out["control_wise0855"] = rows(ctl.sort_values("w1w2", ascending=False), 1)
    return out


def check_neowise(ra, dec):
    df = cone("neowiser_p1bs_psd", ra, dec, 3,
              cols="mjd, ra, dec, w1mpro, w1sigmpro, w2mpro, w2sigmpro, qual_frame, cc_flags, moon_masked, saa_sep",
              top=5000)
    mep = cone("allwise_p3as_mep", ra, dec, 3, cols="mjd, w1mpro_ep, w1sigmpro_ep, w2mpro_ep, w2sigmpro_ep", top=2000)
    mep = mep.rename(columns={"w1mpro_ep": "w1mpro", "w1sigmpro_ep": "w1sigmpro", "w2mpro_ep": "w2mpro",
                              "w2sigmpro_ep": "w2sigmpro"})
    good = df[(df.qual_frame > 0)] if "qual_frame" in df else df
    allp = pd.concat([mep.assign(src="allwise_mep"), good.assign(src="neowise")], ignore_index=True)
    return {"n_neowise": len(df), "n_neowise_good": len(good), "n_allwise_mep": len(mep),
            "seasons": season_stats(allp)}


def season_stats(df, gap_days=50.0):
    """Bin single exposures into visits (WISE sees a point every ~6 months for ~1-2 days)."""
    if df.empty:
        return []
    df = df.sort_values("mjd").reset_index(drop=True)
    vid = np.concatenate([[0], np.cumsum(np.diff(df.mjd.to_numpy()) > gap_days)])
    out = []
    for _, g in df.groupby(vid):
        rec = {"mjd": round(float(g.mjd.mean()), 2), "n": int(len(g))}
        for b in ("w1", "w2"):
            m = g[f"{b}mpro"].dropna()
            if len(m):
                rec[b] = round(float(m.median()), 3)
                rec[f"{b}_err"] = round(float(1.253 * m.std(ddof=1) / math.sqrt(len(m))) if len(m) > 1 else float("nan"), 3)
        out.append(rec)
    return out


def check_2mass_gaia(ra, dec):
    tm = cone("fp_psc", ra, dec, 10, cols="ra, dec, j_m, h_m, k_m, ph_qual")
    g = cone("gaia_dr3_source", ra, dec, 10, cols="source_id, ra, dec, phot_g_mean_mag, parallax, pmra, pmdec")
    for d in (tm, g):
        if len(d):
            d["sep"] = sep_arcsec(ra, dec, d.ra, d.dec)
    return {"twomass_within_10": rows(tm), "gaia_within_10": rows(g)}


def check_irsa_far_ir(ra, dec):
    """Find IRSA tables for AKARI, IRAS, Herschel, Spitzer, Planck in TAP_SCHEMA, then cone each."""
    sch = irsa("SELECT table_name FROM TAP_SCHEMA.tables")
    names = [t for t in sch.table_name.astype(str)
             if any(k in t.lower() for k in ("akari", "iras", "herschel", "hppsc", "spsc", "seip", "slphot", "planck",
                                             "spherex", "mipsgal", "swire", "unwise"))
             and "planck_toi" not in t.lower() and "." not in t]  # skip Planck time-ordered data and image tables
    out = {"tables_found": names, "matches": {}, "errors": {}}
    for t in names:
        r = 60 if "iras" in t.lower() or "planck" in t.lower() else 20
        try:
            df = cone(t, ra, dec, r, top=10)
            if len(df):
                out["matches"][t] = rows(df, 5)
        except Exception as e:  # many tables have no ra/dec columns; record and move on
            out["errors"][t] = str(e)[-200:]
    return out


def check_legacy(ra, dec):
    q = ("SELECT ra, dec, type, mag_g, mag_r, mag_i, mag_z, mag_w1, mag_w2, mag_w3, mag_w4, psfdepth_g, psfdepth_r, "
         "psfdepth_i, psfdepth_z, nobs_g, nobs_r, nobs_i, nobs_z, maskbits, fitbits, brick_primary FROM ls_dr10.tractor "
         f"WHERE 't' = q3c_radial_query(ra, dec, {ra:.6f}, {dec:.6f}, {30 / 3600:.6f})")
    for attempt in range(5):
        r = requests.post(DATALAB, data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q}, timeout=180)
        if r.ok and not r.text.lstrip().startswith("<") and "Exception" not in r.text[:300]:
            break
        time.sleep(60)
    else:
        return legacy_viewer(ra, dec, f"Data Lab failed: {r.text[-150:]}")
    df = _csv(r.text)
    df["sep"] = sep_arcsec(ra, dec, df.ra, df.dec)
    df = df.sort_values("sep")
    depth = {}
    for b in "griz":  # psfdepth is the 5-sigma point-source inverse variance (nanomaggies^-2) at that spot
        v = df[f"psfdepth_{b}"].replace(0, np.nan).dropna() if f"psfdepth_{b}" in df else pd.Series(dtype=float)
        if len(v):
            depth[b] = round(float(22.5 - 2.5 * np.log10(5 / np.sqrt(v.median()))), 2)
    return {"n_within_30": len(df), "nearest": rows(df, 12), "psf_depth_5sigma_AB": depth}


def legacy_viewer(ra, dec, why):
    """Fallback: the Legacy Survey viewer's DR10 catalogue for a 60-arcsec box."""
    d = 30 / 3600
    dra = d / math.cos(math.radians(dec))
    u = (f"https://www.legacysurvey.org/viewer/ls-dr10/cat.json?ralo={ra - dra}&rahi={ra + dra}"
         f"&declo={dec - d}&dechi={dec + d}")
    r = requests.get(u, timeout=120, headers=UA)
    r.raise_for_status()
    j = r.json()
    df = pd.DataFrame(j["rd"], columns=["ra", "dec"]) if "rd" in j else pd.DataFrame()
    for k in ("type", "fluxes", "sourceid"):
        if k in j and len(j[k]) == len(df):
            df[k] = [json.dumps(x) if isinstance(x, (dict, list)) else x for x in j[k]]
    if len(df):
        df["sep"] = sep_arcsec(ra, dec, df.ra, df.dec)
        df = df.sort_values("sep")
    return {"via": "legacysurvey.org viewer cat.json", "why": why, "n_in_60arcsec_box": len(df),
            "keys": list(j.keys()), "nearest": rows(df, 12)}


def check_panstarrs(ra, dec):
    out = {}
    for kind in ("mean", "stack"):
        u = (f"https://catalogs.mast.stsci.edu/api/v0.1/panstarrs/dr2/{kind}.csv?ra={ra}&dec={dec}"
             f"&radius={5 / 3600}&nDetections.gte=1")
        r = requests.get(u, timeout=120, headers=UA)
        r.raise_for_status()
        df = _csv(r.text) if r.text.strip() else pd.DataFrame()
        if len(df):
            df["sep"] = sep_arcsec(ra, dec, df.raMean if "raMean" in df else df.raStack,
                                   df.decMean if "decMean" in df else df.decStack)
        out[kind] = {"n_within_5": len(df), "rows": rows(df.sort_values("sep") if len(df) else df, 5)}
    return out


def check_simbad(ra, dec):
    q = ("SELECT basic.main_id, basic.otype, basic.ra, basic.dec, basic.nbref, "
         f"DISTANCE(POINT('ICRS', ra, dec), POINT('ICRS', {ra:.6f}, {dec:.6f})) * 3600 AS sep FROM basic "
         f"WHERE CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {ra:.6f}, {dec:.6f}, {60 / 3600:.6f})) = 1 ORDER BY sep")
    errs = {}
    for u in SIMBAD_TAPS:
        try:
            r = requests.post(u, data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q},
                              timeout=240, headers=UA)
            if not r.ok or r.text.lstrip().startswith("<"):
                raise RuntimeError(f"HTTP {r.status_code}: {r.text[-200:]}")
            df = _csv(r.text)
            return {"server": u, "n_within_60": len(df), "rows": rows(df, 20)}
        except Exception as e:
            errs[u] = str(e)[-300:]
    raise RuntimeError(json.dumps(errs))


def check_ned(ra, dec):
    q = ("SELECT prefname, pretype, ra, dec, z, n_crossref FROM NEDTAP.objdir WHERE CONTAINS(POINT('ICRS', ra, dec), "
         f"CIRCLE('ICRS', {ra:.6f}, {dec:.6f}, {30 / 3600:.6f})) = 1")
    r = requests.post(NED_TAP, data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q},
                      timeout=120, headers=UA)
    if not r.ok or r.text.lstrip().startswith("<"):
        import re
        msg = re.findall(r"QUERY_STATUS\" value=\"ERROR\">([^<]*)", r.text)
        try:
            from astroquery.ipac.ned import Ned
            from astropy.coordinates import SkyCoord
            import astropy.units as u
            t = Ned.query_region(SkyCoord(ra, dec, unit="deg"), radius=30 * u.arcsec).to_pandas()
            return {"via": "astroquery", "tap_error": msg[:1], "n_within_30": len(t),
                    "rows": rows(t.sort_values("Separation") if "Separation" in t else t, 20)}
        except Exception as e:
            raise RuntimeError(f"NED TAP HTTP {r.status_code}: {msg[:1]}; astroquery: {e}")
    df = _csv(r.text)
    if len(df):
        df["sep"] = sep_arcsec(ra, dec, df.ra, df.dec)
    return {"n_within_30": len(df), "rows": rows(df.sort_values("sep") if len(df) else df, 20)}


def vizier_cone(cat, ra, dec, r_arcsec):
    last = None
    for m in VIZIER_MIRRORS:
        try:
            r = requests.get(f"{m}/viz-bin/asu-tsv", params={"-source": cat, "-c": f"{ra:.6f} {dec:+.6f}",
                             "-c.rs": r_arcsec, "-out.max": 50, "-out.add": "_r", "-out.all": "",
                             "-sort": "_r"}, timeout=90, headers=UA)
            r.raise_for_status()
            bad = [ln for ln in r.text.splitlines() if ln.startswith("#INFO") and "Error" in ln]
            if bad:
                raise RuntimeError("; ".join(bad)[:300])
            lines = [ln for ln in r.text.splitlines() if ln and not ln.startswith("#")]
            if not lines:
                return {"mirror": m, "n": 0, "rows": []}
            hdr, data = lines[0].split("\t"), [ln.split("\t") for ln in lines[3:]]  # skip units and dashes
            return {"mirror": m, "n": len(data), "rows": [dict(zip(hdr, d)) for d in data[:5]]}
        except Exception as e:
            last = f"{m}: {e}"
    raise RuntimeError(last)


def check_vizier(ra, dec):
    out = {}
    for cat, r, what in VIZIER:
        try:
            out[cat] = {"what": what, "radius_arcsec": r, **vizier_cone(cat, ra, dec, r)}
        except Exception as e:
            out[cat] = {"what": what, "radius_arcsec": r, "error": str(e)[-300:]}
    return out


def check_vizier_all(ra, dec):
    """Every VizieR table with a row within 5 arcsec (literature check)."""
    from astroquery.vizier import Vizier
    from astropy.coordinates import SkyCoord
    import astropy.units as u
    last = None
    for m in VIZIER_MIRRORS:
        try:
            v = Vizier(row_limit=5, columns=["*", "_r"], timeout=600)
            v.VIZIER_SERVER = m.replace("https://", "")
            res = v.query_region(SkyCoord(ra, dec, unit="deg"), radius=5 * u.arcsec)
            return {"mirror": m, "tables": {k: {"n": len(t), "min_r": float(np.min(t["_r"])) if "_r" in t.colnames else None}
                                            for k, t in res.items()}}
        except Exception as e:
            last = f"{m}: {e}"
    raise RuntimeError(last)


def check_images(ra, dec, desig):
    OUT.mkdir(parents=True, exist_ok=True)
    got = {}
    for name, layer, pix in (("ls-dr10", "ls-dr10", 0.262), ("unwise-neo7", "unwise-neo7", 2.75), ("ls-dr10-wide", "ls-dr10", 1.0)):
        u = f"https://www.legacysurvey.org/viewer/cutout.jpg?ra={ra}&dec={dec}&layer={layer}&pixscale={pix}&size=256"
        try:
            r = requests.get(u, timeout=120, headers=UA)
            r.raise_for_status()
            p = OUT / f"{desig}_{name}.jpg"
            p.write_bytes(r.content)
            got[name] = p.name
        except Exception as e:
            got[name] = f"error: {e}"
    return got


# ---------------------------------------------------------------- SPHEREx
def wave_at(hdul, x, y):
    """Central wavelength and bandwidth (um) at 0-based pixel (x, y), from the WCS-WAVE lookup table."""
    try:
        from astropy.wcs import WCS
        w = WCS(hdul["IMAGE"].header, fobj=hdul, key="W")
        lam = w.pixel_to_world_values(x, y)
        lam = float(np.ravel(lam)[0])
        if 0.5 < lam < 6:
            return lam, float("nan"), "wcs_tab"
    except Exception:
        pass
    t = hdul["WCS-WAVE"].data
    X, Y, V = np.ravel(t["X"][0]), np.ravel(t["Y"][0]), np.asarray(t["VALUES"][0])
    V = V.reshape(len(Y), len(X), -1) if V.size == len(X) * len(Y) * 2 else V
    from scipy.interpolate import RegularGridInterpolator
    # header CRPIX?W tells where the table's pixel grid sits relative to this (possibly cut-out) image
    h = hdul["IMAGE"].header
    xo, yo = x + 1 - h.get("CRPIX1W", 1.0), y + 1 - h.get("CRPIX2W", 1.0)
    f = RegularGridInterpolator((Y, X), V, bounds_error=False, fill_value=None)
    lam, bw = f([[yo, xo]])[0][:2]
    return float(lam), float(bw), "table"


def aperture(img, var, flags, x, y, r_ap=2.0, r_in=4.0, r_out=7.0):
    """Background-subtracted aperture sum (MJy/sr summed over pixels) and its error."""
    yy, xx = np.indices(img.shape)
    rr = np.hypot(xx - x, yy - y)
    ap, an = rr <= r_ap, (rr >= r_in) & (rr <= r_out)
    good = np.isfinite(img)
    an &= good & (flags == 0) if flags is not None else good
    if ap.sum() == 0 or an.sum() < 8:
        return np.nan, np.nan, -1
    bkg = np.nanmedian(img[an])
    s = np.nansum(img[ap & good] - bkg)
    e = math.sqrt(np.nansum(var[ap & good]) + ap.sum() ** 2 * np.nanvar(img[an]) / an.sum()) if var is not None else np.nan
    fl = int(np.bitwise_or.reduce(flags[ap].astype(np.int64))) if flags is not None else 0
    return s, e, fl


def datalink_this(url):
    """Resolve an IRSA DataLink URL to the primary file (semantics #this)."""
    from astropy.io.votable import parse_single_table
    r = requests.get(url, timeout=120, headers=UA)
    r.raise_for_status()
    t = parse_single_table(io.BytesIO(r.content)).to_table(use_names_over_ids=True)
    cols = {c.lower(): c for c in t.colnames}
    sem, acc = cols.get("semantics"), cols.get("access_url")
    if not sem or not acc:
        raise RuntimeError(f"datalink columns {t.colnames}")
    for row in t:
        if str(row[sem]).strip() == "#this" and str(row[acc]).startswith("http"):
            return str(row[acc])
    raise RuntimeError(f"no #this link among {[str(x) for x in t[sem]]}")


def spherex_one(url, ra, dec):
    from astropy.io import fits
    from astropy.wcs import WCS
    if "datalink" in url:
        url = datalink_this(url)
    r = requests.get(url + ("&" if "?" in url else "?") + f"center={ra},{dec}&size=0.03", timeout=180, headers=UA)
    r.raise_for_status()
    with fits.open(io.BytesIO(r.content)) as h:
        img = h["IMAGE"].data.astype(float)
        var = h["VARIANCE"].data.astype(float) if "VARIANCE" in h else None
        flg = h["FLAGS"].data if "FLAGS" in h else None
        x, y = (float(np.ravel(v)[0]) for v in WCS(h["IMAGE"].header).world_to_pixel_values(ra, dec))
        if not (2 <= x < img.shape[1] - 2 and 2 <= y < img.shape[0] - 2):
            return None
        lam, bw, how = wave_at(h, float(x), float(y))
        s, e, fl = aperture(img, var, flg, float(x), float(y))
        cflag = int(flg[int(round(y)), int(round(x))]) if flg is not None else 0
    k = PIX_SR * 1e6 * 1e3  # MJy/sr * sr -> Jy -> mJy
    return {"lam_um": round(lam, 4), "bw_um": round(bw, 4) if bw == bw else None, "flux_mJy_raw": s * k,
            "err_mJy_raw": e * k, "ap_flags": fl, "centre_flag": cflag, "wave_from": how}


def check_spherex(ra, dec, max_images=400):
    """SPHEREx L2 spectral images covering the position (IRSA TAP spherex.obscore), aperture photometry on cutouts."""
    out = {}
    df = irsa("SELECT * FROM spherex.obscore WHERE CONTAINS(POINT('ICRS', "
              f"{ra:.6f}, {dec:.6f}), s_region) = 1")
    out["n_obscore_rows"] = len(df)
    out["columns"] = list(df.columns)
    for c in ("obs_collection", "dataproduct_subtype", "obs_intent", "dataproduct_type"):
        if c in df:
            out[f"counts_{c}"] = {str(k): int(v) for k, v in df[c].value_counts().items()}
    if "obs_intent" in df:
        df = df[df.obs_intent.astype(str).str.lower().isin(["science", "nan"])]
    if "dataproduct_subtype" in df and df.dataproduct_subtype.astype(str).str.contains("spectral_image").any():
        df = df[df.dataproduct_subtype.astype(str).str.contains("spectral_image", na=False)]
    urls = [u for u in df.access_url.dropna().astype(str)] if "access_url" in df else []
    out["example_urls"] = urls[:3]
    urls = list(dict.fromkeys(urls))[:max_images]
    pts, errs = [], []
    with cf.ThreadPoolExecutor(6) as ex:
        for f in cf.as_completed([ex.submit(spherex_one, u, ra, dec) for u in urls]):
            try:
                p = f.result()
                if p:
                    pts.append(p)
            except Exception as e:
                errs.append(f"{type(e).__name__}: {str(e)[-150:]} @ {traceback.extract_tb(e.__traceback__)[-1].lineno}")
    out.update(n_images=len(urls), n_points=len(pts), n_errors=len(errs), first_errors=list(dict.fromkeys(errs))[:5])
    pts.sort(key=lambda p: p["lam_um"])
    out["points"] = pts
    out["binned"] = bin_spectrum(pts)
    return out


SOURCE_BIT = 1 << 21  # SPHEREx FLAGS bit set on pixels at catalogued sources; informational, not a defect


def clean(p):
    return p["ap_flags"] >= 0 and (p["ap_flags"] & ~SOURCE_BIT) == 0


def bin_spectrum(pts, edges=None):
    """Inverse-variance weighted fluxes in wavelength bins, using clean apertures only."""
    good = [p for p in pts if clean(p) and p["err_mJy_raw"] == p["err_mJy_raw"] and p["err_mJy_raw"] > 0]
    edges = edges or [0.75, 1.0, 1.25, 1.5, 1.75, 2.0, 2.25, 2.5, 2.75, 2.95, 3.15, 3.25, 3.35, 3.45, 3.7, 3.95, 4.15,
                      4.25, 4.35, 4.6, 4.8, 5.0]
    out = []
    for lo, hi in zip(edges[:-1], edges[1:]):
        sel = [p for p in good if lo <= p["lam_um"] < hi]
        if not sel:
            continue
        w = np.array([1 / p["err_mJy_raw"] ** 2 for p in sel])
        f = np.array([p["flux_mJy_raw"] for p in sel])
        out.append({"lo": lo, "hi": hi, "n": len(sel), "flux_mJy_raw": round(float((w * f).sum() / w.sum()), 4),
                    "err_mJy_raw": round(float(1 / math.sqrt(w.sum())), 4)})
    return out


def check_dust(ra, dec):
    """Foreground dust column (IRSA Galactic Dust Reddening service: SFD and Schlafly & Finkbeiner 2011)."""
    import re
    r = requests.get("https://irsa.ipac.caltech.edu/cgi-bin/DUST/nph-dust",
                     params={"locstr": f"{ra:.6f} {dec:+.6f} equ j2000", "regSize": 5.0}, timeout=120, headers=UA)
    r.raise_for_status()
    out = {}
    for tag in ("refPixelValueSFD", "meanValueSFD", "maxValueSFD", "refPixelValueSandF", "meanValueSandF", "maxValueSandF"):
        m = re.findall(rf"<{tag}>\s*([^<]+)</{tag}>", r.text)
        if m:
            out[tag] = " ".join(m[0].split())
    m = re.findall(r"<ext>.*?<desc>([^<]*)</desc>.*?<refPixelValue>([^<]*)</refPixelValue>.*?<meanValue>([^<]*)</meanValue>"
                   r".*?<maxValue>([^<]*)</maxValue>", r.text, re.S)
    out["sections"] = [[" ".join(x.split()) for x in t] for t in m]
    if not out["sections"] and len(out) == 1:
        out["raw"] = r.text[:1500]
    return out


def check_spherex_control(ra, dec):
    """Same SPHEREx photometry on nearby 2MASS stars, to show whether a spectral feature is instrumental."""
    tm = cone("fp_psc", ra, dec, 600, cols="ra, dec, j_m, k_m, ph_qual", top=500)
    tm = tm[(tm.k_m > 10.5) & (tm.k_m < 12.5)].copy()
    tm["sep"] = sep_arcsec(ra, dec, tm.ra, tm.dec)
    out = {}
    for _, s in tm.sort_values("sep").head(2).iterrows():
        sp = check_spherex(float(s.ra), float(s.dec), max_images=400)
        out[f"{s.ra:.5f}{s.dec:+.5f}"] = {"k_m": float(s.k_m), "j_m": float(s.j_m), "sep_arcsec": float(s.sep),
                                          "n_points": sp["n_points"], "points": sp["points"]}
    return out


GAIA_TAP = "https://gea.esac.esa.int/tap-server/tap/sync"


def gaia_nearest(ra, dec, r_arcsec=3.0):
    q = ("SELECT TOP 1 g.source_id, g.ra, g.dec, g.pmra, g.pmdec, g.parallax, g.parallax_over_error, g.ruwe, "
         "g.ipd_frac_multi_peak, g.ipd_gof_harmonic_amplitude, g.non_single_star, g.duplicated_source, g.phot_g_mean_mag, "
         "g.bp_rp, g.phot_bp_rp_excess_factor, g.radial_velocity, g.phot_variable_flag, g.has_xp_continuous, "
         "g.has_epoch_photometry, a.teff_gspphot, a.logg_gspphot, a.mh_gspphot, a.spectraltype_esphs, "
         "a.classlabel_espels, a.ew_espels_halpha, a.ew_espels_halpha_uncertainty, a.activityindex_espcs, "
         "a.activityindex_espcs_uncertainty, a.classprob_dsc_combmod_star, a.flags_espels, "
         f"DISTANCE(POINT('ICRS', g.ra, g.dec), POINT('ICRS', {ra:.6f}, {dec:.6f})) * 3600 AS sep "
         "FROM gaiadr3.gaia_source AS g LEFT JOIN gaiadr3.astrophysical_parameters AS a USING (source_id) "
         f"WHERE CONTAINS(POINT('ICRS', g.ra, g.dec), CIRCLE('ICRS', {ra:.6f}, {dec:.6f}, {r_arcsec / 3600:.6f})) = 1 "
         "ORDER BY sep")
    last = None
    for _ in range(3):
        r = requests.post(GAIA_TAP, data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q},
                          timeout=300, headers=UA)
        if r.ok and not r.text.lstrip().startswith("<"):
            df = _csv(r.text)
            if len(df):
                return rows(df, 1)[0]
            raise RuntimeError("no Gaia DR3 source within 3 arcsec")
        last = f"HTTP {r.status_code}: {r.text[-200:]}"
        time.sleep(60)
    raise RuntimeError(last)


def check_gaia_star(ra, dec):
    """The star's own Gaia DR3 properties: astrometric binarity hints, H-alpha (ESP-ELS), activity index (ESP-CS)."""
    g = gaia_nearest(ra, dec)
    vs = None
    if g.get("phot_variable_flag") == "VARIABLE":
        r = requests.post(GAIA_TAP, data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY":
                          f"SELECT * FROM gaiadr3.vari_summary WHERE source_id = {g['source_id']}"}, timeout=300, headers=UA)
        vs = rows(_csv(r.text), 1) if r.ok and not r.text.lstrip().startswith("<") else r.text[-200:]
    return {"gaia": g, "vari_summary": vs}


def _ibe_cutout(ra, dec, band, size_arcsec):
    from astropy.io import fits
    s = requests.get("https://irsa.ipac.caltech.edu/ibe/search/wise/allwise/p3am_cdd",
                     params={"POS": f"{ra:.6f},{dec:.6f}", "columns": "coadd_id,band", "ct": "csv"}, timeout=120, headers=UA)
    s.raise_for_status()
    t = _csv(s.text)
    cid = str(t[t.band == band].coadd_id.iloc[0])
    u = (f"https://irsa.ipac.caltech.edu/ibe/data/wise/allwise/p3am_cdd/{cid[:2]}/{cid[:4]}/{cid}/{cid}-w{band}-int-3.fits")
    r = requests.get(u, params={"center": f"{ra:.6f},{dec:.6f}", "size": f"{size_arcsec}arcsec", "gzip": "false"},
                     timeout=300, headers=UA)
    r.raise_for_status()
    h = fits.open(io.BytesIO(r.content))
    return cid, h[0].data.astype(float), h[0].header


def check_wise_centroid(ra, dec):
    """Free-centre PSF fits in AllWISE Atlas W1-W4 images vs the Gaia star (propagated to the WISE epoch).

    A blend with a background source would pull the W3/W4 centre off the star while W1 stays on it."""
    from astropy.wcs import WCS
    from pipeline.track_d import centroid as cen
    g = gaia_nearest(ra, dec)
    dt_yr = 2010.5 - 2016.0  # AllWISE W3/W4 data: cryogenic mission, 2010
    sra = g["ra"] + (g["pmra"] or 0) * dt_yr / 3.6e6 / math.cos(math.radians(g["dec"]))
    sdec = g["dec"] + (g["pmdec"] or 0) * dt_yr / 3.6e6
    out = {"gaia_source_id": str(g["source_id"]), "star_radec_2010p5": [sra, sdec], "bands": {}}
    fits_, star_xy = {}, {}
    OUT.mkdir(parents=True, exist_ok=True)
    stamps = {}
    for b in (1, 2, 3, 4):
        try:
            cid, img, hdr = _ibe_cutout(sra, sdec, b, 400)
            w = WCS(hdr)
            sx, sy = (float(v) for v in w.world_to_pixel_values(sra, sdec))
            fw = cen.FWHM_ARCSEC[b]
            free = cen.fit_psf(img, sx, sy, fw)
            forced = cen.fit_psf(img, sx, sy, fw, free=False)
            half = max(12, int(2.5 * fw / cen.PIX_ARCSEC))
            err = cen.injection_errors(img, free["amp"], fw, (sx, sy), half=half)
            ra_fit, dec_fit = (float(v) for v in w.pixel_to_world_values(free["x"], free["y"]))
            fits_[b], star_xy[b] = free, (sx, sy)
            out["bands"][f"W{b}"] = {"coadd_id": cid, "fit": free, "fit_radec": [ra_fit, dec_fit], "forced_at_star": forced,
                                     "snr_free": free["amp"] / err["s_amp"] if err["s_amp"] else None,
                                     "injection": err, "sigma_centroid_arcsec":
                                     round(math.hypot(err["sx_pix"], err["sy_pix"]) / math.sqrt(2) * cen.PIX_ARCSEC, 3)}
            ix, iy = int(round(sx)), int(round(sy))
            stamps[f"W{b}"] = img[iy - 20:iy + 21, ix - 20:ix + 21]
            stamps[f"W{b}_star_xy"] = np.array([sx - (ix - 20), sy - (iy - 20)])
        except Exception as e:
            out["bands"][f"W{b}"] = {"error": f"{type(e).__name__}: {str(e)[-300:]}"}
    off = cen.band_offsets(fits_, star_xy)
    for b, d in off.items():
        o = out["bands"][f"W{b}"]
        o.update(d)
        sig = o["sigma_centroid_arcsec"]
        if b != 1 and 1 in fits_:
            s1 = out["bands"]["W1"]["sigma_centroid_arcsec"]
            tot = math.hypot(sig, s1)
            o["offset_minus_w1_arcsec"] = round(math.hypot(d["dx_minus_w1_arcsec"], d["dy_minus_w1_arcsec"]), 3)
            o["offset_minus_w1_sigma"] = round(o["offset_minus_w1_arcsec"] / tot, 2) if tot else None  # per-axis sigmas
            # 2-D offset over per-axis sigma; chi2 with 2 dof: p = exp(-chi2/2)
            chi2 = (d["dx_minus_w1_arcsec"] ** 2 + d["dy_minus_w1_arcsec"] ** 2) / tot ** 2 if tot else float("nan")
            o["p_consistent_with_star"] = round(math.exp(-chi2 / 2), 4)
    if stamps:
        np.savez_compressed(OUT / f"{out['gaia_source_id']}_wise_stamps.npz", **stamps)
    return out


CHECKS = {"dust": check_dust, "spherex_control": check_spherex_control, "allwise": check_allwise, "catwise_pm": check_catwise_pm, "neowise": check_neowise,
          "twomass_gaia": check_2mass_gaia, "irsa_far_ir": check_irsa_far_ir, "legacy_dr10": check_legacy,
          "panstarrs": check_panstarrs, "simbad": check_simbad, "ned": check_ned, "vizier": check_vizier,
          "vizier_all": check_vizier_all, "spherex": check_spherex, "gaia_star": check_gaia_star,
          "wise_centroid": check_wise_centroid}


def write_spectrum(desig):
    """Offline: binned SPHEREx spectrum (CSV) from a finished follow-up JSON."""
    r = json.loads((OUT / f"{desig}.json").read_text())
    b = pd.DataFrame(bin_spectrum(r["checks"]["spherex"]["points"]))
    b["snr"] = (b.flux_mJy_raw / b.err_mJy_raw).round(1)
    b.to_csv(OUT / f"{desig}_spherex_binned.csv", index=False)
    return b


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("designation")
    ap.add_argument("--ra", type=float, required=True)
    ap.add_argument("--dec", type=float, required=True)
    ap.add_argument("--only", default="")
    ap.add_argument("--spectrum-only", action="store_true", help="rewrite the binned SPHEREx CSV, no queries")
    a = ap.parse_args(argv)
    if a.spectrum_only:
        print(write_spectrum(a.designation).to_string())
        return
    OUT.mkdir(parents=True, exist_ok=True)
    path = OUT / f"{a.designation}.json"
    res = json.loads(path.read_text()) if path.exists() else {}
    res.update({"designation": a.designation, "ra": a.ra, "dec": a.dec,
                "run_utc": dt.datetime.now(dt.timezone.utc).isoformat(timespec="seconds")})
    res.setdefault("checks", {})
    todo = [c for c in CHECKS if not a.only or c in a.only.split(",")]
    for name in todo:
        t0 = time.time()
        try:
            res["checks"][name] = {"ok": True, **CHECKS[name](a.ra, a.dec)}
        except Exception as e:
            res["checks"][name] = {"ok": False, "error": f"{type(e).__name__}: {str(e)[-600:]}",
                                   "trace": traceback.format_exc()[-800:]}
        res["checks"][name]["seconds"] = round(time.time() - t0, 1)
        print(f"{name}: ok={res['checks'][name]['ok']} ({res['checks'][name]['seconds']} s)", flush=True)
        path.write_text(json.dumps(res, indent=1, default=str))
    if not a.only or "images" in a.only:
        res["images"] = check_images(a.ra, a.dec, a.designation)
    path.write_text(json.dumps(res, indent=1, default=str))


if __name__ == "__main__":
    main()
