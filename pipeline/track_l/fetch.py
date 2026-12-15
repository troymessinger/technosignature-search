"""Catalogue downloads for Track L (run from GitHub Actions; the dev container cannot reach the archives).

  wide binaries    El-Badry, Rix & Heintz 2021 (VizieR J/MNRAS/506/2269), plus its shifted chance-alignment control
  cluster members  Hunt & Reffert 2023 (VizieR J/A+A/673/A114)
  GALAH DR4        allstar FITS from Data Central (Buder et al. 2025)
  APOGEE DR17      allStarLite FITS from the SDSS Science Archive Server
  Gaia DR3 GSP-Spec  gaiadr3.astrophysical_parameters, clean flags only (Gaia Archive TAP)

Every table is cached as data/track_l/<name>.csv.gz and returned with canonical column names.
"""
from __future__ import annotations

import io
import pathlib
import time

import numpy as np
import pandas as pd
import requests

from pipeline.track_v.fetch import parse_tsv

ROOT = pathlib.Path(__file__).resolve().parents[2]
CACHE = ROOT / "data" / "track_l"
UA = {"User-Agent": "technosignature-search/track-l"}
MIRRORS = ["https://vizier.cfa.harvard.edu", "https://vizier.cds.unistra.fr"]  # CDS often answers "page unavailable"
GALAH_URL = "https://cloud.datacentral.org.au/teamdata/GALAH/public/GALAH_DR4/catalogs/galah_dr4_allstar_240705.fits"
APOGEE_URL = ("https://data.sdss.org/sas/dr17/apogee/spectro/aspcap/dr17/synspec_rev1/"
              "allStarLite-dr17-synspec_rev1.fits")
GAIA_TAP = "https://gea.esac.esa.int/tap-server/tap"
G_MAX = 16.0  # spectroscopic surveys stop near G ~ 15-16; both pair members brighter than this
DEC_BAND = 15  # degrees per VizieR request for the binary catalogues
GALAH_LI_SUN = 1.05  # A(Li)_sun used by GALAH DR4 to turn [Li/Fe] into A(Li)
ABUND_COLS = ["source_id", "teff", "e_teff", "logg", "feh", "e_feh", "ali", "e_ali", "ali_limit", "rv", "vsini", "snr"]


def _cached(name, build):
    CACHE.mkdir(parents=True, exist_ok=True)
    p = CACHE / f"{name}.csv.gz"
    if p.exists():
        return pd.read_csv(p, dtype={"source_id": str, "id1": str, "id2": str}), {"cache": str(p.name)}
    df, meta = build()
    df.to_csv(p, index=False)
    return df, meta


def vizier(cat: str, cols: list[str], constraints: dict) -> tuple[pd.DataFrame, str]:
    params = {"-source": cat, "-out": ",".join(cols), "-out.max": "unlimited", "-oc.form": "d", **constraints}
    errs = []
    for attempt in range(5):
        for m in MIRRORS:
            try:
                r = requests.get(f"{m}/viz-bin/asu-tsv", params=params, timeout=1800, headers=UA)
                r.raise_for_status()
                if r.text.lstrip().startswith("<"):
                    raise RuntimeError("HTML page instead of a table")
                df = parse_tsv(r.text)
                missing = [c for c in cols if c not in df.columns]
                if missing:
                    raise RuntimeError(f"columns missing {missing}; got {list(df.columns)[:30]}")
                return df, m
            except Exception as e:  # noqa: BLE001 - try the next mirror
                errs.append(f"{m}: {str(e)[:200]}")
        time.sleep(60 * (attempt + 1))
    raise RuntimeError(f"VizieR {cat} failed: {errs[-4:]}")


def _num(df, cols):
    for c in cols:
        df[c] = pd.to_numeric(df[c].replace("", np.nan), errors="coerce")
    return df


def _pairs(table: str) -> tuple[pd.DataFrame, dict]:
    """Fetched in declination bands: one request for the whole sky is often cut off by the mirror."""
    cols = ["Source1", "Source2", "Plx1", "Plx2", "Gmag1", "Gmag2", "BPmag1", "BPmag2", "RPmag1", "RPmag2",
            "sepAU", "BinType", "R"]
    cons = {"Gmag1": f"<{G_MAX}", "Gmag2": f"<{G_MAX}"}
    if table == "catalog":
        cons["R"] = "<0.1"  # chance-alignment likelihood; < 0.1 is the paper's high-confidence cut
    parts, mirrors = [], set()
    for d0 in range(-90, 90, DEC_BAND):
        raw, m = vizier(f"J/MNRAS/506/2269/{table}", cols, cons | {"DE_ICRS": f"{d0}..{d0 + DEC_BAND}"})
        parts.append(raw)
        mirrors.add(m)
    raw = pd.concat(parts, ignore_index=True).drop_duplicates(["Source1", "Source2"])
    df = _num(raw.rename(columns={"Source1": "id1", "Source2": "id2", "BinType": "bintype", "R": "r_chance",
                                  "sepAU": "sep_au"}), ["Plx1", "Plx2", "Gmag1", "Gmag2", "BPmag1", "BPmag2",
                                                        "RPmag1", "RPmag2", "sep_au", "r_chance"])
    df.columns = [c.lower() for c in df.columns]
    return df, {"catalogue": f"VizieR J/MNRAS/506/2269/{table}", "mirror": sorted(mirrors), "constraints": cons,
                "dec_band_deg": DEC_BAND, "rows": len(df)}


def binaries():
    return _cached("binaries", lambda: _pairs("catalog"))


def shifted():
    return _cached("shifted", lambda: _pairs("shift"))


def _members():
    cols = ["Name", "GaiaDR3", "Prob", "Plx", "Gmag", "BPmag", "RPmag", "RV"]
    cons = {"Prob": ">=0.7", "Gmag": f"<{G_MAX}"}
    raw, m = vizier("J/A+A/673/A114/members", cols, cons)
    df = _num(raw.rename(columns={"Name": "cluster", "GaiaDR3": "source_id", "Prob": "prob", "Plx": "plx",
                                  "Gmag": "g", "BPmag": "bp", "RPmag": "rp", "RV": "rv_gaia"}),
              ["prob", "plx", "g", "bp", "rp", "rv_gaia"])
    df["cluster"] = df["cluster"].str.strip()
    cl, _ = vizier("J/A+A/673/A114/clusters", ["Name", "Type"], {})
    types = dict(zip(cl["Name"].str.strip(), cl["Type"].str.strip()))
    df["cluster_type"] = df["cluster"].map(types)
    n_all = len(df)
    df = df[df["cluster_type"] == "o"]  # open clusters only: globulars (omega Cen, M4, ...) have real spreads
    return df, {"catalogue": "VizieR J/A+A/673/A114/members (+clusters Type)", "mirror": m, "constraints": cons,
                "rows": len(df), "rows_before_open_cluster_cut": n_all}


def members():
    return _cached("members", _members)


def _download(url: str, dest: pathlib.Path):
    if dest.exists():
        return
    tmp = dest.with_suffix(".part")
    for attempt in range(3):
        try:
            with requests.get(url, stream=True, timeout=600, headers=UA) as r:
                r.raise_for_status()
                with open(tmp, "wb") as f:
                    for chunk in r.iter_content(1 << 22):
                        f.write(chunk)
            tmp.rename(dest)
            return
        except Exception as e:  # noqa: BLE001
            print(f"download retry {url}: {e}")
            time.sleep(60 * (attempt + 1))
    raise RuntimeError(f"download failed: {url}")


def _fits_columns(path: pathlib.Path, want: dict) -> pd.DataFrame:
    """Read only the wanted columns of a FITS binary table (memory-mapped).  want maps canonical name ->
    candidate column names (case-insensitive); a missing optional column becomes NaN."""
    from astropy.io import fits
    with fits.open(path, memmap=True) as h:
        data = h[1].data
        names = {n.lower(): n for n in data.columns.names}
        out = {}
        for k, cands in want.items():
            hit = next((names[c.lower()] for c in cands if c.lower() in names), None)
            if hit is None:
                out[k] = np.full(len(data), np.nan)
                continue
            col = np.asarray(data[hit])
            out[k] = (np.char.strip(col.astype(str)) if col.dtype.kind in "SUO"
                      else col.astype("float64") if col.dtype.kind == "f"
                      else col.astype(col.dtype.newbyteorder("=")))  # FITS is big-endian; pandas wants native
        return pd.DataFrame(out), list(data.columns.names)


def _galah():
    p = CACHE / "galah_dr4_allstar.fits"
    _download(GALAH_URL, p)
    want = {"source_id": ["gaiadr3_source_id"], "teff": ["teff"], "e_teff": ["e_teff"], "logg": ["logg"],
            "feh": ["fe_h"], "e_feh": ["e_fe_h"], "flag_sp": ["flag_sp"],
            "li_fe": ["li_fe", "nn_li_fe"], "e_li_fe": ["e_li_fe", "nn_e_li_fe"],
            "flag_li": ["flag_li_fe", "nn_flag_li_fe"], "rv": ["rv_comp_1", "rv"], "vsini": ["vsini"],
            "snr": ["snr_px_ccd3"], "mass": ["mass"], "age": ["age"]}
    df, allcols = _fits_columns(p, want)
    df = df[(df["flag_sp"] == 0) & (df["snr"] > 30) & (df["source_id"].astype(str) != "-1")].copy()
    df["source_id"] = df["source_id"].astype("int64").astype(str)
    good_li = (df["flag_li"] == 0) | (df["flag_li"] == 1)  # 0 detection, 1 upper limit
    df["ali"] = np.where(good_li, df["li_fe"] + df["feh"] + GALAH_LI_SUN, np.nan)
    df["e_ali"] = np.where(good_li, df["e_li_fe"], np.nan)
    df["ali_limit"] = df["flag_li"] == 1
    df = df.sort_values("snr", ascending=False).drop_duplicates("source_id")
    p.unlink()  # only the extracted columns are kept (and cached)
    keep = ABUND_COLS + ["mass", "age"]
    li_col = next((c for c in ("li_fe", "nn_li_fe") if c in [a.lower() for a in allcols]), None)
    return df[keep], {"catalogue": "GALAH DR4 allstar 240705", "url": GALAH_URL, "rows": len(df),
                      "cuts": "flag_sp == 0, snr_px_ccd3 > 30; A(Li) from flag_li_fe 0 (detection) or 1 (limit)",
                      "li_column": li_col}


def galah():
    return _cached("galah", _galah)


def _apogee():
    p = CACHE / "apogee_dr17_allstarlite.fits"
    _download(APOGEE_URL, p)
    want = {"source_id": ["GAIAEDR3_SOURCE_ID"], "teff": ["TEFF"], "e_teff": ["TEFF_ERR"], "logg": ["LOGG"],
            "feh": ["FE_H"], "e_feh": ["FE_H_ERR"], "feh_flag": ["FE_H_FLAG"], "aspcapflag": ["ASPCAPFLAG"],
            "extratarg": ["EXTRATARG"], "rv": ["VHELIO_AVG"], "vscatter": ["VSCATTER"], "vsini": ["VSINI"],
            "snr": ["SNR"]}
    df, _ = _fits_columns(p, want)
    star_bad = (df["aspcapflag"].astype("int64") & (1 << 23)) != 0
    ok = (~star_bad) & (df["feh_flag"] == 0) & (df["snr"] > 70) & df["feh"].notna() & (df["source_id"] > 0)
    df = df[ok].copy()
    df["source_id"] = df["source_id"].astype("int64").astype(str)
    df = df.sort_values("snr", ascending=False).drop_duplicates("source_id")
    p.unlink()
    for c in ("ali", "e_ali"):
        df[c] = np.nan
    df["ali_limit"] = False
    return df[ABUND_COLS + ["vscatter"]], {"catalogue": "APOGEE DR17 allStarLite (synspec_rev1)", "url": APOGEE_URL,
                                          "rows": len(df), "cuts": "ASPCAPFLAG STAR_BAD unset, FE_H_FLAG == 0, SNR > 70"}


def apogee():
    return _cached("apogee", _apogee)


def _tap_async(adql: str) -> pd.DataFrame:
    data = {"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": adql, "PHASE": "RUN"}
    for attempt in range(3):
        try:
            r = requests.post(f"{GAIA_TAP}/async", data=data, timeout=300, allow_redirects=False, headers=UA)
            job = r.headers.get("Location")
            if not job:
                raise RuntimeError(f"submit failed: HTTP {r.status_code}: {r.text[-300:]}")
            t0 = time.time()
            while True:
                phase = requests.get(f"{job}/phase", timeout=60, headers=UA).text.strip()
                if phase == "COMPLETED":
                    break
                if phase in ("ERROR", "ABORTED") or time.time() - t0 > 5400:
                    raise RuntimeError(f"TAP job {phase}")
                time.sleep(20)
            res = requests.get(f"{job}/results/result", timeout=1800, headers=UA)
            if res.text.lstrip().startswith("<"):
                raise RuntimeError(f"unexpected result: {res.text[:300]}")
            return pd.read_csv(io.StringIO(res.text), dtype={"source_id": str})
        except Exception as e:  # noqa: BLE001
            if attempt == 2:
                raise
            print(f"Gaia TAP retry: {e}")
            time.sleep(120 * (attempt + 1))


def _gspspec():
    q = ("SELECT source_id, teff_gspspec, logg_gspspec, mh_gspspec, mh_gspspec_lower, mh_gspspec_upper "
         "FROM gaiadr3.astrophysical_parameters WHERE mh_gspspec IS NOT NULL "
         "AND flags_gspspec LIKE '0000000000000%'")
    df = _tap_async(q)
    df = df.rename(columns={"teff_gspspec": "teff", "logg_gspspec": "logg", "mh_gspspec": "feh"})
    df["e_feh"] = (df["mh_gspspec_upper"] - df["mh_gspspec_lower"]) / 2
    for c in ("e_teff", "ali", "e_ali", "rv", "vsini", "snr"):
        df[c] = np.nan
    df["ali_limit"] = False
    return df[ABUND_COLS], {"catalogue": "Gaia DR3 astrophysical_parameters (GSP-Spec)", "rows": len(df),
                            "cuts": "first 13 flags_gspspec characters 0", "adql": q}


def gspspec():
    return _cached("gspspec", _gspspec)


GAIA_INFO_COLS = ["source_id", "ruwe", "radial_velocity", "radial_velocity_error", "rv_nb_transits",
                  "non_single_star", "phot_variable_flag", "teff_gspphot", "logg_gspphot", "ag_gspphot"]


def gaia_info(ids) -> pd.DataFrame:
    """Gaia DR3 columns that help vetting (unresolved companions, RV, variability), for a few hundred stars."""
    ids = sorted({str(i) for i in ids if str(i).isdigit()})
    out = []
    for k in range(0, len(ids), 400):
        q = (f"SELECT {', '.join(GAIA_INFO_COLS)} FROM gaiadr3.gaia_source "
             f"WHERE source_id IN ({', '.join(ids[k:k + 400])})")
        for attempt in range(3):
            try:
                r = requests.post(f"{GAIA_TAP}/sync", data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv",
                                                            "QUERY": q}, timeout=600, headers=UA)
                r.raise_for_status()
                if r.text.lstrip().startswith("<"):
                    raise RuntimeError(r.text[:300])
                out.append(pd.read_csv(io.StringIO(r.text), dtype={"source_id": str, "phot_variable_flag": str}))
                break
            except Exception as e:  # noqa: BLE001
                if attempt == 2:
                    raise
                print(f"Gaia sync retry: {e}")
                time.sleep(60 * (attempt + 1))
    return pd.concat(out, ignore_index=True) if out else pd.DataFrame(columns=GAIA_INFO_COLS)
