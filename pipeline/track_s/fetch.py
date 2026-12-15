"""Catalogue access for Track S (runs from GitHub Actions; the dev container cannot reach archives).

  HGCA EDR3 (Brandt 2021, VizieR J/ApJS/254/42/catalog)      Hipparcos-Gaia proper motions, calibrated, 115k stars
  Kervella et al. 2022 (VizieR J/A+A/657/A7/tablea1)         primary masses, spectral types, RUWE, resolved companions
  Gaia DR3 nss_acceleration_astro + gaia_source (ESA TAP)    338k acceleration solutions; IRSA has no NSS tables
  Gaia DR3 gaia_source with radial velocities (ESA, IRSA)    hypervelocity star preselection
  AllWISE (IRSA TAP, upload cross-match)                     infrared excess
  WDS, SB9 (VizieR cones)                                    known visual and spectroscopic binaries
"""
from __future__ import annotations

import io
import time

import numpy as np
import pandas as pd
import requests

from pipeline.track_d import tap

MIRRORS = ["https://vizier.cfa.harvard.edu", "https://vizier.cds.unistra.fr"]  # CDS often serves a 404 page
GAIA_TAP = "https://gea.esac.esa.int/tap-server/tap"
UA = {"User-Agent": "technosignature-search/track-s"}

HGCA_COLS = ["HIP", "Gaia", "RA_ICRS", "DE_ICRS", "RV", "e_RV", "plx", "e_plx", "pmRA", "pmDE", "e_pmRA", "e_pmDE",
             "pmRAhg", "pmDEhg", "e_pmRAhg", "e_pmDEhg", "chi2"]
KERV_COLS = ["HIP", "Name", "Vmag", "Gmag", "Kmag", "SpType", "PlxG3", "RUWE", "snrPMaH2EG3b", "dVt", "e_dVt", "M1",
             "M25au", "L", "B"]


def parse_tsv(text: str) -> pd.DataFrame:
    """VizieR asu-tsv with one table: '#' comments, header, units line, dashes line, then rows."""
    if text.lstrip().startswith("<"):
        raise RuntimeError(f"VizieR returned HTML: {text[:200]}")
    for ln in text.splitlines():
        if ln.startswith("#INFO") and "Error" in ln:
            raise RuntimeError(ln[:300])
    lines = [ln for ln in text.splitlines() if ln and not ln.startswith("#")]
    if not lines:
        return pd.DataFrame()
    hdr = lines[0].split("\t")
    body = [ln for ln in lines[3:] if not ln.startswith("--")]
    df = pd.read_csv(io.StringIO("\n".join(body)), sep="\t", names=hdr, header=None, dtype=str,
                     keep_default_na=False, quoting=3) if body else pd.DataFrame(columns=hdr)
    return df.apply(lambda c: c.str.strip())


def numeric(df: pd.DataFrame, keep_str=()) -> pd.DataFrame:
    for c in df.columns:
        if c not in keep_str:
            df[c] = pd.to_numeric(df[c].replace("", np.nan), errors="coerce")
    return df


def vizier(params: dict, timeout=900) -> tuple[pd.DataFrame, str]:
    errs = []
    for attempt in range(3):
        for m in MIRRORS:
            try:
                r = requests.get(f"{m}/viz-bin/asu-tsv", params=params, timeout=timeout, headers=UA)
                r.raise_for_status()
                return parse_tsv(r.text), m
            except Exception as e:  # noqa: BLE001 - try the next mirror
                errs.append(f"{m}: {str(e)[:150]}")
        time.sleep(20 * (attempt + 1))
    raise RuntimeError(f"VizieR {params.get('-source')} failed: {errs[-4:]}")


def whole_table(cat: str, cols: list[str]) -> tuple[pd.DataFrame, dict]:
    df, m = vizier({"-source": cat, "-out": ",".join(cols), "-out.max": "unlimited", "-oc.form": "d"})
    missing = [c for c in cols if c not in df.columns]
    if missing:
        raise RuntimeError(f"{cat}: columns missing {missing}; got {list(df.columns)}")
    return df, {"catalogue": f"VizieR {cat}", "mirror": m, "rows": int(len(df))}


def hgca() -> tuple[pd.DataFrame, dict]:
    df, src = whole_table("J/ApJS/254/42/catalog", HGCA_COLS)
    return numeric(df, keep_str=("Gaia",)), src


def kervella() -> tuple[pd.DataFrame, dict]:
    df, src = whole_table("J/A+A/657/A7/tablea1", KERV_COLS)
    return numeric(df, keep_str=("Name", "SpType")), src


def gaia_tap(adql: str) -> tuple[pd.DataFrame, str]:
    """ESA Gaia Archive first (has the NSS tables), IRSA's gaia_dr3_source as fallback when the query allows it."""
    try:
        return tap.query(adql, url=GAIA_TAP, timeout_s=5400), "ESA Gaia Archive"
    except Exception as e:  # noqa: BLE001
        if "gaiadr3.gaia_source" not in adql or "nss_" in adql:
            raise
        print(f"Gaia Archive failed ({str(e)[:200]}); trying IRSA")
        return tap.query(adql.replace("gaiadr3.gaia_source", "gaia_dr3_source")), "IRSA gaia_dr3_source"


def gaia_accel() -> tuple[pd.DataFrame, dict]:
    q = ("SELECT a.source_id, a.nss_solution_type, a.parallax, a.parallax_error, a.accel_ra, a.accel_ra_error, "
         "a.accel_dec, a.accel_dec_error, a.significance, g.ra, g.dec, g.phot_g_mean_mag, g.bp_rp, g.ruwe, "
         "g.radial_velocity, g.non_single_star "
         "FROM gaiadr3.nss_acceleration_astro AS a JOIN gaiadr3.gaia_source AS g ON g.source_id = a.source_id "
         "WHERE a.parallax_error > 0 AND a.parallax > 5 * a.parallax_error")
    df, where = gaia_tap(q)
    df["source_id"] = df["source_id"].astype(str)
    return df, {"catalogue": "gaiadr3.nss_acceleration_astro JOIN gaia_source (parallax/error > 5)", "archive": where,
                "rows": int(len(df))}


HVS_MIN_HELIO_KMS = 250.0  # a star with v_GC > 450 km/s moves at least ~200-250 km/s relative to the Sun


def hvs_candidates() -> tuple[pd.DataFrame, dict]:
    v2 = HVS_MIN_HELIO_KMS ** 2
    q = ("SELECT source_id, ra, dec, parallax, parallax_error, pmra, pmra_error, pmdec, pmdec_error, "
         "radial_velocity, radial_velocity_error, rv_nb_transits, phot_g_mean_mag, bp_rp, ruwe "
         "FROM gaiadr3.gaia_source WHERE radial_velocity IS NOT NULL AND parallax_over_error > 5 AND ruwe < 1.4 "
         "AND radial_velocity_error < 20 "
         f"AND (22.4720 * (pmra * pmra + pmdec * pmdec) / (parallax * parallax) "
         f"+ radial_velocity * radial_velocity) > {v2:.0f}")
    df, where = gaia_tap(q)
    df["source_id"] = df["source_id"].astype(str)
    return df, {"catalogue": "Gaia DR3 gaia_source, RV, parallax/error > 5, RUWE < 1.4, heliocentric speed > "
                f"{HVS_MIN_HELIO_KMS:.0f} km/s", "archive": where, "rows": int(len(df))}


def allwise(stars: pd.DataFrame, radius_arcsec=3.0) -> pd.DataFrame:
    """AllWISE photometry for stars with columns key, ra, dec (epoch 2010.5 positions)."""
    if not len(stars):
        return pd.DataFrame()
    up = stars[["key", "ra", "dec"]].copy()
    up["key"] = up["key"].astype(str)
    r = radius_arcsec / 3600
    q = ("SELECT t.key, a.designation, a.ra AS w_ra, a.dec AS w_dec, a.w1mpro, a.w1sigmpro, a.w2mpro, a.w2sigmpro, "
         "a.w3mpro, a.w3sigmpro, a.w3snr, a.w4mpro, a.w4sigmpro, a.w4snr, a.ext_flg, a.cc_flags, a.ph_qual "
         "FROM allwise_p3as_psd AS a, TAP_UPLOAD.t AS t "
         f"WHERE CONTAINS(POINT('ICRS', a.ra, a.dec), CIRCLE('ICRS', t.ra, t.dec, {r:.6f})) = 1")
    df = tap.query(q, upload=up)
    df["key"] = df["key"].astype(str)
    return df


def cone_hits(cat: str, ra: float, dec: float, radius_arcsec: float) -> pd.DataFrame:
    df, _ = vizier({"-source": cat, "-c": f"{ra:.6f} {dec:+.6f}", "-c.rs": f"{radius_arcsec:.1f}", "-out.max": "50"},
                   timeout=120)
    return df
