"""Archival checks for the top Track G candidates (run from GitHub Actions; the container can't reach archives).

For each candidate galaxy:
  legacy   Legacy Survey DR10 Tractor: the galaxy's own forced unWISE W3/W4 photometry (deblended using the
           optical model) and how much W3 flux other sources within 12 arcsec (the W4 beam) contribute
  allwise  AllWISE W1-W4 and flags (deeper than the WISE All-Sky table SkyServer joins)
  agn      Milliquas, Assef+2018 WISE AGN, NVSS and FIRST radio (radio-loud AGN, or the radio that dusty
           star formation makes and waste heat would not)
  simbad / ned  object types in the literature
  spherex  SPHEREx spectral photometry (top few only): PAH 3.3 um means ordinary star formation

  python -m pipeline.track_g.followup --top 25 --spherex 3
"""
from __future__ import annotations

import argparse
import concurrent.futures as cf
import json
import pathlib
import time
import traceback

import numpy as np
import pandas as pd
import requests

from pipeline.track_d import followup as fu

ROOT = pathlib.Path(__file__).resolve().parents[2]
OUT = ROOT / "results" / "track_g"
AGN_CATS = [("VII/294/catalog", 5, "Milliquas QSO/AGN"), ("J/ApJS/234/23/r90cat", 5, "Assef+2018 WISE AGN R90"),
            ("VIII/65/nvss", 30, "NVSS 1.4 GHz"), ("VIII/92/first14", 5, "FIRST 1.4 GHz")]


def nmgy_to_vega(flux, band):
    """Legacy Survey fluxes are AB nanomaggies; WISE Vega = AB - (2.699, 3.339, 5.174, 6.620) for W1..W4."""
    off = {"w1": 2.699, "w2": 3.339, "w3": 5.174, "w4": 6.620}[band]
    return 22.5 - 2.5 * np.log10(flux) - off if flux and flux > 0 else None


def check_legacy(ra, dec):
    q = ("SELECT ra, dec, type, flux_r, flux_w1, flux_w2, flux_w3, flux_ivar_w3, flux_w4, flux_ivar_w4, shape_r, "
         "maskbits, brick_primary FROM ls_dr10.tractor "
         f"WHERE 't' = q3c_radial_query(ra, dec, {ra:.6f}, {dec:.6f}, {15 / 3600:.6f})")
    for attempt in range(8):
        r = requests.post(fu.DATALAB, data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q},
                          timeout=180, headers=fu.UA)
        if r.ok and not r.text.lstrip().startswith("<") and "Exception" not in r.text[:300]:
            break
        time.sleep(60)
    else:
        raise RuntimeError(f"Data Lab: HTTP {r.status_code} {r.text[-200:]}")
    df = fu._csv(r.text)
    df = df[df.brick_primary.astype(str).str.lower().isin(["t", "true", "1"])] if "brick_primary" in df else df
    if not len(df):
        return {"n_within_15": 0}
    df["sep"] = fu.sep_arcsec(ra, dec, df.ra, df.dec)
    df = df.sort_values("sep").reset_index(drop=True)
    me = df.iloc[0]
    others12 = df[(df.index > 0) & (df.sep < 12)]
    w3_tot = float(df.loc[df.sep < 12, "flux_w3"].clip(lower=0).sum())
    return {
        "n_within_15": len(df), "n_others_within_12": len(others12), "self_sep": round(float(me.sep), 2),
        "self_type": me.type, "self_w3_vega": nmgy_to_vega(me.flux_w3, "w3"), "self_w4_vega": nmgy_to_vega(me.flux_w4, "w4"),
        "self_w3_snr": float(me.flux_w3 * np.sqrt(me.flux_ivar_w3)) if me.flux_ivar_w3 > 0 else None,
        "self_w4_snr": float(me.flux_w4 * np.sqrt(me.flux_ivar_w4)) if me.flux_ivar_w4 > 0 else None,
        "self_w12_vega": (nmgy_to_vega(me.flux_w1, "w1") - nmgy_to_vega(me.flux_w2, "w2"))
        if me.flux_w1 > 0 and me.flux_w2 > 0 else None,
        "self_share_of_w3_within_12": round(max(me.flux_w3, 0) / w3_tot, 3) if w3_tot > 0 else None,
        "rows": fu.rows(df, 8),
    }


def check_allwise(ra, dec):
    df = fu.cone("allwise_p3as_psd", ra, dec, 8, "designation, ra, dec, w1mpro, w2mpro, w3mpro, w3snr, w4mpro, w4snr, "
                 "cc_flags, ext_flg, nb, w1gmag, w3gmag")
    if len(df):
        df["sep"] = fu.sep_arcsec(ra, dec, df.ra, df.dec)
        df = df.sort_values("sep")
        df["w12"] = df.w1mpro - df.w2mpro
    return {"n": len(df), "rows": fu.rows(df, 3)}


def retry(fn, *args, tries=3, wait=40):
    for k in range(tries):
        try:
            return fn(*args)
        except Exception:
            if k == tries - 1:
                raise
            time.sleep(wait * (k + 1))


def check_agn(ra, dec):
    out = {}
    for cat, r, what in AGN_CATS:
        try:
            out[cat] = {"what": what, "radius_arcsec": r, **retry(fu.vizier_cone, cat, ra, dec, r)}
        except Exception as e:
            out[cat] = {"what": what, "error": str(e)[-200:]}
    return out


def check_spherex(ra, dec):
    res = fu.check_spherex(ra, dec, max_images=150)
    pts = res.get("points") if isinstance(res, dict) else None
    if pts:
        res["binned"] = fu.bin_spectrum(pts)
        res.pop("points", None)
    return res


CHECKS = {"legacy": check_legacy, "allwise": check_allwise, "agn": check_agn,
          "simbad": lambda ra, dec: retry(fu.check_simbad, ra, dec), "ned": fu.check_ned}


def run_checks(row, spherex: bool) -> dict:
    out = {"specObjID": str(row.specObjID), "ra": float(row.ra), "dec": float(row.dec), "z": float(row.z)}
    checks = dict(CHECKS, **({"spherex": check_spherex} if spherex else {}))
    for name, fn in checks.items():
        try:
            out[name] = fn(float(row.ra), float(row.dec))
        except Exception as e:
            out[name] = {"error": f"{type(e).__name__}: {str(e)[-300:]}", "trace": traceback.format_exc()[-400:]}
    return out


def brief(r: dict) -> dict:
    """One line per candidate for the log and for vetting."""
    lg, aw, agn = r.get("legacy", {}), r.get("allwise", {}), r.get("agn", {})
    nb = lambda cat: agn.get(cat, {}).get("n", agn.get(cat, {}).get("error", "?"))
    simbad = [(x.get("main_id"), x.get("otype")) for x in r.get("simbad", {}).get("rows", [])[:2]]
    ned = [(x.get("prefname") or x.get("Object Name"), x.get("pretype") or x.get("Type"))
           for x in r.get("ned", {}).get("rows", [])[:2]]
    a0 = (aw.get("rows") or [{}])[0]
    return {"specObjID": r["specObjID"], "ra": round(r["ra"], 5), "dec": round(r["dec"], 5), "z": round(r["z"], 4),
            "ls_others12": lg.get("n_others_within_12"), "ls_w3_share": lg.get("self_share_of_w3_within_12"),
            "ls_w3": lg.get("self_w3_vega"), "ls_w3_snr": lg.get("self_w3_snr"), "ls_w12": lg.get("self_w12_vega"),
            "allwise_w3": a0.get("w3mpro"), "allwise_w12": a0.get("w12"), "allwise_ext": a0.get("ext_flg"),
            "milliquas": nb("VII/294/catalog"), "assef_agn": nb("J/ApJS/234/23/r90cat"), "nvss": nb("VIII/65/nvss"),
            "first": nb("VIII/92/first14"), "simbad": simbad, "ned": ned,
            "errors": [k for k, v in r.items() if isinstance(v, dict) and "error" in v]}


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--top", type=int, default=25)
    ap.add_argument("--spherex", type=int, default=3, help="SPHEREx spectra for this many top candidates")
    ap.add_argument("--candidates", default=str(OUT / "candidates.csv"))
    ap.add_argument("--name", default="followup", help="output file stem")
    a = ap.parse_args(argv)
    cand = pd.read_csv(a.candidates, dtype={"specObjID": str, "objID": str}).head(a.top)
    with cf.ThreadPoolExecutor(2) as ex:
        res = list(ex.map(lambda t: run_checks(t[1], t[0] < a.spherex), cand.iterrows()))
    (OUT / f"{a.name}.json").write_text(json.dumps(res, indent=1, default=str) + "\n")
    b = [brief(r) for r in res]
    (OUT / f"{a.name}_brief.json").write_text(json.dumps(b, indent=1, default=str) + "\n")
    for x in b:
        print(json.dumps(x, default=str))
    for r in res:
        if "spherex" in r:
            print("SPHEREX", r["specObjID"], json.dumps(r["spherex"], default=str)[:2500])


if __name__ == "__main__":
    main()
