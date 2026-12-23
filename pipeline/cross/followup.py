"""Cross-match, step 3: archive checks for a short list of stars that are odd in two or more searches.

For each star in results/cross/followup_targets.csv (source_id, ra, dec):
  * the two Track A tests again with G - Ks as the colour.  A white dwarf hidden next to a red dwarf adds blue
    light, so BP - RP comes out too blue.  That alone makes the pair look too faint for its colour and too
    bright in the infrared.  G - Ks barely notices the white dwarf, so both oddities shrink if this is the cause.
  * catalogues: variable stars (VSX), cataclysmic variables (Ritter & Kolb), ROSAT X-ray and GALEX ultraviolet
  * the ZTF light curve: scatter per filter and the strongest period

  python -m pipeline.cross.followup [--calib A-0181]
"""
from __future__ import annotations

import argparse
import concurrent.futures as cf
import json
import pathlib

import numpy as np
import pandas as pd

from pipeline.track_a import analysis, autovet, optical, query
from pipeline.track_w import fetch as wfetch

ROOT = pathlib.Path(__file__).resolve().parents[2]
OUT = ROOT / "results" / "cross"
CATALOGUES = {"vsx": ("B/vsx/vsx", 5), "ritter_kolb_cv": ("B/cb/cbdata", 10), "rosat_2rxs": ("J/A+A/588/A103/cat2rxs", 40),
              "galex_ais": ("II/335/galex_ais", 4), "sdss_wdms": ("J/MNRAS/458/3808", 4)}


HEASARC_TABLES = {"rass2rxs": 40, "rittercv": 10, "erassmain": 15}


def fetch_targets(ids: list[int]) -> pd.DataFrame:
    """The Track A columns for a list of stars, with the unit query's joins."""
    q = query.build_query(0)
    head = q[:q.index("WHERE")]
    return pd.concat([query_csv(head + "WHERE g.source_id IN (" + ",".join(map(str, ids[i:i + 100])) + ")")
                      for i in range(0, len(ids), 100)], ignore_index=True)


def query_csv(q: str) -> pd.DataFrame:
    import io
    import time

    import requests
    for k in range(4):
        r = requests.post(query.TAP_SYNC, data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q}, timeout=300)
        if r.ok and not r.text.lstrip().startswith("<"):
            return pd.read_csv(io.StringIO(r.text), dtype={"ph_qual": str, "cc_flags": str, "var_flg": str, "tmass_ph_qual": str})
        time.sleep(20 * (k + 1))
    raise RuntimeError(f"Gaia TAP: HTTP {r.status_code}")


def colour_test(calib: pd.DataFrame, targets: pd.DataFrame) -> pd.DataFrame:
    """dM_sig and chi_W2/W3 of the targets against the calibration stars, with BP - RP and then with G - Ks."""
    out = targets[["source_id"]].copy()
    both = pd.concat([calib[~calib["source_id"].isin(targets["source_id"])], targets], ignore_index=True)
    for name, colour in (("bprp", both["bp_rp"]), ("gk", both["phot_g_mean_mag"] - both["ks_m"])):
        d = both.assign(bp_rp=colour).dropna(subset=["bp_rp", "ks_m"])
        o = optical.deficit(d)[["source_id", "dM", "dM_sig"]]
        clean, _ = analysis.quality_cuts(d)
        p = analysis.photosphere(clean)[["source_id", "chi_W2", "chi_W3", "chi_W4"]]
        m = o.merge(p, on="source_id", how="left").rename(columns=lambda c: c if c == "source_id" else f"{c}_{name}")
        out = out.merge(m, on="source_id", how="left")
    return out


def heasarc_cone(table: str, ra: float, dec: float, r_arcsec: float) -> dict:
    d = autovet.sync_votable(autovet.HEASARC_TAP, f"SELECT * FROM {table} WHERE CONTAINS(POINT('ICRS', ra, dec), "
                             f"CIRCLE('ICRS', {ra:.6f}, {dec:.6f}, {r_arcsec / 3600:.6f})) = 1", retries=1)
    keep = [c for c in d.columns if c.lower() in ("name", "count_rate", "hardness_ratio_1", "orbital_period", "object_type",
                                                  "alt_name", "ra", "dec")]
    return {"n": int(len(d)), "rows": d[keep].head(2).to_dict("records")}


def light_curve(ra: float, dec: float) -> dict:
    from astropy.timeseries import LombScargle
    lc = wfetch.ztf_lightcurve(ra, dec)
    out = {}
    if lc.empty:
        return {"n": 0}
    for f, g in lc.groupby("filtercode"):
        m, t, e = g["mag"].to_numpy(float), g["mjd"].to_numpy(float), g["magerr"].to_numpy(float)
        r = {"n": int(len(g)), "median_mag": round(float(np.median(m)), 3), "median_err": round(float(np.median(e)), 4),
             "p5_p95_mag": round(float(np.ptp(np.percentile(m, [5, 95]))), 4)}
        if len(g) >= 60:
            ls = LombScargle(t, m, e)
            fr = np.linspace(0.02, 20, 400_000)
            pw = ls.power(fr)
            k = int(np.argmax(pw))
            r.update(period_d=round(float(1 / fr[k]), 6), power=round(float(pw[k]), 3),
                     amplitude_mag=round(float(np.hypot(*ls.model_parameters(fr[k])[1:3])), 4))
        out[str(f)] = r
    return out


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--calib", default="A-0181", help="sky unit whose ordinary stars set the colour relations")
    a = ap.parse_args(argv)
    tg = pd.read_csv(OUT / "followup_targets.csv")
    rows = {str(r.source_id): {"ra": r.ra, "dec": r.dec} for r in tg.itertuples()}
    try:
        ct = colour_test(query.fetch_unit(int(a.calib.split("-")[1])), fetch_targets([int(i) for i in tg["source_id"]]))
        for r in ct.round(3).to_dict("records"):
            rows[str(int(r["source_id"]))]["colour_test"] = {k: (None if pd.isna(v) else v) for k, v in r.items() if k != "source_id"}
    except Exception as e:
        print(f"::warning::colour test failed: {e}")

    dead: dict[str, int] = {}

    def guarded(name, fn):
        """Call an archive, but stop asking one that failed three times in a row."""
        if dead.get(name, 0) >= 3:
            return {"error": "skipped: archive down"}
        try:
            res = fn()
        except Exception as e:
            res = {"error": str(e)[:200]}
        dead[name] = dead.get(name, 0) + 1 if "error" in res else 0
        return res

    def lookup(item):
        i, r = item
        r["ztf"] = guarded("ztf", lambda: light_curve(r["ra"], r["dec"]))
        r["heasarc"] = {t: guarded("heasarc_" + t, lambda t=t, d=d: heasarc_cone(t, r["ra"], r["dec"], d))
                        for t, d in HEASARC_TABLES.items()}
        r["catalogues"] = {k: guarded("vizier_" + k, lambda c=c, rad=rad: wfetch.vizier_cone(c, r["ra"], r["dec"], rad))
                           for k, (c, rad) in CATALOGUES.items()}
        r["simbad"] = guarded("simbad", lambda: wfetch.simbad_cone(r["ra"], r["dec"], 5.0))
        print(i, json.dumps(r, default=str)[:600], flush=True)

    def save():
        (OUT / "followup.json").write_text(json.dumps(rows, indent=1, default=str) + "\n")

    save()
    todo = list(rows.items())
    with cf.ThreadPoolExecutor(6) as ex:
        for k in range(0, len(todo), 12):
            list(ex.map(lookup, todo[k:k + 12]))
            save()


if __name__ == "__main__":
    main()
