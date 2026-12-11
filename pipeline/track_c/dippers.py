"""Track C: irregular dimming ("dipper") search in Gaia DR4 variability statistics.

A swarm under construction, or large orbiting structures, could make a star dip irregularly (as in
KIC 8462852, "Tabby's Star").  Gaia DR4 publishes summary statistics of every source's epoch photometry
(gaiadr4.vari_summary).  Dips make the magnitude distribution skewed towards fainter values, so we look
for nearby stars with:
  * >= 30 G-band epochs, G < 17
  * skewness of G magnitude > SKEW_MIN (dips, not flares or brightenings)
  * trimmed range > RANGE_MIN mag and scatter > 3x the photometric errors (real, not noise)
and record Gaia's own classifications (eclipsing binary, rotation, RR Lyrae, microlensing, AGN) as flags.
Eclipsing binaries are the main natural mimic; young stars with dusty disks are the second.

  python -m pipeline.track_c.dippers A-0123
"""
from __future__ import annotations

import datetime as dt
import io
import json
import pathlib
import sys
import time

import pandas as pd
import requests

from pipeline.track_a.query import TAP_SYNC, unit_bounds

ROOT = pathlib.Path(__file__).resolve().parents[2]
SKEW_MIN, RANGE_MIN, SIG_MIN, MIN_EPOCHS, G_MAX = 1.0, 0.05, 3.0, 30, 17.0

ADQL = """
SELECT g.source_id, g.ra, g.dec, g.parallax, g.phot_g_mean_mag, g.bp_rp,
       v.num_selected_g_fov, v.skewness_mag_g_fov, v.trimmed_range_mag_g_fov, v.std_dev_over_rms_err_mag_g_fov,
       v.abbe_mag_g_fov, v.in_vari_eclipsing_binary, v.in_vari_rotation_modulation, v.in_vari_rrlyrae,
       v.in_vari_microlensing, v.in_vari_agn
FROM gaiadr4.gaia_source AS g
JOIN gaiadr4.vari_summary AS v ON v.source_id = g.source_id
WHERE g.source_id >= {lo} AND g.source_id < {hi}
  AND g.parallax > 3.3333 AND g.parallax_over_error > 10 AND g.ruwe < 1.4 AND g.phot_g_mean_mag < {gmax}
  AND v.num_selected_g_fov >= {nmin}
"""


def fetch(pixel: int) -> pd.DataFrame:
    lo, hi = unit_bounds(pixel)
    q = ADQL.format(lo=lo, hi=hi, gmax=G_MAX, nmin=MIN_EPOCHS)
    for attempt in range(3):
        r = requests.post(TAP_SYNC, data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q,
                                          "MAXREC": 2000000}, timeout=900)
        if r.ok and not r.text.lstrip().startswith("<"):
            return pd.read_csv(io.StringIO(r.text))
        time.sleep(30 * (attempt + 1))
    raise RuntimeError(f"DR4 query failed for pixel {pixel}: HTTP {r.status_code}: {r.text[-400:]}")


def select(df: pd.DataFrame) -> pd.DataFrame:
    m = ((df["skewness_mag_g_fov"] > SKEW_MIN) & (df["trimmed_range_mag_g_fov"] > RANGE_MIN)
         & (df["std_dev_over_rms_err_mag_g_fov"] > SIG_MIN))
    return df[m].copy()


def flags(row) -> list[str]:
    names = {"in_vari_eclipsing_binary": "gaia_eclipsing_binary", "in_vari_rotation_modulation": "gaia_rotation",
             "in_vari_rrlyrae": "gaia_rrlyrae", "in_vari_microlensing": "gaia_microlensing", "in_vari_agn": "gaia_agn"}
    return [v for k, v in names.items() if str(row.get(k)).lower() in ("true", "1")]


def run(unit: str, df: pd.DataFrame | None = None) -> dict:
    pixel = int(unit.split("-")[1])
    df = fetch(pixel) if df is None else df
    sel = select(df)
    dippers = []
    for _, r in sel.sort_values("skewness_mag_g_fov", ascending=False).iterrows():
        dippers.append({"source_id_dr4": int(r["source_id"]), "ra": round(float(r["ra"]), 6),
                        "dec": round(float(r["dec"]), 6), "dist_pc": round(1000 / float(r["parallax"]), 1),
                        "G": round(float(r["phot_g_mean_mag"]), 3), "bp_rp": round(float(r["bp_rp"]), 3),
                        "n_epochs": int(r["num_selected_g_fov"]), "skew": round(float(r["skewness_mag_g_fov"]), 3),
                        "trimmed_range_mag": round(float(r["trimmed_range_mag_g_fov"]), 4),
                        "scatter_over_err": round(float(r["std_dev_over_rms_err_mag_g_fov"]), 2),
                        "flags": flags(r)})
    res = {"unit_id": unit, "track": "C", "gaia_release": "gaiadr4", "n_stars": int(len(df)),
           "criteria": {"skew_min": SKEW_MIN, "range_min": RANGE_MIN, "sig_min": SIG_MIN,
                        "min_epochs": MIN_EPOCHS, "G_max": G_MAX},
           "n_dippers": len(dippers), "n_dippers_unclassified": sum(1 for d in dippers if not d["flags"]),
           "dippers": dippers, "run_utc": dt.datetime.now(dt.timezone.utc).isoformat(timespec="seconds")}
    out = ROOT / "results" / "dippers" / f"{unit}.json"
    out.write_text(json.dumps(res, indent=1) + "\n")
    print(f"{unit}: {len(df)} stars, {len(dippers)} dippers ({res['n_dippers_unclassified']} unclassified)")
    return res


if __name__ == "__main__":
    for u in sys.argv[1:]:
        try:
            run(u)
        except Exception as e:
            print(f"::warning::{u} failed: {e}")
