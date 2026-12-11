"""Deep optical check for Track D sources (Legacy Survey DR10 via NOIRLab Astro Data Lab, from Actions).

A fully enclosed star emits nothing in the optical, to any depth.  A dusty galaxy or obscured AGN at
z ~ 0.5-3, which is the dominant mimic at high latitude, almost always has a host detected at r ~ 22-25.
So any Legacy Survey source within 2 arcsec rejects a candidate; the reason is written to
results/track_d/vetting.json with the optical magnitudes so a person can check it.

  python -m pipeline.track_d.optical --max 400
"""
from __future__ import annotations

import argparse
import datetime as dt
import io
import json
import pathlib
import time

import pandas as pd
import requests

ROOT = pathlib.Path(__file__).resolve().parents[2]
D = ROOT / "results" / "track_d"
DATALAB = "https://datalab.noirlab.edu/tap/sync"
RADIUS_ARCSEC = 2.0
# Data Lab passes queries to PostgreSQL, so use its q3c cone search rather than ADQL CONTAINS.
Q = ("SELECT TOP 5 ra, dec, type, mag_g, mag_r, mag_z FROM ls_dr10.tractor "
     "WHERE 't' = q3c_radial_query(ra, dec, {ra:.6f}, {dec:.6f}, {r:.6f})")
Q_COVER = ("SELECT COUNT(*) AS n FROM ls_dr10.tractor "
           "WHERE 't' = q3c_radial_query(ra, dec, {ra:.6f}, {dec:.6f}, 0.0167)")
SIMBAD = "https://simbad.cds.unistra.fr/simbad/sim-tap/sync"
Q_SIMBAD = ("SELECT main_id, otype, DISTANCE(POINT('ICRS', ra, dec), POINT('ICRS', {ra:.6f}, {dec:.6f})) * 3600 AS sep "
            "FROM basic WHERE CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {ra:.6f}, {dec:.6f}, {r:.6f})) = 1 ORDER BY sep")


def simbad(ra, dec, r_arcsec=6.0):
    r = requests.post(SIMBAD, data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv",
                                    "QUERY": Q_SIMBAD.format(ra=ra, dec=dec, r=r_arcsec / 3600)}, timeout=15)
    if not r.ok or r.text.lstrip().startswith("<"):
        raise RuntimeError(f"SIMBAD HTTP {r.status_code}")
    return pd.read_csv(io.StringIO(r.text))


def tap(q, url=DATALAB):
    r = requests.post(url, data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q}, timeout=30)
    if not r.ok or r.text.lstrip().startswith("<"):
        raise RuntimeError(f"Data Lab HTTP {r.status_code}: {r.text[-300:]}")
    return pd.read_csv(io.StringIO(r.text))


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--max", type=int, default=400)
    ap.add_argument("--max-minutes", type=float, default=40)
    a = ap.parse_args(argv)
    vet_path = D / "vetting.json"
    vetting = json.loads(vet_path.read_text()) if vet_path.exists() else {}
    srcs = [s for p in sorted((D / "units").glob("D-*.json")) for s in json.loads(p.read_text())["sources"]
            if s["tier"] == "clean" and s["designation"] not in vetting]
    srcs.sort(key=lambda s: s["W3"])
    today = dt.date.today().isoformat()
    done, simbad_fail = 0, 0
    t0 = time.time()
    for s in srcs[: a.max]:
        if time.time() - t0 > a.max_minutes * 60:
            print("optical check: time limit reached")
            break
        known = ""
        if simbad_fail < 3:  # give up on SIMBAD after three failures in a row
            try:
                sb = simbad(s["ra"], s["dec"])
                simbad_fail = 0
                if len(sb):
                    known = f"; SIMBAD: {sb.iloc[0]['main_id']} ({sb.iloc[0]['otype']}, {sb.iloc[0]['sep']:.1f}\")"
            except Exception:
                simbad_fail += 1
        try:
            hit = tap(Q.format(ra=s["ra"], dec=s["dec"], r=RADIUS_ARCSEC / 3600))
            if len(hit):
                h = hit.iloc[0]
                vetting[s["designation"]] = {
                    "status": "rejected", "checked_by": "pipeline.track_d.optical", "date": today,
                    "reason": f"Legacy Survey DR10 {h['type']} source within {RADIUS_ARCSEC:g}\" "
                              f"(g={h['mag_g']:.2f}, r={h['mag_r']:.2f}, z={h['mag_z']:.2f}); a fully enclosed star has no optical light{known}"}
            else:
                cover = int(tap(Q_COVER.format(ra=s["ra"], dec=s["dec"]))["n"].iloc[0])
                vetting[s["designation"]] = {
                    "status": "unvetted", "checked_by": "pipeline.track_d.optical", "date": today,
                    "reason": ("no Legacy Survey DR10 source within 2\" (deep-optical dropout; check images)" if cover
                               else "outside Legacy Survey DR10 footprint") + known}
            done += 1
            if done % 25 == 0:  # save progress in case the job is cut short
                vet_path.write_text(json.dumps(dict(sorted(vetting.items())), indent=1) + "\n")
        except Exception as e:  # keep going; unchecked sources stay out of vetting.json
            print(f"{s['designation']}: {e}")
    vet_path.write_text(json.dumps(dict(sorted(vetting.items())), indent=1) + "\n")
    print(f"optical check: {done} sources checked")


if __name__ == "__main__":
    main()
