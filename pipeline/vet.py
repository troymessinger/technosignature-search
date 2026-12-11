"""Automatic checks for unvetted candidates, run on GitHub Actions (needs internet).

For each candidate it saves results/vetting_auto/<source_id>/checks.json and image cutouts:
  * Gaia sources within 12 arcsec (the WISE W4 beam) that could blend into the WISE photometry
  * SIMBAD objects within 15 arcsec and their types (galaxy, YSO, ... ) when SIMBAD is reachable
  * Legacy Survey DR10 optical and unWISE (NEOWISE-7) infrared JPEG cutouts for a person or Claude to inspect

It never sets a final verdict except obvious rejections: a SIMBAD galaxy/QSO/YSO/disk type within 6 arcsec.
Priority order: energy-balance-consistent and swarm-preferring, then energy-balance-consistent, then
swarm-preferring, then highest significance.

  python -m pipeline.vet --max 15
"""
from __future__ import annotations

import argparse
import io
import json
import pathlib

import pandas as pd
import requests

ROOT = pathlib.Path(__file__).resolve().parents[1]
GAIA = "https://gea.esac.esa.int/tap-server/tap/sync"
SIMBAD = "https://simbad.cds.unistra.fr/simbad/sim-tap/sync"
REJECT_OTYPES = ("G", "QSO", "AGN", "Sy1", "Sy2", "BLL", "YSO", "TT*", "Ae*", "Or*", "HH", "PN", "C*", "OH*",
                 "pA*", "IR", "s*r")
CUTOUTS = {
    "legacy_dr10.jpg": "https://www.legacysurvey.org/viewer/jpeg-cutout?ra={ra}&dec={dec}&layer=ls-dr10&pixscale=0.262&size=128",
    "unwise_neo7.jpg": "https://www.legacysurvey.org/viewer/jpeg-cutout?ra={ra}&dec={dec}&layer=unwise-neo7&pixscale=1.375&size=64",
}


def tap(url, q):
    r = requests.post(url, data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q}, timeout=120)
    if not r.ok or r.text.lstrip().startswith("<"):
        raise RuntimeError(f"{url}: HTTP {r.status_code}")
    return pd.read_csv(io.StringIO(r.text))


def check(c):
    ra, dec, sid = c["ra"], c["dec"], c["source_id"]
    out = {"source_id": sid, "ra": ra, "dec": dec}
    circ = lambda rad: f"CONTAINS(POINT('ICRS',ra,dec), CIRCLE('ICRS',{ra},{dec},{rad / 3600}))=1"
    try:
        nb = tap(GAIA, f"SELECT source_id, phot_g_mean_mag, parallax, DISTANCE(POINT('ICRS',ra,dec), POINT('ICRS',{ra},{dec}))*3600 AS sep "
                       f"FROM gaiadr3.gaia_source WHERE {circ(12)} AND source_id != {sid}")
        out["gaia_neighbours_12arcsec"] = nb.round(3).to_dict("records")
    except Exception as e:
        out["gaia_neighbours_12arcsec"] = f"error: {e}"
    try:
        sb = tap(SIMBAD, f"SELECT main_id, otype, DISTANCE(POINT('ICRS',ra,dec), POINT('ICRS',{ra},{dec}))*3600 AS sep "
                         f"FROM basic WHERE {circ(15)}")
        out["simbad_15arcsec"] = sb.round(2).to_dict("records")
    except Exception as e:
        out["simbad_15arcsec"] = f"unavailable: {e}"
    d = ROOT / "results" / "vetting_auto" / str(sid)
    d.mkdir(parents=True, exist_ok=True)
    for name, url in CUTOUTS.items():
        try:
            r = requests.get(url.format(ra=ra, dec=dec), timeout=60)
            if r.ok and r.headers.get("content-type", "").startswith("image"):
                (d / name).write_bytes(r.content)
        except Exception:
            pass
    out["cutouts"] = sorted(p.name for p in d.glob("*.jpg"))
    auto = None
    if isinstance(out["simbad_15arcsec"], list):
        for o in out["simbad_15arcsec"]:
            if o["sep"] < 6 and str(o["otype"]).strip() in REJECT_OTYPES:
                auto = {"status": "rejected", "reason": f"SIMBAD {o['main_id']} type {o['otype']} at {o['sep']}\"",
                        "checked_by": "pipeline.vet"}
    out["auto_verdict"] = auto
    (d / "checks.json").write_text(json.dumps(out, indent=1, default=str) + "\n")
    return auto


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--max", type=int, default=15)
    a = ap.parse_args(argv)
    vpath = ROOT / "results" / "vetting.json"
    vetting = json.loads(vpath.read_text()) if vpath.exists() else {}
    cands = []
    for p in sorted((ROOT / "results" / "units").glob("A-*.json")):
        for c in json.loads(p.read_text()).get("candidates", []):
            sid = str(c["source_id"])
            if sid not in vetting and not (ROOT / "results" / "vetting_auto" / sid / "checks.json").exists():
                cands.append(c)
    eb = lambda c: bool((c.get("energy_balance") or {}).get("consistent_within_3x"))
    cands.sort(key=lambda c: (not (eb(c) and c["prefers_swarm_template"]), not eb(c), not c["prefers_swarm_template"], -max(c["chi_W3"], c["chi_W4"] if c["chi_W4"] == c["chi_W4"] else 0)))
    for c in cands[: a.max]:
        auto = check(c)
        if auto:
            vetting[str(c["source_id"])] = auto
        print(c["source_id"], auto["status"] if auto else "needs review")
    vpath.write_text(json.dumps(vetting, indent=1) + "\n")


if __name__ == "__main__":
    main()
