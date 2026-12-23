"""Automatic checks for unvetted candidates, run on GitHub Actions (needs internet).

For each candidate it saves results/vetting_auto/<source_id>/checks.json and image cutouts:
  * Gaia sources within 12 arcsec (the WISE W4 beam) that could blend into the WISE photometry
  * SIMBAD objects within 15 arcsec and their types (galaxy, YSO, ... ) when SIMBAD is reachable
  * Legacy Survey DR10 optical and unWISE (NEOWISE-7) infrared JPEG cutouts for a person or Claude to inspect
  * Infrared proper motion (pipeline/track_a/ir_motion.py): does the CatWISE2020 source move with the Gaia
    star, plus AllWISE profile-fit chi2 per band as a blend hint

It never sets a final verdict except obvious rejections: a SIMBAD galaxy/QSO/YSO/disk type within 6 arcsec.
Priority order: energy-balance-consistent and swarm-preferring, then energy-balance-consistent, then
swarm-preferring, then highest significance.

  python -m pipeline.vet --max 15
  python -m pipeline.vet --sources 589125481283408000 1382999264817481088   # re-check these, even if checked before
"""
from __future__ import annotations

import argparse
import io
import json
import pathlib

import numpy as np
import pandas as pd
import requests

from pipeline.track_a import ir_motion
from pipeline.track_d import tap as irsa_tap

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
    out["ir_motion"] = ir_motion_check(c, tap_fn=tap)
    if isinstance(out["gaia_neighbours_12arcsec"], str) or str(out["ir_motion"].get("verdict", "")).startswith("error"):
        # Gaia or IRSA was down: save nothing, so the candidate is picked up again next run (an error-only
        # checks.json used to block re-vetting).
        return "skipped"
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


def irsa(q):
    # IRSA async TAP, as Track D uses it. The first re-check with the sync endpoint stalled for 60 min (2026-12-13).
    return irsa_tap.query(q, timeout_s=300)


def ir_motion_check(c, tap_fn=tap, irsa_fn=irsa):
    ra, dec, sid = c["ra"], c["dec"], c["source_id"]
    try:
        g = tap_fn(GAIA, f"SELECT ra, dec, pmra, pmdec, pmra_error, pmdec_error FROM gaiadr3.gaia_source WHERE source_id = {sid}")
        if not len(g) or not (g.pmra.notna().iloc[0]):
            return {"verdict": "no_gaia_motion"}
        gaia = {k: float(g[k].iloc[0]) for k in g.columns}
    except Exception as e:
        return {"verdict": f"error: {e}"}
    cw_row = None
    try:
        cw = irsa_fn(ir_motion.catwise_query(ra, dec))
        if len(cw):
            cw["sep"] = ((cw.ra - ra) ** 2 * np.cos(np.radians(dec)) ** 2 + (cw.dec - dec) ** 2) ** 0.5 * 3600
            cw_row = cw.sort_values("sep").iloc[0].to_dict()
    except Exception as e:
        return {"verdict": f"error: {e}"}
    out = ir_motion.assess(gaia, cw_row, c.get("chi_W2"))
    if cw_row:
        out["catwise_source"] = str(cw_row.get("source_name"))
        out["catwise_n_within_5arcsec"] = int(len(cw))
    try:
        aw = irsa_fn(ir_motion.allwise_profile_query(ra, dec))
        out["allwise_profile"] = aw.round(3).to_dict("records")
    except Exception as e:
        out["allwise_profile"] = f"unavailable: {e}"
    return out


def priority(c) -> tuple:
    """Sort key of the review queue: smaller is reviewed earlier."""
    eb = bool((c.get("energy_balance") or {}).get("consistent_within_3x"))
    sw = c["prefers_swarm_template"]
    return (not (eb and sw), not eb, not sw, -max(c["chi_W3"], c["chi_W4"] if c["chi_W4"] == c["chi_W4"] else 0))


def awaiting_review(entry: dict | None) -> bool:
    """True until a person or Claude has judged the candidate.  Passing the bulk rules is not a judgement: those
    candidates used to drop out of this queue, so nobody ever looked at them.  A review of the WISE images alone also
    leaves a candidate here, because the sharper optical images still have to be checked."""
    return entry is None or (entry["status"] == "needs_followup"
                             and str(entry.get("checked_by", "")).startswith(("pipeline.track_a.", "Claude WISE image review")))


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--max", type=int, default=15)
    ap.add_argument("--sources", nargs="*", default=None, help="Gaia DR3 source ids to (re)check")
    a = ap.parse_args(argv)
    vpath = ROOT / "results" / "vetting.json"
    vetting = json.loads(vpath.read_text()) if vpath.exists() else {}
    cands = []
    for p in sorted((ROOT / "results" / "units").glob("A-*.json")):
        for c in json.loads(p.read_text()).get("candidates", []):
            sid = str(c["source_id"])
            if a.sources:
                if sid in a.sources:
                    cands.append(c)
            elif awaiting_review(vetting.get(sid)) and not (ROOT / "results" / "vetting_auto" / sid / "checks.json").exists():
                cands.append(c)
    spath = ROOT / "results" / "vetting_auto" / "screen.csv"
    tier = dict(pd.read_csv(spath)[["source_id", "tier"]].astype(str).values) if spath.exists() else {}
    cands.sort(key=lambda c: (tier.get(str(c["source_id"]), "2"), priority(c)))  # best tier of screen.py first
    for c in (cands if a.sources else cands[: a.max]):
        auto = check(c)
        if auto == "skipped":
            print(c["source_id"], "skipped: archive unavailable, will retry", flush=True)
            continue
        if auto and awaiting_review(vetting.get(str(c["source_id"]))):
            vetting[str(c["source_id"])] = auto
        print(c["source_id"], auto["status"] if auto else "needs review", flush=True)
    vpath.write_text(json.dumps(vetting, indent=1) + "\n")


if __name__ == "__main__":
    main()
