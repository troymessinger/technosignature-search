"""Literature checks for Track W sources that survive the automatic cuts: SIMBAD (object type, spectral type)
and published white dwarf infrared-excess catalogues on VizieR.  Writes results/track_w/known.json.

A hit in an infrared-excess catalogue means the excess is already known and was explained by its authors as
dust or a companion; a DAZ/DBZ spectral type (metal pollution) is the usual signature of a natural debris disk.

  python -m pipeline.track_w.known
"""
from __future__ import annotations

import argparse
import json
import pathlib
import time

import numpy as np

from pipeline.track_w import fetch

ROOT = pathlib.Path(__file__).resolve().parents[2]
D = ROOT / "results" / "track_w"
KNOWN_CATS = [
    ("J/A+A/707/A268", "Murillo-Ojeda+2026 Gaia 100 pc WDs with IR excess"),
    ("J/MNRAS/489/3990", "Rebassa-Mansergas+2019 IR-excess WDs, Gaia 100 pc"),
    ("J/ApJ/920/156", "Lai+2021 IR excess around bright WDs, Gaia+unWISE II"),
    ("J/ApJ/902/127", "Xu+2020 bright Gaia WDs with unWISE photometry"),
]
BINARY_OTYPES = {"**", "EB*", "SB*", "CV*", "Nova", "XB*", "LXB", "HXB"}  # SIMBAD otypes of binaries / CVs


def _epoch2000(s):
    dt = 2000.0 - 2016.0
    pmra, pmde = (s.get("pmra") or 0.0), (s.get("pmdec") or 0.0)
    return s["ra"] + pmra * dt / 3.6e6 / np.cos(np.radians(s["dec"])), s["dec"] + pmde * dt / 3.6e6


def verdict(out: dict) -> dict:
    """Classify from stored SIMBAD rows and catalogue hits.  Only the nearest SIMBAD object within 3 arcsec is
    taken to be the white dwarf itself."""
    rows = [r for r in (out["simbad"].get("rows") or []) if float(r.get("sep") or 99) < 3.0][:1]
    sp = str(rows[0].get("sp_type") or "") if rows else ""
    sp = "" if sp == "nan" else sp
    ot = str(rows[0].get("otype")) if rows else ""
    v = []
    if any(c.get("n", 0) > 0 for c in out["catalogues"].values()):
        v.append("known_ir_excess")
    if any(x in sp.upper() for x in ("DAZ", "DBZ", "DZ", "DBAZ", "DAZB")):
        v.append("metal_polluted")
    if ot in BINARY_OTYPES or "+" in sp:
        v.append("known_binary")
    return {"simbad_main_id": rows[0].get("main_id") if rows else None, "simbad_otype": ot or None,
            "simbad_sp_type": sp or None, "verdict": v}


def check(s) -> dict:
    ra0, de0 = _epoch2000(s)
    out = {"simbad": fetch.simbad_cone(ra0, de0, 5.0), "catalogues": {}}
    for cat, what in KNOWN_CATS:
        out["catalogues"][cat] = {"what": what, **fetch.vizier_cone(cat, s["ra"], s["dec"], 3.0)}
    out.update(verdict(out))
    return out


ORDER = {"waste_heat_compatible": 0, "warm_dust_like": 1, "companion_like": 2, "unfit": 3}


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--max-seconds", type=float, default=9000)
    a = ap.parse_args(argv)
    t0 = time.time()
    srcs = []
    for p in sorted((D / "units").glob("W-*.json")):
        srcs += [s for s in json.loads(p.read_text())["sources"] if s["tier"] != "rejected"]
    # waste-heat candidates first, then clean before flagged, brightest first: a time-out drops the least useful
    srcs.sort(key=lambda s: (ORDER.get(s["class"], 9), s["tier"] != "clean", s.get("G") or 99))
    ztf = [f for p in sorted((D / "ztf").glob("shard-*.json")) for f in json.loads(p.read_text())["flagged"]]
    srcs = ztf + srcs
    path = D / "known.json"
    done = json.loads(path.read_text()) if path.exists() else {}
    for s in srcs:
        if time.time() - t0 > a.max_seconds:
            print("time budget reached; unchecked sources stay 'unvetted'")
            break
        if s["gaia_id"] in done and "error" not in done[s["gaia_id"]]["simbad"]:
            continue
        done[s["gaia_id"]] = check(s)
        print(s["gaia_id"], done[s["gaia_id"]]["verdict"], done[s["gaia_id"]]["simbad_main_id"], flush=True)
        if len(done) % 50 == 0:
            path.write_text(json.dumps(dict(sorted(done.items())), indent=1, default=str) + "\n")
    path.write_text(json.dumps(dict(sorted(done.items())), indent=1, default=str) + "\n")
    errs = {c: sum(1 for v in done.values() if "error" in v["catalogues"].get(c, {})) for c, _ in KNOWN_CATS}
    print("catalogue errors:", errs)


if __name__ == "__main__":
    main()
