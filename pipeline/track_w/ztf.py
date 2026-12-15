"""ZTF dip search for Track W: the 100 pc white dwarfs (dec > -28) plus every infrared-excess white dwarf
that was not rejected.  Writes results/track_w/ztf/shard-<k>.json.

  python -m pipeline.track_w.ztf --shard 0 --of 8 [--max-seconds 18000]
"""
from __future__ import annotations

import argparse
import json
import pathlib
import time

from pipeline.track_w import analysis, fetch

ROOT = pathlib.Path(__file__).resolve().parents[2]
D = ROOT / "results" / "track_w"


def targets() -> list[list]:
    seen, out = set(), []
    for p in sorted((D / "units").glob("W-*.json")):
        u = json.loads(p.read_text())
        for t in u["ztf_targets"]:
            if t[0] not in seen:
                seen.add(t[0])
                out.append(t + ["100pc"])
        for s in u["sources"]:
            if s["tier"] != "rejected" and s["dec"] > -28 and s["gaia_id"] not in seen:
                seen.add(s["gaia_id"])
                out.append([s["gaia_id"], s["ra"], s["dec"], s["G"], "ir_excess"])
    return out


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--shard", type=int, default=0)
    ap.add_argument("--of", type=int, default=1)
    ap.add_argument("--max-seconds", type=float, default=18000)
    a = ap.parse_args(argv)
    t0 = time.time()
    tg = [t for i, t in enumerate(targets()) if i % a.of == a.shard]
    out = {"shard": a.shard, "of": a.of, "n_targets": len(tg), "done": 0, "errors": 0, "no_data": 0, "flagged": []}
    for gid, ra, dec, g, why in tg:
        if time.time() - t0 > a.max_seconds:
            break
        try:
            lc = fetch.ztf_lightcurve(ra, dec)
        except Exception as e:
            out["errors"] += 1
            print(f"{gid}: {e}")
            continue
        out["done"] += 1
        if lc.empty:
            out["no_data"] += 1
            continue
        r = analysis.dips(lc)
        fl = analysis.dip_flags(r)
        if "repeated_deep_dips" in fl:
            out["flagged"].append({"gaia_id": gid, "ra": ra, "dec": dec, "G": g, "sample": why, "flags": fl,
                                   "objects": [o for o in r["objects"] if o["n_dip"]]})
    (D / "ztf").mkdir(parents=True, exist_ok=True)
    (D / "ztf" / f"shard-{a.shard}.json").write_text(json.dumps(out, indent=1) + "\n")
    print({k: v for k, v in out.items() if k != "flagged"}, "flagged:", len(out["flagged"]))


if __name__ == "__main__":
    main()
