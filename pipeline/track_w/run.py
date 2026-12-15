"""Process one Track W unit and write results/track_w/units/<unit>.json.

  python -m pipeline.track_w.run W-042
"""
from __future__ import annotations

import argparse
import collections
import datetime as dt
import hashlib
import json
import pathlib

import numpy as np

from pipeline import __version__
from pipeline.run_unit import _git_commit
from pipeline.track_d.run import write_unit
from pipeline.track_w import analysis, fetch, units

ROOT = pathlib.Path(__file__).resolve().parents[2]
OUT = ROOT / "results" / "track_w" / "units"
ZTF_PLX_MIN = 10.0     # mas: the 100 pc sample goes to the ZTF dip search
ZTF_DEC_MIN = -28.0
CONTROL_OFFSET = 60.0


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("unit")
    ap.add_argument("--contributor", default="anonymous")
    ap.add_argument("--catalogue", help="local copy from pipeline.track_w.catalogue")
    a = ap.parse_args(argv)
    u = units.unit(a.unit)
    wd, mirror = fetch.white_dwarfs(u, a.catalogue)
    wise = fetch.allwise(wd)
    ctrl = fetch.allwise(wd, offset_arcsec=CONTROL_OFFSET)   # same WDs moved 60" north: chance alignments
    density = analysis.wise_density_per_arcsec2(ctrl, len(wd))
    ctrl_rows, _, _ = analysis.analyse(wd, ctrl, None, density)
    first, _, _ = analysis.analyse(wd, wise)
    ids = {int(s["gaia_id"]) for s in first}
    sub = wd[wd.GaiaEDR3.isin(ids)]
    nbrs = fetch.gaia_neighbours(sub) if len(sub) else None
    rows, sens, stats = analysis.analyse(wd, wise, nbrs, density)
    control = collections.Counter(r["class"] for r in ctrl_rows if r["tier"] != "rejected")
    tiers = collections.Counter(r["tier"] for r in rows)
    classes = collections.Counter((r["class"], r["tier"]) for r in rows)
    ztf = wd[(wd.Plx > ZTF_PLX_MIN) & (wd.DEdeg > ZTF_DEC_MIN)]
    ra, dec = fetch.propagate(ztf, fetch.ZTF_EPOCH)
    digest = hashlib.sha256(wd.sort_values("GaiaEDR3").to_csv(index=False).encode()).hexdigest()
    res = {
        "unit_id": a.unit, "track": "W", "box": u, "area_deg2": round(units.area_deg2(u), 2),
        "counts": {**stats, **{t: tiers.get(t, 0) for t in ("rejected", "flagged", "clean")}},
        "class_counts": {f"{c}|{t}": n for (c, t), n in sorted(classes.items())},
        "flag_counts": dict(sorted(collections.Counter(f for r in rows for f in r["flags"]).items())),
        "sensitivity": sens,
        "control": {"offset_arcsec": CONTROL_OFFSET, "wise_per_arcmin2": round(density * 3600, 3),
                    "excess_not_rejected_by_class": dict(sorted(control.items())),
                    "note": "AllWISE matched at positions 60 arcsec north of each WD: every 'excess' here is a chance alignment"},
        "ztf_targets": [[str(int(g)), round(float(r_), 6), round(float(d_), 6), round(float(m), 2)]
                        for g, r_, d_, m in zip(ztf.GaiaEDR3, ra, dec, ztf.Gmag)],
        "provenance": {"pipeline_version": __version__, "git_commit": _git_commit(),
                       "archives": {"white_dwarfs": f"{fetch.WD_CAT} Pwd>={fetch.P_WD_MIN} via {mirror}",
                                    "infrared": "IRSA allwise_p3as_psd (6 arcsec, positions moved to epoch 2010.5)",
                                    "neighbours": "IRSA gaia_dr3_source (8 arcsec, excess sources only)"},
                       "input_rows": int(len(wd)), "input_sha256": digest, "allwise_rows": int(len(wise)),
                       "run_utc": dt.datetime.now(dt.timezone.utc).isoformat(timespec="seconds"), "contributor": a.contributor},
        "sources": rows,
    }
    OUT.mkdir(parents=True, exist_ok=True)
    write_unit(OUT / f"{a.unit}.json", res)
    print(f"{a.unit}: {res['counts']}")


if __name__ == "__main__":
    main()
