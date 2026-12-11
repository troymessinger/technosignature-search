"""Process one Track D unit and write results/track_d/units/<unit>.json.

  python -m pipeline.track_d.run D-042
  python -m pipeline.track_d.run D-042 --input saved.csv --gaia saved_gaia.csv   # offline re-analysis
"""
from __future__ import annotations

import argparse
import collections
import datetime as dt
import hashlib
import json
import pathlib

import pandas as pd

from pipeline import __version__
from pipeline.run_unit import _git_commit
from pipeline.track_d import analysis, query

ROOT = pathlib.Path(__file__).resolve().parents[2]
OUT = ROOT / "results" / "track_d" / "units"


def write_unit(path, res):
    """Compact JSON: header fields indented, one source per line (units can hold thousands of sources)."""
    head = {k: v for k, v in res.items() if k != "sources"}
    body = ",\n".join(json.dumps(s, separators=(",", ":")) for s in res["sources"])
    txt = json.dumps(head, indent=1)[:-2] + ',\n "sources": [\n' + body + "\n ]\n}\n"
    json.loads(txt)
    path.write_text(txt)


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("unit")
    ap.add_argument("--input")
    ap.add_argument("--gaia")
    ap.add_argument("--contributor", default="anonymous")
    a = ap.parse_args(argv)
    u = query.unit(a.unit)
    df = pd.read_csv(a.input, dtype={"ph_qual": str, "cc_flags": str, "var_flg": str}) if a.input else query.fetch(u)
    gaia = pd.read_csv(a.gaia) if a.gaia else query.gaia_neighbours(df)
    digest = hashlib.sha256(df.sort_values("cntr").to_csv(index=False).encode()).hexdigest() if len(df) else ""
    rows = analysis.analyse(df, gaia) if len(df) else []
    flag_counts = collections.Counter(f for r in rows for f in r["flags"])
    tiers = collections.Counter(r["tier"] for r in rows)
    res = {
        "unit_id": a.unit, "track": "D", "box": u, "area_deg2": round(query.area_deg2(u), 2),
        "counts": {"preselected": len(rows), **{t: tiers.get(t, 0) for t in ("rejected", "flagged", "clean")}},
        "flag_counts": dict(sorted(flag_counts.items())),
        "sources": [r for r in rows if r["tier"] != "rejected"],
        "provenance": {"pipeline_version": __version__, "git_commit": _git_commit(), "archive": "IRSA allwise_p3as_psd + gaia_dr3_source",
                       "query": query.build_query(u), "input_rows": int(len(df)), "input_sha256": digest,
                       "run_utc": dt.datetime.now(dt.timezone.utc).isoformat(timespec="seconds"), "contributor": a.contributor},
    }
    OUT.mkdir(parents=True, exist_ok=True)
    write_unit(OUT / f"{a.unit}.json", res)
    print(f"{a.unit}: {res['counts']}")


if __name__ == "__main__":
    main()
