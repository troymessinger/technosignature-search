"""Process one work unit and write results/units/<unit>.json.

  python -m pipeline.run_unit A-0123              # fetch from the Gaia Archive and analyse
  python -m pipeline.run_unit A-0123 --input x.csv  # analyse a previously saved table
"""
from __future__ import annotations

import argparse
import datetime as dt
import hashlib
import json
import os
import pathlib
import subprocess

import pandas as pd

from pipeline import __version__
from pipeline.track_a import analysis, injection, query

ROOT = pathlib.Path(__file__).resolve().parents[1]


def _git_commit() -> str:
    # Release images have no .git; the release workflow bakes the tagged commit in as TS_GIT_COMMIT.
    if os.environ.get("TS_GIT_COMMIT"):
        return os.environ["TS_GIT_COMMIT"]
    try:
        return subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT, text=True).strip()
    except Exception:
        return "unknown"


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("unit", help="work unit id, e.g. A-0123")
    ap.add_argument("--input", help="CSV saved from an earlier fetch")
    ap.add_argument("--save-input", help="also save the fetched table to this CSV path")
    ap.add_argument("--no-injection", action="store_true")
    ap.add_argument("--contributor", default="anonymous", help="GitHub handle to credit")
    ap.add_argument("--out-dir", help="write the unit JSON here instead of results/units/")
    a = ap.parse_args(argv)

    track, num = a.unit.split("-")
    if track != "A":
        raise SystemExit("Only Track A units are implemented so far.")
    pixel = int(num)
    df = pd.read_csv(a.input, dtype={"ph_qual": str, "cc_flags": str, "var_flg": str}) if a.input \
        else query.fetch_unit(pixel)
    if a.save_input:
        df.to_csv(a.save_input, index=False)
    digest = hashlib.sha256(df.sort_values("source_id").to_csv(index=False).encode()).hexdigest()

    res = analysis.run(df, a.unit)
    if not a.no_injection and res["status"] == "ok":
        clean, _ = analysis.quality_cuts(df)
        res["injection_recovery"] = injection.run(clean)
    res["provenance"] = {
        "pipeline_version": __version__, "git_commit": _git_commit(), "gaia_release": query.GAIA_RELEASE,
        "query": query.build_query(pixel), "input_rows": int(len(df)), "input_sha256": digest,
        "run_utc": dt.datetime.now(dt.timezone.utc).isoformat(timespec="seconds"), "contributor": a.contributor,
    }
    out = (pathlib.Path(a.out_dir) if a.out_dir else ROOT / "results" / "units") / f"{a.unit}.json"
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(res, indent=1, default=float) + "\n")
    shown = out.relative_to(ROOT) if out.is_relative_to(ROOT) else out
    print(f"{a.unit}: {res['counts']} -> {len(res.get('candidates', []))} candidates; wrote {shown}")
    return out


if __name__ == "__main__":
    main()
