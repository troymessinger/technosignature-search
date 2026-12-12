"""Entry point of the volunteer release image (docs/volunteer.md).

  python -m pipeline.volunteer --next 3 --out /out      # pick 3 free Track A units at random, run them
  python -m pipeline.volunteer --units A-0123 --out /out
  python -m pipeline.volunteer --self-test               # offline check that the image works
  python -m pipeline.volunteer --version

It runs only the code baked into the release image. The network is used for two things: the Gaia
Archive query of each unit, and a read of which units are already done (the file names in
results/units/ on main and open `claim:` issues). Those names can only remove units from the unit list
shipped in the image, so nothing fetched is ever executed or used to build a command. The only files it
writes are results/units-style `A-NNNN.json` files in --out, which a volunteer submits as a results PR
and `verify-results` re-runs.
"""
from __future__ import annotations

import argparse
import csv
import os
import pathlib
import random
import re
import sys

import requests

from pipeline import __version__

ROOT = pathlib.Path(__file__).resolve().parents[1]
REPO = "troymessinger/technosignature-search"
UNIT_RE = re.compile(r"^A-(\d{4})$")


def all_units() -> list[str]:
    with open(ROOT / "work_units" / "track_a_units.csv") as f:
        return [row["unit_id"] for row in csv.DictReader(f) if UNIT_RE.match(row["unit_id"])]


def done_on_main() -> set[str]:
    """Unit ids that already have a result on main, read from the file names only."""
    r = requests.get(f"https://api.github.com/repos/{REPO}/contents/results/units",
                     params={"ref": "main"}, timeout=30, headers={"Accept": "application/vnd.github+json"})
    r.raise_for_status()
    names = (it.get("name", "") for it in r.json() if isinstance(it, dict))
    return {n[:-5] for n in names if n.endswith(".json") and UNIT_RE.match(n[:-5])}


def taken() -> set[str]:
    from pipeline.next_unit import claimed  # open `claim: A-NNNN` issues
    return done_on_main() | claimed()


def check_unit(u: str) -> str:
    u = u.strip().upper()
    m = UNIT_RE.match(u)
    if not m or int(m.group(1)) > 767:
        raise SystemExit(f"{u!r} is not a Track A unit id (A-0000 to A-0767)")
    return u


def self_test() -> None:
    import numpy as np
    import pandas as pd

    from pipeline.track_a import analysis

    rng = np.random.default_rng(1)
    n = 400
    bp_rp, ks = rng.uniform(0.5, 3.5, n), rng.uniform(5, 9, n)
    df = pd.DataFrame({
        "source_id": np.arange(n) + 10**15, "ra": rng.uniform(0, 10, n), "dec": rng.uniform(0, 10, n),
        "parallax": rng.uniform(4, 50, n), "parallax_over_error": 50, "ruwe": 1.0, "phot_g_mean_mag": ks + 2,
        "bp_rp": bp_rp, "teff_gspphot": np.nan, "ks_m": ks,
        "w1mpro": ks - 0.03 - 0.02 * bp_rp, "w1mpro_error": 0.02,
        "w2mpro": ks - 0.05 - 0.03 * bp_rp, "w2mpro_error": 0.02,
        "w3mpro": ks - 0.05 - 0.05 * bp_rp, "w3mpro_error": 0.03,
        "w4mpro": ks - 0.08 - 0.06 * bp_rp, "w4mpro_error": 0.06,
        "ph_qual": "AAAB", "cc_flags": "0000", "ext_flg": 0, "var_flg": "nnnn", "allwise_neighbours": 1,
    })
    res = analysis.run(df, "A-TEST")
    assert res["status"] == "ok", res["status"]
    print(f"self-test ok: technosignature-search {__version__}, {res['counts']}")


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(prog="technosignature-search", description=__doc__.split("\n")[0])
    ap.add_argument("--next", type=int, metavar="N", help="run N free units, chosen at random")
    ap.add_argument("--units", help="comma-separated unit ids to run, e.g. A-0123,A-0124")
    ap.add_argument("--out", default="/out", help="folder for the result files (default /out)")
    ap.add_argument("--contributor", default="anonymous", help="your GitHub handle, for credit")
    ap.add_argument("--no-injection", action="store_true", help="skip injection-recovery (faster)")
    ap.add_argument("--self-test", action="store_true", help="offline check that the image works")
    ap.add_argument("--version", action="store_true")
    a = ap.parse_args(argv)

    if a.version:
        print(f"technosignature-search {__version__} (commit {os.environ.get('TS_GIT_COMMIT', 'unknown')})")
        return 0
    if a.self_test:
        self_test()
        return 0
    if not re.fullmatch(r"[A-Za-z0-9-]{1,39}", a.contributor):
        raise SystemExit("--contributor must be a GitHub handle (letters, digits and '-')")

    if a.units:
        units = [check_unit(u) for u in a.units.split(",") if u.strip()]
    elif a.next:
        if not 1 <= a.next <= 50:
            raise SystemExit("--next must be between 1 and 50")
        try:
            busy = taken()
        except requests.RequestException as e:
            raise SystemExit(f"Could not read which units are done from GitHub ({e}). Try again later, "
                             "or pass --units with ids you have claimed.")
        free = [u for u in all_units() if u not in busy]
        if not free:
            print("ALL_DONE: every Track A unit has a result or a claim. Thank you!")
            return 0
        units = sorted(random.sample(free, min(a.next, len(free))))
    else:
        ap.error("give --next N or --units A-NNNN (or --self-test)")

    out = pathlib.Path(a.out)
    try:
        out.mkdir(parents=True, exist_ok=True)
        (out / ".write-test").write_text("")
        (out / ".write-test").unlink()
    except OSError as e:
        raise SystemExit(f"Cannot write to {out} ({e}). Mount a folder there with -v \"$PWD/out:/out\".")

    from pipeline import run_unit

    written = []
    for u in units:
        print(f"--- {u}", flush=True)
        args = [u, "--out-dir", str(out), "--contributor", a.contributor]
        if a.no_injection:
            args.append("--no-injection")
        try:
            written.append(run_unit.main(args))
        except (requests.RequestException, RuntimeError) as e:
            print(f"{u}: the Gaia Archive did not answer ({e}). Stopping; no result written for it.")
            break
    print(f"\nWrote {len(written)} result file(s) to {out}. Next: copy them into results/units/ in your fork "
          "and open a pull request (docs/volunteer.md). GitHub Actions re-runs every unit before it is merged. "
          "A candidate is never a detection (docs/cautions.md).")
    return 0 if len(written) == len(units) else 1


if __name__ == "__main__":
    sys.exit(main())
