"""Print the next unclaimed Track A unit: not in results/units/ and not claimed by an open issue.

Claims are open GitHub issues titled 'claim: A-0123'.  Uses the public GitHub API (no token needed
for a public repository; set GITHUB_TOKEN to raise the rate limit).
"""
from __future__ import annotations

import csv
import os
import pathlib
import re

import requests

ROOT = pathlib.Path(__file__).resolve().parents[1]
REPO = os.environ.get("TS_REPO", "troymessinger/technosignature-search")


def claimed() -> set[str]:
    out, page = set(), 1
    hdr = {"Authorization": f"Bearer {os.environ['GITHUB_TOKEN']}"} if os.environ.get("GITHUB_TOKEN") else {}
    while True:
        r = requests.get(f"https://api.github.com/repos/{REPO}/issues",
                         params={"state": "open", "per_page": 100, "page": page}, headers=hdr, timeout=30)
        r.raise_for_status()
        items = r.json()
        for it in items:
            m = re.match(r"claim:\s*([AB]-\d{4})", it["title"], re.I)
            if m:
                out.add(m.group(1).upper())
        if len(items) < 100:
            return out
        page += 1


def main(argv=None):
    import argparse
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--list", type=int, default=1, metavar="N", help="print up to N free units")
    ap.add_argument("--skip", nargs="*", default=[], metavar="UNIT",
                    help="units to leave out, e.g. ones that already failed in this run")
    args = ap.parse_args(argv)
    done = {p.stem for p in (ROOT / "results" / "units").glob("A-*.json")}
    taken = done | claimed() | {u.upper() for u in args.skip}
    with open(ROOT / "work_units" / "track_a_units.csv") as f:
        free = [row["unit_id"] for row in csv.DictReader(f) if row["unit_id"] not in taken]
    if not free:
        print("ALL_DONE")
    for u in free[:args.list]:
        print(u)


if __name__ == "__main__":
    main()
