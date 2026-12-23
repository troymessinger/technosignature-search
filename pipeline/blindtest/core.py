"""Shared parts of the blind signal test: would a real signal have been thrown out?

A test plants synthetic signals in copies of real input data, runs the unchanged search and vetting on them, mixes
the survivors with real candidates, and has a reviewer judge the mix without knowing which is which.

The wall between fakes and real results:
  * nothing here writes under results/, work_units/ or skydex/ (check_out_dir refuses);
  * the search part runs in a job with read-only repository access;
  * planted signals carry the kind "planted" and ids that are never Gaia ids; tests/test_blindtest.py fails if either
    shows up under results/.

The seal: the key (which entries are fakes, and what happened to every fake) is stored as a workflow artifact, and
only its SHA-256 is published with the review pack.  The scoring job checks that hash after verdicts are committed.

To add another search, write a module like pipeline/blindtest/track_a.py and reuse the functions below.
"""
from __future__ import annotations

import hashlib
import json
import math
import pathlib

ROOT = pathlib.Path(__file__).resolve().parents[2]
PROTECTED = ("results", "work_units", "skydex", "_site")
MARK = "planted"


def check_out_dir(path) -> pathlib.Path:
    p = pathlib.Path(path).resolve()
    for d in PROTECTED:
        if p.is_relative_to(ROOT / d):
            raise SystemExit(f"blind test output must not go under {d}/")
    p.mkdir(parents=True, exist_ok=True)
    return p


def digest(path) -> str:
    return hashlib.sha256(pathlib.Path(path).read_bytes()).hexdigest()


def wilson(k: int, n: int, z: float = 1.96):
    if n == 0:
        return None
    p, d = k / n, 1 + z * z / n
    c, s = p + z * z / (2 * n), z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n))
    return [round(max(0.0, (c - s) / d), 4), round(min(1.0, (c + s) / d), 4)]


def rate(k: int, n: int) -> dict:
    return {"k": k, "n": n, "fraction": round(k / n, 4) if n else None, "ci95": wilson(k, n)}


def funnel(plants: list[dict], stages: list[str]) -> dict:
    """plants: dicts with "died_at" (a stage name, or None when the signal got through everything before review).
    Returns how many enter and leave every stage."""
    left, out = len(plants), []
    for s in stages:
        lost = sum(p["died_at"] == s for p in plants)
        out.append({"stage": s, "entered": left, "lost": lost, "kept": rate(left - lost, left)})
        left -= lost
    unknown = {p["died_at"] for p in plants} - set(stages) - {None}
    if unknown:
        raise ValueError(f"unknown stages {unknown}")
    return {"planted": len(plants), "stages": out, "survived": rate(left, len(plants))}


def load_verdicts(path, pack_ids: set[str]) -> dict[str, dict]:
    v = json.loads(pathlib.Path(path).read_text())
    if set(v) != pack_ids:
        raise SystemExit(f"verdicts and pack differ: {sorted(set(v) ^ pack_ids)[:5]}")
    for k, x in v.items():
        if x.get("verdict") not in ("keep", "reject") or not x.get("reason"):
            raise SystemExit(f"{k}: needs a verdict (keep or reject) and a reason")
    return v
