"""Sky units for Track W: the same 112 RA x Dec boxes as Track D (W-000 ... W-111)."""
from __future__ import annotations

from pipeline.track_d import query as dq


def units() -> list[dict]:
    return [dict(u, id="W-" + u["id"][2:]) for u in dq.units()]


def unit(uid: str) -> dict:
    for u in units():
        if u["id"] == uid:
            return u
    raise ValueError(f"unknown Track W unit {uid}")


def area_deg2(u: dict) -> float:
    return dq.area_deg2(u)
