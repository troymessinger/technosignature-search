"""Sky units for Track V and the order they are searched in.

POSS-I covers dec > -30 deg.  Units are boxes of about 1 deg^2: 110 declination bands of 1 deg from -30 to
+80 deg (the polar cap is left for later because RA boxes degenerate there), each cut into
ceil(360 cos(dec)) RA slices.  Unit ids are V-00000 ... in that order.  `order()` puts high Galactic
latitude first: plate crowding, extinction and Gaia/PS1 confusion are all lowest there.

  python -m pipeline.track_v.units --next 24 --shard 0 --of 4   # print ids still to do
"""
from __future__ import annotations

import argparse
import functools
import math
import pathlib

import numpy as np

ROOT = pathlib.Path(__file__).resolve().parents[2]
DONE = ROOT / "results" / "track_v" / "units"
DEC_MIN, DEC_MAX = -30, 80


@functools.lru_cache(maxsize=1)
def units() -> tuple:
    out = []
    for d0 in range(DEC_MIN, DEC_MAX):
        n = max(1, math.ceil(360 * math.cos(math.radians(d0 + 0.5))))
        for i in range(n):
            out.append({"id": f"V-{len(out):05d}", "ra0": round(360.0 * i / n, 6), "ra1": round(360.0 * (i + 1) / n, 6),
                        "dec0": float(d0), "dec1": float(d0 + 1)})
    return tuple(out)


def unit(uid: str) -> dict:
    try:
        u = units()[int(uid.split("-")[1])]
    except (IndexError, ValueError):
        raise ValueError(f"unknown Track V unit {uid}")
    if u["id"] != uid:
        raise ValueError(f"unknown Track V unit {uid}")
    return dict(u)


def area_deg2(u: dict) -> float:
    return math.degrees(math.radians(u["ra1"] - u["ra0"])) * math.degrees(
        math.sin(math.radians(u["dec1"])) - math.sin(math.radians(u["dec0"])))


def galactic(ra, dec):
    """Galactic (l, b) in degrees, without astropy (J2000 rotation matrix)."""
    ra, dec = np.radians(np.asarray(ra, float)), np.radians(np.asarray(dec, float))
    m = np.array([[-0.0548755604, -0.8734370902, -0.4838350155],
                  [0.4941094279, -0.4448296300, 0.7469822445],
                  [-0.8676661490, -0.1980763734, 0.4559837762]])
    v = np.stack([np.cos(dec) * np.cos(ra), np.cos(dec) * np.sin(ra), np.sin(dec)])
    g = m @ v.reshape(3, -1)
    l = np.degrees(np.arctan2(g[1], g[0])) % 360
    b = np.degrees(np.arcsin(np.clip(g[2], -1, 1)))
    return l.reshape(np.shape(ra)), b.reshape(np.shape(ra))


@functools.lru_cache(maxsize=1)
def order() -> tuple:
    us = units()
    ra = np.array([(u["ra0"] + u["ra1"]) / 2 for u in us])
    dec = np.array([(u["dec0"] + u["dec1"]) / 2 for u in us])
    _, b = galactic(ra, dec)
    idx = np.lexsort((np.arange(len(us)), -np.abs(np.round(b, 1))))
    return tuple(us[i]["id"] for i in idx)


def todo(n: int, shard: int = 0, of: int = 1) -> list[str]:
    done = {p.stem for p in DONE.glob("V-*.json")} if DONE.exists() else set()
    pending = [u for u in order() if u not in done][:n]
    return pending[shard::of]


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--next", type=int, default=1)
    ap.add_argument("--shard", type=int, default=0)
    ap.add_argument("--of", type=int, default=1)
    a = ap.parse_args(argv)
    print(" ".join(todo(a.next, a.shard, a.of)))


if __name__ == "__main__":
    main()
