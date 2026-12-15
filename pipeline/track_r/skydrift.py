"""Drift rate a tone from a source fixed on the sky would show at Green Bank (Earth's rotation only).

  python -m pipeline.track_r.skydrift R-0017 1423.4331      # expected drift at the start of each ON scan

Breakthrough Listen fine-resolution data are topocentric, so a distant transmitter's tone drifts by
  drift = -f / c * omega^2 * R_earth * cos(lat) * cos(dec) * cos(hour angle)
(about -0.12 Hz/s at 1.4 GHz near the meridian).  Earth's orbital motion adds at most ~0.03 Hz/s at 1.4 GHz.
A tone with drift ~0 while the expected value is ~-0.1 Hz/s is fixed in the telescope's frame, as local
interference is (unless the transmitter's own acceleration happens to cancel Earth's).
"""
from __future__ import annotations

import argparse
import json
import math
import pathlib

GBT_LON_DEG, GBT_LAT_DEG = -79.8398, 38.4331
OMEGA, R_EARTH, C = 7.2921e-5, 6.371e6, 2.998e8
ORBIT_MAX_HZ_S_PER_GHZ = 0.0059 / C * 1e9      # Earth's orbital acceleration ~0.0059 m/s^2


def gmst_rad(mjd: float) -> float:
    return math.radians((280.46061837 + 360.98564736629 * (mjd - 51544.5)) % 360)


def expected_drift(f_mhz: float, ra_deg: float, dec_deg: float, mjd: float):
    ha = gmst_rad(mjd) + math.radians(GBT_LON_DEG) - math.radians(ra_deg)
    lat, dec = math.radians(GBT_LAT_DEG), math.radians(dec_deg)
    acc = OMEGA ** 2 * R_EARTH * math.cos(lat) * math.cos(dec) * math.cos(ha)
    return -f_mhz * 1e6 * acc / C, math.degrees(ha) % 360


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("unit")
    ap.add_argument("f_mhz", type=float)
    a = ap.parse_args(argv)
    r = json.loads((pathlib.Path(__file__).resolve().parents[2] / "results" / "radio" / f"{a.unit}.json").read_text())
    ra, dec = float(r["header"]["src_raj"]) * 15, float(r["header"]["src_dej"])
    for s in r["scans"]:
        if s["on"]:
            d, ha = expected_drift(a.f_mhz, ra, dec, s["tstart_mjd"])
            print(f"MJD {s['tstart_mjd']:.5f}  hour angle {ha:6.1f} deg  expected drift {d:+.3f} Hz/s "
                  f"(+-{ORBIT_MAX_HZ_S_PER_GHZ * a.f_mhz / 1e3:.3f} from Earth's orbit)")


if __name__ == "__main__":
    main()
