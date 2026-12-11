"""Build the Track R work-unit list from the Breakthrough Listen Open Data Archive index.

A unit is one Green Bank L-band ABACAD cadence (three ON scans of a star interleaved with three OFF scans) of
fine-resolution ("0000") HDF5 files, searched over one band.  The first slice searches the protected
1400-1427 MHz radio-astronomy band (hydrogen line; transmitting there is prohibited, so interference is low) in
the cadences of the Breakthrough Listen nearby-star survey (Price et al. 2020).  Later passes can widen the band
by re-running the same units with another ``band_mhz``.

  python -m pipeline.track_r.catalog --probe                     # print what the archive index answers
  python -m pipeline.track_r.catalog --build [--max-units N]     # write work_units/track_r_units.json
"""
from __future__ import annotations

import argparse
import collections
import datetime as dt
import json
import pathlib
import re

from pipeline.track_r import archive

ROOT = pathlib.Path(__file__).resolve().parents[2]
OUT = ROOT / "work_units" / "track_r_units.json"
DEFAULT_BAND = [1400.0, 1427.0]
LBAND_CENTRES = (1501.46, 1500.0, 1475.1)      # spliced L-band products seen in the archive (MHz)
FINE = re.compile(r"\.0000\.h5$")
EVENTS_CSV = "https://seti.berkeley.edu/listen2019/lband2019_events.csv"


def _rows(ans):
    if isinstance(ans, dict):
        for k in ("data", "result", "files"):
            if isinstance(ans.get(k), list):
                return ans[k]
    return ans if isinstance(ans, list) else []


def probe():
    """Print a compact view of the archive index for a few query styles (to check field names)."""
    tries = [
        {"target": "HIP65352", "telescopes": "GBT", "file-types": "HDF5", "limit": 50},
        {"target": "HIP65352", "limit": 50},
        {"target": "", "telescope": "GBT", "cadence": True, "file_type": "HDF5", "primaryTarget": True,
         "grades": "fine", "limit": 20},
        {"target": "VOYAGER", "limit": 20},
    ]
    for p in tries:
        try:
            ans = archive.api_query(p)
        except Exception as e:                       # noqa: BLE001
            print("QUERY", p, "FAILED", repr(e)[:300])
            continue
        rows = _rows(ans)
        print("QUERY", p, "->", type(ans).__name__, (list(ans.keys()) if isinstance(ans, dict) else ""),
              len(rows), "rows")
        for r in rows[:6]:
            print("   ", json.dumps(r)[:600])
        if rows and isinstance(rows[0], dict) and rows[0].get("cadence_url"):
            try:
                cad = _rows(archive.get_json(rows[0]["cadence_url"]))
                print("   CADENCE", rows[0]["cadence_url"], len(cad), "rows")
                for r in cad[:8]:
                    print("      ", json.dumps(r)[:400])
            except Exception as e:                   # noqa: BLE001
                print("   CADENCE FAILED", repr(e)[:200])


def _f(r, *keys, default=None):
    for k in keys:
        if k in r and r[k] not in (None, ""):
            return r[k]
    return default


def _mjd(r):
    v = _f(r, "mjd", "MJD", "tstart")
    if v is not None:
        return float(v)
    utc = _f(r, "utc", "time", "date")
    if utc:
        t = dt.datetime.fromisoformat(str(utc).replace("Z", "+00:00"))
        if t.tzinfo is None:
            t = t.replace(tzinfo=dt.timezone.utc)
        return (t - dt.datetime(1858, 11, 17, tzinfo=dt.timezone.utc)).total_seconds() / 86400.0
    m = re.search(r"guppi_(\d{5})_(\d{5})", str(r.get("url", "")))
    if m:
        return int(m.group(1)) + int(m.group(2)) / 86400.0
    return None


def is_lband_fine(r) -> bool:
    url = str(r.get("url", ""))
    if not FINE.search(url) or "GBT" not in str(_f(r, "telescope", default="GBT")).upper():
        return False
    c = _f(r, "center_freq", "centre_freq", "freq")
    if c is not None:
        return 1100 < float(c) < 1900
    return "spliced" in url


def cadences_from_files(rows):
    """Group fine-resolution L-band files into ABACAD cadences: six consecutive scans within 45 minutes where
    scans 1, 3, 5 share the target name and 2, 4, 6 are other targets."""
    files = []
    for r in rows:
        if not is_lband_fine(r):
            continue
        m = _mjd(r)
        if m is None:
            continue
        files.append({"url": r["url"], "target": str(_f(r, "target", "source", default="")).strip(),
                      "mjd": m, "size": _f(r, "size"), "center_freq": _f(r, "center_freq")})
    # one file per scan (prefer spliced, then the largest)
    by_scan = {}
    for f in files:
        key = (round(f["mjd"] * 86400 / 5), str(f["center_freq"]))
        cur = by_scan.get(key)
        if cur is None or ("spliced" in f["url"]) > ("spliced" in cur["url"]):
            by_scan[key] = f
    scans = sorted(by_scan.values(), key=lambda f: f["mjd"])
    out, i = [], 0
    while i + 6 <= len(scans):
        w = scans[i: i + 6]
        on_t = {w[0]["target"].upper(), w[2]["target"].upper(), w[4]["target"].upper()}
        offs = [w[1]["target"].upper(), w[3]["target"].upper(), w[5]["target"].upper()]
        same_band = len({str(x["center_freq"]) for x in w}) == 1
        if (len(on_t) == 1 and all(o not in on_t for o in offs) and same_band
                and (w[5]["mjd"] - w[0]["mjd"]) * 1440 < 45):
            out.append(w)
            i += 6
        else:
            i += 1
    return out


def price2020_targets():
    """Targets of the Price et al. (2020) L-band survey that appear in its public event table."""
    import csv
    import io
    import urllib.request
    with urllib.request.urlopen(EVENTS_CSV, timeout=120) as r:
        txt = r.read().decode()
    return sorted({row["Source"].strip() for row in csv.DictReader(io.StringIO(txt)) if row.get("Source")})


def build(targets=None, max_units=None, band=DEFAULT_BAND, log=print):
    if targets is None:
        targets = price2020_targets()
        log(f"{len(targets)} targets from the Price et al. 2020 L-band event table")
    units, seen = [], set()
    for n, t in enumerate(targets):
        try:
            rows = _rows(archive.api_query({"target": t, "limit": 5000}))
        except Exception as e:                       # noqa: BLE001
            log(f"  {t}: query failed {e!r}"[:200])
            continue
        # OFF scans are listed under their own names; also ask for files near the ON scans' time is not possible
        # with the index, so fetch the cadence's OFF targets by name when they are missing
        cads = cadences_from_files(rows)
        if not cads:
            offs = collections.Counter()
            for r in rows:
                if is_lband_fine(r):
                    pass
            extra = []
            for r in rows:
                cu = r.get("cadence_url")
                if cu and cu not in seen:
                    seen.add(cu)
                    try:
                        extra.extend(_rows(archive.get_json(cu)))
                    except Exception:                # noqa: BLE001
                        pass
            cads = cadences_from_files(rows + extra)
        for w in cads[:1]:                           # one cadence per star in the first slice
            units.append({"target": w[0]["target"], "band_mhz": list(band), "mjd": round(w[0]["mjd"], 6),
                          "scans": [{"url": f["url"], "on": i % 2 == 0, "target": f["target"],
                                     "size": f["size"]} for i, f in enumerate(w)]})
        if n % 25 == 0:
            log(f"  {n + 1}/{len(targets)} targets, {len(units)} cadences")
        if max_units and len(units) >= max_units:
            break
    units.sort(key=lambda u: (u["target"], u["mjd"]))
    for i, u in enumerate(units):
        u["unit"] = f"R-{i:04d}"
    return {"description": "Track R units: Green Bank L-band ABACAD cadences (fine-resolution HDF5) from the "
                           "Breakthrough Listen Open Data Archive; band_mhz is the band searched.",
            "built_utc": dt.datetime.now(dt.timezone.utc).isoformat(timespec="seconds"),
            "source": archive.API, "units": [{"unit": u.pop("unit"), **u} for u in units]}


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--probe", action="store_true")
    ap.add_argument("--build", action="store_true")
    ap.add_argument("--targets", nargs="*")
    ap.add_argument("--max-units", type=int)
    ap.add_argument("--out", default=str(OUT))
    a = ap.parse_args(argv)
    if a.probe:
        probe()
    if a.build:
        cat = build(a.targets, a.max_units)
        pathlib.Path(a.out).write_text(json.dumps(cat, indent=1) + "\n")
        print(f"wrote {len(cat['units'])} units to {a.out}")


if __name__ == "__main__":
    main()
