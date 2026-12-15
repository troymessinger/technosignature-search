"""Process one Track N unit (about 50 stars) and write results/track_n/units/<unit>.json.

  python -m pipeline.track_n.run N-0123 --contributor github-actions
  python -m pipeline.track_n.run N-0123 --spectra dir/   # offline: dir/<dp_id>.fits already downloaded
"""
from __future__ import annotations

import argparse
import datetime as dt
import hashlib
import json
import math
import pathlib
import tempfile

from pipeline import __version__
from pipeline.run_unit import _git_commit
from pipeline.track_n import VERSION, fetch, measure, targets

ROOT = pathlib.Path(__file__).resolve().parents[2]
OUT = ROOT / "results" / "track_n" / "units"


def write_unit(path, res):
    head = {k: v for k, v in res.items() if k != "stars"}
    body = ",\n".join(json.dumps(s, separators=(",", ":")) for s in res["stars"])
    txt = json.dumps(head, indent=1)[:-2] + ',\n "stars": [\n' + body + ("\n" if body else "") + " ]\n}\n"
    json.loads(txt)
    path.write_text(txt)


def abs_g(g, plx):
    if g is None or plx is None or plx <= 0:
        return None
    return round(g + 5 * math.log10(plx / 100.0), 3)


def process_star(row, spectra_dir, tmp, offline):
    rec = {"target_name": row.target_name, "ra": round(float(row.ra), 6), "dec": round(float(row.dec), 6),
           "dp_id": row.dp_id, "snr": float(row.snr), "n_spectra": int(row.n_spectra)}
    try:
        if offline:
            path = pathlib.Path(spectra_dir) / f"{row.dp_id}.fits"
        else:
            path = pathlib.Path(tmp) / "s.fits"
            fetch.download(row.dp_id, path)
        rec["sha256"] = hashlib.sha256(path.read_bytes()).hexdigest()
        wave, flux, hdr = measure.load_fits(path)
        rec["mjd"] = hdr.get("MJD-OBS")
        rec.update(measure.measure(wave, flux, row.snr))
    except Exception as e:  # noqa: BLE001 - one bad file must not stop the unit
        rec["error"] = f"spectrum: {str(e)[:300]}"
        return rec
    if not offline:
        try:
            gm = fetch.gaia_match(float(row.ra), float(row.dec))
            rec["gaia"] = gm
            if gm:
                gm["abs_g"] = abs_g(gm["g"], gm["plx"])
        except Exception as e:  # noqa: BLE001
            rec["gaia_error"] = str(e)[:300]
    return rec


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("unit")
    ap.add_argument("--spectra")
    ap.add_argument("--contributor", default="anonymous")
    a = ap.parse_args(argv)
    rows = targets.unit_rows(a.unit)
    stars = []
    with tempfile.TemporaryDirectory() as tmp:
        for row in rows.itertuples():
            stars.append(process_star(row, a.spectra, tmp, bool(a.spectra)))
    n_err = sum("error" in s for s in stars)
    res = {
        "unit_id": a.unit, "track": "N", "track_version": VERSION, "instrument": "HARPS",
        "counts": {"stars": len(stars), "measured": len(stars) - n_err, "errors": n_err,
                   "gaia_matched": sum(bool(s.get("gaia")) for s in stars)},
        "settings": {"min_snr": targets.MIN_SNR, "side_offset_A": measure.SIDE_A,
                     "continuum_half_A": measure.CONT_HALF_A, "min_half_window_A": measure.MIN_HALF_A},
        "stars": stars,
        "provenance": {"pipeline_version": __version__, "git_commit": _git_commit(),
                       "archives": {"spectra": "ESO archive, HARPS Phase 3 1D (ivoa.ObsCore)",
                                    "gaia": "VizieR I/355/gaiadr3"},
                       "run_utc": dt.datetime.now(dt.timezone.utc).isoformat(timespec="seconds"),
                       "contributor": a.contributor},
    }
    OUT.mkdir(parents=True, exist_ok=True)
    write_unit(OUT / f"{a.unit}.json", res)
    print(f"{a.unit}: {json.dumps(res['counts'])}")


if __name__ == "__main__":
    main()
