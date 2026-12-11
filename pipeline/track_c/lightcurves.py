"""Track C stage 2: test dip candidates against their actual Gaia DR4 epoch light curves.

Stage 1 (dippers.py) uses summary statistics, which a single bad measurement can fool.  Here each
unclassified dipper's G-band light curve is downloaded (DataLink, EPOCH_PHOTOMETRY, 50 sources per
anonymous request) and kept only if it shows real, repeated dimming:

  * >= 3 dip epochs fainter than the median by > max(5 robust sigma, 0.03 mag)
  * the dips fall on >= 2 separate occasions (gap > 2 days), so one bad scan can't make a dipper
  * dips are confirmed in BP or RP where those exist (same epoch, also fainter by > 3 sigma)
  * no single epoch carries most of the skewness: depth of the 2nd-deepest dip >= 30 % of the deepest

  python -m pipeline.track_c.lightcurves --probe 4499509963810414592   # print the light-curve columns
  python -m pipeline.track_c.lightcurves --max 5000                     # run on results/catalogue/dippers.csv
"""
from __future__ import annotations

import argparse
import csv
import json
import pathlib
import time

import numpy as np

ROOT = pathlib.Path(__file__).resolve().parents[2]
BATCH = 50


def _load(ids):
    from astroquery.gaia import Gaia
    for attempt in range(3):
        try:
            return Gaia.load_data(ids=list(ids), data_release="Gaia DR4", retrieval_type="EPOCH_PHOTOMETRY",
                                  data_structure="DATAMODEL_STANDARD", format="votable", linking_parameter="SOURCE_ID")
        except Exception as e:  # network or archive hiccup
            err = e
            time.sleep(20 * (attempt + 1))
    raise RuntimeError(err)


def _tables(result):
    """Yield (source_id, astropy Table) from whatever structure load_data returned."""
    for key, items in result.items():
        for t in (items if isinstance(items, list) else [items]):
            tab = t.to_table() if hasattr(t, "to_table") else t
            sid = None
            for c in tab.colnames:
                if c.lower() == "source_id" and len(tab):
                    sid = int(tab[c][0])
            if sid is None:
                digits = "".join(ch if ch.isdigit() else " " for ch in key).split()
                sid = int(max(digits, key=len)) if digits else None
            yield sid, tab


def _band(tab, band):
    """Return (time_days, mag, mag_err) for band 'G', 'BP' or 'RP', with rejected points removed.

    Handles both the per-band rows layout (band column) and the wide layout (g_mag, bp_mag ...).
    """
    cols = {c.lower(): c for c in tab.colnames}
    b = band.lower()
    if "band" in cols:
        sel = np.array([str(x).strip().upper() == band for x in tab[cols["band"]]])
        t = np.asarray(tab[cols.get("time", cols.get("obs_time", ""))][sel], float)
        m = np.asarray(tab[cols["mag"]][sel], float)
        f = np.asarray(tab[cols.get("flux_over_error", cols.get("flux", ""))][sel], float)
        bad = np.zeros(sel.sum(), bool)
        for k in ("rejected_by_photometry", "rejected_by_variability"):
            if k in cols:
                bad |= np.asarray(tab[cols[k]][sel]).astype(str) == "True"
    else:
        pref = {"g": "g", "bp": "bp", "rp": "rp"}[b]
        tc = next((cols[c] for c in cols if c.startswith(pref + "_") and ("time" in c)), None)
        mc = next((cols[c] for c in cols if c in (f"{pref}_mag", f"{pref}_transit_mag")), None)
        fc = next((cols[c] for c in cols if c == f"{pref}_flux_over_error"), None)
        if tc is None or mc is None:
            return None
        t, m = np.asarray(tab[tc], float), np.asarray(tab[mc], float)
        f = np.asarray(tab[fc], float) if fc else np.full(len(m), 100.0)
        bad = np.zeros(len(m), bool)
    ok = np.isfinite(t) & np.isfinite(m) & ~bad
    err = 1.0857 / np.where(np.isfinite(f) & (f > 0), f, np.nan)
    return t[ok], m[ok], err[ok]


def assess(tab) -> dict:
    g = _band(tab, "G")
    if g is None or len(g[1]) < 20:
        return {"verdict": "insufficient_data"}
    t, m, e = g
    med = np.median(m)
    mad = 1.4826 * np.median(np.abs(m - med))
    thr = max(5 * mad, 5 * np.nanmedian(e), 0.03)
    dips = m - med > thr
    out = {"n_epochs": int(len(m)), "median_G": round(float(med), 4), "robust_sigma": round(float(mad), 4),
           "threshold_mag": round(float(thr), 4), "n_dip_epochs": int(dips.sum())}
    if dips.sum() < 3:
        out["verdict"] = "rejected_too_few_dips"
        return out
    td = np.sort(t[dips])
    occasions = 1 + int((np.diff(td) > 2.0).sum())
    depths = np.sort(m[dips] - med)[::-1]
    out.update({"n_dip_occasions": occasions, "max_depth_mag": round(float(depths[0]), 4),
                "second_depth_mag": round(float(depths[1]), 4)})
    confirmed = 0
    for band in ("BP", "RP"):
        bb = _band(tab, band)
        if bb is None or len(bb[1]) < 10:
            continue
        tb, mb, eb = bb
        medb, madb = np.median(mb), 1.4826 * np.median(np.abs(mb - np.median(mb)))
        for tt in t[dips]:
            k = np.argmin(np.abs(tb - tt))
            if abs(tb[k] - tt) < 0.01 and mb[k] - medb > 3 * max(madb, np.nanmedian(eb)):
                confirmed += 1
    out["dips_confirmed_in_bp_or_rp"] = int(confirmed)
    if occasions < 2:
        out["verdict"] = "rejected_single_occasion"
    elif depths[1] < 0.3 * depths[0]:
        out["verdict"] = "rejected_single_outlier_dominates"
    elif confirmed == 0:
        out["verdict"] = "unconfirmed_in_bp_rp"
    else:
        out["verdict"] = "multi_dip"
    return out


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--probe", type=int)
    ap.add_argument("--max", type=int, default=5000)
    a = ap.parse_args(argv)
    if a.probe:
        for sid, tab in _tables(_load([a.probe])):
            print(sid, tab.colnames, len(tab))
            print(tab[:5])
            print(json.dumps(assess(tab), indent=1))
        return
    rows = [r for r in csv.DictReader(open(ROOT / "results" / "catalogue" / "dippers.csv")) if not r["flags"]]
    rows = rows[: a.max]
    out_path = ROOT / "results" / "dippers_lc.json"
    done = json.loads(out_path.read_text()) if out_path.exists() else {}
    todo = [r["source_id_dr4"] for r in rows if r["source_id_dr4"] not in done]
    for i in range(0, len(todo), BATCH):
        ids = todo[i:i + BATCH]
        try:
            for sid, tab in _tables(_load([int(x) for x in ids])):
                if sid is not None:
                    done[str(sid)] = assess(tab)
        except Exception as e:
            print(f"::warning::batch {i} failed: {e}")
        for x in ids:
            done.setdefault(x, {"verdict": "no_light_curve"})
        if i % 500 == 0:
            out_path.write_text(json.dumps(done, indent=0) + "\n")
            print(i, len(done))
    out_path.write_text(json.dumps(done, indent=0) + "\n")
    from collections import Counter
    print(Counter(v["verdict"] for v in done.values()))


if __name__ == "__main__":
    main()
