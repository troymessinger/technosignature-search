"""Track C stage 2: test dip candidates against their actual Gaia DR4 epoch light curves.

Stage 1 (dippers.py) uses summary statistics, which a single bad measurement can fool.  Here each
unclassified dipper's G-band light curve is downloaded (DataLink, EPOCH_PHOTOMETRY, 50 sources per
anonymous request) and kept only if it shows real, repeated dimming:

  * >= 3 dip epochs fainter than the median by > max(5 robust sigma, 0.03 mag)
  * the dips fall on >= 2 separate occasions (gap > 2 days), so one bad scan can't make a dipper
  * >= 3 dips are confirmed in BP or RP (same epoch, also fainter by > 3 sigma)
  * the star is not a likely close pair or scan-angle artefact (see artefact_flags: Gaia's
    ipd_frac_multi_peak > 2 %, ipd_gof_harmonic_amplitude > 0.1, or a large BP/RP flux excess),
    because a companion falling in or out of the window at different scan angles fakes repeated dips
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
BATCH = 20
DATA_URL = "https://gea.esac.esa.int/data-server/data"


def _load(ids):
    """Download DR4 epoch photometry for up to 50 ids; returns {name: [astropy Table]}.

    Direct HTTP with a hard timeout (astroquery's load_data can block indefinitely on large requests).
    """
    import io
    import zipfile

    import requests
    from astropy.io.votable import parse
    err = None
    for attempt in range(3):
        try:
            r = requests.post(DATA_URL, data={"RETRIEVAL_TYPE": "EPOCH_PHOTOMETRY", "RELEASE": "Gaia DR4",
                                              "DATA_STRUCTURE": "DATAMODEL_STANDARD", "FORMAT": "votable",
                                              "ID": ",".join(str(i) for i in ids)}, timeout=(30, 300))
            r.raise_for_status()
            out = {}
            if r.content[:2] == b"PK":
                with zipfile.ZipFile(io.BytesIO(r.content)) as z:
                    for name in z.namelist():
                        out[name] = [t.to_table() for t in parse(io.BytesIO(z.read(name))).iter_tables()]
            else:
                out["all"] = [t.to_table() for t in parse(io.BytesIO(r.content)).iter_tables()]
            return out
        except Exception as e:
            err = e
            time.sleep(15 * (attempt + 1))
    raise RuntimeError(err)


def _tables(result):
    """Yield (source_id, astropy Table) per source, splitting multi-source tables by source_id."""
    for key, items in result.items():
        for tab in items:
            cols = {c.lower(): c for c in tab.colnames}
            if "source_id" in cols and len(tab):
                sids = np.asarray(tab[cols["source_id"]]).astype(np.int64)
                for sid in np.unique(sids):
                    yield int(sid), tab[sids == sid]
            else:
                digits = "".join(ch if ch.isdigit() else " " for ch in key).split()
                yield (int(max(digits, key=len)) if digits else None), tab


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
    elif confirmed < 3:
        out["verdict"] = "unconfirmed_in_bp_rp"
    else:
        out["verdict"] = "multi_dip"
    return out


ARTEFACT_ADQL = """SELECT source_id, ipd_frac_multi_peak, ipd_gof_harmonic_amplitude, phot_bp_rp_excess_factor, bp_rp
FROM gaiadr4.gaia_source WHERE source_id IN ({ids})"""


def artefact_flags(ids) -> dict:
    """Close-pair / scan-angle indicators from gaiadr4.gaia_source, queried in chunks of 500."""
    import io

    import pandas as pd
    import requests
    from pipeline.track_a.query import TAP_SYNC
    out = {}
    ids = [int(i) for i in ids]
    for k in range(0, len(ids), 500):
        q = ARTEFACT_ADQL.format(ids=",".join(map(str, ids[k:k + 500])))
        for attempt in range(5):
            r = requests.post(TAP_SYNC, data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q},
                              timeout=600)
            if r.ok and not r.text.lstrip().startswith("<"):
                break
            time.sleep(60 * (attempt + 1))
        else:
            print(f"::warning::artefact query chunk {k} failed")
            continue
        df = pd.read_csv(io.StringIO(r.text))
        for _, row in df.iterrows():
            c = row["bp_rp"] if row["bp_rp"] == row["bp_rp"] else 1.0
            # Riello et al. 2021 expected excess factor C* ~ 0: approximate the locus by 1.15 + 0.06 (bp_rp)^2
            excess = row["phot_bp_rp_excess_factor"] - (1.15 + 0.06 * c * c)
            f = []
            if row["ipd_frac_multi_peak"] > 2:
                f.append("multi_peak")
            if row["ipd_gof_harmonic_amplitude"] > 0.1:
                f.append("scan_angle_harmonic")
            if excess > 0.15:
                f.append("bp_rp_flux_excess")
            out[str(int(row["source_id"]))] = f
    return out


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--probe", help="comma-separated DR4 source_ids")
    ap.add_argument("--max", type=int, default=5000)
    ap.add_argument("--reassess", action="store_true", help="add artefact flags to existing results and re-grade")
    ap.add_argument("--time-limit", type=float, default=4.5 * 3600, help="stop after this many seconds")
    a = ap.parse_args(argv)
    if a.probe:
        res = _load([int(x) for x in a.probe.split(",")])
        for k, v in res.items():
            print("KEY", k, [(t.meta, getattr(t, "ID", None)) for t in v][:3])
        for sid, tab in _tables(res):
            print(sid, tab.colnames, len(tab))
            print(tab[:5])
            print(json.dumps(assess(tab), indent=1))
        return
    rows = [r for r in csv.DictReader(open(ROOT / "results" / "catalogue" / "dippers.csv")) if not r["flags"]]
    if a.reassess:
        out_path = ROOT / "results" / "dippers_lc.json"
        done = json.loads(out_path.read_text())
        need = [k for k, v in done.items() if "artefact_flags" not in v]
        flags = artefact_flags(need)
        for k in need:
            v = done[k]
            v["artefact_flags"] = flags.get(k, ["not_found"])
            if v.get("verdict") == "multi_dip" and v.get("dips_confirmed_in_bp_or_rp", 0) < 3:
                v["verdict"] = "unconfirmed_in_bp_rp"
            if v.get("verdict") == "multi_dip" and v["artefact_flags"]:
                v["verdict"] = "likely_close_pair_or_scan_artefact"
        out_path.write_text(json.dumps(done, indent=0) + "\n")
        from collections import Counter
        print(Counter(v["verdict"] for v in done.values()))
        return
    rows = rows[: a.max]
    out_path = ROOT / "results" / "dippers_lc.json"
    done = json.loads(out_path.read_text()) if out_path.exists() else {}
    todo = [r["source_id_dr4"] for r in rows if r["source_id_dr4"] not in done]
    t0 = time.time()
    for i in range(0, len(todo), BATCH):
        if time.time() - t0 > a.time_limit:
            print(f"time limit reached after {i} stars; progress saved, run again to resume")
            break
        ids = todo[i:i + BATCH]
        tb = time.time()
        try:
            for sid, tab in _tables(_load([int(x) for x in ids])):
                if sid is None and len(ids) == 1:
                    sid = int(ids[0])
                if sid is not None:
                    done[str(sid)] = assess(tab)
        except Exception as e:
            print(f"::warning::batch {i} failed: {e}")
        for x in ids:
            done.setdefault(x, {"verdict": "no_light_curve"})
        print(f"batch {i // BATCH}: {len(ids)} stars in {time.time() - tb:.0f}s, {len(done)} done", flush=True)
        if (i // BATCH) % 10 == 0:
            out_path.write_text(json.dumps(done, indent=0) + "\n")
    out_path.write_text(json.dumps(done, indent=0) + "\n")
    from collections import Counter
    print(Counter(v["verdict"] for v in done.values()))


if __name__ == "__main__":
    main()
