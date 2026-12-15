"""Track R limits: transmitter-power (EIRP) limits per star, completeness from injection, event tally.

  python -m pipeline.track_r.limits --fetch-distances   # Hipparcos parallaxes from the Gaia Archive (Actions)
  python -m pipeline.track_r.limits                     # results/radio/limits.json and limits.csv

Minimum detectable flux density for a narrowband tone one channel wide (Enriquez et al. 2017, eq. 4):
  S_min = SNR * SEFD / dnu * sqrt(dnu / (n_pol * t_obs)),   EIRP_min = 4 pi d^2 * S_min * dnu
with SEFD = 10 Jy (Green Bank L-band, as used by Enriquez et al. 2017 and Price et al. 2020), n_pol = 2,
t_obs = one ON scan, dnu = one fine channel.  SNR is the injection-calibrated value at which >= 90 % of
injected continuous tones with |drift| <= 10 Hz/s were recovered by this pipeline.  Faster drifts spread the
power of a tone over sqrt(channels crossed per integration) and are less complete (reported separately).
"""
from __future__ import annotations

import argparse
import collections
import csv
import io
import json
import math
import pathlib

ROOT = pathlib.Path(__file__).resolve().parents[2]
RES = ROOT / "results" / "radio"
DIST = ROOT / "work_units" / "track_r_distances.csv"
UNITS = ROOT / "work_units" / "track_r_units.json"
SEFD_JY = 10.0
N_POL = 2
PC_M = 3.0857e16
# Gliese names in the unit list and their Hipparcos numbers
GJ_TO_HIP = {"GJ166": 19849, "GJ280": 37279, "GJ699": 87937}
RFI_RECUR_KHZ = 2.0      # an event whose frequency recurs toward >= RFI_RECUR_STARS other stars is interference
RFI_RECUR_STARS = 2


def hip_of(target: str):
    t = target.upper().replace(" ", "")
    if t in GJ_TO_HIP:
        return GJ_TO_HIP[t]
    return int(t[3:]) if t.startswith("HIP") and t[3:].isdigit() else None


def fetch_distances():
    import requests
    hips = sorted({h for u in json.loads(UNITS.read_text())["units"] if (h := hip_of(u["target"]))})
    q = ("SELECT hip, plx, e_plx FROM public.hipparcos_newreduction WHERE hip IN ("
         + ",".join(map(str, hips)) + ")")
    r = requests.post("https://gea.esac.esa.int/tap-server/tap/sync", timeout=300,
                      data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q})
    r.raise_for_status()
    rows = list(csv.DictReader(io.StringIO(r.text)))
    with DIST.open("w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["hip", "plx_mas", "e_plx_mas", "source"])
        for row in rows:
            w.writerow([row["hip"], row["plx"], row["e_plx"], "Hipparcos new reduction (van Leeuwen 2007), Gaia Archive"])
    print(f"{len(rows)} of {len(hips)} parallaxes written to {DIST}")


def completeness(results):
    agg = collections.defaultdict(lambda: [0, 0])
    for r in results:
        inj = r.get("injection_recovery") or {}
        for k, (a, b) in (inj.get("recovery") or {}).items():
            agg[k][0] += a
            agg[k][1] += b
    return {k: {"found": a, "injected": b, "fraction": round(a / b, 3) if b else None} for k, (a, b) in sorted(agg.items())}


def snr_at(comp, frac=0.9, kind="continuous", bins=("0-1", "1-10")):
    """Lowest injected SNR at which every listed drift bin reaches `frac` recovery."""
    snrs = sorted({int(k.split("_snr")[1].split("_")[0]) for k in comp if k.startswith(kind)})
    for s in snrs:
        ok = []
        for b in bins:
            c = comp.get(f"{kind}_snr{s}_drift{b}")
            ok.append(c is not None and c["fraction"] is not None and c["fraction"] >= frac)
        if all(ok):
            return s
    return None


def tally_events(results):
    """Classify stored events: recurring interference (same frequency toward other stars) vs. unique."""
    evs = [(e["f_mhz"], r["target"], r["unit"], e) for r in results for e in r["events"]]
    evs.sort(key=lambda x: x[0])
    fs = [x[0] for x in evs]
    import bisect
    out = collections.Counter()
    unique = []
    for f, tgt, unit, e in evs:
        lo = bisect.bisect_left(fs, f - RFI_RECUR_KHZ / 1e3)
        hi = bisect.bisect_right(fs, f + RFI_RECUR_KHZ / 1e3)
        others = {evs[i][1] for i in range(lo, hi)} - {tgt}
        tag = "recurrent_rfi" if len(others) >= RFI_RECUR_STARS else "unique"
        out[(e["class"], tag)] += 1
        if tag == "unique" and e["class"] != "intermittent":
            unique.append({"unit": unit, "target": tgt, "f_mhz": f, "class": e["class"]})
    return {f"{c}_{t}": n for (c, t), n in sorted(out.items())}, unique


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--fetch-distances", action="store_true")
    a = ap.parse_args(argv)
    if a.fetch_distances:
        fetch_distances()
        return
    results = [json.loads(p.read_text()) for p in sorted(RES.glob("R-[0-9]*.json"))]
    plx = {}
    if DIST.exists():
        for row in csv.DictReader(DIST.open()):
            plx[int(row["hip"])] = float(row["plx_mas"])
    comp = completeness(results)
    snr90 = snr_at(comp)
    rows = []
    for r in results:
        g = r["grid"]
        dnu, t = abs(g["foff_hz"]), g["nt"] * g["tsamp_s"]
        s_min_jy = (snr90 or float("nan")) * SEFD_JY / dnu * math.sqrt(dnu / (N_POL * t))
        flux = s_min_jy * 1e-26 * dnu
        hip = hip_of(r["target"])
        p = plx.get(hip) if hip else None
        d_pc = 1000.0 / p if p and p > 0 else None
        eirp = 4 * math.pi * (d_pc * PC_M) ** 2 * flux if d_pc else None
        bands = [(c["f_lo_mhz"], c["f_hi_mhz"]) for c in r["coarse"]]
        rows.append({"unit": r["unit"], "target": r["target"], "hip": hip, "distance_pc": round(d_pc, 2) if d_pc else None,
                     "mjd": round(r["scans"][0]["tstart_mjd"], 4), "f_lo_mhz": round(min(b[0] for b in bands), 3),
                     "f_hi_mhz": round(max(b[1] for b in bands), 3), "channel_hz": round(dnu, 3), "t_scan_s": round(t, 1),
                     "s_min_jy": round(s_min_jy, 3), "flux_min_w_m2": f"{flux:.3e}",
                     "eirp_min_w": f"{eirp:.3e}" if eirp else None, "track_r_version": r["provenance"]["track_r_version"],
                     "events_continuous": r["counts"]["events_continuous"], "events_partial": r["counts"]["events_partial"],
                     "events_intermittent": r["counts"]["events_intermittent"]})
    tally, unique = tally_events(results)
    eirps = sorted(float(x["eirp_min_w"]) for x in rows if x["eirp_min_w"])
    out = {"n_units": len(rows), "sefd_jy": SEFD_JY, "snr_90pct_drift_le_10": snr90,
           "eirp_min_w": {"n": len(eirps), "min": eirps[0] if eirps else None,
                          "median": eirps[len(eirps) // 2] if eirps else None, "max": eirps[-1] if eirps else None},
           "completeness": comp, "event_tally_stored": tally, "unique_partial_or_continuous": unique, "units": rows}
    (RES / "limits.json").write_text(json.dumps(out, indent=1) + "\n")
    with (RES / "limits.csv").open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    print(json.dumps({k: out[k] for k in ("n_units", "snr_90pct_drift_le_10", "eirp_min_w", "event_tally_stored")}))


if __name__ == "__main__":
    main()
