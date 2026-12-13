"""Vetting checks for a flagged Track B unit (a "shoulder_candidate").  Writes results/clarke/vet/<unit>.json.

  python -m pipeline.track_b.vet B-0085 [--trials 50]

Needs MAST (GitHub Actions).  A flag is never a detection; these checks ask whether ordinary noise or
data handling can make the same shoulder.  For the unit's own light curve:

 1. baseline    re-run the standard measurement (must reproduce the flag).
 2. time slides the strongest check: cut out the real transits, multiply the fitted planet (no belt) into the
                light curve at many fake times, and run the standard measurement on each.  The share of
                fakes that reach the real significance is an empirical false-alarm probability that
                includes correlated (red) noise, which the pipeline cannot estimate from < 6 transits.
 3. per transit belt amplitude from each transit alone, and from the pre-ingress and post-egress halves
                (a belt is symmetric and the same in every transit; spots, systematics and TTVs are not).
 4. detrending  linear and cubic instead of quadratic, and a 1.5x wider window.
 5. SAP flux    the same measurement on simple-aperture flux (PDC systematics corrections removed), and on
                PDCSAP with the quality flags applied (Kepler's SAP_QUALITY column is not applied by fetch.py).
 6. data        flagged-cadence share and the longest gap inside each transit window, file (sector or
                quarter) of each transit, and the CROWDSAP / FLFRCSAP contamination keywords.
 7. residuals   the folded planet-only residuals, binned to 30 min, for a person to plot and inspect.
"""
from __future__ import annotations

import argparse
import json
import pathlib
import time

import numpy as np

from . import fetch, model as M, run as R, search as S

OUT = R.OUT / "vet"


def _rows(m):
    return [{"r_star": r["r_star"], "s": r["s"], "snr": r["snr"]} for r in m["scan"]] if m else None


def _max_snr(m):
    v = [r["snr"] for r in m["scan"] if r["valid"]] if m else []
    return float(max(v)) if v else None


def _setup(pl, m):
    """Ephemeris, mask and window the standard measurement used."""
    par = m["planet_fit"]
    t0 = pl["t0"] + m["t0_offset_days"]
    return par, t0, m["mask_days"], m["window_days"]


def _prepared(t, f, e, pl, m):
    """Detrended windows exactly as measure() made them, with its timing corrections applied."""
    par, t0, mask, window = _setup(pl, m)
    d = S.prepare(t, f, e, pl["period"], t0, mask, window, pl.get("others"))
    sh = m.get("epoch_shift") or {}
    if sh:
        d["tau"] = d["tau"] - np.array([sh.get(int(k), m["t0_offset_days"]) - m["t0_offset_days"] for k in d["epoch"]])
    d["tau"] = d["tau"] - par["dt"]
    return d


def per_transit(d, pl, m, r, exp_days):
    """Linear belt amplitude (planet fixed at the planet-only fit) per transit and per half."""
    par, P = m["planet_fit"], pl["period"]
    nsub = 7 if exp_days > 0.01 else 1
    planet = M.transit_model(d["tau"], P, par["p"], par["a_r"], par["b"], par["u1"], par["u2"], exp_days=exp_days, nsub=nsub)
    col = M.belt_column(d["tau"], P, par["p"], par["a_r"], par["b"], par["u1"], par["u2"], r, exp_days=exp_days, nsub=nsub)
    res = d["flux"] - planet

    def est(sel):
        w = 1 / d["err"][sel] ** 2
        den = np.sum(w * col[sel] ** 2)
        if not den > 0:
            return None
        s = float(np.sum(w * col[sel] * res[sel]) / den)
        return {"s": s, "sigma_white": float(1 / np.sqrt(den)), "snr_white": float(s * np.sqrt(den))}

    out = {"all": est(np.ones(len(res), bool)), "pre_ingress": est(d["tau"] < 0), "post_egress": est(d["tau"] > 0),
           "epochs": {}}
    for ep in np.unique(d["epoch"]):
        i = d["epoch"] == ep
        out["epochs"][int(ep)] = {"all": est(i), "pre": est(i & (d["tau"] < 0)), "post": est(i & (d["tau"] > 0)),
                                  "t_mid_bjd": float(pl["t0"] + m["t0_offset_days"] + ep * P)}
    return out


def residuals(d, pl, m, exp_days, width=30 / 1440):
    par, P = m["planet_fit"], pl["period"]
    nsub = 7 if exp_days > 0.01 else 1
    planet = M.transit_model(d["tau"], P, par["p"], par["a_r"], par["b"], par["u1"], par["u2"], exp_days=exp_days, nsub=nsub)
    res = d["flux"] - planet
    oot = np.abs(d["tau"]) > m["mask_days"]
    sig = 1.4826 * np.median(np.abs(res[oot] - np.median(res[oot])))
    x, y, e = S.fold_bin(d["tau"], res, width, m["window_days"], sig)
    return {"bin_days": width, "tau": np.round(x, 5).tolist(), "resid_ppm": np.round(y * 1e6, 1).tolist(),
            "err_ppm": np.round(e * 1e6, 1).tolist()}


def time_slides(t, f, e, pl, m, grid, exp_days, n_max, budget_s):
    """Standard measurement on fake transits of the fitted planet placed away from the real ones."""
    par, t0, mask, window = _setup(pl, m)
    P = pl["period"]
    ph = (t - t0 + P / 2) % P - P / 2
    keep = np.abs(ph) > window + 0.1
    t, f, e = t[keep], f[keep], e[keep]
    nsub = 7 if exp_days > 0.01 else 1
    init = {k: par[k] for k in ("p", "a_r", "b", "q1", "q2")}
    offsets = np.arange(2 * window, P - 2 * window, window)
    rng = np.random.default_rng(1)
    rng.shuffle(offsets)
    out, start = [], time.time()
    for off in offsets:
        if len(out) >= n_max or time.time() - start > budget_s:
            break
        fake = {**pl, "t0": t0 + off}
        tau = (t - fake["t0"] + P / 2) % P - P / 2
        ff = f * M.transit_model(tau, P, par["p"], par["a_r"], par["b"], par["u1"], par["u2"], exp_days=exp_days, nsub=nsub)
        mm = S.measure(t, ff, e, fake, grid, exp_days, init)
        if mm is None or mm["n_transits"] < 2:
            continue
        out.append({"offset_days": float(off), "n_transits": mm["n_transits"], "max_snr": _max_snr(mm),
                    "snr": [round(r["snr"], 3) for r in mm["scan"]]})
    return out


def data_checks(pl, m, files):
    """Quality flags, gaps and contamination keywords from the raw files in the MAST cache."""
    from astropy.io import fits
    _, t0, mask, window = _setup(pl, m)
    P = pl["period"]
    paths = {p.name: p for p in fetch.CACHE.rglob("*.fits")}
    per_file, sap, pdc = [], [], []
    for name in files:
        p = paths.get(name)
        if p is None:
            continue
        with fits.open(p, memmap=False) as h:
            d, hdr, h0 = h[1].data, h[1].header, h[0].header
            tt = np.asarray(d["TIME"], float) + hdr.get("BJDREFI", 0) + hdr.get("BJDREFF", 0.0)
            cols = set(d.columns.names)
            q = np.asarray(d["QUALITY"] if "QUALITY" in cols else d["SAP_QUALITY"])
            fs, es = np.asarray(d["SAP_FLUX"], float), np.asarray(d["SAP_FLUX_ERR"], float)
            fp, ep_ = np.asarray(d["PDCSAP_FLUX"], float), np.asarray(d["PDCSAP_FLUX_ERR"], float)
            row = {"file": name, "sector": h0.get("SECTOR"), "quarter": h0.get("QUARTER"),
                   "crowdsap": hdr.get("CROWDSAP"), "flfrcsap": hdr.get("FLFRCSAP"), "cdpp_ppm": hdr.get("CDPP1_0")}
        ok = np.isfinite(tt) & np.isfinite(fs) & np.isfinite(es) & (q == 0) & (es > 0)
        if ok.sum() > 50:
            med = np.median(fs[ok])
            sap.append((tt[ok], fs[ok] / med, es[ok] / med))
        okp = np.isfinite(tt) & np.isfinite(fp) & np.isfinite(ep_) & (q == 0) & (ep_ > 0)
        if okp.sum() > 50:
            med = np.median(fp[okp])
            pdc.append((tt[okp], fp[okp] / med, ep_[okp] / med))
        n = np.round((tt - t0) / P)
        tau = tt - t0 - n * P
        for ep in np.unique(n[np.isfinite(tau) & (np.abs(tau) < window)]):
            i = (n == ep) & (np.abs(tau) < window)
            good = i & (q == 0) & np.isfinite(fs)
            tg = np.sort(tt[good])
            edges = np.concatenate([[t0 + ep * P - window], tg, [t0 + ep * P + window]])
            near = i & (np.abs(tau) < mask)
            row.setdefault("transits", {})[int(ep)] = {
                "flagged_fraction": float(1 - good.sum() / max(i.sum(), 1)),
                "flagged_fraction_in_mask": float(1 - (near & good).sum() / max(near.sum(), 1)),
                "longest_gap_days": float(np.max(np.diff(edges))),
                "flag_bits_in_mask": int(np.bitwise_or.reduce(q[near])) if near.any() else 0}
        per_file.append(row)
    def join(parts):
        if not parts:
            return None
        tt = np.concatenate([s[0] for s in parts]); o = np.argsort(tt)
        return tt[o], np.concatenate([s[1] for s in parts])[o], np.concatenate([s[2] for s in parts])[o]
    return [r for r in per_file if "transits" in r] + [{"file": r["file"], "crowdsap": r["crowdsap"], "flfrcsap": r["flfrcsap"]}
                                                       for r in per_file if "transits" not in r], join(sap), join(pdc)


def vet(unit, trials=50, budget_s=2400):
    pl = R.target(R.units()[unit])
    lc = fetch.fetch(pl.get("kic") or None, pl["tic_id"] or None)
    if lc is None:
        raise SystemExit(f"{unit}: no light curve")
    t, f, e, x = lc["time"], lc["flux"], lc["flux_err"], lc["exposure_days"]
    grid = S.radius_grid(pl)
    init = {"p": pl["p"], "a_r": pl["a_r"], "b": pl["b"]}
    m = S.measure(t, f, e, pl, grid, x, init)
    k = int(np.argmax([r["snr"] if r["valid"] else -np.inf for r in m["scan"]]))
    out = {"unit": unit, "planet": pl["pl_name"], "mission": lc["mission"], "input_sha256": lc["sha256"],
           "baseline": {"max_snr": _max_snr(m), "peak_index": k, "planet_fit": m["planet_fit"],
                        "n_transits": m["n_transits"], "scan": _rows(m)}}
    d = _prepared(t, f, e, pl, m)
    out["per_transit_at_peak"] = per_transit(d, pl, m, grid[k], x)
    out["residuals"] = residuals(d, pl, m, x)
    out["detrending"] = {}
    for name, kw in (("linear", {"order": 1}), ("cubic", {"order": 3}), ("wide_window", {"window_factor": 4.5})):
        mm = S.measure(t, f, e, pl, grid, x, init, **kw)
        out["detrending"][name] = {"max_snr": _max_snr(mm), "scan": _rows(mm)}
    files, sap, pdc = data_checks(pl, m, lc["files"])
    out["data"] = files
    ms = S.measure(*sap, pl, grid, x, init) if sap else None
    out["sap_flux"] = {"max_snr": _max_snr(ms), "scan": _rows(ms)}
    # Kepler files name the flag column SAP_QUALITY; fetch.py only knows QUALITY (TESS), so its Kepler light
    # curves keep flagged cadences.  Re-measure PDCSAP with the flags applied.
    mq = S.measure(*pdc, pl, grid, x, init) if pdc else None
    out["pdcsap_quality_filtered"] = {"max_snr": _max_snr(mq), "n_points": int(len(pdc[0])) if pdc else None,
                                      "n_points_pipeline": int(len(t)), "scan": _rows(mq)}
    sl = time_slides(t, f, e, pl, m, grid, x, trials, budget_s)
    obs = out["baseline"]["max_snr"]
    mx = np.array([s["max_snr"] for s in sl if s["max_snr"] is not None])
    out["time_slides"] = {
        "n": int(len(mx)), "n_at_least_observed": int((mx >= obs).sum()) if len(mx) else None,
        "false_alarm_probability": float(((mx >= obs).sum() + 1) / (len(mx) + 1)) if len(mx) else None,
        "n_at_least_5": int((mx >= 5).sum()) if len(mx) else None,
        "max_snr_median": float(np.median(mx)) if len(mx) else None,
        "max_snr_p90": float(np.percentile(mx, 90)) if len(mx) else None,
        "snr_robust_std_at_peak_radius": float(1.4826 * np.median(np.abs(
            np.array([s["snr"][k] for s in sl]) - np.median([s["snr"][k] for s in sl])))) if sl else None,
        "trials": sl}
    out["note"] = "Vetting checks only; a flag is never a detection (docs/cautions.md)."
    OUT.mkdir(parents=True, exist_ok=True)
    text = json.dumps(out, indent=1, default=float) + "\n"
    (OUT / f"{unit}.json").write_text(text)
    # also into the job log, base64 in chunks, so the file can be recovered where artifact storage is blocked
    import base64, hashlib, zlib
    b = base64.b64encode(zlib.compress(text.encode(), 9)).decode()
    for i in range(0, len(b), 4000):
        print(f"VETB64 {unit} {i // 4000} {b[i:i + 4000]}")
    print(f"VETSHA {unit} {hashlib.sha256(text.encode()).hexdigest()}")
    ts = out["time_slides"]
    print(f"{unit}: baseline {obs:.2f}; slides n={ts['n']} >=obs {ts['n_at_least_observed']} >=5 {ts['n_at_least_5']} "
          f"median {ts['max_snr_median']}; linear {out['detrending']['linear']['max_snr']} cubic "
          f"{out['detrending']['cubic']['max_snr']} wide {out['detrending']['wide_window']['max_snr']} sap {out['sap_flux']['max_snr']} "
          f"pdc-q {out['pdcsap_quality_filtered']['max_snr']}")
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("units", nargs="+")
    ap.add_argument("--trials", type=int, default=50)
    ap.add_argument("--budget-s", type=float, default=2400)
    a = ap.parse_args()
    for u in a.units:
        vet(u, a.trials, a.budget_s)


if __name__ == "__main__":
    main()
