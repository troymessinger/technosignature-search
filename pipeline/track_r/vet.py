"""Vet one Track R event: waterfalls of all six scans, and the same frequency in other cadences.

  python -m pipeline.track_r.vet R-0004 1426.6129059 0.3337 --compare R-0230 R-0142 --out results/radio/vetting

Writes <out>/<unit>_<MHz>.png (six stacked waterfalls with the predicted track) and <out>/<unit>_<MHz>.json:
for every compared scan, the strongest drifting hit (|drift| <= 4 Hz/s) within +-window of the frequency,
and the peak of the time-averaged spectrum there.  A signal at the same frequency toward other stars or
in OFF pointings, especially in the same session, is local interference.
"""
from __future__ import annotations

import argparse
import contextlib
import json
import pathlib

import numpy as np

from pipeline.track_r import archive, dedoppler as dd, run

ROOT = pathlib.Path(__file__).resolve().parents[2]


def _slice(scan, f_hz, half_hz):
    k = int((f_hz - scan.fch1) / scan.foff) // scan.nfpc
    x, f0 = scan.read_coarse(k)
    y = dd.normalise(x)[0]
    c = (f_hz - f0) / scan.foff
    h = int(half_hz / abs(scan.foff))
    a, b = max(0, int(c) - h), min(y.shape[1], int(c) + h)
    return y[:, a:b], f0 + a * scan.foff, c - a


def _measure(y, f_lo, foff, tsamp, f_hz, window_hz):
    hits, _ = dd.search(y, foff, tsamp, f_lo, max_drift_hz_s=4.0, snr_min=6.0, top2_z_min=8.0)
    near = [h for h in hits if abs(h["f_start_mhz"] * 1e6 - f_hz) <= window_hz]
    best = max(near, key=lambda h: h["snr"], default=None)
    spec = y.mean(axis=0) * np.sqrt(y.shape[0])
    c = int((f_hz - f_lo) / foff)
    w = int(window_hz / abs(foff))
    seg = spec[max(0, c - w): c + w + 1]
    return {"best_hit": None if best is None else {k: round(best[k], 4) if isinstance(best[k], float) else best[k]
                                                    for k in ("f_start_mhz", "drift_hz_s", "snr", "top2", "level")},
            "spectrum_peak_snr": round(float(seg.max()), 2) if seg.size else None}


def vet(unit_id, f_mhz, drift, compare=(), half_khz=3.0, window_khz=2.0, out=None):
    out = pathlib.Path(out or ROOT / "results" / "radio" / "vetting")
    out.mkdir(parents=True, exist_ok=True)
    unit = run.load_unit(unit_id)
    f_hz = f_mhz * 1e6
    tag = f"{unit_id}_{f_mhz:.4f}"
    res = {"unit": unit_id, "target": unit["target"], "f_mhz": f_mhz, "drift_hz_s": drift,
           "window_khz": window_khz, "scans": [], "compare": []}
    panels = []
    with contextlib.ExitStack() as st:
        scans = [st.enter_context(archive.Scan(s["url"])) for s in unit["scans"]]
        t0 = scans[0].tstart
        for s, meta in zip(scans, unit["scans"]):
            dt = (s.tstart - t0) * 86400
            fp = f_hz + drift * dt                   # predicted start frequency of this scan
            y, f_lo, _ = _slice(s, fp, half_khz * 1e3)
            m = _measure(y, f_lo, s.foff, s.tsamp, fp, window_khz * 1e3)
            res["scans"].append({"source": s.source, "on": meta["on"], "dt_s": round(dt, 1), **m})
            panels.append((y, f_lo, s.foff, s.tsamp, fp, s.source))
    for cu in compare:
        u = run.load_unit(cu)
        for meta in u["scans"]:
            with archive.Scan(meta["url"]) as s:
                y, f_lo, _ = _slice(s, f_hz, half_khz * 1e3)
                m = _measure(y, f_lo, s.foff, s.tsamp, f_hz, window_khz * 1e3)
                res["compare"].append({"unit": cu, "source": s.source, "on": meta["on"],
                                       "mjd": round(s.tstart, 5), **m})
    _plot(panels, drift, out / f"{tag}.png", f"{unit_id} {unit['target']}  {f_mhz:.6f} MHz  drift {drift} Hz/s")
    (out / f"{tag}.json").write_text(json.dumps(res, indent=1) + "\n")
    return res


def _plot(panels, drift, path, title):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, axes = plt.subplots(len(panels), 1, figsize=(7, 1.6 * len(panels)), sharex=True)
    for ax, (y, f_lo, foff, tsamp, fp, src) in zip(np.atleast_1d(axes), panels):
        nt, nf = y.shape
        f = (f_lo + np.arange(nf) * foff - fp) / 1e3       # kHz relative to the predicted track start
        ax.imshow(y, aspect="auto", origin="lower", cmap="viridis", vmin=-2, vmax=8,
                  extent=[f[0], f[-1], 0, nt * tsamp])
        t = np.array([0, nt * tsamp])
        ax.plot(drift * t / 1e3, t, "r--", lw=0.8)
        ax.set_ylabel(src[:14], fontsize=7)
    np.atleast_1d(axes)[-1].set_xlabel("kHz from predicted track")
    fig.suptitle(title, fontsize=9)
    fig.tight_layout()
    fig.savefig(path, dpi=110)


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("unit")
    ap.add_argument("f_mhz", type=float)
    ap.add_argument("drift", type=float)
    ap.add_argument("--compare", nargs="*", default=[])
    ap.add_argument("--out")
    a = ap.parse_args(argv)
    r = vet(a.unit, a.f_mhz, a.drift, a.compare, out=a.out)
    for s in r["scans"] + r["compare"]:
        print(json.dumps(s))


if __name__ == "__main__":
    main()
