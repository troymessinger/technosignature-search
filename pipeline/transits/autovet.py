"""First look at the flagged Kepler stars, done by fixed rules, so that a person only sees the ones that stand out.

  python -m pipeline.transits.autovet measure --workers 12      # measure every flagged star without a verdict
  python -m pipeline.transits.autovet verdicts                  # write the clear cases to results/vetting.json

`measure` downloads each star's light curve and, for its deepest dips, Kepler's pixel images, and appends one line per
star to results/transits/autovet.jsonl. `decide` turns the numbers into one of
  starspots   a wave among similar waves on a star that turns with changing spots
  variable    no dip is much larger than the star's usual changes at the time, but there is no steady rhythm
  neighbour   the lost light is not at the star, in at least two dips (never for an overexposed star)
  detector    the lost light is spread evenly along a whole detector column
  look        anything else: a person has to look; the rules never decide that a dip is interesting or not
Checked against 139 stars vetted by eye and against hidden artificial signals: docs/transits.md.
"""
from __future__ import annotations

import argparse
import datetime as dt
import gzip
import io
import json
import pathlib
import re
import warnings
from concurrent.futures import ProcessPoolExecutor, as_completed

import numpy as np

from pipeline.transits import fetch, known, shapes, summary

ROOT = pathlib.Path(__file__).resolve().parents[2]
OUT = ROOT / "results" / "transits" / "autovet.jsonl"
VETTING = ROOT / "results" / "vetting.json"
N_DIPS = 3                     # deepest dips examined per star
ROT_MIN = 0.3                  # strength of the repeat in the light curve (1 = perfect)
WIDE_DAYS = 3.5                # a starspot dip is at least this wide ...
SLOW_DAYS = 1.0                # irregular changes: the deepest dip is at least this wide
WAVE_RATIO = 3.0               # ... and not much deeper than the star's other waves at the time
PIXEL = 3.98                   # arcsec
OFF_ARCSEC, OFF_SIGMA = PIXEL, 4.0   # light lost farther from the star than this is not the star's
OVEREXPOSED = 1.2e5            # electrons per second in the brightest pixel: near full, so light spills along the column
BY = "Claude, by fixed rules (pipeline/transits/autovet.py) on the light curve and Kepler pixel images"
# last day (year + day of year) in the pixel files' names -> Kepler day range of that quarter
QUARTERS = {"2009166": (131, 165.4), "2009259": (169, 259.1), "2009350": (259.2, 350.3), "2010078": (352, 442.7),
            "2010174": (443, 538.6), "2010265": (539, 629.7), "2010355": (630, 720), "2011073": (735, 802.7),
            "2011177": (808, 906.3), "2011271": (906.4, 1000.7), "2012004": (1001, 1098.7), "2012088": (1099, 1182.4),
            "2012179": (1182.5, 1273.5), "2012277": (1273.6, 1371.7), "2013011": (1373, 1471.5),
            "2013098": (1472, 1558.3), "2013131": (1559, 1592)}


# ---------------------------------------------------------------- light curve

def rotation(t, f, step=0.25, longest=100.0):
    """(period in days, strength) of the strongest repeat, from the light curve's autocorrelation. Strength is the
    height of the peak above the dip before it, halved, so a clean wave gives about 1 and noise about 0."""
    k = np.floor((t - t[0]) / step).astype(int)
    n = np.bincount(k)
    x = np.bincount(k, f) / np.maximum(n, 1)
    have = n > 0
    lo, hi = np.percentile(x[have], [1, 99])
    x = np.where(have, np.clip(x, lo, hi), 0.0)
    x[have] -= x[have].mean()
    size = 2 ** int(np.ceil(np.log2(2 * len(x))))
    power = lambda a: np.fft.irfft(np.abs(np.fft.rfft(a, size)) ** 2)[: int(longest / step)]  # noqa: E731
    pairs = power(have.astype(float))
    ac = power(x) / np.maximum(pairs, 1)
    if ac[0] <= 0:
        return None, 0.0
    ac = np.convolve(ac / ac[0], np.ones(3) / 3, "same")
    peaks = [i for i in range(2, len(ac) - 2) if ac[i] > ac[i - 1] and ac[i] >= ac[i + 1]]
    if not peaks:
        return None, 0.0
    best = max(((ac[i] - ac[: i + 1].min()) / 2, i) for i in peaks)
    return round(best[1] * step, 2), round(float(best[0]), 3)


def deepest(events):
    ok = [e for e in events if not e["near_gap"] and not e.get("pdc_only")] or events
    return sorted(ok, key=lambda e: -e["depth"])[:N_DIPS]


def wave_ratio(t, f, e, around=40.0):
    """Depth of a dip over the usual size of the star's changes on the same time scale in the weeks around it."""
    w, a, b = e["duration_d"], e["t_start"], e["t_start"] + e["duration_d"]
    near = (t > a - around) & (t < b + around)
    x, y = t[near], f[near]
    out = (x < a - 0.25 * w) | (x > b + 0.25 * w)
    if out.sum() < 50:
        return None
    # the change over half a dip's width, measured everywhere outside the dip
    y0 = np.interp(x + w / 2, x, y) - y
    ok = out & (x + w / 2 < x[-1]) & ((x + w / 2 < a - 0.25 * w) | (x > b))
    if ok.sum() < 50:
        return None
    usual = np.percentile(np.abs(y0[ok]), 90)
    return round(float(e["depth"] / usual), 2) if usual > 0 else None


# ---------------------------------------------------------------- pixel images

def pixel_files(kepid):
    k = f"{kepid:09d}"
    r = fetch.get(fetch.S3, params={"list-type": "2", "prefix": f"kepler/public/target_pixel_files/{k[:4]}/{k}/"}, timeout=60)
    return re.findall(r"<Key>([^<]*lpd-targ\.fits\.gz)</Key>", r.text)


def file_for(files, day):
    for u in files:
        a, b = QUARTERS.get(u.rsplit("-", 2)[-2][:7], (0, 0))
        if a <= day <= b:
            return u
    return None


def read_pixels(content):
    """(times, images, star's x and y in pixels)."""
    from astropy.io import fits
    from astropy.wcs import WCS
    with fits.open(io.BytesIO(gzip.decompress(content)), memmap=False) as h:
        d = h[1].data
        t, cube, q = np.asarray(d["TIME"], float), np.asarray(d["FLUX"], float), np.asarray(d["QUALITY"])
        w = WCS(h[2].header)
        x, y = w.all_world2pix(h[0].header["RA_OBJ"], h[0].header["DEC_OBJ"], 0)
    ok = (q == 0) & np.isfinite(t)
    return t[ok], cube[ok], float(x), float(y)


def _centre(img):
    """Light-weighted centre of the 3 x 3 pixels around the brightest one."""
    j, i = np.unravel_index(np.nanargmax(img), img.shape)
    ys, xs = np.mgrid[max(j - 1, 0): j + 2, max(i - 1, 0): i + 2]
    keep = (ys < img.shape[0]) & (xs < img.shape[1])
    ys, xs = ys[keep], xs[keep]
    v = np.clip(np.nan_to_num(img[ys, xs]), 0, None)
    return float((v * xs).sum() / v.sum()), float((v * ys).sum() / v.sum())


def lost_light(t, cube, x, y, e):
    """Where the light of one dip is lost: offset from the star and its error, both in arcsec, and the dip's depth in
    the raw pixels. The light before and after the dip is averaged, which cancels a steady drift. The error is half the
    difference between using the nearer and the farther half of that light."""
    w, a, b = e["duration_d"], e["t_start"], e["t_start"] + e["duration_d"]
    side = max(0.3, 0.6 * w)
    core = np.abs(t - e["t_min"]) < max(0.03, 0.2 * w)

    def around(lo, hi):
        """Mean image before and after the dip, between lo and hi days from its edges."""
        p, q = (t < a - lo) & (t >= a - hi), (t > b + lo) & (t <= b + hi)
        return None if p.sum() < 2 or q.sum() < 2 else (np.nanmean(cube[p], axis=0) + np.nanmean(cube[q], axis=0)) / 2

    with warnings.catch_warnings():
        warnings.simplefilter("ignore")            # pixels that were never read are empty in every image
        full, near, far = around(0, side), around(0, side / 2), around(side / 2, side)
        if core.sum() < 2 or full is None:
            return None
        dip = np.nanmean(cube[core], axis=0)
    if not np.isfinite(full).any() or not np.nanmax(full - dip) > 0:
        return None
    at = [_centre(i - dip) if i is not None and np.nanmax(i - dip) > 0 else None for i in (full, near, far)]
    err = 99.0 if not (at[1] and at[2]) else PIXEL * np.hypot(at[1][0] - at[2][0], at[1][1] - at[2][1]) / 2
    # the star's own centre in the same images takes out small pointing errors
    sx, sy = _centre(full)
    if PIXEL * np.hypot(sx - x, sy - y) > 3.0:     # a brighter star is in the image: use the catalogue position
        sx, sy = x, y
    out = {"off": round(float(PIXEL * np.hypot(at[0][0] - sx, at[0][1] - sy)), 2), "err": round(float(max(err, 0.2)), 2),
           "raw_depth": round(float(np.nansum(full - dip) / np.nansum(full)), 5), "peak": round(float(np.nanmax(full)))}
    if whole_column(full, full - dip):
        out["column"] = True
    return out


def whole_column(full, lost) -> bool:
    """True when the light is lost evenly along one whole detector column, although the star fills only part of it."""
    if full.shape[0] < 4:
        return False
    i = int(np.argmax(np.nansum(lost, axis=0)))
    a, b = lost[:, i][np.isfinite(lost[:, i])], full[:, i][np.isfinite(full[:, i])]
    return bool(a.size >= 4 and a.sum() > 0.45 * np.nansum(np.abs(lost)) and np.median(a) > 0.55 * a.max()
                and np.median(b) < 0.35 * b.max())


# ---------------------------------------------------------------- one star

def light_curve_part(t, f, star):
    tb, fb = shapes._bin(t, f)
    p, s = rotation(tb, fb)
    return {"rot_d": p, "rot": s, "dips": [{"t": e["t_min"], "dur": e["duration_d"], "depth": e["depth"],
                                             "wave": wave_ratio(tb, fb, e)} for e in deepest(star["events"])]}


def measure(star):
    """All numbers for one flagged star; problems with the pixel files are noted, not raised."""
    out = {"id": star["id"], "unit": star.get("unit"), "label": star["label"], "score": star["anomaly_score"]}
    try:
        t, f, _, _, _ = fetch.kepler_lightcurve(star["id"])
        out.update(light_curve_part(t, f, star))
    except Exception as ex:
        return dict(out, error=str(ex)[:150])
    try:
        files, cache = pixel_files(star["id"]), {}
        for d, e in zip(out["dips"], deepest(star["events"])):
            u = file_for(files, e["t_min"])
            if not u:
                continue
            if u not in cache:
                cache[u] = read_pixels(fetch.get(fetch.S3 + u, timeout=120).content)
            d.update(lost_light(*cache[u], e) or {})
    except Exception as ex:
        out["pixel_error"] = str(ex)[:150]
    return out


def off_star(d) -> bool:
    """An overexposed star spills light up and down its column, and a change in brightness then shows only at the ends
    of the spill, arcseconds away from the star. So the position says nothing for such a star."""
    if d.get("peak", 0) > OVEREXPOSED:
        return False
    return d.get("off", 0) > OFF_ARCSEC and d["off"] > OFF_SIGMA * d["err"]


def decide(m) -> str:
    dips = m.get("dips") or []
    if not dips:
        return "look"
    off = [off_star(d) for d in dips]
    if dips[0].get("column") and dips[0].get("peak", 0) < OVEREXPOSED:
        return "detector"
    if sum("off" in d for d in dips) >= 2 and all(o for o, d in zip(off, dips) if "off" in d):
        return "neighbour"
    e = dips[0]
    if m["rot"] >= ROT_MIN and e["dur"] >= WIDE_DAYS and e["wave"] is not None and e["wave"] < WAVE_RATIO and not any(off):
        return "starspots"
    if e["dur"] >= SLOW_DAYS and all(d["wave"] is not None and d["wave"] < WAVE_RATIO for d in dips) and not any(off):
        return "variable"
    return "look"


def reason(m, what) -> str:
    e = m["dips"][0]
    if what == "detector":
        return (f"A detector fault. In the deepest dip ({100 * e['depth']:.1f}%, {e['dur']:.2f} d wide, day {e['t']:.1f}) light "
                "is missing evenly along one whole column of pixels, above and below the star too, and not in the shape of the star.")
    if what == "neighbour":
        return (f"A neighbour's light. In the pixel images of {sum(map(off_star, m['dips']))} of the deepest dips the lost "
                f"light sits {np.median([d['off'] for d in m['dips'] if off_star(d)]):.0f} arcsec from the star.")
    if what == "variable":
        return (f"The light goes up and down irregularly, with no steady rhythm. The deepest dip counted ({100 * e['depth']:.1f}%, "
                f"{e['dur']:.1f} d wide, day {e['t']:.0f}) is {e['wave']:.1f} times the star's usual change at that time, and none of "
                "the deepest dips stands out from those changes. An ordinary variable star explains this.")
    at_star = any(d.get("off", 99) < 1.5 for d in m["dips"])
    return (f"The light goes up and down in smooth waves that repeat about every {m['rot_d']:.0f} d. The deepest dip counted "
            f"({100 * e['depth']:.1f}%, {e['dur']:.0f} d wide, day {e['t']:.0f}) is {e['wave']:.1f} times the star's usual "
            "change at that time, so it is one of these waves."
            + (" In the pixel images the light is lost at the star itself." if at_star else "")
            + " Slow rotation with changing starspots explains this.")


# ---------------------------------------------------------------- commands

def flagged():
    """Flagged Kepler stars that are neither set aside as known binaries nor have a verdict."""
    ebs, seen = known.load(), json.loads(VETTING.read_text())
    out = []
    for p in sorted(summary.RES.glob("K-*.json")):
        d = json.loads(p.read_text())
        out += [dict(s, unit=p.stem) for s in d["stars"] if s.get("anomaly_score", 0) > 0
                and not summary.set_aside("Kepler", s["id"], s, ebs) and f"KIC {s['id']}" not in seen]
    return out


def load():
    return {m["id"]: m for m in map(json.loads, OUT.read_text().splitlines())} if OUT.exists() else {}


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("command", choices=["measure", "verdicts"])
    ap.add_argument("--workers", type=int, default=12)
    a = ap.parse_args(argv)
    done = load()
    if a.command == "measure":
        todo = [s for s in flagged() if s["id"] not in done or "error" in done[s["id"]] or "pixel_error" in done[s["id"]]]
        print(len(todo), "stars to measure", flush=True)
        with ProcessPoolExecutor(a.workers) as ex, open(OUT, "a") as f:
            for i, r in enumerate(as_completed([ex.submit(measure, s) for s in todo]), 1):
                f.write(json.dumps(r.result()) + "\n")
                f.flush()
                if i % 200 == 0:
                    print(i, flush=True)
        return
    v, n = json.loads(VETTING.read_text()), {}
    today = dt.date.today().isoformat()
    for s in flagged():
        m = done.get(s["id"])
        what = decide(m) if m and "error" not in m else "not measured"
        n[what] = n.get(what, 0) + 1
        if what != "look" and what != "not measured":
            v[f"KIC {s['id']}"] = {"status": "rejected", "reason": reason(m, what), "checked_by": BY, "date": today}
    VETTING.write_text(json.dumps(v, indent=1) + "\n")
    print(n)


if __name__ == "__main__":
    main()
