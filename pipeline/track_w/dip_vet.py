"""Vet the white dwarfs that the ZTF dip search flagged: are the faint epochs real, and what makes them?

  python -m pipeline.track_w.dip_vet fetch     (needs IRSA, SIMBAD and VizieR; run by white-dwarfs.yml)
  python -m pipeline.track_w.dip_vet analyse   (offline, from the files that fetch wrote)

Everything is in results/track_w/dip_vetting/: epochs/<gaia_id>.csv.gz (every ZTF epoch of the star, with the
fade of the comparison stars in that exposure), archives/<gaia_id>.json and the verdict inputs <gaia_id>.json.

For every flagged star:
1. every ZTF epoch, bad ones included, plus every other ZTF star nearby in the same exposures;
2. a faint epoch is `bad_exposure` when the comparison stars faded too, `suspect_psf` when the shape, position or
   noise of the detection is unlike the star's normal epochs, `shallow_exposure` when the star was near the
   exposure's limit, and `clean` otherwise;
3. a search for a period that puts the clean dips at one phase (an eclipse), with a shuffled control;
4. Gaia neighbours, SIMBAD, and published lists of eclipsing binaries.
"""
from __future__ import annotations

import argparse
import io
import json
import os
import pathlib
import time
from concurrent.futures import ThreadPoolExecutor

import numpy as np
import pandas as pd
import requests

from pipeline.track_w import analysis, fetch, ztf_s3

ROOT = pathlib.Path(__file__).resolve().parents[2]
D = ROOT / "results" / "track_w"
OUT = D / "dip_vetting"
COLS = ["oid", "expid", "hjd", "mjd", "mag", "magerr", "catflags", "filtercode", "ra", "dec", "chi", "sharp",
        "limitmag", "airmass", "exptime", "field", "ccdid", "qid"]
ECLIPSE_CATS = {"I/358/veb": "Gaia DR3 eclipsing binaries", "J/ApJS/249/18/table2": "Chen+2020 ZTF variables",
                "I/358/vclassre": "Gaia DR3 variability class"}
COMP_FADE = 0.10        # median fade of the comparison stars that marks a bad exposure (mag)
MIN_COMP = 5
MIN_HEADROOM = 1.0       # mag
Z_CHI, Z_SHARP = 4.0, 8.0  # robust sigmas; checked on the known eclipses, which must stay clean
Q_DAYS = (0.004, 0.012, 0.035)  # eclipse windows tried: 6, 17 and 50 min
P_MIN, P_MAX = 0.05, 5.0
MAX_EVENTS = 25
_FAST = None


def flagged() -> list[dict]:
    return [f for p in sorted((D / "ztf").glob("shard-*.json")) for f in json.loads(p.read_text())["flagged"]]


# ---------------------------------------------------------------- fetch
def ztf_cone(ra, dec, r_arcsec) -> pd.DataFrame:
    params = {"POS": f"CIRCLE {ra:.6f} {dec:.6f} {r_arcsec / 3600:.6f}", "FORMAT": "csv"}
    last = None
    for k in range(3):
        try:
            r = requests.get(fetch.ZTF_LC, params=params, timeout=600, headers=fetch.UA)
            r.raise_for_status()
            if r.text.lstrip().startswith("<"):
                raise RuntimeError(r.text[:200])
            df = pd.read_csv(io.StringIO(r.text))
            return df[[c for c in COLS if c in df.columns]]
        except Exception as e:  # noqa: BLE001 - reported below
            last = e
            time.sleep(10 * (k + 1))
    raise RuntimeError(f"ZTF cone failed: {last}")


def bright_neighbours(ra, dec, r_arcsec=30, gmax=12) -> list | dict:
    """Gaia stars bright enough for their glare to spoil ZTF photometry of the white dwarf."""
    try:
        r = requests.get("https://vizier.cfa.harvard.edu/viz-bin/asu-tsv", timeout=60, headers=fetch.UA, params={
            "-source": "I/355/gaiadr3", "-c": f"{ra:.6f} {dec:+.6f}", "-c.rs": r_arcsec, "-out": "Source,Gmag",
            "-out.add": "_r", "Gmag": f"<{gmax}", "-sort": "_r"})
        r.raise_for_status()
        t = fetch._vizier_tsv(r.text)
        return [{k: str(v).strip() for k, v in x.items()} for x in t.to_dict(orient="records")]
    except Exception as e:  # noqa: BLE001
        return {"error": str(e)[-200:]}


def with_shapes(aws: pd.DataFrame, service: pd.DataFrame) -> pd.DataFrame:
    """The service's epochs (with chi, sharp and position), given the comparison fade found in the AWS copy."""
    f = aws[["oid", "hjd", "comp_fade", "comp_n"]].sort_values("hjd")
    return pd.merge_asof(service.sort_values("hjd"), f, on="hjd", by="oid", direction="nearest", tolerance=2e-4)


def fetch_all(shard=0, of=1, s3=False):
    for k in ("epochs", "archives"):
        (OUT / k).mkdir(parents=True, exist_ok=True)
    known = json.loads((D / "known.json").read_text())
    for f in flagged()[shard::of]:
        gid, ra, dec, t0 = f["gaia_id"], f["ra"], f["dec"], time.time()
        p = OUT / "epochs" / f"{gid}.csv.gz"
        if not p.exists():
            try:
                # crowded fields have enough comparison stars close by
                r = 60 if abs(_glat(ra, dec)) < 15 else 180
                near = (ztf_s3.cone if s3 else ztf_cone)(ra, dec, r)
                own = near[fetch.sep_arcsec(near.ra, near.dec, ra, dec) < 3.0]
                fade = comparison_fade(near, own.oid.unique())
                if s3:   # one small request to the service for what the AWS copy lacks: detection shapes, positions
                    own = with_shapes(own.merge(fade, on=["expid", "filtercode"], how="left"), ztf_cone(ra, dec, 3.0))
                else:
                    own = own.merge(fade, on=["expid", "filtercode"], how="left")
                own.round({"mag": 4, "magerr": 4, "comp_fade": 4, "ra": 7, "dec": 7}).to_csv(p, index=False)
            except Exception as e:  # noqa: BLE001 - report and go on with the next star
                print(gid, "ztf", e, flush=True)
        js = OUT / "archives" / f"{gid}.json"
        if not js.exists():
            js.write_text(json.dumps({
                "simbad": known[gid]["simbad"] if gid in known else fetch.simbad_cone(ra, dec, 10.0),
                "gaia": fetch.vizier_cone("I/355/gaiadr3", ra, dec, 15.0),
                "bright_neighbours": bright_neighbours(ra, dec),
                "catalogues": {c: fetch.vizier_cone(c, ra, dec, 5.0) for c in ECLIPSE_CATS}}, indent=1) + "\n")
        print(gid, "done", round(time.time() - t0), "s", flush=True)


def _glat(ra, dec):
    a, d = np.radians([ra, dec])
    return float(np.degrees(np.arcsin(np.sin(d) * np.sin(np.radians(27.12825))
                                      + np.cos(d) * np.cos(np.radians(27.12825)) * np.cos(a - np.radians(192.85948)))))


# ---------------------------------------------------------------- analysis
def comparison_fade(comp: pd.DataFrame, own_oids) -> pd.DataFrame:
    """Per exposure and filter: how much the other stars (>= 30 good epochs, brighter than 19) faded at once."""
    c = comp[(comp.catflags == 0) & ~comp.oid.isin(own_oids)].copy()
    g = c.groupby("oid")["mag"]
    c["med"], c["n"] = g.transform("median"), g.transform("size")
    c["sd"] = 1.4826 * (c.mag - c.med).abs().groupby(c.oid).transform("median")
    c = c[(c.n >= 30) & (c.med < 19) & (c.sd < 0.08)]
    c["dm"] = c.mag - c.med
    return c.groupby(["expid", "filtercode"])["dm"].agg(comp_fade="median", comp_n="size").reset_index()


def mark_epochs(lc: pd.DataFrame) -> pd.DataFrame:
    """Dips as in analysis.dips, each with a reason to distrust it where there is one."""
    out = []
    for _, g in lc[lc.catflags == 0].groupby(["oid", "filtercode"]):
        if len(g) < 20:
            continue
        g = g.copy()
        med = g.mag.median()
        mad = 1.4826 * (g.mag - med).abs().median()
        g["med"], g["mad"], g["dm"] = med, mad, g.mag - med
        g["dip"] = g.dm > np.maximum(analysis.DIP_MIN_MAG, analysis.DIP_SIGMA * np.hypot(g.magerr, mad))
        for c in ("chi", "sharp"):
            m = g[c].median()
            g[f"z_{c}"] = (g[c] - m) / max(1.4826 * (g[c] - m).abs().median(), 1e-3)
        # distance from where the star should be: its own track (proper motion), fitted to the normal epochs
        x = (g.ra - g.ra.median()) * np.cos(np.radians(g.dec.median())) * 3600
        y = (g.dec - g.dec.median()) * 3600
        n, yr = ~g.dip, (g.mjd - g.mjd.median()) / 365.25
        x, y = (v - np.polyval(np.polyfit(yr[n], v[n], 1), yr) for v in (x, y))
        x, y = x - x[n].median(), y - y[n].median()
        g["offset"] = np.hypot(x, y)
        # position errors grow as the star fades
        g["offset_max"] = np.maximum(np.percentile(g.offset[n], 95), 0.1) * 10 ** (0.4 * g.dm.clip(lower=0))
        out.append(g)
    if not out:
        return pd.DataFrame()
    e = pd.concat(out)
    bad = (e.comp_n >= MIN_COMP) & (e.comp_fade > COMP_FADE)
    psf = (e.z_chi > Z_CHI) | (e.z_sharp.abs() > Z_SHARP) | (e.offset > e.offset_max)
    # the star is lost in the noise of an exposure whose 5-sigma limit is barely fainter than the star
    shallow = e.limitmag < e.med + MIN_HEADROOM if "limitmag" in e else False
    e["quality"] = np.select([bad, psf, shallow], ["bad_exposure", "suspect_psf", "shallow_exposure"], "clean")
    return e


def _scan(f0, df, n, q, dips, out, need, step):
    """Best (score, frequency, dips in window, non-dips in window, window length) over n trial frequencies."""
    K, N = len(dips), len(dips) + len(out)
    p0 = K / N
    b0, b1, b2, b3, b4 = 0.0, 0.0, 0, 0, 0.0
    ph = np.empty(K)
    for i in range(0, n, step):
        f = f0 + i * df
        w = q * f
        for j in range(K):
            x = dips[j] * f
            ph[j] = x - np.floor(x)
        # a window with `need` dips must hold one of the first K - need + 1: skip hopeless frequencies cheaply
        ok = False
        for a in range(K - need + 1):
            m = 0
            for j in range(K):
                d = abs(ph[j] - ph[a])
                if d <= w or d >= 1.0 - w:
                    m += 1
            if m >= need:
                ok = True
                break
        if not ok:
            continue
        k, s, far = 0, 0.0, 0.0
        for a in range(K):            # window starting at each dip
            m, last = 0, 0.0
            for j in range(K):
                d = ph[j] - ph[a]
                if d < 0:
                    d += 1.0
                if d <= w:
                    m += 1
                    if d > last:
                        last = d
            if m > k:
                k, s, far = m, ph[a], last
        if k < need:
            continue
        inside = 0
        for x in out:
            y = x * f - s
            y -= np.floor(y)
            if y <= far:
                inside += 1
        # log likelihood ratio of "dips happen in this window" over "dips happen at any phase"
        M = k + inside
        p1, p2 = k / M, max(K - k, 0.5) / (N - M + 1)
        ll = k * np.log(p1 / p0) + (K - k) * np.log(p2 / p0)
        if inside:
            ll += inside * (np.log(1 - p1) - np.log(1 - p0))
        if ll > b0:
            b0, b1, b2, b3, b4 = ll, f, k, inside, far / f * 1440
    return b0, b1, b2, b3, b4


def _best(grid, dips, out):
    """Scan one frequency grid on all cores."""
    global _FAST
    if _FAST is None:
        import numba
        _FAST = numba.njit(nogil=True)(_scan)
    f0, df, n, q = grid
    need = max(3, int(np.ceil(0.75 * len(dips))))
    w = os.cpu_count() or 1
    with ThreadPoolExecutor(w) as ex:
        return max(ex.map(lambda i: _FAST(f0 + i * df, df, n - i, q, dips, out, need, w), range(w)))


def period_search(e: pd.DataFrame, n_null: int = 20, seed: int = 1) -> dict:
    """Clean dips at one phase?  The control draws as many random epochs from the same light curve."""
    c = e[e.quality == "clean"]
    t = np.sort(c.hjd.to_numpy(float)) - 2450000.0
    dips = c.hjd[c.dip].to_numpy(float) - 2450000.0
    u = np.unique(np.round(dips, 2))       # one event per 15 min, so a well-sampled eclipse counts once
    dips = np.array([dips[np.argmin(np.abs(dips - x))] for x in u])
    if not 4 <= len(dips) <= MAX_EVENTS:   # an eclipse is rare: dozens of faint epochs are something else
        return {"n_events": int(len(dips)), "searched": False}
    normal = c.hjd[~c.dip].to_numpy(float) - 2450000.0

    def away(x, ev):
        return x[np.abs(x[:, None] - ev[None, :]).min(axis=1) > 0.01]

    out = away(normal, dips)
    T = t.max() - t.min()
    rng = np.random.default_rng(seed)
    null = []
    grids = [(1 / P_MAX, 0.3 * q / T, int((1 / P_MIN - 1 / P_MAX) / (0.3 * q / T)), q) for q in Q_DAYS]
    best = max(_best(g, dips, out) for g in grids)
    for _ in range(n_null):
        d = rng.choice(t, len(dips), replace=False)
        null.append(max(_best(g, d, away(t, d))[0] for g in grids))
    return {"n_events": int(len(dips)), "searched": True, "score": round(best[0], 2),
            "period_d": round(1 / best[1], 7) if best[1] else None, "n_in_window": best[2],
            "normal_epochs_in_window": best[3], "window_min": round(best[4], 1) if best[4] else None,
            "null_max": round(max(null), 2), "null_median": round(float(np.median(null)), 2),
            # an eclipse also leaves (almost) no normal epoch inside the window
            "eclipse_like": bool(best[1] and best[0] > max(null) and best[3] <= max(1, 0.2 * best[2]))}


def summarise(f: dict, n_null=20) -> tuple[dict, pd.DataFrame]:
    gid = f["gaia_id"]
    e = mark_epochs(pd.read_csv(OUT / "epochs" / f"{gid}.csv.gz"))
    d = e[e.dip]
    # photometry spoiled by a bright neighbour scatters both ways; an occulting body only dims
    rises = e.dm < -np.maximum(analysis.DIP_MIN_MAG, analysis.DIP_SIGMA * np.hypot(e.magerr, e["mad"]))
    r = {"gaia_id": gid, "ra": f["ra"], "dec": f["dec"], "G": f["G"], "n_epochs": int(len(e)), "n_dips": int(len(d)),
         "n_rises": int(rises.sum()), "normal_epochs_not_clean": round(float((e[~e.dip].quality != "clean").mean()), 3),
         "quality": {k: int(v) for k, v in d.quality.value_counts().items()},
         "dips": [{"hjd": round(x.hjd, 5), "filter": x.filtercode, "depth": round(1 - 10 ** (-0.4 * x.dm), 3),
                   "comp_fade": None if pd.isna(x.comp_fade) else round(x.comp_fade, 3), "quality": x.quality}
                  for x in d.itertuples()],
         "period": period_search(e, n_null)}
    return r, e


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("step", choices=["fetch", "analyse"])
    ap.add_argument("--shard", type=int, default=0)
    ap.add_argument("--of", type=int, default=1)
    ap.add_argument("--s3", action="store_true", help="light curves from the AWS copy (no detection shapes)")
    a = ap.parse_args(argv)
    if a.step == "fetch":
        return fetch_all(a.shard, a.of, a.s3)
    for f in flagged()[a.shard::a.of]:
        if not (OUT / "epochs" / f"{f['gaia_id']}.csv.gz").exists():
            print(f["gaia_id"], "no light curve")
            continue
        r, _ = summarise(f)
        (OUT / f"{f['gaia_id']}.json").write_text(json.dumps(r, indent=1) + "\n")
        print(r["gaia_id"], r["G"], r["n_dips"], r["quality"], r["period"], flush=True)


if __name__ == "__main__":
    main()
