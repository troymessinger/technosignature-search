"""Where does the 12 or 22 micron light really come from?  Position of each target in the AllWISE atlas images.

Background galaxies a few arcsec from a star are the main false alarm of Track A.  They sit inside the WISE beam, so
the catalogue gives the star their heat, but they pull the measured position towards them.  If a share q of the light
is excess and it comes from a source at distance s, the position moves by q * s.  A swarm moves nothing.

For every target this fits a round Gaussian of fixed width plus a flat background to the W3 and W4 atlas image, and
saves the offset from the star's Gaia position moved to the WISE epoch.  Control stars get the same treatment and set
the real errors as a function of S/N (pipeline/track_a/screen.py).

  python -m pipeline.track_a.centroid        # measures targets not yet in results/vetting_auto/centroids.csv
"""
from __future__ import annotations

import argparse
import concurrent.futures as cf
import re
import time

import numpy as np
import pandas as pd
import requests
from scipy.optimize import least_squares

from pipeline.track_a import autovet

OUT = autovet.OUT / "centroids.csv"
BUCKET = "https://nasa-irsa-wise.s3.us-west-2.amazonaws.com/"  # IRSA's public copy on AWS; IRSA itself limits the rate
IMAGES = "wise/allwise/images/p3am_cdd/"
EPOCH = 2010.4  # mean date of the W3/W4 images (cryogenic survey, Jan-Aug 2010)
SIGMA = {3: 4.44, 4: 6.5}  # arcsec; widths of point sources in the atlas images, measured on bright control stars
R_FIT = {3: 10.0, 4: 16.0}
SIZE = 90  # arcsec
HEAD = 28800  # bytes read first; holds the whole FITS header


def fit(img: np.ndarray, x0: float, y0: float, scale: float, band: int) -> dict | None:
    """Offsets in pixels from (x0, y0), flux and S/N of a point source; None when there is too little image."""
    yy, xx = np.mgrid[:img.shape[0], :img.shape[1]]
    r = np.hypot(xx - x0, yy - y0) * scale
    ring = np.isfinite(img) & (r > 1.8 * R_FIT[band]) & (r < 42)
    use = np.isfinite(img) & (r < R_FIT[band])
    if use.sum() < 0.9 * np.pi * (R_FIT[band] / scale) ** 2 or ring.sum() < 200:
        return None
    sky = np.median(img[ring])
    rms = 1.4826 * np.median(np.abs(img[ring] - sky))
    s, X, Y, D = SIGMA[band] / scale, xx[use], yy[use], img[use]

    def model(p, width):
        return p[2] * np.exp(-((X - x0 - p[0]) ** 2 + (Y - y0 - p[1]) ** 2) / (2 * width**2)) + p[3]

    peak = max(float(np.nanmax(D) - sky), rms)
    lim = 6 / scale
    start, low, high = [0, 0, peak, sky], [-lim, -lim, 0, -np.inf], [lim, lim, np.inf, np.inf]
    a = least_squares(lambda p: (model(p, s) - D) / rms, start, bounds=(low, high), x_scale=[1, 1, peak, rms])
    b = least_squares(lambda p: (model(p, p[4]) - D) / rms, [*a.x, s], bounds=(low + [0.5 * s], high + [3 * s]),
                      x_scale=[1, 1, peak, rms, 1])
    n_ind = max(1.0, len(D) / (4 * np.pi * s**2))
    return {"dx": a.x[0], "dy": a.x[1], "peak_snr": a.x[2] / rms, "width_ratio": b.x[4] / s, "sky_rms": rms,
            "chi2": 2 * a.cost / len(D), "n_beams": n_ind}


def _get(url: str, params: dict | None = None, span: tuple[int, int] | None = None):
    hdr = {"Range": f"bytes={span[0]}-{span[1]}"} if span else {}
    for attempt in range(5):
        try:
            r = requests.get(url, params=params, headers=hdr, timeout=(10, 60))
            if r.ok:
                return r
        except requests.RequestException:
            pass
        time.sleep(2 * (attempt + 1))
    raise RuntimeError(f"no answer from {url}")


def tile_index() -> tuple[list[str], np.ndarray]:
    """Names and centres (deg) of all AllWISE atlas tiles; the name holds the centre, e.g. 1430p106_ac51."""
    def listing(prefix):
        out, token = [], None
        while True:
            q = {"list-type": 2, "delimiter": "/", "prefix": prefix, **({"continuation-token": token} if token else {})}
            t = _get(BUCKET, q).text
            out += re.findall(r"<CommonPrefixes><Prefix>([^<]+)</Prefix>", t)
            m = re.search(r"<NextContinuationToken>([^<]+)<", t)
            if not m:
                return out
            token = m.group(1)
    with cf.ThreadPoolExecutor(32) as ex:
        ra_dirs = [d for ds in ex.map(listing, listing(IMAGES)) for d in ds]
        tiles = [d for ds in ex.map(listing, ra_dirs) for d in ds]
    names = [n for n in (t.rstrip("/").split("/")[-1] for t in tiles) if re.fullmatch(r"\d{4}[pm]\d{3}_ac51", n)]
    cen = np.array([[int(n[:4]) / 10, (1 if n[4] == "p" else -1) * int(n[5:8]) / 10] for n in names])
    return names, cen


def cutout(name: str, band: int, ra: float, dec: float):
    """Image around a position, its pixel coordinates and the full tile's WCS: only the rows needed are downloaded."""
    from astropy.io import fits
    from astropy.wcs import WCS
    url = f"{BUCKET}{IMAGES}{name[:2]}/{name[:4]}/{name}/{name}-w{band}-int-3.fits"
    raw = _get(url, span=(0, HEAD - 1)).content
    h = fits.Header.fromstring(raw[:raw.index(b"END" + b" " * 77) + 80].decode("ascii"))
    start = 2880 * -(-(raw.index(b"END" + b" " * 77) + 80) // 2880)
    nx, ny, size = h["NAXIS1"], h["NAXIS2"], abs(h["BITPIX"]) // 8
    w = WCS(h)
    x, y = (float(v) for v in w.all_world2pix([[ra, dec]], 0)[0])
    scale = 3600 * float(np.sqrt(abs(np.linalg.det(w.pixel_scale_matrix))))
    half = int(SIZE / 2 / scale) + 1
    y0, y1 = max(0, int(round(y)) - half), min(ny, int(round(y)) + half + 1)
    x0, x1 = max(0, int(round(x)) - half), min(nx, int(round(x)) + half + 1)
    if y1 - y0 < half or x1 - x0 < half:
        return None
    data = _get(url, span=(start + y0 * nx * size, start + y1 * nx * size - 1)).content
    img = np.frombuffer(data, dtype=f">f{size}").reshape(y1 - y0, nx)[:, x0:x1].astype(float)
    return img, x, y, x0, y0, scale, w


def measure(t: dict) -> dict:
    out = {"source_id": t["source_id"]}
    dt = EPOCH - 2016.0
    dec = t["dec"] + t["pmdec"] * dt / 3.6e6
    ra = t["ra"] + t["pmra"] * dt / 3.6e6 / np.cos(np.radians(dec))
    for band in (3, 4):
        try:
            c = cutout(t["tile"], band, ra, dec)
        except (RuntimeError, ValueError) as e:
            return dict(out, error=str(e)[:200])
        f = c and fit(c[0], c[1] - c[3], c[2] - c[4], c[5], band)
        if not f:
            continue
        ra2, dec2 = c[6].all_pix2world([[c[1] + f["dx"], c[2] + f["dy"]]], 0)[0]
        out.update({f"w{band}_dra": round(float(ra2 - ra) * np.cos(np.radians(dec)) * 3600, 3),
                    f"w{band}_ddec": round(float(dec2 - dec) * 3600, 3)})
        out.update({f"w{band}_{k}": round(float(f[k]), 3) for k in ("peak_snr", "width_ratio", "sky_rms", "chi2")})
    return out


def targets() -> pd.DataFrame:
    """Every candidate and control with a Gaia motion, those that passed the bulk rules first.  Rejected candidates are
    measured too: the neighbour rules reject by chance, and the position can show that the star is the source."""
    rows = []
    for r in autovet.load_checks().values():
        pm = (r["evidence"].get("ir_motion") or {}).get("gaia_pm_masyr")
        if pm and (r["status"] == "pass" or r["kind"] == "candidate"):
            rows.append({"source_id": r["source_id"], "first": r["status"] == "pass", "kind": r["kind"], "ra": r["ra"], "dec": r["dec"],
                         "pmra": pm[0], "pmdec": pm[1]})
    return pd.DataFrame(rows)


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--max", type=int, default=100000)
    ap.add_argument("--minutes", type=float, default=300, help="stop starting new targets after this long")
    a = ap.parse_args(argv)
    t = targets()
    old = pd.read_csv(OUT) if OUT.exists() else pd.DataFrame(columns=["source_id"])
    t = t[~t["source_id"].isin(old["source_id"])].sample(frac=1, random_state=1)
    t = t.sort_values("first", ascending=False, kind="stable").head(a.max)
    if t.empty:
        print("nothing to measure")
        return
    names, cen = tile_index()
    near = [int(np.argmin(autovet._sep(r, d, cen[:, 0], cen[:, 1]))) for r, d in zip(t["ra"], t["dec"])]
    t = t.assign(tile=[names[i] for i in near])
    print(f"{len(t)} targets, {len(names)} tiles", flush=True)
    end, res, jobs = time.time() + 60 * a.minutes, [], t.to_dict("records")
    with cf.ThreadPoolExecutor(24) as ex:
        for i in range(0, len(jobs), 120):
            if time.time() > end:
                break
            res += [r for r in ex.map(measure, jobs[i:i + 120]) if "error" not in r]
            new = pd.DataFrame(res)
            pd.concat([old, new] if len(old) else [new], ignore_index=True).sort_values("source_id").to_csv(OUT, index=False)
            print(f"{min(i + 120, len(jobs))}/{len(jobs)} tried, {len(res)} measured", flush=True)


if __name__ == "__main__":
    main()
