"""SPHEREx spectra (0.75 to 5 microns) of a list of stars, measured on the public level 2 images.

SPHEREx sees every point of the sky through a filter whose colour changes across the detector, so a star's spectrum is
the set of its brightnesses in 200 or more images.  For each image that covers a star this

  * reads only the few rows around the star, over HTTP, from IRSA's public copy on AWS (about 0.4 MB, not 66 MB)
  * moves the Gaia position to the date of the image
  * fits the image's own point-spread function at the star and at its Gaia neighbours, plus a flat background
  * takes the wavelength from the image's lookup table

Bad pixels are masked by the flag image.  A measurement is dropped when the mask takes more than 30 % of the star's light.
Pixels are 6.15 arcsec, so anything closer than about 5 arcsec that Gaia does not list is measured as part of the star.

  python -m pipeline.spherex stars.csv outdir/      # stars.csv: source_id, ra, dec at epoch 2016.0; proper motions are looked up
"""
from __future__ import annotations

import argparse
import concurrent.futures as cf
import io
import pathlib
import re
import threading
import time
import warnings

import numpy as np
import pandas as pd
import requests

SIA = "https://irsa.ipac.caltech.edu/SIA"
TAP = "https://irsa.ipac.caltech.edu/TAP/sync"
BUCKET = "https://nasa-irsa-spherex.s3.us-east-1.amazonaws.com/"
COLLECTION = "spherex_dr1"
N = 2040  # detector size, pixels
HALF = 5  # half width of the fitted box, pixels
OVER = 5  # oversampling of the point-spread function
# transient, overflow, sample-up-the-ramp error, dead, dichroic, missing, hot, cold, no phantom, nonlinear, persistence,
# outlier.  Bits checked against the per-flag pixel counts in an image header.
BAD = sum(1 << b for b in (0, 1, 2, 6, 7, 9, 10, 11, 14, 15, 17, 19))
_local = threading.local()


def _get(url: str, span: tuple[int, int] | None = None, **kw) -> requests.Response:
    s = getattr(_local, "s", None)
    if s is None:
        s = _local.s = requests.Session()
    hdr = {"Range": f"bytes={span[0]}-{span[1] - 1}"} if span else {}
    err = None
    for k in range(5):
        try:
            r = s.get(url, headers=hdr, timeout=(10, 90), **kw)
            if r.ok:
                return r
            err = f"HTTP {r.status_code}"
        except requests.RequestException as e:
            err = str(e)
        time.sleep(1.5 * (k + 1))
    raise RuntimeError(f"{url[:120]}: {err}")


def images(ra: float, dec: float) -> list[str]:
    """Keys of all level 2 images that contain a position.  The CSV holds unquoted commas, so match the key itself."""
    t = _get(SIA, params={"COLLECTION": COLLECTION, "POS": f"circle {ra:.6f} {dec:.6f} 0.003", "RESPONSEFORMAT": "CSV",
                          "MAXREC": 20000}).text
    return sorted(set(re.findall(r'"key": ?"([^"]+level2_[^"]+\.fits)"', t.replace('""', '"'))))


def gaia_around(ra: float, dec: float, radius: float = 30.0) -> pd.DataFrame:
    q = ("SELECT source_id, ra, dec, pmra, pmdec, phot_g_mean_mag FROM gaia_dr3_source WHERE CONTAINS(POINT('ICRS', ra, dec), "
         f"CIRCLE('ICRS', {ra:.6f}, {dec:.6f}, {radius / 3600:.6f})) = 1")
    t = _get(TAP, params={"QUERY": q, "FORMAT": "csv", "LANG": "ADQL", "REQUEST": "doQuery"}).text
    return pd.read_csv(io.StringIO(t), dtype={"source_id": "int64"}).fillna({"pmra": 0.0, "pmdec": 0.0})


def _headers(url: str) -> list[tuple[int, int, object]]:
    """(start, start of data, header) of the primary, image, flag, variance, psf and wavelength extensions."""
    from astropy.io import fits
    out, off = [], 0
    while True:
        r = _get(url, (off, off + 2880 * (9 if out else 10)))
        b, total = r.content, int(r.headers["Content-Range"].split("/")[1])
        start = 0
        while start < len(b):
            m = next((i for i in range(start, len(b) - 79, 80) if b[i:i + 80].rstrip() == b"END"), None)
            if m is None:
                break
            h = fits.Header.fromstring(b[start:m + 80].decode("ascii"))
            data = off + start + 2880 * -(-(m + 80 - start) // 2880)
            size = 0
            if h["NAXIS"]:
                size = abs(h["BITPIX"]) // 8 * int(np.prod([h[f"NAXIS{i + 1}"] for i in range(h["NAXIS"])])) + h.get("PCOUNT", 0)
            out.append((off + start, data, h))
            end = data + 2880 * -(-size // 2880)
            start = end - off
            if end >= total:
                return out
        off = off + start


def _rows(url: str, data: int, y0: int, y1: int, x0: int, x1: int) -> np.ndarray:
    b = _get(url, (data + y0 * N * 4, data + y1 * N * 4)).content
    return np.frombuffer(b, dtype=">f4").reshape(y1 - y0, N)[:, x0:x1].astype(float)


def _flags(url: str, data: int, h, y0: int, y1: int, x0: int, x1: int) -> np.ndarray:
    """Rows of the compressed flag image: rebuild a small compressed table from those rows and let astropy read it."""
    from astropy.io import fits
    d = np.frombuffer(_get(url, (data + y0 * 8, data + y1 * 8)).content, dtype=">i4").reshape(-1, 2)
    heap, lo = data + h["NAXIS1"] * h["NAXIS2"], int(d[:, 1].min())
    raw = _get(url, (heap + lo, heap + int((d[:, 1] + d[:, 0]).max()))).content
    g = h.copy()
    g["NAXIS2"] = g["ZNAXIS2"] = y1 - y0
    g["PCOUNT"] = len(raw)
    desc = np.column_stack([d[:, 0], d[:, 1] - lo]).astype(">i4").tobytes()
    body = desc + raw
    blob = fits.PrimaryHDU().header.tostring().encode() + g.tostring().encode() + body + b"\0" * (-len(body) % 2880)
    with fits.open(io.BytesIO(blob)) as f:
        return np.asarray(f[1].data)[:, x0:x1]


def _psf(url: str, data: int, h, x: float, y: float) -> np.ndarray:
    """The oversampled point-spread function of the zone nearest to a pixel (zones: 11 across, 41 up)."""
    nx, ny = 11, h["NAXIS2"] // 11
    k = min(ny - 1, max(0, int(y / (N / ny)))) * nx + min(nx - 1, max(0, int(x / (N / nx))))
    b = _get(url, (data + k * h["NAXIS1"], data + (k + 1) * h["NAXIS1"])).content
    return np.frombuffer(b[-33 * 33 * 8:], dtype=">f8").reshape(33, 33).astype(float)


def stamp_psf(e: np.ndarray, dx: np.ndarray, dy: np.ndarray) -> np.ndarray:
    """Share of a star's light in pixels whose centres are (dx, dy) from the star.  The model already includes the pixel."""
    from scipy.ndimage import map_coordinates
    return map_coordinates(e, [16 + dy * OVER, 16 + dx * OVER], order=1, cval=0.0) * OVER**2


def wavelength(url: str, data: int, h, x: float, y: float) -> tuple[float, float]:
    """Centre and width of the pixel's colour band.  The size of the lookup table differs between detectors."""
    from scipy.interpolate import RegularGridInterpolator
    nx, ny = (int(re.match(r"\d+", h[f"TFORM{i}"])[0]) for i in (1, 2))
    b = _get(url, (data, data + h["NAXIS1"])).content
    X, Y = (np.frombuffer(b[i:j], ">i4").astype(float) for i, j in ((0, 4 * nx), (4 * nx, 4 * (nx + ny))))
    v = np.frombuffer(b[4 * (nx + ny):], ">f4").reshape(ny, nx, 2).astype(float)
    return tuple(float(a) for a in RegularGridInterpolator((Y, X), v)([[y + 1, x + 1]])[0])


def measure(key: str, star: dict, neighbours: list[dict]) -> dict | None:
    """Flux of a star in one image, microjansky, with neighbours fitted at the same time."""
    from astropy.wcs import WCS
    url = BUCKET + key
    hd = {h.get("EXTNAME", "PRIMARY"): (d, h) for _, d, h in _headers(url)}
    hi = hd["IMAGE"][1]
    mjd = float(hi["MJD-AVG"])
    dt = (mjd - 57388.5) / 365.25  # years since 2016.0

    def now(s):
        dec = s["dec"] + s.get("pmdec", 0) * dt / 3.6e6
        return s["ra"] + s.get("pmra", 0) * dt / 3.6e6 / np.cos(np.radians(dec)), dec
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        w = WCS(hi)
        xy = w.all_world2pix([now(s) for s in [star, *neighbours]], 0)
    x, y = xy[0]
    cx, cy = int(round(x)), int(round(y))
    x0, x1, y0, y1 = cx - HALF, cx + HALF + 1, cy - HALF, cy + HALF + 1
    if x0 < 0 or y0 < 0 or x1 > N or y1 > N:
        return None
    img = _rows(url, hd["IMAGE"][0], y0, y1, x0, x1)
    var = _rows(url, hd["VARIANCE"][0], y0, y1, x0, x1)
    bad = (_flags(url, *hd["FLAGS"], y0, y1, x0, x1) & BAD) != 0
    ok = ~bad & np.isfinite(img) & np.isfinite(var) & (var > 0)
    e = _psf(url, *hd["EPSF"], x, y)
    yy, xx = np.mgrid[y0:y1, x0:x1]
    cols = [stamp_psf(e, xx - a, yy - b) for a, b in xy]
    keep = [0] + [i for i in range(1, len(cols)) if cols[i][ok].sum() > 0.02]
    share = float(cols[0][ok].sum() / max(cols[0].sum(), 1e-9))
    if share < 0.7 or ok.sum() < 40:
        return None
    A = np.column_stack([cols[i][ok] for i in keep] + [np.ones(ok.sum())])
    sg = np.sqrt(var[ok] + (0.02 * np.abs(cols[0][ok]) * max(img[ok].max() - np.median(img[ok]), 0)) ** 2)
    sol, *_ = np.linalg.lstsq(A / sg[:, None], img[ok] / sg, rcond=None)
    try:
        cov = np.linalg.inv((A / sg[:, None]).T @ (A / sg[:, None]))
    except np.linalg.LinAlgError:
        return None
    chi2 = float((((img[ok] - A @ sol) / sg) ** 2).sum() / max(ok.sum() - len(sol), 1))
    ujy = 1e12 * float(abs(np.linalg.det(w.pixel_scale_matrix))) * np.radians(1) ** 2  # per pixel, for 1 MJy/sr
    wl, bw = wavelength(url, *hd["WCS-WAVE"], x, y)
    return {"wavelength_um": round(wl, 4), "bandwidth_um": round(bw, 4), "flux_ujy": round(sol[0] * ujy, 1),
            "err_ujy": round(float(np.sqrt(cov[0, 0])) * ujy, 1), "chi2": round(chi2, 2), "psf_share": round(share, 2),
            "mjd": round(mjd, 5), "detector": int(hi["DETECTOR"]), "image": key.split("/")[-1]}


def binned(d: pd.DataFrame, per_octave: int = 28) -> pd.DataFrame:
    """Clipped weighted means in equal steps of log wavelength.  The error is the larger of formal and scatter."""
    k = np.floor(np.log2(d["wavelength_um"] / 0.7) * per_octave).astype(int)
    out = []
    for _, g in d.groupby(k):
        f, s = g["flux_ujy"].to_numpy(float), g["err_ujy"].to_numpy(float)
        med = np.median(f)
        mad = 1.4826 * np.median(np.abs(f - med))
        c = np.abs(f - med) <= 4 * np.maximum(mad, s) if len(f) > 2 else np.ones(len(f), bool)
        f, s, wl = f[c], s[c], g["wavelength_um"].to_numpy()[c]
        wt = 1 / s**2
        m = (f * wt).sum() / wt.sum()
        chi = np.sqrt(max(1.0, (wt * (f - m) ** 2).sum() / max(len(f) - 1, 1)))
        out.append({"wavelength_um": round(float(np.average(wl, weights=wt)), 4), "flux_ujy": round(float(m), 1),
                    "err_ujy": round(float(chi / np.sqrt(wt.sum())), 1), "n": len(f)})
    return pd.DataFrame(out)


def spectrum(star: dict, max_images: int | None = None, workers: int = 24) -> pd.DataFrame:
    g = gaia_around(star["ra"], star["dec"])
    me = g[g["source_id"] == int(star["source_id"])]
    if len(me):
        star = {**star, **me.iloc[0][["ra", "dec", "pmra", "pmdec"]].to_dict()}
        mag = float(me.iloc[0]["phot_g_mean_mag"])
    else:
        mag = 20.0
    sep = 3600 * np.hypot((g["ra"] - star["ra"]) * np.cos(np.radians(star["dec"])), g["dec"] - star["dec"])
    # closer than 3 arcsec cannot be separated; much fainter ones do not matter
    nb = g[(g["source_id"] != int(star["source_id"])) & (sep > 3) & (g["phot_g_mean_mag"] < mag + 4)]
    keys = images(star["ra"], star["dec"])
    if max_images and len(keys) > max_images:
        keys = [keys[i] for i in np.linspace(0, len(keys) - 1, max_images).astype(int)]

    def one(k):
        try:
            return measure(k, star, nb.to_dict("records"))
        except (RuntimeError, KeyError, ValueError) as e:
            return {"error": str(e)[:200]}
    with cf.ThreadPoolExecutor(workers) as ex:
        r = [x for x in ex.map(one, keys) if x]
    bad = [x["error"] for x in r if "error" in x]
    print(f"{star['source_id']}: {len(keys)} images, {len(r) - len(bad)} measured, {len(nb)} neighbours fitted, "
          f"{len(bad)} failed {bad[:1]}", flush=True)
    good = [x for x in r if "error" not in x]
    return pd.DataFrame(good).sort_values("wavelength_um") if good else pd.DataFrame()


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("stars")
    ap.add_argument("out")
    ap.add_argument("--max-images", type=int, help="use at most this many images per star, spread evenly")
    a = ap.parse_args(argv)
    out = pathlib.Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    for s in pd.read_csv(a.stars, dtype={"source_id": "int64"}).to_dict("records"):
        p = out / f"{s['source_id']}.csv"
        if p.exists():
            continue
        try:
            d = spectrum({k: s[k] for k in ("source_id", "ra", "dec")}, a.max_images)
        except RuntimeError as e:
            print(f"{s['source_id']}: {e}", flush=True)
            continue
        if len(d):
            d.to_csv(p, index=False)
            binned(d).to_csv(out / f"{s['source_id']}_binned.csv", index=False)


if __name__ == "__main__":
    main()
