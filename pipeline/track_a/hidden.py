"""Look for a galaxy or second star hidden in a candidate's glare, on the Pan-STARRS1 stack images.

Catalogues list nothing within about 2" of a bright star.  This subtracts the star, using other stars in the same image as
the model of its shape, and shows what is left.  Data: the public copy of Pan-STARRS1 on AWS (bucket stpubdata).

The score is the peak significance of the residual 0.8" to 3.5" from the star, and the area above 4 sigma.  A score alone is
not a verdict: imperfect subtraction of a bright star also leaves a ring.  Look at the picture, and run ordinary stars too.
On 120 control stars fainter than G = 14.5, one or two showed a real source that close.

  python -m pipeline.track_a.hidden stars.csv outdir/     # stars.csv: source_id, ra, dec.  Writes hidden.csv and hidden.png

Needs photutils and pillow on top of requirements.txt.
"""
from __future__ import annotations

import argparse
import concurrent.futures as cf
import multiprocessing
import pathlib
import warnings

import numpy as np
import pandas as pd

ROOT = "https://stpubdata.s3.us-east-1.amazonaws.com/panstarrs/ps1/public/"
CATALOGUE = ROOT + "hats/stack_object/stack_object/"
BANDS = "grizy"
PIX = 0.25  # arcsec
HALF, R = 500, 36  # half width of the image read and of the star cutout, pixels


def sky_cells(ra: float, dec: float, partitions: set) -> list[tuple[int, int]]:
    """Projection and sky cells that cover a position, nearest catalogue source first."""
    import astropy.units as u
    import fsspec
    import pyarrow.parquet as pq
    from astropy_healpix import HEALPix
    pix = int(HEALPix(2**29, order="nested").lonlat_to_healpix(ra * u.deg, dec * u.deg))
    for order in range(13):
        n = pix >> (2 * (29 - order))
        if (order, n) in partitions:
            break
    else:
        return []
    with fsspec.open(f"{CATALOGUE}dataset/Norder={order}/Dir={n // 10000 * 10000}/Npix={n}.parquet", block_size=2**20).open() as f:
        t = pq.ParquetFile(f).read(columns=["projectionID", "skyCellID", "raMean", "decMean"]).to_pandas()
    t["sep"] = np.hypot((t["raMean"] - ra) * np.cos(np.radians(dec)), t["decMean"] - dec) * 3600
    t = t[t["sep"] < 15].sort_values("sep")
    return [tuple(map(int, x)) for x in t[["projectionID", "skyCellID"]].drop_duplicates().to_numpy()]


def image(ra: float, dec: float, band: str, cells: list) -> tuple[np.ndarray, float, float] | None:
    """Linear-flux image centred on the star, and the star's position in it."""
    from astropy.io import fits
    from astropy.wcs import WCS
    for p, c in cells:
        url = f"{ROOT}rings.v3.skycell/{p:04d}/{c:03d}/rings.v3.skycell.{p:04d}.{c:03d}.stk.{band}.unconv.fits"
        for _ in range(3):
            try:
                with fits.open(url, use_fsspec=True, fsspec_kwargs={"block_size": 300000, "cache_type": "bytes"}) as h:
                    hd = h[1]
                    x, y = map(float, WCS(hd.header).all_world2pix(ra, dec, 0))
                    xi, yi, (ny, nx) = round(x), round(y), hd.shape
                    if not (40 < xi < nx - 40 and 40 < yi < ny - 40):
                        break
                    y0, y1, x0, x1 = max(0, yi - HALF), min(ny, yi + HALF + 1), max(0, xi - HALF), min(nx, xi + HALF + 1)
                    im = np.full((2 * HALF + 1, 2 * HALF + 1), np.nan)
                    im[y0 - yi + HALF:y1 - yi + HALF, x0 - xi + HALF:x1 - xi + HALF] = hd.section[y0:y1, x0:x1]
                    if hd.header.get("BOFFSET") is not None:  # stacks are stored on an asinh scale
                        im = hd.header["BOFFSET"] + 2 * hd.header["BSOFTEN"] * np.sinh(im / 1.0857362)
                    return im, HALF + x - xi, HALF + y - yi
            except OSError:
                continue
    return None


def centre(im: np.ndarray, x: float, y: float, r: int = 8, width: float = 2.4) -> tuple[float, float, float]:
    """Gaussian-weighted centre and second moment."""
    xi, yi = round(x), round(y)
    yy, xx = np.mgrid[yi - r - 4:yi + r + 5, xi - r - 4:xi + r + 5]
    cut = np.nan_to_num(im[yi - r - 4:yi + r + 5, xi - r - 4:xi + r + 5])
    for _ in range(25):
        w = cut * np.exp(-((xx - x) ** 2 + (yy - y) ** 2) / 2 / width**2)
        x, y = (w * xx).sum() / w.sum(), (w * yy).sum() / w.sum()
    return x, y, (w * ((xx - x) ** 2 + (yy - y) ** 2)).sum() / w.sum()


def subtract(cut: np.ndarray, psf: np.ndarray, sky: float) -> tuple[np.ndarray, float]:
    """Remove the star: its shape, a small shift and a small change of width are fitted together."""
    from scipy.ndimage import gaussian_laplace
    yy, xx = np.mgrid[-R:R + 1, -R:R + 1]
    use = np.hypot(xx, yy) < 16
    basis = [psf, np.gradient(psf, axis=0), np.gradient(psf, axis=1), gaussian_laplace(psf, 1.0)]
    w = 1 / np.sqrt(sky**2 + (0.03 * np.maximum(cut[use], 0)) ** 2)
    a = np.linalg.lstsq(np.array([b[use] for b in basis]).T * w[:, None], cut[use] * w, rcond=None)[0]
    return cut - sum(k * b for k, b in zip(a, basis)), float(a[0])


def residual(im: np.ndarray, x: float, y: float) -> dict | None:
    """Star-subtracted cutout, its noise map and the star's flux; None if the star is saturated or too few models exist."""
    from astropy.stats import sigma_clipped_stats
    from photutils.detection import DAOStarFinder
    from scipy.ndimage import shift
    yy, xx = np.mgrid[-R:R + 1, -R:R + 1]
    rad = np.hypot(xx, yy)
    _, bg, sky = sigma_clipped_stats(im[np.isfinite(im)][::7])
    im = im - bg

    def cutout(cx, cy):
        ix, iy = int(cx), int(cy)
        c = im[iy - R - 2:iy + R + 3, ix - R - 2:ix + R + 3]
        return shift(np.nan_to_num(c), (iy - cy, ix - cx), order=3)[2:-2, 2:-2] if c.shape == (2 * R + 5,) * 2 else None

    xi, yi = round(x), round(y)
    core = im[yi - 4:yi + 5, xi - 4:xi + 5]
    if not np.isfinite(core).all():
        return None
    cx, cy, _ = centre(im, x, y)
    if not np.hypot(cx - x, cy - y) < 4:
        return None
    found = DAOStarFinder(threshold=max(80 * sky, 0.004 * core.max()), fwhm=4.5)(np.nan_to_num(im))
    if found is None:
        return None
    col = "x_centroid" if "x_centroid" in found.colnames else "xcentroid"
    xs, ys = np.array(found[col]), np.array(found[col.replace("x", "y", 1)])
    peak = np.array([im[round(b), round(a)] for a, b in zip(xs, ys)])
    models = []
    for i in np.argsort(-peak):
        a, b = xs[i], ys[i]
        if min(a, b) < R + 4 or max(a, b) > 2 * HALF - 4 - R or np.hypot(a - x, b - y) < 45:
            continue
        if ((np.hypot(xs - a, ys - b) < R) & (peak > 0.03 * peak[i])).sum() > 1:
            continue
        if not np.isfinite(im[int(b) - R:int(b) + R + 1, int(a) - R:int(a) + R + 1]).all():
            continue
        mx, my, size = centre(im, a, b)
        if not np.hypot(mx - a, my - b) < 1.5:
            continue
        c = cutout(mx, my)
        models.append((c / c[rad < 8].sum(), size))
        if len(models) == 30:
            break
    if len(models) < 4:
        return None
    size = np.array([m[1] for m in models])
    ok = np.abs(size - np.median(size)) < 3 * (1.4826 * np.median(np.abs(size - np.median(size))) + 0.02 * np.median(size))
    stars = [m[0] for m, good in zip(models, ok) if good]
    psf = np.median(stars, axis=0)
    res, flux = subtract(cutout(cx, cy), psf, sky)
    scatter = np.median([np.square(subtract(s * flux, psf, sky)[0]) for s in stars], axis=0)
    return {"res": res, "flux": flux, "sky": sky, "noise": np.sqrt(2.2 * scatter + sky**2)}


def one(row, partitions: set) -> tuple[dict, dict]:
    from scipy.ndimage import gaussian_filter
    warnings.filterwarnings("ignore")
    cells, got = sky_cells(row["ra"], row["dec"], partitions), {}
    with cf.ThreadPoolExecutor(5) as ex:
        images = list(ex.map(lambda band: image(row["ra"], row["dec"], band, cells), BANDS))
    for band, im in zip(BANDS, images):
        r = residual(*im) if im else None
        if r:
            got[band] = r
    out = {"source_id": row["source_id"], "bands": "".join(got)}
    if got:
        yy, xx = np.mgrid[-R:R + 1, -R:R + 1]
        rad = np.hypot(xx, yy)
        num = sum(gaussian_filter(r["res"] * r["flux"] / r["noise"] ** 2, 1.6) for r in got.values())
        den = np.sqrt(sum(gaussian_filter((r["flux"] / r["noise"]) ** 2, 1.6) for r in got.values()))
        sn = np.where((rad >= 3.2) & (rad < 14), 3 * num / den, -np.inf)
        j, i = np.unravel_index(sn.argmax(), sn.shape)
        out |= {"peak_sn": round(float(sn[j, i]), 1), "east": round((R - i) * PIX, 2), "north": round((j - R) * PIX, 2),
                "pixels_above_4": int((sn > 4).sum())}
    return out, got


def picture(done: list, path: pathlib.Path):
    from PIL import Image, ImageDraw
    sheet = Image.new("L", (5 * 152, max(1, len(done)) * 168), 255)
    draw = ImageDraw.Draw(sheet)
    for n, (out, got) in enumerate(done):
        draw.text((0, n * 168), f"{out['source_id']}  {BANDS}, star removed, 18 arcsec wide, north up, east left", fill=0)
        for k, band in enumerate(BANDS):
            if band in got:
                v = np.clip(0.4 + got[band]["res"][::-1] / (20 * got[band]["sky"]), 0, 1)
                sheet.paste(Image.fromarray((255 * v).astype("uint8")).resize((150, 150), 0), (k * 152, n * 168 + 14))
    sheet.save(path)


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("stars")
    ap.add_argument("outdir")
    a = ap.parse_args(argv)
    outdir = pathlib.Path(a.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    part = pd.read_csv(CATALOGUE + "partition_info.csv")
    partitions = set(map(tuple, part[["Norder", "Npix"]].to_numpy()))
    stars = pd.read_csv(a.stars)
    with cf.ProcessPoolExecutor(4, mp_context=multiprocessing.get_context("spawn")) as ex:
        done = list(ex.map(one, stars.to_dict("records"), [partitions] * len(stars)))
    table = pd.DataFrame([d[0] for d in done])
    table.to_csv(outdir / "hidden.csv", index=False)
    picture(done, outdir / "hidden.png")
    print(table.to_string())


if __name__ == "__main__":
    main()
