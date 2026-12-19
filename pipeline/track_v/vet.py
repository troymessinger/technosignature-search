"""Vet Track V candidates: automatic contamination cuts, then image montages for a person to inspect.

  python -m pipeline.track_v.vet cuts     # writes automatic rejections to results/track_v/vetting.json
  python -m pipeline.track_v.vet images   # cutouts for every candidate still unvetted -> results/track_v/followup/

Automatic cuts (each reason is written into vetting.json so a person can check it):
  too_bright   R1 < 14.  Gaia DR3 is complete to G ~ 20.7 and saturates only at G < 3, so a point source this bright
               on POSS-I with no Gaia or PS1 counterpart is an extended galaxy, a nebula knot or a plate artefact.
  b1_is_21     B1 exactly 21.0 on an otherwise red source: in these units the value recurs far more than chance allows
               and marks unreliable blue photometry in USNO-B1.0; the entry is set aside for the image check, not rejected.
  stripe       >= 4 unmatched entries in one unit on a line of constant declination or RA (within 6") spread over
               > 0.1 deg: plate-edge, scan-line or satellite-trail artefacts.
  galaxy       inside 1.5 x the D25 ellipse of a HyperLEDA galaxy (VizieR VII/237): galaxy halos, HII regions and
               arms that photographic catalogues split into "stars".

Images per candidate (2' x 2', north up): DSS1 red and blue (POSS-I, 1950s), DSS2 red (POSS-II, ~1990),
Pan-STARRS1 gri (2010-2014) and Legacy Surveys DR10 (2014-2019), from STScI and NOIRLab.
"""
from __future__ import annotations

import argparse
import datetime as dt
import io
import json
import math
import pathlib
import time

import numpy as np
import pandas as pd
import requests

from pipeline.track_v import fetch, units

ROOT = pathlib.Path(__file__).resolve().parents[2]
V = ROOT / "results" / "track_v"
VET = V / "vetting.json"
FOLLOW = V / "followup"
UA = {"User-Agent": "technosignature-search/track-v-vet"}
STRIPE_TOL = 6.0 / 3600


def load_vetting() -> dict:
    return json.loads(VET.read_text()) if VET.exists() else {}


def save_vetting(v: dict):
    VET.write_text(json.dumps(dict(sorted(v.items())), indent=1, ensure_ascii=False) + "\n")


def unit_sources() -> dict[str, list[dict]]:
    return {json.loads(p.read_text())["unit_id"]: json.loads(p.read_text())["sources"]
            for p in sorted((V / "units").glob("V-*.json"))}


def stripes(sources: list[dict]) -> set[str]:
    """ids of unmatched entries lying on lines of constant dec or constant RA (>= 4 entries over > 0.1 deg)."""
    out = set()
    if len(sources) < 4:
        return out
    df = pd.DataFrame(sources)
    for coord, other in (("dec", "ra"), ("ra", "dec")):
        vals = df[coord].to_numpy()
        if coord == "ra":
            vals = vals * np.cos(np.radians(df["dec"].to_numpy()))
        order = np.argsort(vals)
        v, ids = vals[order], df["usno_id"].to_numpy()[order]
        oth = df[other].to_numpy()[order]
        i = 0
        while i < len(v):
            j = i
            while j + 1 < len(v) and v[j + 1] - v[i] <= STRIPE_TOL:
                j += 1
            if j - i + 1 >= 4 and np.ptp(oth[i:j + 1]) > 0.1:
                out.update(ids[i:j + 1])
            i = j + 1
    return out


def in_galaxy(ra, dec, gal: pd.DataFrame, scale: float = 1.5) -> str | None:
    """PGC name of a galaxy whose scaled D25 ellipse contains (ra, dec)."""
    for g in gal.itertuples():
        a = scale * 0.5 * 0.1 * 10 ** g.logD25 / 60.0  # semi-major axis, deg (logD25 in 0.1 arcmin)
        b = a / 10 ** (g.logR25 if np.isfinite(g.logR25) else 0.0)
        dx = (ra - g.ra) * math.cos(math.radians(dec))
        dy = dec - g.dec
        if dx * dx + dy * dy > a * a:
            continue
        pa = math.radians(g.PA if np.isfinite(g.PA) else 0.0)  # east of north
        u = dx * math.sin(pa) + dy * math.cos(pa)
        w = dx * math.cos(pa) - dy * math.sin(pa)
        if (u / a) ** 2 + (w / max(b, 1e-6)) ** 2 <= 1:
            return f"PGC {g.PGC}"
    return None


def galaxies(uid: str) -> pd.DataFrame:
    raw, _ = fetch.vizier_box("VII/237/pgc", units.unit(uid), 0.3, ["PGC", "RAJ2000", "DEJ2000", "logD25", "logR25", "PA"])
    print(f"  VII/237 rows {len(raw)} columns {list(raw.columns)[:10]}", flush=True)
    if not len(raw):
        return pd.DataFrame(columns=["PGC", "ra", "dec", "logD25", "logR25", "PA"])
    df = raw.rename(columns={"RAJ2000": "ra", "DEJ2000": "dec"})
    if df["ra"].astype(str).str.contains(" ").any():  # VII/237 stores sexagesimal positions
        from astropy.coordinates import SkyCoord
        import astropy.units as au
        c = SkyCoord(df["ra"].to_numpy(), df["dec"].to_numpy(), unit=(au.hourangle, au.deg))
        df["ra"], df["dec"] = c.ra.deg, c.dec.deg
    for c in ("ra", "dec", "logD25", "logR25", "PA"):
        df[c] = pd.to_numeric(df[c].replace("", np.nan), errors="coerce")
    return df[np.isfinite(df.logD25)].reset_index(drop=True)


def cuts():
    vet = load_vetting()
    today = dt.date.today().isoformat()
    n = {}
    for uid, srcs in unit_sources().items():
        cands = [s for s in srcs if s["tier"] == "candidate"]
        if not cands:
            continue
        on_line = stripes(srcs)
        gal = galaxies(uid)
        print(f"{uid}: {len(gal)} HyperLEDA galaxies with D25 (first at {gal.ra.iloc[0] if len(gal) else None})", flush=True)
        for s in cands:
            if not vet.get(s["usno_id"], {}).get("checked_by", "auto").startswith("auto"):
                continue  # keep verdicts from an image check
            reasons, status = [], "rejected"
            if s["R1"] is not None and s["R1"] < 14:
                reasons.append(f"too_bright: R1 = {s['R1']} would be far inside Gaia's range; no Gaia or PS1 source "
                               f"within 6\"/5\"")
            if s["usno_id"] in on_line:
                reasons.append("stripe: one of >= 4 unmatched USNO-B entries on a line of constant RA or Dec in this unit")
            g = in_galaxy(s["ra"], s["dec"], gal)
            if g:
                reasons.append(f"galaxy: inside 1.5 x D25 ellipse of {g} (HyperLEDA)")
            if not reasons:
                status = "unvetted"
                if s["B1"] == 21.0:
                    reasons.append("b1_is_21: B1 = 21.0 exactly (suspect USNO-B photometry); needs image check")
            for r in reasons:
                n[r.split(":")[0]] = n.get(r.split(":")[0], 0) + 1
            vet[s["usno_id"]] = {"status": status, "reason": "; ".join(reasons) or "passed automatic cuts; needs image check",
                                 "checked_by": "auto (pipeline.track_v.vet cuts)", "date": today, "unit_id": uid,
                                 "ra": s["ra"], "dec": s["dec"], "R1": s["R1"], "B1": s["B1"]}
    save_vetting(vet)
    st = pd.Series([v["status"] for v in vet.values()]).value_counts().to_dict()
    print(json.dumps({"reasons": n, "status": st}))


def _get(url, params=None, tries=2):
    for k in range(tries):
        try:
            r = requests.get(url, params=params, timeout=40, headers=UA)
            r.raise_for_status()
            return r
        except Exception:  # noqa: BLE001
            if k == tries - 1:
                raise
            time.sleep(5 * (k + 1))


def cutouts(ra: float, dec: float, size_arcmin: float = 2.0) -> dict:
    """name -> PIL image (or None)."""
    from PIL import Image
    out = {}
    for name, survey in (("DSS1 red 1950s", "poss1_red"), ("DSS1 blue 1950s", "poss1_blue"), ("DSS2 red ~1990", "poss2ukstu_red")):
        try:
            r = _get("https://archive.stsci.edu/cgi-bin/dss_search",
                     {"v": survey, "r": f"{ra:.6f}", "d": f"{dec:.6f}", "e": "J2000", "h": size_arcmin, "w": size_arcmin, "f": "gif"})
            out[name] = Image.open(io.BytesIO(r.content)).convert("L")
        except Exception:  # noqa: BLE001
            out[name] = None
    try:
        t = _get("https://ps1images.stsci.edu/cgi-bin/ps1filenames.py", {"ra": ra, "dec": dec, "filters": "gri"}).text
        rows = [ln.split() for ln in t.splitlines()[1:] if ln.strip()]
        fn = {r[4]: r[7] for r in rows if len(r) >= 8}
        px = int(size_arcmin * 60 / 0.25)
        r = _get("https://ps1images.stsci.edu/cgi-bin/fitscut.cgi",
                 {"ra": ra, "dec": dec, "size": px, "format": "jpg", "red": fn["i"], "green": fn["r"], "blue": fn["g"]})
        out["PS1 gri 2012"] = Image.open(io.BytesIO(r.content)).convert("RGB")
    except Exception:  # noqa: BLE001
        out["PS1 gri 2012"] = None
    try:
        r = _get("https://www.legacysurvey.org/viewer/cutout.jpg",
                 {"ra": ra, "dec": dec, "layer": "ls-dr10", "pixscale": 0.5, "size": int(size_arcmin * 120)})
        out["Legacy DR10"] = Image.open(io.BytesIO(r.content)).convert("RGB")
    except Exception:  # noqa: BLE001
        out["Legacy DR10"] = None
    return out


def _row(label: str, ims: dict, cell: int = 170):
    from PIL import Image, ImageDraw
    names = list(ims)
    row = Image.new("RGB", (cell * len(names), cell + 28), "white")
    d = ImageDraw.Draw(row)
    d.text((4, 2), label, fill="black")
    for k, nm in enumerate(names):
        x0 = k * cell
        im = ims[nm]
        if im is not None:
            row.paste(im.convert("RGB").resize((cell, cell)), (x0, 28))
        else:
            d.text((x0 + 40, 90), "no image", fill="red")
        c = cell // 2
        for a, b in (((x0 + c - 16, 28 + c), (x0 + c - 6, 28 + c)), ((x0 + c + 6, 28 + c), (x0 + c + 16, 28 + c)),
                     ((x0 + c, 28 + c - 16), (x0 + c, 28 + c - 6)), ((x0 + c, 28 + c + 6), (x0 + c, 28 + c + 16))):
            d.line([a, b], fill=(255, 40, 40), width=2)
        d.text((x0 + 4, 16), nm, fill=(0, 0, 160))
    return row


def images(per_sheet: int = 6, budget_s: float = 6000):
    """One row image per candidate in followup/rows/ (kept between runs, so a re-run resumes), then contact sheets."""
    from concurrent.futures import ThreadPoolExecutor
    from PIL import Image
    vet = load_vetting()
    todo = sorted((k for k, v in vet.items() if v["status"] == "unvetted"), key=lambda k: (vet[k]["R1"] or 99, k))
    rows_dir = FOLLOW / "rows"
    rows_dir.mkdir(parents=True, exist_ok=True)
    t0 = time.time()

    def one(k):
        if (rows_dir / f"{k}.jpg").exists() or time.time() - t0 > budget_s:
            return
        v = vet[k]
        ims = cutouts(v["ra"], v["dec"])
        lab = f"USNO-B1.0 {k}  RA {v['ra']:.5f} Dec {v['dec']:+.5f}  B1={v['B1']} R1={v['R1']}  {v['unit_id']}"
        _row(lab, ims).save(rows_dir / f"{k}.jpg", quality=80)
        (rows_dir / f"{k}.json").write_text(json.dumps({"missing": [n for n, im in ims.items() if im is None]}))
        print(f"row {k}", flush=True)

    with ThreadPoolExecutor(6) as ex:
        list(ex.map(one, todo))
    # sheets show every candidate with an image row (checked or not), in a fixed order, so sheet numbers stay put
    done = sorted((k for k in vet if (rows_dir / f"{k}.jpg").exists()), key=lambda k: (vet[k]["R1"] or 99, k))
    index = []
    for s0 in range(0, len(done), per_sheet):
        rows = [Image.open(rows_dir / f"{k}.jpg") for k in done[s0:s0 + per_sheet]]
        sheet = Image.new("RGB", (max(r.width for r in rows), sum(r.height for r in rows)), "white")
        y = 0
        for k, r in zip(done[s0:s0 + per_sheet], rows):
            sheet.paste(r, (0, y))
            y += r.height
            index.append({"n": len(index), "usno_id": k, "sheet": s0 // per_sheet,
                          **json.loads((rows_dir / f"{k}.json").read_text())})
        sheet.save(FOLLOW / f"sheet_{s0 // per_sheet:03d}.jpg", quality=80)
    (FOLLOW / "index.json").write_text(json.dumps(index, indent=1) + "\n")
    left = [k for k in todo if not (rows_dir / f"{k}.jpg").exists()]
    print(f"{len(done)} candidates have images; {len(left)} unvetted ones left for a re-run")


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("step", choices=["cuts", "images"])
    a = ap.parse_args(argv)
    cuts() if a.step == "cuts" else images()


if __name__ == "__main__":
    main()
