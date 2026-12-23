"""Track G end to end: fetch SDSS slices, derive, compare with twins, write results/track_g/.

  python -m pipeline.track_g.run                    # all 72 RA slices
  python -m pipeline.track_g.run --slices 36-37     # a quick test
"""
from __future__ import annotations

import argparse
import concurrent.futures as cf
import datetime as dt
import json
import pathlib
import time

import numpy as np
import pandas as pd

from pipeline.track_g import VERSION, analysis, fetch

ROOT = pathlib.Path(__file__).resolve().parents[2]
OUT = ROOT / "results" / "track_g"
CACHE = ROOT / "work" / "track_g"


def parse_slices(s: str) -> list[int]:
    out: list[int] = []
    for part in s.split(","):
        a, _, b = part.partition("-")
        out += list(range(int(a), int(b or a) + 1))
    return out


def get_slice(i: int) -> tuple[int, pd.DataFrame | None, str | None, float]:
    path = CACHE / f"slice_{i:02d}.csv.gz"
    t = time.time()
    if path.exists():
        return i, pd.read_csv(path, dtype={"cc_flags": str, "specObjID": str, "objID": str}), None, 0.0
    try:
        df = fetch.fetch_slice(i)
        df.to_csv(path, index=False)
        return i, df, None, time.time() - t
    except Exception as e:  # one slice failing must not hide the rest
        return i, None, str(e)[-400:], time.time() - t


def histogram(d: pd.DataFrame) -> list[dict]:
    edges = [0, 0.001, 0.003, 0.01, 0.03, 0.1, 0.25, 0.5, 0.75, 0.85, 1.0001]
    lim = d.loc[d.wise_cntr.notna(), "fmax_any"]
    counts, _ = np.histogram(lim, bins=edges)
    return [{"fmax_from": a, "fmax_to": min(b, 1.0), "galaxies": int(c)} for a, b, c in zip(edges[:-1], edges[1:], counts)]


def markdown(s: dict) -> str:
    q = s["summary"]
    lines = [
        "# Track G: galaxy-scale waste heat (SDSS DR17 + MPA-JHU + WISE)", "",
        "Archival search, not a detection. See docs/track_g.md and docs/cautions.md.", "",
        f"- Galaxies (0.01 < z < 0.15, SDSS spectra with MPA-JHU) matched to AllWISE: {q['all_matched']['with_wise']:,}; "
        f"with clean WISE and sane SDSS photometry (the sample below): **{q['galaxies']:,}**",
        f"- Conservative limit (all W3/W4 light treated as waste heat, worst case over 150-600 K): median galaxy "
        f"f_max = {q['fmax_any_quantiles'].get(0.5, 'n/a')}; galaxies with f_max < 1%: {q['count_fmax_any_below']['0.01']:,}, "
        f"< 10%: {q['count_fmax_any_below']['0.1']:,}",
        f"- Galaxies whose W3/W4 could hold more than 50% / 75% / 85% of their power at 300 K: "
        f"{q['count_fmax_300K_above']['0.5']:,} / {q['count_fmax_300K_above']['0.75']:,} / {q['count_fmax_300K_above']['0.85']:,}",
        f"- Clean, non-AGN galaxies with W3 excess > 3 sigma over their twins: {q['flag_ir']:,}; "
        f"of these also > 2 sigma too faint in the optical for their velocity dispersion and size: {q['flag_both']:,}; "
        f"with infrared excess power within 3x of the missing starlight: {q['balance_ok']:,}",
        "", f"Failed slices: {s['failed_slices'] or 'none'}", "",
        "Top candidates are in candidates.csv (unvetted; most are expected to be dusty starbursts, hidden AGN or "
        "blends in the 12 arcsec W4 beam).",
    ]
    return "\n".join(lines) + "\n"


def save_table(df: pd.DataFrame, path) -> None:
    """Write a CSV with 5 significant figures, but positions to 1e-6 deg: "%.5g" moves a source by up to 18 arcsec."""
    df.assign(**{c: df[c].map("{:.6f}".format) for c in ("ra", "dec") if c in df}).to_csv(
        path, index=False, float_format="%.5g")


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--slices", default="0-71")
    ap.add_argument("--workers", type=int, default=3)
    ap.add_argument("--out", default=str(OUT))
    a = ap.parse_args(argv)
    CACHE.mkdir(parents=True, exist_ok=True)
    out = pathlib.Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    frames, failed, timing = [], {}, {}
    with cf.ThreadPoolExecutor(a.workers) as ex:
        for i, df, err, secs in ex.map(get_slice, parse_slices(a.slices)):
            timing[i] = round(secs)
            if err:
                failed[i] = err
                print(f"slice {i}: FAILED {err[:200]}")
            else:
                print(f"slice {i}: {len(df)} galaxies ({secs:.0f} s)", flush=True)
                if len(df):
                    frames.append(df)
    d = pd.concat(frames, ignore_index=True).drop_duplicates("specObjID")
    # One spectrum per photometric object (SDSS re-observed some galaxies).
    d = d.sort_values("w3snr", ascending=False, na_position="last").drop_duplicates("objID").reset_index(drop=True)
    d = analysis.select(analysis.excesses(analysis.derive(d)))
    cand = analysis.candidates(d)
    s = {"track": "G", "version": VERSION, "date": dt.date.today().isoformat(),
         "sources": {"sdss": fetch.SKYSERVER, "z_range": [fetch.Z_MIN, fetch.Z_MAX], "slice_deg": fetch.SLICE_DEG},
         "summary": analysis.summary(d), "fmax_histogram": histogram(d),
         "failed_slices": {str(k): v for k, v in failed.items()}, "slice_seconds": timing,
         "bol_per_nuLnu_r": analysis.BOL_PER_NU_LNU_R, "twins_k": analysis.K}
    (out / "summary.json").write_text(json.dumps(s, indent=1) + "\n")
    save_table(cand, out / "candidates.csv")
    save_table(analysis.high_fmax(d), out / "high_fmax.csv")
    (out / "SUMMARY.md").write_text(markdown(s))
    save_table(d, CACHE / "all_galaxies.csv.gz")
    print(json.dumps(s["summary"], indent=1))
    print(cand.head(40).to_string())
    return d


if __name__ == "__main__":
    main()
