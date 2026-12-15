"""Run every Track L test and write results/track_l/{summary.json, candidates.csv, SUMMARY.md}.

  python -m pipeline.track_l.run            # downloads into data/track_l (GitHub Actions)
  python -m pipeline.track_l.run --only binaries,clusters   # subset of tests

A failing archive is recorded in summary.json and the other tests still run.
"""
from __future__ import annotations

import argparse
import csv
import datetime as dt
import json
import pathlib
import traceback

import pandas as pd

from pipeline import __version__
from pipeline.run_unit import _git_commit
from pipeline.track_l import VERSION, analysis as A, fetch as F

ROOT = pathlib.Path(__file__).resolve().parents[2]
OUT = ROOT / "results" / "track_l"
SURVEYS = {"galah": F.galah, "apogee": F.apogee, "gspspec": F.gspspec}
TOP = 40


def _load(name, fn, prov, errors):
    try:
        df, meta = fn()
        prov[name] = meta | {"rows_used": int(len(df))}
        return df
    except Exception as e:  # noqa: BLE001 - one archive down must not stop the rest
        errors[name] = f"{type(e).__name__}: {str(e)[:500]}"
        traceback.print_exc()
        return None


def _key(r):
    return tuple(sorted((r["id1"], r["id2"])))


def annotate_pairs(rows, deltas):
    """Add the same pair's [Fe/H] difference from the other surveys (sign follows id1 - id2 of the row)."""
    for r in rows:
        if r["test"] != "binary_feh":
            continue
        other = {}
        for s, dd in deltas.items():
            if s == r["survey"] or _key(r) not in dd:
                continue
            d, first = dd[_key(r)]
            other[s] = round(d if first == r["id1"] else -d, 3)
        r["other_surveys_delta"] = other


def spectro_logg(rows, abund):
    """Attach a spectroscopic logg to inverted-evolution stars when any survey has one: a subgiant must have
    logg ~ 3.5-4.1; a pre-main-sequence star in a young pair would show up as a dwarf-like logg plus lithium."""
    look = {}
    for s in ("galah", "apogee", "gspspec"):
        df = abund.get(s)
        if df is None:
            continue
        for sid, lg, li in zip(df["source_id"], df["logg"], df["ali"]):
            look.setdefault(sid, {}).setdefault(s, {"logg": A._f(lg, 2), "ali": A._f(li, 2)})
    for r in rows:
        if r["test"] == "inverted_evolution":
            r["evolved_spec"] = look.get(r["evolved_id"], {})
            r["ms_spec"] = look.get(r["ms_id"], {})


ID_FIELDS = ("source_id", "id1", "id2", "evolved_id", "ms_id")


def attach_gaia(rows, errors):
    """Add Gaia DR3 RUWE, RV, non_single_star, variability and GSP-Phot logg to every flagged star."""
    ids = {r[f] for r in rows for f in ID_FIELDS if f in r}
    if not ids:
        return
    try:
        info = F.gaia_info(ids).set_index("source_id")
    except Exception as e:  # noqa: BLE001
        errors["gaia_info"] = f"{type(e).__name__}: {str(e)[:300]}"
        return
    for r in rows:
        for f in ID_FIELDS:
            if f in r and r[f] in info.index:
                g = info.loc[r[f]]
                r[f"gaia_{f}"] = {c: (A._f(g[c], 3) if c != "phot_variable_flag" else str(g[c]))
                                  for c in info.columns}


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--only", default="binaries,clusters,inverted")
    a = ap.parse_args(argv)
    only = set(a.only.split(","))
    prov, errors, stats, rows = {}, {}, {}, []
    pairs = _load("binaries", F.binaries, prov, errors)
    shift = _load("shifted", F.shifted, prov, errors) if "binaries" in only else None
    mem = _load("members", F.members, prov, errors) if "clusters" in only else None
    abund = {}
    if only & {"binaries", "clusters", "inverted"}:
        for s, fn in SURVEYS.items():
            abund[s] = _load(s, fn, prov, errors)
    deltas = {}
    for s, ab in abund.items():
        if ab is None:
            continue
        if "binaries" in only and pairs is not None:
            pp = A.join_pairs(pairs, ab)
            st, rw = A.pair_feh(pp, s)
            stats[f"binary_feh_{s}"] = st
            rows += rw
            deltas[s] = {tuple(sorted((i1, i2))): (d, i1) for i1, i2, d in
                         zip(pp["id1"], pp["id2"], pp["feh_1"] - pp["feh_2"]) if pd.notna(d)}
            if shift is not None:  # control: unrelated stars, same selection
                st, _ = A.pair_feh(A.join_pairs(shift, ab), s)
                stats[f"control_shifted_feh_{s}"] = {k: st.get(k) for k in ("n_pairs", "n_twins",
                                                                              "robust_sigma_dfeh_twins",
                                                                              "abs_dfeh_twins", "n_flagged")}
            if ab["ali"].notna().any():
                st, rw = A.pair_li(pp, s)
                stats[f"binary_li_{s}"] = st
                rows += rw
        if "clusters" in only and mem is not None:
            st, rw = A.cluster_feh(mem, ab, s)
            stats[f"cluster_feh_{s}"] = st
            rows += rw
            if ab["ali"].notna().any():
                st, rw = A.cluster_li(mem, ab, s)
                stats[f"cluster_li_{s}"] = st
                rows += rw
    annotate_pairs(rows, deltas)
    if "inverted" in only and pairs is not None:
        st, rw = A.inverted_pairs(pairs)
        stats["inverted_evolution"] = st
        spectro_logg(rw, abund)
        rows += rw
    attach_gaia(rows, errors)
    vet_path = OUT / "vetting.json"
    vetting = json.loads(vet_path.read_text()) if vet_path.exists() else {}
    for r in rows:
        key = r.get("source_id") or (f"{r['id1']}+{r['id2']}" if "id1" in r else f"{r['evolved_id']}+{r['ms_id']}")
        r["key"] = key
        v = vetting.get(key, {"status": "unvetted"})
        r["vetting_status"], r["vetting_reason"] = v["status"], v.get("reason", "")
        r["mimics"] = A.mimics(r)
        r["tier"] = "explained" if r["mimics"] else "candidate"
    rows.sort(key=lambda r: (r["test"], r["tier"] != "candidate", -abs(r.get("z") or r.get("delta") or 0)))
    by_test = {}
    for r in rows:
        by_test.setdefault(f"{r['test']}_{r['survey']}", []).append(r)
    summary = {"track": "L", "track_version": VERSION, "stats": stats, "errors": errors,
               "thresholds": {k: getattr(A, k) for k in dir(A) if k.isupper()},
               "top_candidates": {k: v[:TOP] for k, v in by_test.items()},
               "provenance": {"pipeline_version": __version__, "git_commit": _git_commit(), "archives": prov,
                              "run_utc": dt.datetime.now(dt.timezone.utc).isoformat(timespec="seconds")}}
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "summary.json").write_text(json.dumps(summary, indent=1, default=str) + "\n")
    cols = sorted({k for r in rows for k in r})
    with open(OUT / "candidates.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols)
        w.writeheader()
        for r in rows:
            w.writerow({k: json.dumps(v) if isinstance(v, (dict, list)) else v for k, v in r.items()})
    write_md(summary, by_test)
    print(json.dumps({"stats": stats, "errors": errors}, indent=1, default=str)[:20000])


def write_md(summary, by_test):
    L = ["# Track L: star lifting (chemistry and evolution that do not match a star's siblings)", "",
         "Archival candidates only: nothing here is a detection (docs/cautions.md, docs/track_l.md).", "",
         f"Run {summary['provenance']['run_utc']}, commit {summary['provenance']['git_commit'][:10]}.", "",
         "| test | stars or pairs tested | flagged |", "|---|---|---|"]
    for k, st in summary["stats"].items():
        n = st.get("n_twins", st.get("n_stars", st.get("n_stars_tested", st.get("n_subgiant_plus_ms", st.get("n_pairs")))))
        L.append(f"| {k} | {n} | {st.get('n_flagged')} |")
    L += ["", f"Rows with a visible natural explanation are marked `explained` ({A.MIMIC_RULES})."]
    if summary["errors"]:
        L += ["", "Archive errors: " + "; ".join(f"{k}: {v[:120]}" for k, v in summary["errors"].items())]
    for k, v in by_test.items():
        L += ["", f"## {k} ({len(v)})", ""]
        for r in v[:10]:
            ident = r.get("source_id") or r.get("key")
            L.append(f"- {ident}: delta {r.get('delta')}, z {r.get('z')}, {r.get('cluster', '')} "
                     f"{r['tier']} {','.join(r['mimics'])} [{r['vetting_status']}]")
    (OUT / "SUMMARY.md").write_text("\n".join(L) + "\n")


if __name__ == "__main__":
    main()
