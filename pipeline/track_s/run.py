"""Run Track S end to end and write results/track_s/ (summary.json plus small CSV tables).

    python -m pipeline.track_s.run [--only pma,gaia_accel,hvs]
"""
from __future__ import annotations

import argparse
import datetime as dt
import json
import pathlib
import traceback

import numpy as np
import pandas as pd

from pipeline.track_s import VERSION, analysis as A, fetch, physics as P

OUT = pathlib.Path("results/track_s")
MAX_CONE_CHECKS = 60
STREAM_VERSIONS = {"pma": 3, "gaia_accel": 2, "hvs": 2}  # bump one to make --skip-done redo that stream


def _f(x, nd=4):
    return None if x is None or (isinstance(x, float) and not np.isfinite(x)) else round(float(x), nd)


def clean(x):
    """JSON-safe copy: numpy scalars to Python, NaN to None."""
    if isinstance(x, dict):
        return {str(k): clean(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [clean(v) for v in x]
    if isinstance(x, (np.bool_, bool)):
        return bool(x)
    if isinstance(x, (np.integer,)):
        return int(x)
    if isinstance(x, (float, np.floating)):
        return None if not np.isfinite(x) else float(f"{float(x):.6g}")
    if x is pd.NA or x is pd.NaT:
        return None
    return x


def known_binary(row) -> dict:
    """WDS within 10" and SB9 within 5" of the star (VizieR cones)."""
    out = {}
    for key, cat, rad in (("wds", "B/wds/wds", 10.0), ("sb9", "B/sb9/main", 5.0)):
        try:
            hits = fetch.cone_hits(cat, row["ra"], row["dec"], rad)
            out[key] = int(len(hits))
        except Exception as e:  # noqa: BLE001
            out[key] = None
            out[f"{key}_error"] = str(e)[:150]
    return out


def run_pma(summary: dict) -> None:
    try:
        hg, s1 = fetch.hgca()
        kv, s2 = fetch.kervella()
        summary["archives"] += [s1, s2]
        source = "HGCA EDR3 (Brandt 2021) + Kervella et al. 2022"
    except Exception as e:  # noqa: BLE001 - VizieR down: build the anomaly ourselves from the ESA archive
        summary["errors"].append(f"pma VizieR: {str(e)[:200]}")
        x, s1 = fetch.hip_gaia_esa()
        hg, kv, info = A.hgca_like(x)
        summary["archives"].append({**s1, **info})
        source = "own Hipparcos-Gaia anomaly (ESA archive; VizieR unreachable)"
    print(f"pma: {len(hg)} stars from {source}", flush=True)
    t = A.pma_table(hg, kv)
    counts = t["cls"].value_counts().to_dict()
    sens = t[t["caplan_sensitive"]].copy()
    cand = A.unexplained(t).copy()
    n_before_simbad = len(cand)
    try:
        sb = fetch.simbad_hip(cand["hip"].tolist())
        cand = A.simbad_flags(cand, sb)
        cand = cand[cand["known_multiple"] != True]  # noqa: E712 - None (no SIMBAD entry) stays
        cand = A.unexplained(cand)  # re-apply the spectral-type cut with SIMBAD types filled in
    except Exception as e:  # noqa: BLE001
        summary["errors"].append(f"pma simbad: {str(e)[:200]}")
        cand = cand.assign(simbad=None, simbad_otypes=None, known_multiple=None)
    # infrared: every star sensitive to a thruster, and every unexplained acceleration
    ir_set = pd.concat([sens, cand]).drop_duplicates("hip")
    try:
        w = fetch.allwise(A.epoch_2010(ir_set))
        ir = A.ir_excess(ir_set, w)
        summary["archives"].append({"catalogue": "IRSA allwise_p3as_psd (3\" upload match)", "rows": int(len(w))})
    except Exception as e:  # noqa: BLE001
        summary["errors"].append(f"pma allwise: {str(e)[:300]}")
        ir = A.ir_excess(ir_set, pd.DataFrame())
    irk = ir.set_index("hip")[["allwise", "ks_w3", "ks_w4", "ir_excess"]]
    sens = sens.join(irk, on="hip")
    cand = cand.join(irk, on="hip")
    checks = [known_binary(r) for _, r in cand.head(MAX_CONE_CHECKS).iterrows()]
    for k in ("wds", "sb9"):
        cand[k] = [c.get(k) for c in checks] + [None] * (len(cand) - len(checks))
    cand["known_binary_catalogue"] = (cand["wds"].fillna(0) > 0) | (cand["sb9"].fillna(0) > 0)
    cols = ["hip", "gaia_edr3", "name", "sptype", "ra", "dec", "dist_pc", "gmag", "m1_msun", "m1_source", "ruwe",
            "chi2", "dpm_masyr", "e_dpm_masyr", "pa_deg", "accel", "e_accel", "accel_lo3", "accel_ul3",
            "ceiling_caplan", "ceiling_shkadov", "m2_min_msun", "cls", "allwise", "ks_w3", "ks_w4", "ir_excess"]
    sens[cols].to_csv(OUT / "pma_thruster_limits.csv", index=False, float_format="%.5g")
    cand[cols + ["simbad", "simbad_otypes", "wds", "sb9"]].to_csv(OUT / "pma_unexplained.csv", index=False, float_format="%.5g")
    tr = t[t["cls"] == "thruster_range"]
    good = t[(t["plx"] > 10 * t["e_plx"]) & ~t["bright_systematics"].fillna(False)]
    ratio = good["accel_ul3"] / good["ceiling_caplan"]
    best = good.assign(ratio=ratio).sort_values("ratio")
    shk = t[t["shkadov_sensitive"]]
    summary["pma"] = {
        "source": source, "stars": int(len(t)), "classes": {k: int(v) for k, v in counts.items()},
        "significant_5sigma": int(t["significant"].sum()),
        "caplan_sensitive": int(len(sens)), "shkadov_sensitive": int(len(shk)),
        "caplan_sensitive_with_ir_excess": int(sens["ir_excess"].fillna(False).sum()),
        "caplan_sensitive_max_dist_pc": _f(sens["dist_pc"].max(), 2) if len(sens) else None,
        "caplan_sensitive_by_type": sens["sptype"].fillna("?").str[:1].value_counts().to_dict(),
        "thruster_range": tr[["hip", "name", "sptype", "dist_pc", "chi2", "accel", "ceiling_caplan", "ruwe",
                              "n_resolved_companions"]].head(50).to_dict("records"),
        "unexplained_before_simbad": int(n_before_simbad), "unexplained": int(len(cand)),
        "unexplained_no_known_binary": int((~cand["known_binary_catalogue"]).sum()),
        "unexplained_wds_sb9_checked": int(cand["wds"].notna().sum()),
        "best_caplan_ratio": best[["hip", "gaia_edr3", "dist_pc", "gmag", "m1_msun", "accel_ul3", "ceiling_caplan",
                                   "ratio"]].head(15).to_dict("records"),
        "stars_within_10x_caplan": int((ratio < 10).sum()), "stars_within_100x_caplan": int((ratio < 100).sum()),
        "unexplained_top": cand[["hip", "name", "simbad", "sptype", "dist_pc", "gmag", "m1_msun", "m2_min_msun", "accel",
                                 "dpm_masyr", "chi2", "ruwe", "wds", "sb9", "ir_excess"]].head(25).to_dict("records"),
        "ceilings_sun": {"caplan": P.A_CAPLAN_SUN, "shkadov": P.A_SHKADOV_SUN},
    }


def run_gaia_accel(summary: dict) -> None:
    g, s = fetch.gaia_accel()
    summary["archives"].append(s)
    o = A.gaia_accel_table(g)
    dark = o[o["dark_massive_needed"]].sort_values("m2_min_msun", ascending=False)
    cols = ["source_id", "nss_solution_type", "ra", "dec", "dist_pc", "phot_g_mean_mag", "bp_rp", "mg", "ruwe",
            "significance", "accel", "accel_lo3", "m1_msun", "m2_min_msun", "radial_velocity"]
    dark[cols].to_csv(OUT / "gaia_accel_dark.csv", index=False, float_format="%.5g")
    summary["gaia_accel"] = {"solutions": int(len(o)), "main_sequence": int(o["main_sequence"].sum()),
                             "thruster_range": int(o["thruster_range"].sum()),
                             "min_accel": _f(o["accel"].min(), 14), "median_accel": _f(o["accel"].median(), 12),
                             "dark_massive_needed": int(len(dark)),
                             "dark_top": dark[cols].head(20).to_dict("records")}


def run_hvs(summary: dict) -> None:
    cache = OUT / "hvs_input.csv"  # the full-sky IRSA scan takes ~30 min; keep its fast subset
    if cache.exists():
        h = pd.read_csv(cache, dtype={"source_id": str})
        s = json.loads((OUT / "hvs_input.json").read_text())
    else:
        h, s = fetch.hvs_candidates()
        h = h[A.nominal_vgc(h) > 350].reset_index(drop=True)  # MC only where an unbound speed is within reach
        h.to_csv(cache, index=False)
        s = {**s, "cached_as": cache.name, "cached_rows": int(len(h))}
        (OUT / "hvs_input.json").write_text(json.dumps(s) + "\n")
    summary["archives"].append(s)
    print(f"hvs: {s['rows']} preselected, {len(h)} with nominal v_GC > 350 km/s", flush=True)
    v = A.hvs_speeds(h)
    fast = v[(v["p_unbound"] >= 0.5) | (v["v_gc"] > 450)].copy()
    org = A.origins(fast) if len(fast) else fast
    cols = ["source_id", "ra", "dec", "parallax", "parallax_error", "phot_g_mean_mag", "bp_rp", "ruwe",
            "radial_velocity", "radial_velocity_error", "rv_nb_transits", "v_gc", "v_gc_lo", "v_gc_hi", "v_esc",
            "p_unbound", "p_gc", "p_disc", "p_lmc", "p_none", "t_back_myr", "strict"]
    org = org.sort_values("p_unbound", ascending=False)
    org["strict"] = A.hvs_strict(org) if len(org) else False
    org[[c for c in cols if c in org]].to_csv(OUT / "hvs.csv", index=False, float_format="%.5g")
    unb = org[org["p_unbound"] >= 0.5] if len(org) else org
    noorig = unb[unb["p_none"] >= 0.5] if len(unb) else unb
    st = unb[unb["strict"]] if len(unb) else unb
    summary["hvs"] = {"preselected": int(s["rows"]), "nominal_vgc_over_350": int(len(h)), "fast_or_unbound": int(len(org)),
                      "unbound_p50": int(len(unb)), "unbound_p90": int((org["p_unbound"] >= 0.9).sum()) if len(org) else 0,
                      "unbound_no_origin": int(len(noorig)),
                      "unbound_strict": int(len(st)), "unbound_strict_no_origin": int((st["p_none"] >= 0.5).sum()),
                      "unbound_rv_over_400_fraction": float((unb["radial_velocity"].abs() > 400).mean()) if len(unb) else None,
                      "unbound_strict_list": st[[c for c in cols if c in st]].to_dict("records")}


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--only", default="pma,gaia_accel,hvs")
    ap.add_argument("--skip-done", action="store_true", help="skip streams already in summary.json at this VERSION")
    a = ap.parse_args(argv)
    OUT.mkdir(parents=True, exist_ok=True)
    summary = {"track": "S", "version": VERSION, "date": dt.datetime.now(dt.timezone.utc).isoformat(timespec="seconds"),
               "archives": [], "errors": []}
    prev = OUT / "summary.json"
    if prev.exists():  # keep streams that are not re-run this time
        old = json.loads(prev.read_text())
        summary.update({k: v for k, v in old.items() if k in ("pma", "gaia_accel", "hvs")})
        rerun = set(a.only.split(","))  # keep errors of streams not re-run now
        summary["errors"] = [e for e in old.get("errors", []) if (e.split(":")[0].split(" ")[0] in STREAM_VERSIONS
                              and e.split(":")[0].split(" ")[0] not in rerun)]
    for name, fn in (("pma", run_pma), ("gaia_accel", run_gaia_accel), ("hvs", run_hvs)):
        if name not in a.only.split(","):
            continue
        done = summary.get(name) or {}
        if a.skip_done and done and done.get("stream_version", 1) == STREAM_VERSIONS[name]:
            print(f"== {name}: already done at stream version {STREAM_VERSIONS[name]}, skipped")
            continue
        try:
            fn(summary)
            summary[name]["stream_version"] = STREAM_VERSIONS[name]
        except Exception as e:  # noqa: BLE001 - keep going with the other streams
            traceback.print_exc()
            summary["errors"].append(f"{name}: {str(e)[:400]}")
        prev.write_text(json.dumps(clean(summary), indent=1, default=str) + "\n")  # after each stream
        print(f"== {name} done: " + json.dumps(clean(summary.get(name)), default=str)[:3000], flush=True)
    summary = clean(summary)
    print(json.dumps({k: v for k, v in summary.items() if k != "archives"}, indent=1, default=str)[:20000])


if __name__ == "__main__":
    main()
