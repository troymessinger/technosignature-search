"""Do Track A's unexplained infrared-excess stars cluster in space more than the stars that were searched?

  python -m pipeline.clustering.run            # needs results/clustering/searched/*.npz and context.npz (searched.py, context.py)

Writes results/clustering/summary.json, patches.csv and SUMMARY.md.  Method and caveats: docs/clustering.md.
"""
from __future__ import annotations

import argparse
import datetime as dt
import json
import pathlib

import numpy as np
import pandas as pd

from pipeline.clustering import searched, stats
from pipeline.track_a import limits

ROOT = pathlib.Path(__file__).resolve().parents[2]
OUT = ROOT / "results" / "clustering"
UNITS = ROOT / "results" / "units"
# Nearby star-forming regions and young or rich clusters: name, RA, Dec, distance (pc), rough radius (pc)
KNOWN = [
    ("Taurus", 68, 26, 145, 25), ("Perseus (NGC 1333 / IC 348)", 54, 31.5, 300, 25), ("Pleiades", 56.6, 24.1, 136, 12),
    ("Hyades", 66.9, 15.9, 47, 12), ("Praesepe", 130.0, 19.6, 185, 12), ("Coma Berenices", 186.0, 26.0, 86, 10),
    ("Alpha Persei", 51.6, 48.9, 175, 15), ("Upper Scorpius / Ophiuchus", 243, -23.5, 142, 25),
    ("Upper Centaurus-Lupus", 227, -40, 145, 35), ("Lower Centaurus-Crux", 188, -57, 115, 30),
    ("Lupus clouds", 240, -39, 158, 15), ("Chamaeleon", 168, -77, 190, 20), ("Corona Australis", 285.5, -37, 152, 12),
    ("Cepheus Flare", 335, 73, 300, 50), ("IC 2602", 160.6, -64.4, 152, 12), ("IC 2391", 130.3, -53.0, 151, 12),
    ("NGC 2451A", 115.8, -38.3, 193, 12), ("Blanco 1", 1.0, -29.9, 237, 12), ("NGC 2516", 119.5, -60.8, 410, 15),
    ("Orion", 84, -2, 390, 60), ("Serpens / Aquila Rift", 277, 0, 430, 40), ("Beta Pictoris group", 270, -30, 40, 25),
    ("Tucana-Horologium", 35, -58, 46, 15), ("Cepheus-Hercules / Cinyra", 290, 65, 300, 60),
]


def load() -> tuple[pd.DataFrame, dict]:
    checks = limits.load_checks()
    frames, info = [], {"units_done": 0, "units_with_star_list": 0, "units_fully_vetted": 0}
    for i, f in enumerate(sorted(UNITS.glob("A-*.json"))):
        info["units_done"] += 1
        if not (searched.OUT / f"{f.stem}.npz").exists():
            continue
        d = pd.DataFrame(searched.load(f.stem))
        cand = {int(c["source_id"]) for c in json.loads(f.read_text()).get("candidates", [])}
        st = {s: checks[s]["status"] if s in checks else "pending" for s in cand}
        vetted = "pending" not in st.values()
        d["unit"], d["unit_idx"], d["unit_vetted"] = f.stem, i, vetted
        d["cand"] = d["source_id"].isin(cand)
        d["passed"] = d["source_id"].isin([s for s, v in st.items() if v == "pass"])
        info["units_with_star_list"] += 1
        info["units_fully_vetted"] += vetted
        frames.append(d)
    df = pd.concat(frames, ignore_index=True)
    ctx = dict(np.load(OUT / "context.npz"))
    pix6 = (df["source_id"].to_numpy() >> 47).astype(int)
    ra, dec = stats.nested_to_radec(df["source_id"].to_numpy() >> 35, 12)
    xyz = stats.galactic_xyz(ra, dec, df["dist_pc"].to_numpy())
    df["ra"], df["dec"] = ra, dec
    df[["x", "y", "z"]] = xyz
    df["abs_b"] = np.abs(np.degrees(np.arcsin(xyz[:, 2] / df["dist_pc"])))
    df["log_density"] = np.log10(ctx["gaia_counts"][pix6] + 1.0) if "gaia_counts" in ctx else np.nan
    df["log_a0"] = np.log10(np.maximum(ctx["a0"][pix6], 0.01)) if "a0" in ctx else np.nan
    young = [k for k in ctx if k.startswith("young_")]
    df["young"] = df["source_id"].isin(np.concatenate([ctx[k] for k in young])) if young else False
    info["young_star_catalogues"] = {k[6:]: int(df["source_id"].isin(ctx[k]).sum()) for k in young}
    info["environment_maps"] = [k for k in ("gaia_counts", "a0") if k in ctx]
    return df, info


def expected_w3(df):
    """Photospheric W3 magnitude from G and BP-RP (median colour relation of the sample).  The *observed* W3 must stay
    out of the chance model: compared with G it is the excess itself, and the model would then simply re-draw the
    observed candidates and hide any clustering."""
    x, y = df["bp_rp"].to_numpy(), (df["g"] - df["w3"]).to_numpy()
    e = np.unique(np.nanquantile(x, np.linspace(0, 1, 41)))
    b = np.clip(np.searchsorted(e, x) - 1, 0, len(e) - 2)
    med = pd.Series(y).groupby(b).median()
    mid = pd.Series(x).groupby(b).median()
    return df["g"].to_numpy() - np.interp(x, mid, med)


def ecliptic_lat(ra, dec):
    a, d, e = np.radians(ra), np.radians(dec), np.radians(23.4393)
    return np.degrees(np.arcsin(np.sin(d) * np.cos(e) - np.cos(d) * np.sin(e) * np.sin(a)))


def chance_model(df, marked):
    """Probability of being marked from things that do not depend on the star's own infrared excess: colour, G,
    expected W3, distance, WISE depth (ecliptic latitude), and crowding and dust along the line of sight."""
    cols = [df["bp_rp"], df["g"], pd.Series(expected_w3(df)), np.log10(df["dist_pc"]),
            pd.Series(np.abs(ecliptic_lat(df["ra"], df["dec"])))]
    cols += [df[c] for c in ("abs_b", "log_density", "log_a0") if df[c].notna().any()]
    B = [stats.hinge_basis(c.to_numpy()) for c in cols]
    cross = (B[0][:, :, None] * B[2][:, None, :]).reshape(len(df), -1)  # colour x expected brightness
    return stats.fit_probability(marked, np.hstack(B + [cross]))


def _table(key, edges, obs, sim):
    m, rows = sim.mean(0), []
    for lo, hi, o, x, mm in zip(edges[:-1], edges[1:], obs, sim.T, m):
        rows.append({key: [float(lo), float(hi)], "observed": int(o), "expected": round(float(mm), 1),
                     "chance_95pct_range": [round(float(v), 1) for v in np.percentile(x, [2.5, 97.5])],
                     "ratio": round(float(o / mm), 3) if mm else None,
                     "p_value": round(float((1 + (x >= o).sum()) / (1 + len(x))), 4)})
    return rows


def test(df, marked, null, rng, sims=400, scan_sims=200):
    """Compare the marked stars with chance draws from `null` (stats.Independent or stats.SkyMatched)."""
    xyz = df[["x", "y", "z"]].to_numpy()
    marked = np.asarray(marked)
    n = int(marked.sum())
    space, sight = [], []
    for k in range(sims):  # draws vary a little in number; pair counts scale with number squared
        d = null.draw(rng)
        f = (n / d.sum()) ** 2
        space.append(stats.pairs(xyz[d]) * f)
        if k < scan_sims:
            sight.append(stats.sightline_pairs(xyz[d]) * f)
    res = {"n_marked": n, "n_searched": len(df),
           "expected_from_stars_with_p_above_half": round(float(null.p[null.p > 0.5].sum() / null.p.sum()), 4),
           "pairs": _table("separation_pc", stats.SHELLS_PC, stats.pairs(xyz[marked]), np.array(space)),
           "same_sightline_different_distance": _table("separation_deg", stats.ANGLES_DEG, stats.sightline_pairs(xyz[marked]),
                                                       np.array(sight))}
    sc = stats.Scan(xyz, null.p)
    best0 = np.sort([sc.best(null.draw(rng)) for _ in range(scan_sims)])
    best = sc.best(marked)
    thr = float(np.quantile(best0, 0.95))
    res["scan"] = {"best": round(best, 2), "chance_median": round(float(np.median(best0)), 2),
                   "chance_95th": round(thr, 2), "chance_99th": round(float(np.quantile(best0, 0.99)), 2),
                   "p_value": round(float((1 + (best0 >= best).sum()) / (1 + scan_sims)), 4)}
    return res, sc, thr


def describe(df, marked, p, patches):
    """Position, counts, known neighbours and shared motion of each patch."""
    from scipy.spatial import cKDTree
    xyz = df[["x", "y", "z"]].to_numpy()
    tree = cKDTree(xyz)
    kx = stats.galactic_xyz([k[1] for k in KNOWN], [k[2] for k in KNOWN], [k[3] for k in KNOWN])
    vt = 4.74e-3 * df[["pmra", "pmdec"]].to_numpy() * df["dist_pc"].to_numpy()[:, None]
    marked, young = np.asarray(marked), df["young"].to_numpy()

    def spread(i):
        v = vt[i]
        v = v[np.isfinite(v).all(1)]
        return float(np.median(np.hypot(*(v - np.median(v, 0)).T))) if len(v) > 3 else None
    out = []
    for q in patches:
        i = np.array(tree.query_ball_point(q["centre"], q["radius"] + stats.VOXEL_PC / 2))
        j = i[marked[i]]
        c = q["centre"]
        d = float(np.linalg.norm(c))
        eq = stats._GAL.T @ (c / d)
        near = np.linalg.norm(kx - c, axis=1) - [k[4] for k in KNOWN]
        k = int(np.argmin(near))
        out.append({"ra": round(float(np.degrees(np.arctan2(eq[1], eq[0])) % 360), 2), "dec": round(float(np.degrees(np.arcsin(eq[2]))), 2),
                    "dist_pc": round(d, 1), "radius_pc": q["radius"], "statistic": round(q["stat"], 2),
                    "marked": len(j), "expected": round(float(p[i].sum()), 2), "searched": len(i),
                    "known_young_marked": int(young[j].sum()), "known_young_searched": int(young[i].sum()),
                    "motion_spread_kms_marked": spread(j), "motion_spread_kms_searched": spread(i),
                    "nearest_known_region": KNOWN[k][0], "gap_to_region_pc": round(float(max(near[k], 0)), 1),
                    "units": ";".join(sorted(set(df["unit"].to_numpy()[j]))),
                    "source_ids": ";".join(map(str, df["source_id"].to_numpy()[j]))})
    return out


def power(df, marked, p, threshold, rng, sizes=(5, 10, 20, 40), radius=10.0, trials=40):
    """How often a planted patch of k extra marked stars inside `radius` pc is found, with the sky-matched chance
    model rebuilt each time from the marks including the planted ones (as it would be for a real patch)."""
    from scipy.spatial import cKDTree
    xyz = df[["x", "y", "z"]].to_numpy()
    tree = cKDTree(xyz)
    out = {}
    for k in sizes:
        hit = n = 0
        while n < trials:
            i = tree.query_ball_point(xyz[rng.integers(len(xyz))], radius)
            if len(i) < 2 * k:
                continue
            n += 1
            m = stats.SkyMatched(xyz, marked, p).draw(rng)
            m[rng.choice(i, k, replace=False)] = True
            hit += stats.Scan(xyz, stats.SkyMatched(xyz, m, p).p).best(m) > threshold
        out[str(k)] = round(hit / trials, 2)
    return {"radius_pc": radius, "trials": trials, "found_fraction_by_extra_stars": out}


def samples(df):
    v = df["unit_vetted"]
    return {  # name: (searched stars to compare with, marked stars)
        "all_excess": (np.ones(len(df), bool), df["cand"]),
        "passed_vetting": (v, df["passed"]),
        "passed_vetting_no_known_young": (v & ~df["young"], df["passed"]),
        "failed_vetting": (v, df["cand"] & ~df["passed"]),
        # must come out strongly clustered, or the test is broken: 1 in 5 of the known young stars
        "control_known_young": (np.ones(len(df), bool), df["young"] & (df["source_id"] % 5 == 0)),
    }


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--sims", type=int, default=400)
    ap.add_argument("--scan-sims", type=int, default=200)
    ap.add_argument("--seed", type=int, default=1)
    a = ap.parse_args(argv)
    rng = np.random.default_rng(a.seed)
    df, info = load()
    out = {"run_utc": dt.datetime.now(dt.timezone.utc).isoformat(timespec="seconds"), **info, "sims": a.sims,
           "scan_sims": a.scan_sims, "tests": {}}
    rows = []
    for name, (ref, marked) in samples(df).items():
        sub = df[ref].reset_index(drop=True)
        m = marked[ref].to_numpy()
        if m.sum() < 30:
            out["tests"][name] = {"skipped": f"only {int(m.sum())} marked stars"}
            continue
        p1 = chance_model(sub, m)
        p2 = stats.group_rate(m, p1, sub["unit_idx"].to_numpy())
        res = {}
        for null, model in (("star_and_environment", stats.Independent(p1)), ("plus_sky_unit_rate", stats.Independent(p2)),
                            ("sky_matched", stats.SkyMatched(sub[["x", "y", "z"]].to_numpy(), m, p1))):
            r, sc, thr = test(sub, m, model, rng, a.sims, a.scan_sims)
            pt = describe(sub, m, model.p, sc.patches(m, thr))
            r["patches"] = len(pt)
            if name == "passed_vetting_no_known_young" and null == "sky_matched":
                r["power"] = power(sub, m, p1, thr, rng)
            rows += [{"sample": name, "chance_model": null, **x} for x in pt]
            res[null] = r
            print(name, null, json.dumps(r), flush=True)
        out["tests"][name] = res
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "summary.json").write_text(json.dumps(out, indent=1) + "\n")
    pd.DataFrame(rows).to_csv(OUT / "patches.csv", index=False)
    write_md(out)


def write_md(out):
    L = ["# Do the unexplained infrared-excess stars cluster?", "",
         "Archival candidates only: nothing here is a detection (docs/cautions.md, docs/clustering.md).", "",
         f"Run {out['run_utc']}: {out['units_with_star_list']} of {out['units_done']} finished units have a searched-star list, "
         f"{out['units_fully_vetted']} of them are fully vetted. The survey has 768 units, so this is preliminary.", "",
         "Ratio = observed pairs / pairs expected if the marked stars were random searched stars. 1 means no clustering. "
         "`sky_matched` is the headline: it keeps false patches on the sky and tests only for grouping in 3D.", ""]
    h = out["tests"].get("passed_vetting_no_known_young", {}).get("sky_matched")
    if h:
        q = h["pairs"][1]
        L += [f"**Vetted stars, known young stars removed, sky-matched:** {q['observed']} pairs {q['separation_pc'][0]:g}–"
              f"{q['separation_pc'][1]:g} pc apart against {q['expected']} expected (ratio {q['ratio']}, p = {q['p_value']}); "
              f"strongest patch p = {h['scan']['p_value']}. Planted patches of extra marked stars within "
              f"{h['power']['radius_pc']:g} pc were found this often: "
              + ", ".join(f"{k} stars {v:.0%}" for k, v in h["power"]["found_fraction_by_extra_stars"].items()) + ".", ""]
    for name, t in out["tests"].items():
        L += [f"## {name}", ""]
        if "skipped" in t:
            L += [t["skipped"], ""]
            continue
        for null, r in t.items():
            L += [f"**{null}**: {r['n_marked']} marked of {r['n_searched']} searched. Patch scan p = {r['scan']['p_value']}, "
                  f"{r['patches']} patches above the 95 % chance level.", "",
                  "| separation (pc) | observed pairs | expected | ratio | p |", "|---|---|---|---|---|"]
            L += [f"| {q['separation_pc'][0]:g}–{q['separation_pc'][1]:g} | {q['observed']} | {q['expected']} | {q['ratio']} | {q['p_value']} |"
                  for q in r["pairs"]]
            L += ["", "| angle on the sky (deg), > 40 pc apart in distance | observed pairs | expected | ratio | p |", "|---|---|---|---|---|"]
            L += [f"| {q['separation_deg'][0]:g}–{q['separation_deg'][1]:g} | {q['observed']} | {q['expected']} | {q['ratio']} | {q['p_value']} |"
                  for q in r["same_sightline_different_distance"]]
            L.append("")
    (OUT / "SUMMARY.md").write_text("\n".join(L) + "\n")


if __name__ == "__main__":
    main()
