"""Blind signal test for Track A (infrared excess).  See core.py for the rules and docs/blind-test.md.

  python -m pipeline.blindtest.track_a search --config C --shard 0 --shards 4 --out DIR   # plant + search
  python -m pipeline.blindtest.track_a vet --config C --found DIR --pack DIR --sealed DIR # vet + build the pack
  python -m pipeline.blindtest.track_a score --sealed DIR --test DIR                      # after the review

Differences from pipeline/track_a/injection.py, which only tests the 5 sigma threshold:
  * hosts are drawn from every star the query returns, not only those that already passed the quality cuts;
  * the swarm dims the star in every band as well as adding heat;
  * S/N, upper limits and ph_qual are recomputed, so a signal can be lost at (or gained by) the quality cuts;
  * some swarms are colder, hotter or broader than the template the search fits;
  * the signal goes through the vetting rules with its host's real neighbours, then through review.
Not simulated: images, profile-fit chi2, variability, and Gaia's own object classes keep the host's real values.
"""
from __future__ import annotations

import argparse
import json
import os
import pathlib
import secrets
import time

import numpy as np
import pandas as pd

from pipeline import physics as ph
from pipeline.blindtest import core
from pipeline.track_a import analysis, autovet, query

KINDS = {"template": 0.4, "cool": 0.2, "hot": 0.2, "broad": 0.2}
STAGES = ["quality_cuts", "five_sigma", "vetting_rules"]
F_EDGES = [0.003, 0.01, 0.03, 0.1, 0.3, 0.7]
SYS_MAG = {"W3": (0.013, 0.018), "W4": (0.018, 0.026)}  # range of the error floor of bright sources (magnitudes)
BAND_COL = {"Ks": "ks_m", "W1": "w1mpro", "W2": "w2mpro", "W3": "w3mpro", "W4": "w4mpro"}


# ---------------------------------------------------------------- signals

def draw_signal(rng) -> dict:
    kind = str(rng.choice(list(KINDS), p=list(KINDS.values())))
    f = float(10 ** rng.uniform(np.log10(F_EDGES[0]), np.log10(F_EDGES[-1])))
    if kind == "template":
        comp = [[float(rng.uniform(300, 380)), 0.25], [float(rng.uniform(150, 500)), 0.75]]
    elif kind == "cool":
        comp = [[float(rng.uniform(100, 200)), 1.0]]
    elif kind == "hot":
        comp = [[float(rng.uniform(600, 1000)), 1.0]]
    else:  # equal power per log temperature, as for a swarm spread over many orbits
        comp = [[float(t), 1 / 6] for t in np.geomspace(rng.uniform(80, 150), rng.uniform(500, 900), 6)]
    return {"kind": kind, "f": f, "components_T_K_and_share": comp}


def signal_jy(sig: dict, band: str, fbol: float) -> float:
    """Heat re-emitted in a band (Jy) by a swarm catching a fraction f of the star's true flux fbol."""
    return float(sum(ph.greybody_fnu_jy(band, T, w * sig["f"] * fbol) for T, w in sig["components_T_K_and_share"]))


def _colour_model(clean: pd.DataFrame, col: str):
    x, c = clean["bp_rp"].to_numpy(), (clean["ks_m"] - clean[col]).to_numpy()
    keep = np.isfinite(c)
    for _ in range(3):
        med, sig = analysis._running_median(x[keep], c[keep])
        keep = np.isfinite(c) & (np.abs(c - med(x)) < 3 * np.maximum(sig(x), 0.02))
    return analysis._running_median(x[keep], c[keep])[0]


def plant(df: pd.DataFrame, rng, n: int, exclude=()) -> tuple[pd.DataFrame, list[dict]]:
    """Copy of df with n signals planted in random stars, and one record per signal."""
    clean, _ = analysis.quality_cuts(df)
    colour = {b: _colour_model(clean, BAND_COL[b]) for b in ("W3", "W4")}
    noise = {}
    for b in ("W3", "W4"):  # typical flux error of faint detections = the background noise of this unit
        e = df[f"{BAND_COL[b]}_error"]
        snr = 1.0857 / e
        faint = df[(snr > 2) & (snr < 6)]
        faint = faint if len(faint) else df[np.isfinite(snr)]
        noise[b] = float(np.median(ph.mag_err_to_jy_err(faint[BAND_COL[b]], faint[f"{BAND_COL[b]}_error"], b)))
    ok = df[["ks_m", "w1mpro", "w2mpro", "w3mpro", "w4mpro", "bp_rp", "phot_g_mean_mag"]].notna().all(axis=1)
    ok &= ~df["source_id"].isin(set(exclude))
    hosts = rng.choice(np.flatnonzero(ok.to_numpy()), size=min(n, int(ok.sum())), replace=False)
    out, plants = df.copy(), []
    cols = {c: i for i, c in enumerate(out.columns)}
    for i in hosts:
        r, sig = df.iloc[i], draw_signal(rng)
        f = sig["f"]
        teff = r["teff_gspphot"] if np.isfinite(r["teff_gspphot"]) else float(analysis._teff_from_bprp(r["bp_rp"]))
        fbol = float(ph.fbol_from_ks(ph.mag_to_jy(r["ks_m"], "Ks"), teff))
        out.iloc[i, cols["phot_g_mean_mag"]] = r["phot_g_mean_mag"] - 2.5 * np.log10(1 - f)
        for b in ("Ks", "W1", "W2"):
            flux = (1 - f) * float(ph.mag_to_jy(r[BAND_COL[b]], b)) + signal_jy(sig, b, fbol)
            out.iloc[i, cols[BAND_COL[b]]] = -2.5 * np.log10(flux / ph.BANDS[b]["zp_jy"])
        qual = list(str(r["ph_qual"]).ljust(4, "X"))
        snrs = {}
        for b, pos in (("W3", 2), ("W4", 3)):
            col = BAND_COL[b]
            zp = ph.BANDS[b]["zp_jy"]
            phot = float(ph.mag_to_jy(r["ks_m"] - colour[b](r["bp_rp"]), b))
            if np.isfinite(r[f"{col}_error"]):
                base = float(ph.mag_to_jy(r[col], b))
                err = float(ph.mag_err_to_jy_err(r[col], r[f"{col}_error"], b))
            else:  # catalogue gives only an upper limit: draw a measurement around the expected starlight
                err = noise[b]
                base = phot + rng.normal(0, err)
            flux = base - f * phot + signal_jy(sig, b, fbol)
            # drawn per star: one fixed floor gave every bright fake the same S/N and unmasked 7 in the first test
            err = max(err, rng.uniform(*SYS_MAG[b]) * abs(flux) / 1.0857)
            snr = snrs[b] = flux / err
            if snr >= 2:
                mag, mag_err = -2.5 * np.log10(flux / zp), 1.0857 / snr
            else:  # AllWISE convention: 95 % upper limit, no error
                mag, mag_err = -2.5 * np.log10((max(flux, 0.0) + 2 * err) / zp), np.nan
            out.iloc[i, cols[col]] = mag
            out.iloc[i, cols[f"{col}_error"]] = mag_err
            qual[pos] = "A" if snr >= 10 else "B" if snr >= 3 else "C" if snr >= 2 else "U"
        out.iloc[i, cols["ph_qual"]] = "".join(qual)
        plants.append({"kind": core.MARK, "source_id": int(r["source_id"]), "signal": sig,
                       "w1mpro": float(out.iloc[i, cols["w1mpro"]]), "w2mpro": float(out.iloc[i, cols["w2mpro"]]),
                       "w3snr": float(snrs["W3"]), "w4snr": float(snrs["W4"])})
    return out, plants


def failed_cut(row: pd.DataFrame) -> str | None:
    """Name of the first quality cut a star fails."""
    _, counts = analysis.quality_cuts(row)
    return next((k for k, v in counts.items() if v == 0), None)


def search(df: pd.DataFrame, unit: str, rng, n: int, exclude=()) -> list[dict]:
    """Plant n signals and run the search exactly as run_unit does."""
    planted, plants = plant(df, rng, n, exclude)
    res = analysis.run(planted, unit)
    cands = {c["source_id"]: c for c in res["candidates"]}
    by_id = planted.set_index("source_id", drop=False)
    for p in plants:
        p["unit"] = unit
        p["lost_cut"] = failed_cut(by_id.loc[[p["source_id"]]])
        p["candidate"] = cands.get(p["source_id"])
        p["died_at"] = "quality_cuts" if p["lost_cut"] else None if p["candidate"] else "five_sigma"
    return plants


# ---------------------------------------------------------------- vetting

def with_signal(evidence: dict, p: dict) -> dict:
    """The host's vetting evidence as the catalogues would show it with the signal present."""
    ev = json.loads(json.dumps(evidence, default=autovet._clean))
    aw = ev.get("allwise")
    if isinstance(aw, list) and aw:
        t = min(aw, key=lambda s: s["sep"])
        # same number of decimals as the catalogue, so rounding can't give a fake away
        t.update({k: round(p[k], n) for k, n in (("w1mpro", 3), ("w2mpro", 3), ("w3snr", 1), ("w4snr", 1))})
    return ev


def vet_all(targets: list[dict]) -> dict[int, dict]:
    """autovet evidence per source_id; targets whose archives failed are tried again, up to 3 rounds."""
    todo = pd.DataFrame(targets).drop_duplicates("source_id")
    done: dict[int, dict] = {}
    for attempt in range(3):
        for i in range(0, len(todo), 200):
            for r in autovet.run_batch(todo.iloc[i:i + 200]):
                done[r["source_id"]] = r
            print(f"round {attempt + 1}: {len(done)} checked", flush=True)
        todo = todo[[done[int(s)]["status"] == "pending" or bool(done[int(s)]["missing"]) for s in todo["source_id"]]]
        if todo.empty:
            break
        time.sleep(120)
    return done


def _galactic(ra, dec):
    a, d = np.radians(ra - 192.85948), np.radians(dec)
    d0 = np.radians(27.12825)
    b = np.arcsin(np.sin(d) * np.sin(d0) + np.cos(d) * np.cos(d0) * np.cos(a))
    y = np.cos(d) * np.sin(a)
    x = np.sin(d) * np.cos(d0) - np.cos(d) * np.sin(d0) * np.cos(a)
    return (122.93192 - np.degrees(np.arctan2(y, x))) % 360, float(np.degrees(b))


def pack_entry(cand: dict, ev: dict) -> dict:
    """What the reviewer sees: the same fields for fakes and real candidates, without ids or exact positions."""
    lon, lat = _galactic(cand["ra"], cand["dec"])
    keep = {k: cand[k] for k in ("dist_pc", "bp_rp", "teff_K", "chi_W2", "chi_W3", "chi_W4", "swarm_fit", "dust_fit",
                                 "prefers_swarm_template", "flags", "optical_dM", "energy_balance")}
    sid = cand["source_id"]
    e = {"gaia_neighbours": [{"sep": g["sep"], "g_mag": g["g_mag"]} for g in ev["gaia"] if int(g["source_id"]) != sid],
         "gaia_vari_class": next((g.get("vari_class") for g in ev["gaia"] if int(g["source_id"]) == sid), None),
         "allwise": [{k: v for k, v in s.items() if k != "designation"} for s in ev["allwise"]],
         "optical": ev["optical"], "catwise_seps": [s["sep"] for s in ev["catwise"]],
         "ir_motion": {k: v for k, v in (ev.get("ir_motion") or {}).items() if k not in ("catwise_source", "chi_W2")}}
    e = json.loads(json.dumps(e, default=autovet._clean))
    return {"galactic_l_deg": round(float(lon)), "galactic_b_deg": round(lat), **keep, "evidence": e}


def _get_image(url: str) -> bytes | None:
    import requests
    for _ in range(2):
        try:
            r = requests.get(url, timeout=(10, 30))
            if r.ok and r.headers.get("content-type", "").startswith("image"):
                return r.content
        except requests.RequestException:
            pass
    return None


def _ps1_url(ra: float, dec: float) -> str | None:
    """Pan-STARRS1 colour cutout, 34" wide like the Legacy one."""
    import requests
    try:
        r = requests.get("https://ps1images.stsci.edu/cgi-bin/ps1filenames.py",
                         params={"ra": ra, "dec": dec, "filters": "gri"}, timeout=(10, 30))
        rows = [line.split() for line in r.text.splitlines()[1:]]
        f = {x[4]: x[7] for x in rows}
        return ("https://ps1images.stsci.edu/cgi-bin/fitscut.cgi?size=136&output_size=272&format=jpg"
                f"&ra={ra}&dec={dec}&red={f['i']}&green={f['r']}&blue={f['g']}")
    except (requests.RequestException, KeyError, IndexError):
        return None


def fetch_cutouts(jobs: list[tuple[dict, pathlib.Path]]):
    """Images for the pack, in parallel with short timeouts: legacysurvey.org can hang, and images are optional."""
    from concurrent.futures import ThreadPoolExecutor

    from pipeline.vet import CUTOUTS

    def one(job):
        cand, stem = job
        urls = {n: u.format(ra=cand["ra"], dec=cand["dec"]) for n, u in CUTOUTS.items()}
        urls["ps1.jpg"] = _ps1_url(cand["ra"], cand["dec"])
        for name, url in urls.items():
            img = _get_image(url) if url else None
            if img:
                stem.with_name(f"{stem.name}_{name}").write_bytes(img)

    with ThreadPoolExecutor(8) as ex:
        list(ex.map(one, jobs))


# ---------------------------------------------------------------- commands

def real_candidates() -> dict[int, dict]:
    out = {}
    for p in sorted((core.ROOT / "results" / "units").glob("A-*.json")):
        r = json.loads(p.read_text())
        for c in r.get("candidates", []):
            out[int(c["source_id"])] = dict(c, unit=r["unit_id"])
    return out


def pick_units(cfg) -> list[str]:
    if cfg.get("units"):
        return cfg["units"]
    done = sorted(p.stem for p in (core.ROOT / "results" / "units").glob("A-*.json"))
    return sorted(np.random.default_rng(cfg["unit_seed"]).choice(done, size=cfg["n_units"], replace=False).tolist())


def cmd_search(a, cfg):
    out = core.check_out_dir(a.out)
    known = set(real_candidates())
    for u in pick_units(cfg)[a.shard::a.shards]:
        seed = secrets.randbits(63)  # drawn on the runner, so the published code and config can't give the key away
        try:
            df = query.fetch_unit(int(u.split("-")[1]))
        except Exception as e:
            print(f"::warning::{u} not fetched: {str(e)[:200]}", flush=True)
            continue
        plants = search(df, u, np.random.default_rng(seed), cfg["plants_per_unit"], known)
        (out / f"{u}.json").write_text(json.dumps({"unit": u, "seed": seed, "plants": plants}, default=autovet._clean))
        print(f"{u}: searched", flush=True)


def cmd_vet(a, cfg):
    pack_dir, sealed = core.check_out_dir(a.pack), core.check_out_dir(a.sealed)
    files = sorted(pathlib.Path(a.found).glob("A-*.json"))
    found = [json.loads(p.read_text()) for p in files]
    plants = [p for u in found for p in u["plants"]]
    seed = secrets.randbits(63)
    rng = np.random.default_rng(seed)

    flagged = [p for p in plants if p["candidate"]]
    checks = autovet.load_checks()
    # units searched by older code lack chi_W2, which would tell the reviewer that an entry is real
    pool = [c for s, c in real_candidates().items() if checks.get(s, {}).get("status") == "pass" and "chi_W2" in c]
    # the number of fakes in the pack is random, so the reviewer can't work it out by counting
    n_fake = int(rng.integers(round(0.3 * cfg["pack_size"]), round(0.7 * cfg["pack_size"]) + 1))
    real = [pool[i] for i in rng.choice(len(pool), size=min(len(pool), 2 * cfg["pack_size"]), replace=False)]
    tgt = [{"source_id": int(c["source_id"]), "ra": c["ra"], "dec": c["dec"], "unit": u, "kind": "candidate",
            "chi_W2": c.get("chi_W2")}
           for c, u in [(p["candidate"], p["unit"]) for p in flagged] + [(c, c["unit"]) for c in real]]
    ev = vet_all(tgt)

    for p in flagged:
        host = ev[p["source_id"]]
        evidence = with_signal(host["evidence"], p)
        v = autovet.assess(p["candidate"], evidence)
        p.update({"evidence": evidence, "vet": v, "host_only_failed": host["failed"]})
        if v["status"] == "fail":
            p["died_at"] = "vetting_rules"
        elif v["status"] == "pending":
            p["died_at"] = "pending"
    passed = [p for p in flagged if p["vet"]["status"] == "pass"]
    fakes = [passed[i] for i in rng.permutation(len(passed))[:n_fake]]
    reals = [c for c in real if ev[c["source_id"]]["status"] == "pass"][:cfg["pack_size"] - len(fakes)]
    entries = [("fake", p["candidate"], p["evidence"]) for p in fakes]
    entries += [("real", c, ev[c["source_id"]]["evidence"]) for c in reals]
    pack, key, shots = {}, {}, []
    (pack_dir / "cutouts").mkdir(exist_ok=True)
    for n, i in enumerate(rng.permutation(len(entries)), 1):
        what, cand, evid = entries[i]
        bid = f"{cfg['prefix']}-{n:02d}"
        pack[bid] = pack_entry(cand, evid)
        key[bid] = {"what": what, "source_id": int(cand["source_id"])}
        shots.append((cand, pack_dir / "cutouts" / bid))
    fetch_cutouts(shots)
    (pack_dir / "pack.json").write_text(json.dumps(pack, indent=1, default=autovet._clean) + "\n")
    kp = sealed / "key.json"
    kp.write_text(json.dumps({"config": cfg, "vet_seed": seed, "units": [{"unit": u["unit"], "seed": u["seed"]} for u in found],
                              "pack": key, "plants": plants}, default=autovet._clean) + "\n")
    (pack_dir / "seal.json").write_text(json.dumps({"key_sha256": core.digest(kp), "run_id": os.environ.get("GITHUB_RUN_ID"),
                                                    "units_requested": len(pick_units(cfg)), "units_searched": len(found)},
                                                   indent=1) + "\n")


def by_group(plants, group):
    out = {}
    for name in dict.fromkeys(group(p) for p in plants):
        out[name] = core.funnel([p for p in plants if group(p) == name], STAGES)
    return dict(sorted(out.items()))


def f_bin(p):
    f = p["signal"]["f"]
    i = int(np.clip(np.searchsorted(F_EDGES, f, side="right") - 1, 0, len(F_EDGES) - 2))
    return f"{F_EDGES[i]:g}-{F_EDGES[i + 1]:g}"


def summarise(key: dict, pack: dict, verdicts: dict) -> dict:
    from pipeline.vet import priority
    unfinished = [p for p in key["plants"] if p["died_at"] == "pending"]
    plants = [p for p in key["plants"] if p["died_at"] != "pending"]
    flagged = [p for p in plants if p["candidate"]]
    killed = [p for p in flagged if p["died_at"] == "vetting_rules"]
    rules = {}
    for p in killed:
        for r in p["vet"]["failed"]:
            d = rules.setdefault(r, {"hit": 0, "only_reason": 0, "caused_by_signal": 0})
            d["hit"] += 1
            d["only_reason"] += p["vet"]["failed"] == [r]
            d["caused_by_signal"] += r not in p["host_only_failed"]
    cuts = pd.Series([p["lost_cut"] for p in plants if p["lost_cut"]]).value_counts().to_dict()
    real_q = sorted(priority(c) for c in real_candidates().values())
    passed = [p for p in flagged if p["died_at"] is None]
    ranks = [sum(q < priority(p["candidate"]) for q in real_q) + 1 for p in passed]
    review = {}
    for what in ("fake", "real"):
        ids = [i for i, k in key["pack"].items() if k["what"] == what]
        kept = [i for i in ids if verdicts[i]["verdict"] == "keep"]
        review[what] = {"kept": core.rate(len(kept), len(ids)),
                        "rejected": {i: verdicts[i]["reason"] for i in ids if i not in kept}}
    return {
        "planted": len(plants), "archives_failed": len(unfinished), "overall": core.funnel(plants, STAGES),
        "by_covering_fraction": by_group(plants, f_bin), "by_kind": by_group(plants, lambda p: p["signal"]["kind"]),
        "quality_cuts_that_lost_signals": cuts, "vetting_rules_that_lost_signals": rules,
        "review": review,
        "review_queue": {"real_candidates": len(real_q), "median_rank_of_surviving_signal": float(np.median(ranks)) if ranks else None,
                         "in_top_10": core.rate(sum(r <= 10 for r in ranks), len(ranks)),
                         "in_top_100": core.rate(sum(r <= 100 for r in ranks), len(ranks))},
    }


def cmd_score(a, cfg):
    test = core.check_out_dir(a.test)
    kp = pathlib.Path(a.sealed) / "key.json"
    seal = json.loads((test / "seal.json").read_text())
    if core.digest(kp) != seal["key_sha256"]:
        raise SystemExit("the key does not match the hash published with the pack")
    pack = json.loads((test / "pack.json").read_text())
    verdicts = core.load_verdicts(test / "verdicts.json", set(pack))
    key = json.loads(kp.read_text())
    (test / "score.json").write_text(json.dumps(summarise(key, pack, verdicts), indent=1) + "\n")
    (test / "key.json").write_text(kp.read_text())


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    sub = ap.add_subparsers(dest="cmd", required=True)
    s = sub.add_parser("search")
    s.add_argument("--config", required=True), s.add_argument("--out", required=True)
    s.add_argument("--shard", type=int, default=0), s.add_argument("--shards", type=int, default=1)
    v = sub.add_parser("vet")
    for o in ("--config", "--found", "--pack", "--sealed"):
        v.add_argument(o, required=True)
    c = sub.add_parser("score")
    c.add_argument("--sealed", required=True), c.add_argument("--test", required=True)
    a = ap.parse_args(argv)
    cfg = json.loads(pathlib.Path(a.config).read_text()) if getattr(a, "config", None) else {}
    {"search": cmd_search, "vet": cmd_vet, "score": cmd_score}[a.cmd](a, cfg)


if __name__ == "__main__":
    main()
