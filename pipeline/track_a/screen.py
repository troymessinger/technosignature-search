"""Second screen of the Track A candidates: is the heat at the star, and is there a simpler explanation?

Uses the image positions from pipeline/track_a/centroid.py.  Three questions per candidate:

1. Where is the excess?  With q the share of the band's light that is excess, a shift d of the measured position puts the
   source of the excess d / q from the star.  The position error comes from control stars of similar S/N.
     off_star   the shift is larger than 97 % of control stars show, and the excess lies > 1.5" away.  Rejected.
     on_star    the excess is within 2.5" of the star at 2 sigma.
     unclear    the image can't tell (faint, or the excess is a small share of the light).
2. Was it rejected only for a neighbour?  If the excess is on_star and the neighbour is more than twice as far away as
   the largest offset allowed, the neighbour is not the source and the candidate comes back ("restored").
3. Is there a known or likely natural explanation?  Young stars (lists based on positions, motions and optical light, never
   on infrared excess, which a swarm would share), published excess, a hot star with a small cold excess (debris
   disc), brightness that doesn't fit an energy-balanced swarm, glowing dust clouds around the position.  These lower the rank, they do not reject.

Verdicts of this screen go into results/vetting.json and replace automatic ones only, never a person's.  The upper limits
(limits.py) use the bulk rules alone, because those are what the control stars calibrate, so they do not change.

  python -m pipeline.track_a.screen
"""
from __future__ import annotations

import datetime as dt
import json

import numpy as np
import pandas as pd

from pipeline.track_a import autovet, centroid

OUT = autovet.OUT / "screen.csv"
PHOTOMETRY = autovet.OUT / "photometry.csv"  # AllWISE magnitudes and 2MASS Ks with its quality flag (IRSA, 2026-12-23)
KNOWN = autovet.OUT / "known.json"  # source_id -> {"young": [...], "excess": [...], "type": [...]}
CAL = 0.04  # typical scatter of the photospheric colour, magnitudes
OFF_MIN, ON_MAX = 1.5, 2.5  # arcsec
F_TESTED = 0.003  # smallest covering fraction in the blind signal test
NEIGHBOUR_RULES = {"crowded", "gaia_neighbour", "ir_neighbour", "galaxy_in_beam"}


def excess_share(chi: float, snr: float) -> float:
    """Share q of the measured light that is excess, from its significance: solves
    q = chi * sqrt((1/snr)^2 + (0.921 CAL (1 - q))^2)."""
    q = 0.5
    for _ in range(50):
        q = 0.5 * q + 0.5 * min(1.0, chi * np.hypot(1 / max(snr, 0.1), 0.921 * CAL * (1 - q)))
    return float(np.clip(q, 0.01, 1.0))


def error_model(snr: np.ndarray, d: np.ndarray) -> tuple[float, float, float]:
    """Per-axis position error sqrt((a / snr)^2 + b^2) fitted to control-star offsets (n x 2), and the radius in those
    errors that contains 97 % of them.  The other 3 % mostly have an unrelated faint galaxy in the beam.  planted_loss()
    measures what that costs."""
    lo, hi = (snr > 5) & (snr < 12), snr > 30
    mad = lambda v: 1.4826 * float(np.median(np.abs(v)))
    b = mad(d[hi]) if hi.sum() >= 20 else 0.2
    a = np.sqrt(max(mad(d[lo] * snr[lo, None]) ** 2 - (b * np.median(snr[lo])) ** 2, 1.0))
    r = np.hypot(*(d / np.hypot(a / snr, b)[:, None]).T)
    return float(a), float(b), float(np.quantile(r[snr > 5], 0.97))


def locate(dx, dy, snr, q, model) -> dict:
    a, b, r_max = model
    sig = float(np.hypot(a / snr, b))
    d = float(np.hypot(dx, dy))
    out = {"shift": round(d, 2), "shift_sigma": round(d / sig, 1), "excess_share": round(q, 2),
           "excess_offset": round(d / q, 1), "excess_offset_max": round((d + 2 * sig) / q, 1)}
    if d / sig > r_max and d / q > OFF_MIN:
        out["place"] = "off_star"
    elif (d + 2 * sig) / q < ON_MAX:
        out["place"] = "on_star"
    else:
        out["place"] = "unclear"
    return out


def nearest_neighbour(ev: dict, sid: int) -> float | None:
    """Distance of the nearest catalogued source that is not the star (arcsec)."""
    seps = [g["sep"] for g in ev["gaia"] if int(g["source_id"]) != sid]
    seps += sorted(s["sep"] for s in ev["allwise"])[1:]
    if isinstance(ev.get("optical"), dict):
        seps += [s["sep"] for s in ev["optical"]["sources"] if s["sep"] >= autovet.R_MATCH]
    seps += [x["sep"] for x in ev.get("xsc") or []]
    return min(seps) if seps else None


def planted_loss(model: dict, controls: dict, key=autovet.ROOT / "blind_tests" / "track-a-1" / "key.json", repeats: int = 5) -> dict:
    """What the position check does to the planted swarms that passed the bulk rules.  Each gets the offset of a control
    star of similar S/N, in units of the position error, because a swarm's heat is centred on its star."""
    rng, places = np.random.default_rng(1), []
    for p in json.loads(key.read_text())["plants"]:
        c = p["candidate"]
        if not c or autovet.assess(c, p["evidence"])["failed"]:
            continue
        for _ in range(repeats):
            got = []
            for b in (3, 4):
                chi, snr = c[f"chi_W{b}"], p[f"w{b}snr"]
                if chi == chi and chi >= 5 and snr >= 3:
                    a, floor, _r = model[b]
                    near = np.argsort(np.abs(np.log(controls[b][0] / snr)))[:60]
                    j = rng.choice(near)
                    d = controls[b][1][j] * np.hypot(a / snr, floor) / np.hypot(a / controls[b][0][j], floor)
                    got.append(locate(*d, snr, excess_share(chi, snr), model[b]))
            if got:
                got.sort(key=lambda x: (x["place"] != "off_star", x["excess_offset_max"]))
                places.append(got[0]["place"])
    return {k: round(places.count(k) / len(places), 3) for k in ("on_star", "unclear", "off_star")} | {"trials": len(places)}


def bad_ks(p: pd.DataFrame) -> pd.Series:
    """The search predicts the star's W3 from 2MASS Ks.  Where Ks failed (quality D, E, F or U) and reads too faint, an
    ordinary star looks infrared-bright.  Such a star is recognised by flat WISE colours: W2 - W3 has no excess in it."""
    return p["ph_qual"].str[2].isin(list("DEFU")) & (p["k_m"] - p["w2mpro"] > 0.25) & (p["w2mpro"] - p["w3mpro"] < 0.15)


def run() -> pd.DataFrame:
    checks = autovet.load_checks()
    cen = pd.read_csv(centroid.OUT).set_index("source_id")
    known = json.loads(KNOWN.read_text()) if KNOWN.exists() else {}
    cands = {}
    for p in sorted((autovet.ROOT / "results" / "units").glob("A-*.json")):
        r = json.loads(p.read_text())
        cands.update({int(c["source_id"]): dict(c, unit=r["unit_id"]) for c in r.get("candidates", [])})
    aw = {s: min(r["evidence"]["allwise"], key=lambda x: x["sep"]) for s, r in checks.items() if r["evidence"]["allwise"]}

    ctrl = [s for s, r in checks.items() if r["kind"] == "control" and r["status"] == "pass" and s in cen.index and s in aw]
    model, controls, sky99 = {}, {}, {}
    for b in (3, 4):
        c = cen.loc[ctrl].assign(snr=[aw[s][f"w{b}snr"] or 0 for s in ctrl]).dropna(subset=[f"w{b}_dra"])
        model[b] = error_model(c["snr"].to_numpy(float), c[[f"w{b}_dra", f"w{b}_ddec"]].to_numpy())
        good = c[c["snr"] > 5]
        controls[b] = good["snr"].to_numpy(float), good[[f"w{b}_dra", f"w{b}_ddec"]].to_numpy()
        sky99[b] = float(c[f"w{b}_sky_rms"].quantile(0.95))
    print("position error model per band (a, b, 97 % radius):", {k: np.round(v, 2).tolist() for k, v in model.items()})
    print("planted swarms after the position check:", planted_loss(model, controls))

    rows = []
    for sid, c in cands.items():
        r = checks.get(sid)
        if r is None or r["status"] not in ("pass", "fail"):
            continue
        row = {"source_id": sid, "unit": c["unit"], "rules": r["status"], "failed": ";".join(r["failed"]), "place": "not_measured"}
        if sid in cen.index and sid in aw:
            m, best = cen.loc[sid], []
            for b in (3, 4):
                chi, snr = c[f"chi_W{b}"], aw[sid][f"w{b}snr"] or 0
                if chi == chi and chi >= 5 and snr >= 3 and np.isfinite(m[f"w{b}_dra"]):
                    best.append(dict(locate(m[f"w{b}_dra"], m[f"w{b}_ddec"], snr, excess_share(chi, snr), model[b]), band=f"W{b}",
                                     cloudy=bool(m[f"w{b}_sky_rms"] > sky99[b])))
            if best:  # an offset in either band decides; otherwise the tighter band
                best.sort(key=lambda x: (x["place"] != "off_star", x["excess_offset_max"]))
                row.update(best[0])
        ev = r["evidence"]
        nn = nearest_neighbour(ev, sid)
        row["neighbour_sep"] = nn
        row["restored"] = bool(r["status"] == "fail" and set(r["failed"]) <= NEIGHBOUR_RULES and row["place"] == "on_star"
                               and nn is not None and nn > 2 * row["excess_offset_max"])
        k = known.get(str(sid), {})
        f = c["swarm_fit"]["f"]
        dM = c["optical_dM"]
        row.update({"young": ";".join(k.get("young", [])), "published_excess": ";".join(k.get("excess", [])),
                    "type": ";".join(k.get("type", [])), "f": f, "chi": max(c["chi_W3"], c["chi_W4"] if c["chi_W4"] == c["chi_W4"] else 0),
                    "bp_rp": c["bp_rp"], "dist_pc": c["dist_pc"], "dust_T_K": c["dust_fit"]["T_dust_K"], "optical_dM": dM,
                    "debris_like": bool(f < F_TESTED and c["dust_fit"]["T_dust_K"] < 300),
                    # a grey swarm must dim the star by -2.5 log10(1 - f); 0.6 mag is twice the usual spread of the sequence
                    # far more dimming than the heat allows: white and brown dwarfs, subdwarfs, edge-on discs
                    "too_dim": bool(dM is not None and dM + 2.5 * np.log10(1 - f) > 1.0),
                    "dimming_missing": bool(dM is not None and -2.5 * np.log10(1 - f) - dM > 0.6)})
        rows.append(row)
    d = pd.DataFrame(rows)
    phot = pd.read_csv(PHOTOMETRY)
    d["bad_ks"] = d["source_id"].isin(phot.loc[bad_ks(phot), "source_id"])
    alive = ((d["rules"] == "pass") & (d["place"] != "off_star")) | d["restored"]
    alive &= ~d["bad_ks"]
    natural = (d["young"] != "") | (d["published_excess"] != "") | (d["type"] != "") | d["debris_like"] | d["dimming_missing"] \
        | d["too_dim"] | (d["cloudy"] == True)  # noqa: E712
    d["tier"] = np.select([~alive, alive & ~natural & (d["place"] == "on_star"), alive & ~natural], ["out", "1", "2"], "3")
    return d.sort_values(["tier", "chi"], ascending=[True, False])


def write_vetting(d: pd.DataFrame):
    path = autovet.ROOT / "results" / "vetting.json"
    vetting = json.loads(path.read_text())
    today = dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%d")
    for r in d.itertuples():
        cur = vetting.get(str(r.source_id), {})
        if cur and not str(cur.get("checked_by", "")).startswith("pipeline.track_a."):
            continue
        if r.bad_ks:
            v = {"status": "rejected", "reason":
                 "Bad input: the 2MASS Ks magnitude used to predict the star's infrared light failed (quality flag D, E, F or U) and is "
                 "too faint. The WISE colours W2 - W3 are those of a bare star, so there is no excess in W3."}
        elif r.rules == "pass" and r.place == "off_star":
            v = {"status": "rejected", "reason":
                 f"Image position check: the {r.band} light is centred {r.shift:.1f}\" from the star ({r.shift_sigma:.1f} sigma), which puts the "
                 f"source of the excess about {r.excess_offset:.1f}\" away. The excess is not the star's; most likely a background galaxy."}
        elif r.restored:
            v = {"status": "needs_followup", "reason":
                 f"Restored: rejected earlier only for a neighbour (nearest {r.neighbour_sep:.1f}\"), but the {r.band} image puts the excess "
                 f"within {r.excess_offset_max:.1f}\" of the star, so the neighbour is not its source. Rank tier {r.tier} (screen.py)."}
        elif str(cur.get("checked_by", "")).startswith("pipeline.track_a.screen"):  # an earlier run said otherwise: undo it
            v = {"status": "needs_followup" if r.rules == "pass" else "rejected", "reason":
                 "Bulk rules: " + (f"rejected ({r.failed})" if r.failed else "passed") + ". The image position check does not change that."}
        else:
            continue
        vetting[str(r.source_id)] = {**v, "checked_by": "pipeline.track_a.screen v2", "date": today}
    path.write_text(json.dumps(vetting, indent=1) + "\n")


def main():
    d = run()
    d.to_csv(OUT, index=False)
    write_vetting(d)
    print(pd.crosstab(d["rules"], d["place"]).to_string())
    print("restored:", int(d["restored"].sum()), "| tiers:", d["tier"].value_counts().to_dict())


if __name__ == "__main__":
    main()
