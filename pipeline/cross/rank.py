"""Cross-match, step 4: one line per short-listed star with the ordinary explanation found, if any.

Reads results/cross/{pairs.csv,followup.json,motions.csv} and writes ranked.csv.  Rules, first match wins:
  known_binary_or_cv  VSX, Ritter & Kolb or Gaia list it as an eclipsing or cataclysmic binary
  known_young_star    VSX lists it as a young star
  close_pair_likely   the same period under a day in two ZTF filters, away from daily aliases
  old_metal_poor      still too faint in G - Ks, and moving across the sky faster than 100 km/s
  hidden_blue_light   too faint in BP - RP but normal in G - Ks (< 3 sigma), as with an unseen white dwarf
  young_region        at least five other strong infrared-excess stars within 5 deg and 15 % in distance
  known_rotator       VSX or Gaia put the variability down to rotation, spots or pulsation
  marginal            every signal is below its own search's threshold
  open                none of the above.  Not a detection: it still needs images, spectra and a literature check

Stars examined one by one get two more columns, deep_verdict and deep_reason, from results/cross/deep_vetting.json, which is
written by hand.

  python -m pipeline.cross.rank
"""
from __future__ import annotations

import json
import pathlib

import numpy as np
import pandas as pd

ROOT = pathlib.Path(__file__).resolve().parents[2]
OUT = ROOT / "results" / "cross"
EXPLAINED = {"known_binary_or_cv", "known_young_star", "close_pair_likely", "old_metal_poor", "hidden_blue_light",
             "young_region", "known_rotator", "marginal"}


def common_period(ztf: dict, min_power: float = 0.25) -> float | None:
    """A period under a day shared by two filters (factor 2 allowed), not within 1 % of a daily alias."""
    p = [v["period_d"] for v in ztf.values() if isinstance(v, dict) and v.get("power", 0) >= min_power]
    for i, a in enumerate(p):
        for b in p[i + 1:]:
            alias = min(abs(a * k - 1) for k in (1, 2, 3, 4))
            if a < 0.9 and alias > 0.01 and min(abs(a / b / f - 1) for f in (0.5, 1, 2)) < 1e-3:
                return max(a, b)
    return None


def n_young_neighbours(ir: pd.DataFrame, ra: float, dec: float, dist: float) -> int:
    r = np.radians
    cos = np.sin(r(ir.dec)) * np.sin(r(dec)) + np.cos(r(ir.dec)) * np.cos(r(dec)) * np.cos(r(ir.ra - ra))
    near = (cos > np.cos(r(5))) & (np.abs(ir.dist_pc / dist - 1) < 0.15) & (cos < np.cos(r(1 / 3600)))
    return int((near & (ir.chi_W3 > 8) & (ir.bp_rp > 1)).sum())


def verdict(row: dict, f: dict, gaia_class: str | None, vtan: float | None, neighbours: int) -> str:
    vsx = " ".join(str(r.get("Type", "")).strip() for r in f["catalogues"]["vsx"].get("rows", []))
    parts = {t for s in vsx.replace("+", "/").replace("|", "/").split() for t in s.split("/")}
    cv = f["catalogues"]["ritter_kolb_cv"].get("n") or f.get("heasarc", {}).get("rittercv", {}).get("n")
    if cv or parts & {"EA", "EW", "EB", "E", "WD", "NL", "UG", "DQ", "AM"} or gaia_class in ("ECL", "CV"):
        return "known_binary_or_cv"
    if parts & {"YSO", "TTS", "ISA", "INS"} or gaia_class == "YSO":
        return "known_young_star"
    if common_period(f.get("ztf", {})):
        return "close_pair_likely"
    ct = f.get("colour_test") or {}
    if "FAINT" in row["pair"]:
        gk = ct.get("dM_sig_gk")
        if gk is not None and gk < 3:
            return "hidden_blue_light"
        if gk is not None and vtan is not None and vtan > 100:
            return "old_metal_poor"
    elif neighbours >= 5:
        return "young_region"
    if parts & {"ROT", "RS"} or gaia_class in ("SOLAR_LIKE", "RS", "DSCT|GDOR|SXPHE"):
        # rotation explains the dimming, not a strong infrared excess
        if not row["strong_IR"]:
            return "known_rotator"
    if not any(row[f"strong_{c}"] for c in row["pair"].split("+")):
        return "marginal"
    return "open"


def main():
    p = pd.read_csv(OUT / "pairs.csv", dtype={"source_id": str})
    fu = json.loads((OUT / "followup.json").read_text())
    checks = json.loads((OUT / "checks.json").read_text())
    vt = pd.read_csv(OUT / "motions.csv", dtype={"source_id": str}).set_index("source_id")["vtan_kms"].to_dict()
    ir = pd.read_csv(ROOT / "results" / "catalogue" / "ir_excess.csv")
    rows = []
    for i, g in p.groupby("source_id", sort=False):
        r = g.iloc[0].to_dict()
        if i not in fu:
            continue
        r["pair"] = "+".join(k for k in ("IR", "FAINT", "DIP") if any(k in x for x in g["pair"]))
        cls = checks.get(i, {}).get("gaia_vari_class")
        nb = n_young_neighbours(ir, r["ra"], r["dec"], 1000 / r["parallax"])
        ct = fu[i].get("colour_test") or {}
        rows.append({"source_id": i, "pair": r["pair"], "expected_by_chance": r["expected_by_chance"],
                     "verdict": verdict(r, fu[i], cls, vt.get(i), nb), "ra": r["ra"], "dec": r["dec"],
                     "dist_pc": round(1000 / r["parallax"], 1), "bp_rp": r["bp_rp"], "chi_W3": r["chi_W3"], "chi_W4": r["chi_W4"],
                     "dM_sig": r["dM_sig"], "dM_sig_gk": ct.get("dM_sig_gk"), "chi_W3_gk": ct.get("chi_W3_gk"),
                     "skew": r["skew"], "range_mag": r["range"], "period_d": common_period(fu[i].get("ztf", {})),
                     "vtan_kms": vt.get(i), "young_neighbours": nb, "gaia_class": cls,
                     "vsx": "; ".join(f"{x['Name'].strip()} ({x['Type'].strip()})" for x in fu[i]["catalogues"]["vsx"].get("rows", [])
                                      if {"Name", "Type"} <= set(x)),
                     "ritter_kolb": "; ".join(x["Name"].strip() for x in fu[i]["catalogues"]["ritter_kolb_cv"].get("rows", []) if "Name" in x)})
    d = pd.DataFrame(rows).sort_values("expected_by_chance")
    deep = json.loads((OUT / "deep_vetting.json").read_text())
    for c in ("deep_verdict", "deep_reason"):
        d[c] = [deep.get(i, {}).get(c) for i in d["source_id"]]
    d.to_csv(OUT / "ranked.csv", index=False)
    print(d.groupby(["pair", "verdict"]).size())
    print(d[d.verdict == "open"].drop(columns=["ra", "dec", "vsx", "ritter_kolb"]).to_string(index=False))
    print(d.head(12)[["source_id", "pair", "expected_by_chance", "verdict", "vsx"]].to_string(index=False))


if __name__ == "__main__":
    main()
