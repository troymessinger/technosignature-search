"""Upper limits on the fraction of nearby stars hosting a swarm, valid with candidates still in the sample.

For a hosting fraction p, the expected number of hosts that end up as unrejected candidates is
    mu(p) = p * sum_u  n_u * R_u(T_rad, f) * P_pass_u
  n_u       clean stars analysed in unit u (results/units/<u>.json limits.n_stars)
  R_u       injection-recovery fraction for a swarm of covering fraction f at T_rad (unit JSON), i.e. how
            often a host would have been flagged as a >= 5 sigma candidate at all
  P_pass_u  fraction of the unit's random control stars that pass the same automated vetting rules
            (pipeline/track_a/autovet.py), i.e. how often a host would have survived vetting
Every unrejected candidate (passed or still pending) is treated as a possible host, as long as its fitted
covering fraction is within a factor 3 of f (a >= 5 sigma excess pins f to well within that).  With k such
candidates, the 95 % upper limit is p < mu95(k) / N_eff, with mu95 the classical Poisson upper limit.

Conservative choices: P_pass is replaced by its pooled 95 % lower bound scaled per unit; units whose controls
have not been checked yet count with P_pass = 0; R is the injection result at T_arr = 250 K only.
"""
from __future__ import annotations

import json
import math
import pathlib

import numpy as np
from scipy import stats

ROOT = pathlib.Path(__file__).resolve().parents[2]
F_FACTOR = 3.0


def poisson_upper(k: int, cl: float = 0.95) -> float:
    return float(stats.chi2.ppf(cl, 2 * k + 2) / 2.0)


def wilson_lower(k: int, n: int, z: float = 1.645) -> float:
    if n == 0:
        return 0.0
    p = k / n
    d = 1 + z * z / n
    c = p + z * z / (2 * n)
    s = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n))
    return max(0.0, (c - s) / d)


def compute(units: list[dict], checks: dict[int, dict], vetting: dict | None = None) -> dict:
    ok = [u for u in units if u.get("status") == "ok" and u.get("injection_recovery")]
    if not ok:
        return {}
    inj0 = ok[0]["injection_recovery"]
    f_inj, T_rad = inj0["f_injected"], inj0["T_rad_grid_K"]
    ctrl = {}
    for r in checks.values():
        if r["kind"] == "control" and r["status"] in ("pass", "fail"):
            ctrl.setdefault(r["unit"], []).append(r["status"] == "pass")
    n_c = sum(len(v) for v in ctrl.values())
    k_c = sum(sum(v) for v in ctrl.values())
    pooled = k_c / n_c if n_c else 0.0
    scale = wilson_lower(k_c, n_c) / pooled if pooled > 0 else 0.0

    n_eff = np.zeros((len(T_rad), len(f_inj)))
    n_raw = np.zeros_like(n_eff)
    units_with_controls = 0
    for u in ok:
        rec = np.asarray(u["injection_recovery"]["recovered_fraction"])
        n = u["limits"]["n_stars"]
        n_raw += n * rec
        c = ctrl.get(u["unit_id"], [])
        if c:
            units_with_controls += 1
            n_eff += n * rec * (sum(c) / len(c)) * scale

    cands, rejected, n_pending = [], 0, 0
    for u in units:
        for c in u.get("candidates", []):
            r = checks.get(int(c["source_id"]))
            st = r["status"] if r else "pending"
            if st == "fail":
                rejected += 1
                continue
            n_pending += st == "pending"
            cands.append(c["swarm_fit"]["f"])
    cf = np.asarray(cands)
    k = [[int((cf * F_FACTOR >= f).sum()) for f in f_inj] for _ in T_rad]
    lim = [[(poisson_upper(k[i][j]) / n_eff[i, j]) if n_eff[i, j] > 0 else None for j in range(len(f_inj))]
           for i in range(len(T_rad))]
    return {
        "method": "p95 = mu95(k) / sum_u n_u R_u P_pass_u (pipeline/track_a/limits.py)",
        "T_rad_grid_K": T_rad, "f": f_inj, "T_arr_K": inj0["T_arr_K"],
        "units": len(ok), "units_with_checked_controls": units_with_controls,
        "controls_checked": n_c, "controls_passing": k_c, "control_pass_fraction": round(pooled, 4),
        "control_pass_fraction_95pct_lower": round(pooled * scale, 4),
        "candidates": sum(len(u.get("candidates", [])) for u in units), "candidates_rejected_auto": rejected,
        "candidates_pending": n_pending,
        "k_possible_hosts_by_Trad_and_f": k,
        "n_detectable_before_vetting_by_Trad_and_f": np.round(n_raw).astype(int).tolist(),
        "n_effective_by_Trad_and_f": np.round(n_eff, 1).tolist(),
        "hosting_fraction_95pct_upper_limit_by_Trad_and_f": lim,
    }


def load_checks(path: pathlib.Path | None = None) -> dict[int, dict]:
    path = path or ROOT / "results" / "vetting_auto" / "bulk_checks.jsonl"
    if not path.exists():
        return {}
    out = {}
    for line in path.read_text().splitlines():
        if line.strip():
            r = json.loads(line)
            out[int(r["source_id"])] = {k: r[k] for k in ("source_id", "kind", "unit", "status")}
    return out
