"""ON/OFF swap test, step 2: do one-scan signals favour the target stars?

  python -m pipeline.track_r.onoff_stats             # writes results/radio_onoff/summary.json and SUMMARY.md

Rules fixed before any OFF-role count was seen (docs/track-r-onoff.md):

* Count, per scan, events seen in that scan only and quiet in the other five.  Leave out coarse channels that are
  flooded with interference in any scan, and frequencies that recur (within 2 kHz) in two or more other cadences in
  either role.  Both cuts treat ON and OFF alike.
* The contrast of a cadence is sum(x_i * n_i), with x = +1 for ON and -1 for OFF after removing the part that a
  steady rise or fall of interference during the cadence would produce.  Each cadence is weighted by 1 / (1 + its
  total count), so a few noisy sessions cannot decide the answer.
* Under "no preference", reversing a cadence in time turns ON into OFF and only flips the sign of its contrast.
  The p-value comes from random sign flips of whole cadences (events within a cadence are not independent).
* Primary test: cadences whose OFF scans are blank-sky positions.  A hint worth following up (never a detection)
  needs one-sided p < 0.01 toward the star, and p < 0.05 when only the four middle scans are compared.
  Everything else is secondary.
"""
from __future__ import annotations

import bisect
import json
import sys

import numpy as np

from pipeline.track_r import limits, onoff, run

N_FLIP = 100_000
N_SIM = 2000
P_HINT = 0.01
P_INNER = 0.05
ON = np.array([1.0, -1.0] * 3)
_T = np.arange(6) - 2.5
X_DETREND = ON - _T * (ON @ _T) / (_T @ _T)      # ON-OFF contrast, blind to a constant and to a linear trend
# The first and last scan have a neighbour on one side only, so interference is vetoed less often there.  A trend acts
# more strongly on those two scans, which X_DETREND does not fully remove.  This contrast leaves them out and is
# blind to a trend across the four middle scans; it is noisier, so it serves as a check on a small primary p-value.
X_INNER = np.array([0.0, -1.0, 3.0, -3.0, 1.0, 0.0])


def load():
    return [json.loads(p.read_text()) for p in sorted(onoff.OUT.glob("R-[0-9]*.json"))]


def off_kind(r) -> str:
    """'blank' if any OFF scan is an offset position named <target>_OFF, else 'star' (all are other stars)."""
    return "blank" if any("OFF" in s["source"].upper() for s, on in zip(r["scans"], r["on_mask"]) if not on) \
        else "star"


def recurrent(units):
    """Set of (unit index, event index) whose frequency recurs in >= RFI_RECUR_STARS other cadences, any role."""
    ev = sorted((e[3], u, i) for u, r in enumerate(units) for i, e in enumerate(r["events"]))
    fs = [e[0] for e in ev]
    w = limits.RFI_RECUR_KHZ / 1e3
    out = set()
    for f, u, i in ev:
        near = ev[bisect.bisect_left(fs, f - w): bisect.bisect_right(fs, f + w)]
        if len({units[v]["target"].upper() for _, v, _ in near} - {units[u]["target"].upper()}) \
                >= limits.RFI_RECUR_STARS:
            out.add((u, i))
    return out


def counts(units, rec=frozenset(), keep=lambda e: e["one_scan"]):
    """(n_units, 6) event counts per scan, without interference-flooded coarse channels and `rec` events."""
    n = np.zeros((len(units), 6))
    for u, r in enumerate(units):
        dense = {c["coarse"] for c in r["coarse"] if c["dense"]}
        for i, row in enumerate(r["events"]):
            e = dict(zip(r["event_fields"], row))
            if e["coarse"] not in dense and (u, i) not in rec and keep(e):
                n[u, e["scan"]] += 1
    return n


def statistic(n, x=X_DETREND):
    return float(((n @ x) / (1 + n.sum(axis=1))).sum())


def flip_test(n, x=X_DETREND, seed=0, n_flip=N_FLIP):
    """(statistic, one-sided p toward ON, two-sided p) from random sign flips of whole cadences."""
    d = (n @ x) / (1 + n.sum(axis=1))
    d = d[d != 0]
    t = float(d.sum())
    if not d.size:
        return 0.0, 1.0, 1.0
    rng = np.random.default_rng(seed)
    null = np.concatenate([(rng.integers(0, 2, (b, d.size)) * 2 - 1) @ d
                           for b in [2000] * (n_flip // 2000)])
    eps = 1e-9 * max(1.0, abs(t))
    return t, float((1 + (null >= t - eps).sum()) / (1 + null.size)), \
        float((1 + (np.abs(null) >= abs(t) - eps).sum()) / (1 + null.size))


def excess_limit(n, seed=0, n_sim=N_SIM):
    """95 % upper limit on extra one-scan events per ON scan: the smallest added Poisson rate whose statistic
    would exceed the observed one in 95 % of simulated surveys (observed counts, cadences randomly reversed)."""
    rng = np.random.default_rng(seed)
    t_obs = statistic(n)
    on = ON > 0

    def power(lam):
        c = 0
        for _ in range(n_sim):
            m = np.where(rng.integers(0, 2, (len(n), 1)) == 1, n[:, ::-1], n)
            m = m + rng.poisson(lam, n.shape) * on
            c += statistic(m) > t_obs
        return c / n_sim
    hi = 0.05
    while power(hi) < 0.95:
        hi *= 2
        if hi > 1e4:
            return None
    lo = 0.0
    for _ in range(9):
        mid = (lo + hi) / 2
        lo, hi = (lo, mid) if power(mid) >= 0.95 else (mid, hi)
    return round(hi, 4)


def describe(n):
    t, p1, p2 = flip_test(n)
    on, off = n[:, ::2].sum(), n[:, 1::2].sum()
    return {"cadences": len(n), "cadences_with_events": int((n.sum(axis=1) > 0).sum()),
            "on_events": int(on), "off_events": int(off), "per_scan": n.sum(axis=0).astype(int).tolist(),
            "cadences_more_on": int((n[:, ::2].sum(axis=1) > n[:, 1::2].sum(axis=1)).sum()),
            "cadences_more_off": int((n[:, ::2].sum(axis=1) < n[:, 1::2].sum(axis=1)).sum()),
            "statistic": round(t, 3), "p_toward_star": round(p1, 5), "p_two_sided": round(p2, 5)}


def recovery(units):
    out = {}
    for r in units:
        inj = r["one_scan_injection"]
        if not inj:
            continue
        for k, v in inj["found"].items():
            o = out.setdefault(k, {"on": [0, 0], "off": [0, 0]})
            for i, f in enumerate(v):
                role = o["on" if r["on_mask"][i] else "off"]
                role[0] += f
                role[1] += inj["injected_per_scan"]
    return out


def reproduces_first_search(units):
    """The ON role must give the same events as the stored r0.2.0 results of the original search."""
    same, differ = 0, []
    for r in units:
        p = run.OUT / f"{r['unit']}.json"
        if not p.exists():
            continue
        old = json.loads(p.read_text())
        if old["provenance"]["track_r_version"] != r["provenance"]["track_r_version"]:
            continue
        new = sum(c["events"]["on"] for c in r["coarse"])
        if new == old["counts"]["events"]:
            same += 1
        else:
            differ.append([r["unit"], old["counts"]["events"], new])
    return {"same": same, "differ": differ}


def analyse(units):
    kinds = np.array([off_kind(r) for r in units])
    rec = recurrent(units)
    n = counts(units, rec)
    blank, star = kinds == "blank", kinds == "star"
    prim = describe(n[blank])
    prim["excess_per_on_scan_upper95"] = excess_limit(n[blank])
    sub = {
        "OFF scans on other stars": n[star],
        "all cadences": n,
        "blank OFF, recurring frequencies kept": counts(units, keep=lambda e: e["one_scan"])[blank],
        "blank OFF, found by summed power": counts(units, rec, lambda e: e["one_scan"] and e["trigger"] == "sum")[blank],
        "blank OFF, found by two brightest integrations":
            counts(units, rec, lambda e: e["one_scan"] and e["trigger"] == "top2")[blank],
        "blank OFF, drifting (|drift| >= 0.02 Hz/s)":
            counts(units, rec, lambda e: e["one_scan"] and abs(e["drift_hz_s"]) >= 0.02)[blank],
        "blank OFF, signal may repeat in its own role": counts(units, rec, lambda e: True)[blank],
    }
    plain, inner = flip_test(n[blank], ON), flip_test(n[blank], X_INNER)
    return {
        "units": len(units), "events_total": sum(len(r["events"]) for r in units),
        "dense_channels": sum(c["dense"] for r in units for c in r["coarse"]),
        "channels": sum(len(r["coarse"]) for r in units), "recurrent_events": len(rec),
        "primary": prim, "primary_without_trend_correction": {"p_toward_star": plain[1], "p_two_sided": plain[2]},
        "primary_middle_scans_only": {"p_toward_star": inner[1], "p_two_sided": inner[2]},
        "hint": prim["p_toward_star"] < P_HINT and inner[1] < P_INNER, "p_hint": P_HINT, "p_middle_scans": P_INNER,
        "secondary": {k: describe(v) for k, v in sub.items()},
        "one_scan_injection_recovery": recovery(units),
        "check_against_first_search": reproduces_first_search(units)}


def main():
    units = load()
    if not units:
        sys.exit("no units in results/radio_onoff")
    s = analyse(units)
    (onoff.OUT / "summary.json").write_text(json.dumps(s, indent=1) + "\n")
    p = s["primary"]
    L = ["# Do one-scan radio signals favour the target stars?", "",
         "Swap test of the Breakthrough Listen cadences (docs/track-r-onoff.md). **Nothing here is a detection.**", "",
         f"{s['units']} cadences. Primary test: p = {p['p_toward_star']} toward the star "
         f"(a hint needs p < {P_HINT}), and p = {s['primary_middle_scans_only']['p_toward_star']:.4f} with the four "
         f"middle scans only (a hint needs p < {P_INNER}). Hint: {'yes' if s['hint'] else 'no'}.", "",
         "| sample | cadences | ON events | OFF events | p toward star | p two-sided |", "|---|---|---|---|---|---|"]
    for k, v in {"PRIMARY: blank OFF positions": p, **s["secondary"]}.items():
        L.append(f"| {k} | {v['cadences']} | {v['on_events']} | {v['off_events']} | {v['p_toward_star']} | "
                 f"{v['p_two_sided']} |")
    (onoff.OUT / "SUMMARY.md").write_text("\n".join(L) + "\n")
    print("\n".join(L))


if __name__ == "__main__":
    main()
