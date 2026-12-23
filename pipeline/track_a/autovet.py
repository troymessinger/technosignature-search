"""Bulk automatic vetting of Track A candidates, and of a random control sample of ordinary stars.

Every target gets the same fixed rules, so the fraction of control stars that pass tells us how often a
real swarm host would have survived vetting.  That fraction goes into the upper limits
(pipeline/track_a/limits.py).  Strict rejection is therefore safe only for rules that look at the surroundings: they hit
control stars as often as swarm hosts.  A rule that reacts to the swarm itself never shows up in the controls and makes the
limits too strong, as the W1-W2 rule did up to version 3.  pipeline/blindtest tests for that.

About half of the control stars fail too.  "Rejected" means that a neighbour could supply the excess, not that it does.

Rules (a target fails if any applies; every reason names the source and separation so a person can check it):
  crowded           >= 3 other Gaia sources within 12" (the W4 beam), or >= 6 optical catalogue sources
  gaia_neighbour    another Gaia source within 6.5" (the W3 beam), any brightness
  ir_neighbour      another AllWISE source within 12", or AllWISE says the profile fit used > 1 component
  galaxy_in_beam    an extended Pan-STARRS1 source (i < 21.5, iPSF - iKron > 0.05), a 2MASS extended source, or a
                    Gaia DR3 galaxy/quasar classification (classlabel_dsc_joint) within 12"
  known_object      Gaia DR3 variability class YSO for the target, or a Milliquas AGN/QSO within 6"
  poor_psf_fit      AllWISE W3 or W4 profile-fit reduced chi2 > 3 (extended or blended in the band)
  ir_position       the CatWISE2020 source sits > 1.5" from the star's position at the CatWISE epoch, or shares
                    less than half of its proper motion (pipeline/track_a/ir_motion.py)

Warning only (kept in the reason, never a rejection):
  red_w1w2          AllWISE W1 - W2 >= 0.8.  Up to version 3 this rejected the target as AGN-like, but warm circumstellar
                    material, a swarm included, makes the same colour: the blind signal test lost 186 of 784 planted
                    swarms to it, mostly the largest.  Real AGN are still caught by the other rules.

Pan-STARRS objects brighter than i = 16 within 6" are treated as fragments of the (bright, nearby) target star.

Optical catalogue: Pan-STARRS1 DR2 (MAST TAP) for dec > -30, otherwise none (recorded as catalogue "none"; the
Gaia, AllWISE and 2MASS rules still apply).  Pan-STARRS covers the Galactic plane, where Legacy Survey DR10 has
almost no coverage.  The DR10 catalogue was not usable from Actions on 2026-12-15 (NOIRLab Data Lab TAP returned
database pool errors and the viewer's cat.json returned an HTML page), so it is not used at all, which keeps the
rules identical for every target.

A target whose required checks failed (archive down, HTML error page) is saved as "pending" with no
verdict and is retried on the next run, so an outage never leaves an error-only record behind.  SIMBAD is
recorded when it answers but is not a rule, because it has been unreachable from Actions since 2026-12-09
and a rule that only sometimes runs would treat candidates and controls differently.

Passing every rule is not "survives": cautions.md still asks for SPHEREx, literature and variability
checks.  Passing candidates are recorded as needs_followup and count as possible signals in the limits.

  python -m pipeline.track_a.autovet --controls-only            # draw the control sample for new units
  python -m pipeline.track_a.autovet --max 400                  # check up to 400 targets not yet done
"""
from __future__ import annotations

import argparse
import concurrent.futures as cf
import datetime as dt
import io
import json
import math
import pathlib
import re
import time

import numpy as np
import pandas as pd
import requests

from pipeline.track_a import analysis, ir_motion, query
from pipeline.track_d import tap as irsa_tap

VERSION = 5  # 5: AllWISE positions are compared at the AllWISE epoch; 4: a red W1-W2 colour is a warning, not a rejection (blind_tests/track-a-1)
SAME_EVIDENCE_AS = {3, 4}  # older versions whose saved evidence holds everything the current rules read
ROOT = pathlib.Path(__file__).resolve().parents[2]
OUT = ROOT / "results" / "vetting_auto"
CHECKS = OUT / "bulk_checks.jsonl"
CONTROLS = OUT / "controls.csv"
GAIA_TAP = "https://gea.esac.esa.int/tap-server/tap"
PS1_TAP = "https://mast.stsci.edu/vo-tap/api/v0.1/ps1dr2/sync"
HEASARC_TAP = "https://heasarc.gsfc.nasa.gov/xamin/vo/tap/sync"
SIMBAD_TAP = "https://simbad.cds.unistra.fr/simbad/sim-tap/sync"

R_W4, R_W3, R_MATCH = 12.0, 6.5, 1.5  # arcsec
N_GAIA_CROWDED, N_OPT_CROWDED = 3, 6
GAIA_TOTAL_SOURCES = 1_811_709_771  # gaiadr3.gaia_source rows; random_index runs 0..N-1
ALLWISE_EPOCH, GAIA_EPOCH = 2010.5, 2016.0
CONTROL_FRACTION = 0.01  # random_index cut for the control query (about 60 input rows per unit)
CONTROLS_PER_UNIT = 6
REQUIRED = ("gaia", "allwise", "xsc", "catwise", "milliquas", "optical")


# ---------------------------------------------------------------- archive access

def _sep(ra1, dec1, ra2, dec2):
    d1, d2 = np.radians(dec1), np.radians(dec2)
    c = np.sin(d1) * np.sin(d2) + np.cos(d1) * np.cos(d2) * np.cos(np.radians(np.asarray(ra2) - np.asarray(ra1)))
    return np.degrees(np.arccos(np.clip(c, -1, 1))) * 3600.0


def _votable_df(text: str) -> pd.DataFrame:
    from astropy.io.votable import parse_single_table
    from astropy.io.votable.exceptions import VOTableSpecWarning  # noqa: F401  (import check)
    if 'value="ERROR"' in text:
        import re
        raise RuntimeError("TAP error: " + " ".join(re.findall(r'value="ERROR">(.*?)<', text, re.S))[:300])
    return parse_single_table(io.BytesIO(text.encode())).to_table().to_pandas()


def sync_votable(url: str, q: str, retries: int = 3) -> pd.DataFrame:
    last = None
    for attempt in range(retries):
        try:
            r = requests.post(url, data={"REQUEST": "doQuery", "LANG": "ADQL", "QUERY": q,
                                         "RESPONSEFORMAT": "votable", "FORMAT": "votable"}, timeout=120)
            if r.ok and "<VOTABLE" in r.text[:2000]:
                return _votable_df(r.text)
            last = RuntimeError(f"HTTP {r.status_code}, not a VOTable")
        except (requests.RequestException, ValueError) as e:
            last = e
        time.sleep(5 * (attempt + 1))
    raise RuntimeError(f"{url}: {last}")


LABEL_Q = {
    "gal_label": "SELECT source_id, classlabel_dsc_joint AS v FROM gaiadr3.galaxy_candidates WHERE source_id IN ({ids})",
    "qso_label": "SELECT source_id, classlabel_dsc_joint AS v FROM gaiadr3.qso_candidates WHERE source_id IN ({ids})",
    "vari_class": "SELECT source_id, best_class_name AS v FROM gaiadr3.vari_classifier_result WHERE source_id IN ({ids})",
}
# IRSA rejects JOIN ... ON CONTAINS and arithmetic inside CIRCLE (see track_d/query.py): WHERE join, literal radius.
IRSA_Q = {
    "allwise": "SELECT t.source_id AS target_id, a.designation, a.ra, a.dec, a.w1mpro, a.w2mpro, a.w3snr, a.w4snr, "
               "a.w3rchi2, a.w4rchi2, a.nb, a.ext_flg FROM allwise_p3as_psd AS a, TAP_UPLOAD.t AS t "
               "WHERE CONTAINS(POINT('ICRS', a.ra, a.dec), CIRCLE('ICRS', t.ra, t.dec, {r:.6f})) = 1",
    "xsc": "SELECT t.source_id AS target_id, x.designation, x.ra, x.dec, x.k_m_k20fe FROM fp_xsc AS x, TAP_UPLOAD.t AS t "
           "WHERE CONTAINS(POINT('ICRS', x.ra, x.dec), CIRCLE('ICRS', t.ra, t.dec, {r:.6f})) = 1",
    "catwise": "SELECT t.source_id AS target_id, c.source_name, c.ra, c.dec, c.pmra, c.pmdec, c.sigpmra, c.sigpmdec "
               "FROM catwise_2020 AS c, TAP_UPLOAD.t AS t "
               "WHERE CONTAINS(POINT('ICRS', c.ra, c.dec), CIRCLE('ICRS', t.ra, t.dec, {r:.6f})) = 1",
    "gaia_irsa": "SELECT t.source_id AS target_id, g.source_id, g.ra, g.dec, g.phot_g_mean_mag AS g_mag, g.pmra, "
                 "g.pmdec, g.pmra_error, g.pmdec_error FROM gaia_dr3_source AS g, TAP_UPLOAD.t AS t "
                 "WHERE CONTAINS(POINT('ICRS', g.ra, g.dec), CIRCLE('ICRS', t.ra, t.dec, {r:.6f})) = 1",
}
IRSA_RADIUS = {"allwise": R_W4, "xsc": R_W4, "catwise": 5.0, "gaia_irsa": R_W4}


def allwise_sep(t: dict, source: dict, ir_motion_evidence) -> float:
    """Separation (arcsec) of an AllWISE source from where the star was in 2010.5.  A star faster than 0.55"/yr is over 3"
    from its Gaia 2016 position by then and used to be rejected as its own neighbour."""
    pm = (ir_motion_evidence or {}).get("gaia_pm_masyr") if isinstance(ir_motion_evidence, dict) else None
    m = re.fullmatch(r"J(\d\d)(\d\d)(\d\d\.\d+)([+-])(\d\d)(\d\d)(\d\d\.\d+)", str(source.get("designation")))
    if not pm or not m or t.get("ra") is None:
        return source["sep"]
    h, mi, sec, sign, d, am, asec = m.groups()
    ra = 15 * (int(h) + int(mi) / 60 + float(sec) / 3600)
    dec = (int(d) + int(am) / 60 + float(asec) / 3600) * (-1 if sign == "-" else 1)
    years = (ALLWISE_EPOCH - GAIA_EPOCH) / 3.6e6
    return float(_sep(t["ra"] + pm[0] * years / math.cos(math.radians(t["dec"])), t["dec"] + pm[1] * years, ra, dec))


def _with_sep(df: pd.DataFrame, targets: pd.DataFrame) -> pd.DataFrame:
    if df.empty:
        return df.assign(sep=[])
    pos = targets.set_index("source_id")[["ra", "dec"]]
    t = pos.loc[df["target_id"].astype(np.int64)]
    return df.assign(sep=_sep(t["ra"].to_numpy(), t["dec"].to_numpy(), df["ra"].to_numpy(), df["dec"].to_numpy()))


def gaia_sync(q: str, retries: int = 4) -> pd.DataFrame:
    last = None
    for attempt in range(retries):
        try:
            r = requests.post(f"{GAIA_TAP}/sync", data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv",
                                                       "QUERY": q}, timeout=300)
            if r.ok and not r.text.lstrip().startswith("<"):
                return pd.read_csv(io.StringIO(r.text))
            last = f"HTTP {r.status_code}"
        except requests.RequestException as e:
            last = str(e)
        time.sleep(30 * (attempt + 1))
    raise RuntimeError(f"Gaia archive: {last}")


def fetch_gaia(targets: pd.DataFrame) -> pd.DataFrame:
    """Gaia DR3 sources within 12" from IRSA's copy of gaia_source (one upload query; the ESA archive aborts
    anonymous upload joins after 60 s), then galaxy/quasar/variability labels for all of them from the ESA
    archive by source_id.  If ESA is down the labels are marked unchecked and those targets stay pending."""
    up = targets[["source_id", "ra", "dec"]].reset_index(drop=True)
    df = irsa_tap.query(IRSA_Q["gaia_irsa"].format(r=R_W4 / 3600), upload=up, timeout_s=1800)
    df = _with_sep(df, targets)
    ids = sorted(set(df["source_id"].astype(np.int64)) | set(targets["source_id"].astype(np.int64)))
    try:
        for col, q in LABEL_Q.items():
            got = {}
            for i in range(0, len(ids), 400):
                lab = gaia_sync(q.format(ids=",".join(str(x) for x in ids[i:i + 400])))
                got.update(zip(lab["source_id"].astype(np.int64), lab["v"]))
            df[col] = [got.get(int(x)) for x in df["source_id"]]
        return df.assign(labels_checked=True)
    except Exception as e:
        print(f"ESA Gaia archive failed for labels ({e}); targets stay pending", flush=True)
        return df.assign(gal_label=None, qso_label=None, vari_class=None, labels_checked=False)


def fetch_irsa(name: str, targets: pd.DataFrame) -> pd.DataFrame:
    up = targets[["source_id", "ra", "dec"]].reset_index(drop=True)
    df = irsa_tap.query(IRSA_Q[name].format(r=IRSA_RADIUS[name] / 3600), upload=up, timeout_s=1800)
    return _with_sep(df, targets)


PS1_FRAGMENT_R, PS1_FRAGMENT_MAG = 6.0, 16.0
PS1_Q = ("SELECT objID, raMean, decMean, nDetections, iMeanPSFMag, iMeanKronMag FROM dbo.MeanObjectView "
         "WHERE CONTAINS(POINT('ICRS', raMean, decMean), CIRCLE('ICRS', {ra:.6f}, {dec:.6f}, {r:.6f})) = 1 "
         "AND nDetections > 2")


def ps1_sources(ra: float, dec: float, r: float = R_W4) -> list[dict] | None:
    if dec < -30:
        return None
    df = sync_votable(PS1_TAP, PS1_Q.format(ra=ra, dec=dec, r=r / 3600))
    df.columns = [c.lower() for c in df.columns]
    if df.empty:
        return None
    out = []
    for _, s in df.iterrows():
        psf, kron = s.get("imeanpsfmag"), s.get("imeankronmag")
        ok = psf is not None and kron is not None and np.isfinite(psf) and np.isfinite(kron) and psf > 0 and kron > 0
        ext = bool(ok and psf < 21.5 and psf - kron > 0.05)  # the usual PS1 star/galaxy separation
        sep = float(_sep(ra, dec, s["ramean"], s["decmean"]))
        # PS1 splits saturated stars into several bright "objects" within a few arcsec (often with extended
        # PSF-Kron colours); drop those fragments of the target instead of counting them as neighbours.
        if sep < PS1_FRAGMENT_R and (not ok or psf < PS1_FRAGMENT_MAG):
            continue
        out.append({"sep": round(sep, 2), "type": "EXT" if ext else "PSF", "i_psf": round(float(psf), 2) if ok else None})
    return out


def optical(ra: float, dec: float) -> dict:
    """Pan-STARRS1 DR2 where it covers the target (dec > -30), else none."""
    src = ps1_sources(ra, dec)
    if src is not None:
        return {"catalogue": "ps1_dr2", "sources": src}
    return {"catalogue": "none", "sources": []}


def milliquas(ra: float, dec: float) -> list[dict]:
    df = sync_votable(HEASARC_TAP, "SELECT * FROM milliquas WHERE CONTAINS(POINT('ICRS', ra, dec), "
                                   f"CIRCLE('ICRS', {ra:.6f}, {dec:.6f}, {6.0 / 3600:.6f})) = 1")
    df.columns = [c.lower() for c in df.columns]
    typ = next((c for c in ("broad_type", "type", "class", "classification") if c in df.columns), None)
    return [{"name": str(s.get("name")).strip(), "type": str(s[typ]).strip() if typ else "?",
             "sep": round(float(_sep(ra, dec, s["ra"], s["dec"])), 2)} for _, s in df.iterrows()]


def simbad(ra: float, dec: float) -> list[dict] | str:
    try:
        df = sync_votable(SIMBAD_TAP, "SELECT main_id, otype, ra, dec FROM basic WHERE CONTAINS(POINT('ICRS', ra, dec), "
                                      f"CIRCLE('ICRS', {ra:.6f}, {dec:.6f}, {15.0 / 3600:.6f})) = 1", retries=1)
        return [{"main_id": str(s["main_id"]), "otype": str(s["otype"]),
                 "sep": round(float(_sep(ra, dec, s["ra"], s["dec"])), 2)} for _, s in df.iterrows()]
    except Exception as e:
        return f"unavailable: {str(e)[:120]}"


# ---------------------------------------------------------------- rules

def assess(t: dict, ev: dict) -> dict:
    """t: source_id, ra, dec.  ev: evidence per check (lists of dicts, or an 'error: ...' string).
    Returns {"status": "pass"|"fail"|"pending", "failed": [...], "reasons": [...], "missing": [...], "warnings": [...]}."""
    missing = [k for k in REQUIRED if isinstance(ev.get(k), str) or k not in ev]
    if ev.get("gaia_labels_checked") is False:
        missing.append("gaia_labels")
    sid = int(t["source_id"])
    failed, reasons, warnings = [], [], []

    def fail(rule, why):
        if rule not in failed:
            failed.append(rule)
        reasons.append(why)

    gaia = ev.get("gaia") if isinstance(ev.get("gaia"), list) else []
    me = [g for g in gaia if int(g["source_id"]) == sid]
    nb = sorted([g for g in gaia if int(g["source_id"]) != sid], key=lambda g: g["sep"])
    if len(nb) >= N_GAIA_CROWDED:
        fail("crowded", f"{len(nb)} other Gaia DR3 sources within {R_W4:g}\" (nearest {nb[0]['sep']:.1f}\")")
    close = [g for g in nb if g["sep"] < R_W3]
    if close:
        g = close[0]
        mag = f"G={g['g_mag']:.1f}" if g.get("g_mag") is not None and np.isfinite(g["g_mag"]) else "no G mag"
        fail("gaia_neighbour", f"Gaia DR3 {g['source_id']} ({mag}) at {g['sep']:.1f}\", inside the W3 beam")
    for g in gaia:
        for col, what in (("gal_label", "galaxy"), ("qso_label", "quasar")):
            if str(g.get(col) or "").strip().lower() in (what,):
                who = "the target itself" if int(g["source_id"]) == sid else f"Gaia DR3 {g['source_id']} at {g['sep']:.1f}\""
                fail("galaxy_in_beam", f"{who} is classified {what} by Gaia DR3 DSC (joint)")
    if me and str(me[0].get("vari_class") or "").strip() == "YSO":
        fail("known_object", "Gaia DR3 variability classifier: YSO")

    aw = ev.get("allwise") if isinstance(ev.get("allwise"), list) else []
    aw = sorted((dict(a, sep=allwise_sep(t, a, ev.get("ir_motion"))) for a in aw), key=lambda a: a["sep"])
    if aw:
        tgt, others = aw[0], aw[1:]
        if tgt["sep"] > 3.0:  # nearest AllWISE source is not the star (should not happen for a candidate)
            others, tgt = aw, None
        if others:
            fail("ir_neighbour", f"AllWISE {others[0]['designation']} at {others[0]['sep']:.1f}\", inside the W4 beam")
        if tgt is not None:
            if (tgt.get("nb") or 1) > 1:
                fail("ir_neighbour", f"AllWISE {tgt['designation']} profile fit used nb={tgt['nb']} components")
            if tgt.get("w1mpro") is not None and tgt.get("w2mpro") is not None and tgt["w1mpro"] - tgt["w2mpro"] >= 0.8:
                warnings.append(f"AllWISE W1-W2 = {tgt['w1mpro'] - tgt['w2mpro']:.2f} >= 0.8: an AGN in the beam, a cool "
                                "companion or warm material around the star")
            bad = [(b, tgt.get(f"{b}rchi2")) for b in ("w3", "w4") if (tgt.get(f"{b}rchi2") or 0) > 3]
            if bad:
                fail("poor_psf_fit", "AllWISE profile-fit " + ", ".join(f"{b.upper()} rchi2 {v:.1f}" for b, v in bad))
    xsc = ev.get("xsc") if isinstance(ev.get("xsc"), list) else []
    if xsc:
        x = min(xsc, key=lambda x: x["sep"])
        fail("galaxy_in_beam", f"2MASS extended source {x['designation']} at {x['sep']:.1f}\"")
    opt = ev.get("optical") if isinstance(ev.get("optical"), dict) else None
    if opt and opt["sources"]:
        srcs = sorted(opt["sources"], key=lambda s: s["sep"])
        cat = {"ls_dr10": "Legacy DR10", "ps1_dr2": "Pan-STARRS1"}.get(opt["catalogue"], opt["catalogue"])
        rest = srcs[1:] if srcs[0]["sep"] < R_MATCH else srcs
        if len(rest) >= N_OPT_CROWDED:
            fail("crowded", f"{len(rest)} other {cat} sources within {R_W4:g}\"")
        ext = [s for s in rest if s["type"] not in ("PSF", "DUP")]
        if ext:
            fail("galaxy_in_beam", f"extended {cat} source (type {ext[0]['type']}) at {ext[0]['sep']:.1f}\"")
    mq = ev.get("milliquas") if isinstance(ev.get("milliquas"), list) else []
    if mq:
        fail("known_object", f"Milliquas {mq[0]['name']} (type {mq[0]['type']}) at {mq[0]['sep']:.1f}\"")
    im = ev.get("ir_motion") if isinstance(ev.get("ir_motion"), dict) else {}
    # CatWISE proper motions of bright stars carry systematics, so a pm difference alone is not enough: fail
    # only when the W1/W2 source is off the star or is clearly more stationary than it.
    off = im.get("catwise_offset_arcsec") or 0.0
    stationary = (im.get("kappa") is not None and im["kappa"] < 0.5 and (im.get("stationary_rejected_sigma") or 0) >= 3)
    if im.get("verdict") == "mismatch" and (off > R_MATCH or stationary):
        fail("ir_position", f"CatWISE2020 {im.get('catwise_source')} does not move with the star "
                            f"(offset {im.get('catwise_offset_arcsec')}\", pm difference {im.get('pm_difference_sigma')} sigma)")
    status = "fail" if failed else ("pending" if missing else "pass")
    return {"status": status, "failed": failed, "reasons": reasons, "missing": missing, "warnings": warnings}


def reason_text(v: dict, opt_cat: str | None) -> str:
    if v["status"] == "fail":
        return "Automated bulk vetting: " + "; ".join(v["reasons"]) + ". A neighbour or blend could supply the excess, so it can't be assigned to the star; not proof that it does."
    cat = {"ps1_dr2": "Pan-STARRS1", "none": "Pan-STARRS1 (not covered south of dec -30)"}.get(opt_cat, str(opt_cat))
    return ("Automated bulk vetting passed: fewer than 3 Gaia neighbours within 12\" and none within 6.5\", no other "
            f"AllWISE source within 12\", no extended source in {cat} or 2MASS XSC, no Gaia galaxy/quasar/YSO class, "
            "no Milliquas match, W3/W4 profile fits fine, CatWISE position consistent. "
            + "".join(f"Warning: {w}. " for w in v.get("warnings", []))
            + "Still needs SPHEREx, literature and NEOWISE checks (docs/cautions.md).")


# ---------------------------------------------------------------- driver

def candidates() -> pd.DataFrame:
    rows = []
    for p in sorted((ROOT / "results" / "units").glob("A-*.json")):
        r = json.loads(p.read_text())
        for c in r.get("candidates", []):
            rows.append({"source_id": int(c["source_id"]), "ra": c["ra"], "dec": c["dec"], "unit": r["unit_id"],
                         "kind": "candidate", "chi_W2": c.get("chi_W2")})
    return pd.DataFrame(rows)


def draw_controls(units: list[str]) -> pd.DataFrame:
    """A few random clean stars per unit: same Gaia/AllWISE/2MASS query and quality cuts as the unit run,
    restricted to random_index < 1 % of the catalogue."""
    cut = int(CONTROL_FRACTION * GAIA_TOTAL_SOURCES)

    def one(u):
        pixel = int(u.split("-")[1])
        q = query.build_query(pixel) + f"  AND g.random_index < {cut}\n"
        df = None
        for attempt in range(4):
            try:
                r = requests.post(query.TAP_SYNC, data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv",
                                                        "QUERY": q, "MAXREC": 200000}, timeout=900)
                if r.ok and not r.text.lstrip().startswith("<"):
                    df = pd.read_csv(io.StringIO(r.text), dtype={"ph_qual": str, "cc_flags": str, "var_flg": str,
                                                                 "tmass_ph_qual": str})
                    break
                print(f"{u}: control query HTTP {r.status_code}", flush=True)
            except requests.RequestException as e:
                print(f"{u}: control query failed: {e}", flush=True)
            time.sleep(60 * (attempt + 1))
        if df is None:
            print(f"{u}: no controls this run (Gaia unavailable)", flush=True)
            return []
        clean, _ = analysis.quality_cuts(df)
        pick = clean.sample(n=min(CONTROLS_PER_UNIT, len(clean)), random_state=pixel) if len(clean) else clean
        print(f"{u}: {len(df)} rows, {len(clean)} clean, {len(pick)} controls", flush=True)
        rows = [{"source_id": int(s["source_id"]), "ra": s["ra"], "dec": s["dec"], "unit": u, "kind": "control",
                 "n_clean_drawn": int(len(clean))} for _, s in pick.iterrows()]
        # remember that the unit was tried, so it is not redrawn every run
        return rows or [{"source_id": -1, "ra": np.nan, "dec": np.nan, "unit": u, "kind": "control", "n_clean_drawn": 0}]

    with cf.ThreadPoolExecutor(4) as ex:
        rows = [r for rs in ex.map(one, units) for r in rs]
    return pd.DataFrame(rows)


def load_checks() -> dict[int, dict]:
    if not CHECKS.exists():
        return {}
    out = {}
    for line in CHECKS.read_text().splitlines():
        if line.strip():
            r = json.loads(line)
            out[int(r["source_id"])] = r
    return out


def _clean(x):
    if isinstance(x, float) and not np.isfinite(x):
        return None
    if isinstance(x, (np.floating,)):
        return None if not np.isfinite(x) else round(float(x), 4)
    if isinstance(x, (np.integer,)):
        return int(x)
    if isinstance(x, (np.bool_,)):
        return bool(x)
    if isinstance(x, bytes):
        return x.decode()
    return x


def _records(df: pd.DataFrame, sid: int, cols: list[str]) -> list[dict]:
    if df is None or df.empty:
        return []
    sub = df[df["target_id"].astype(np.int64) == sid]
    return [{c: _clean(v) for c, v in r.items()} for r in sub[[c for c in cols if c in sub.columns]].to_dict("records")]


def run_batch(batch: pd.DataFrame) -> list[dict]:
    ev_tab: dict[str, pd.DataFrame | str] = {}
    for name, fn in (("gaia", fetch_gaia), ("allwise", lambda t: fetch_irsa("allwise", t)),
                     ("xsc", lambda t: fetch_irsa("xsc", t)), ("catwise", lambda t: fetch_irsa("catwise", t))):
        try:
            ev_tab[name] = fn(batch)
            print(f"  {name}: {len(ev_tab[name])} rows", flush=True)
        except Exception as e:
            ev_tab[name] = f"error: {str(e)[:200]}"
            print(f"  {name}: {ev_tab[name]}", flush=True)

    def per_object(t):
        res = {}
        for name, fn in (("optical", optical), ("milliquas", milliquas)):
            try:
                res[name] = fn(t["ra"], t["dec"])
            except Exception as e:
                res[name] = f"error: {str(e)[:200]}"
        res["simbad"] = simbad(t["ra"], t["dec"]) if t["kind"] == "candidate" else "not queried for controls"
        return res

    with cf.ThreadPoolExecutor(6) as ex:
        objs = list(ex.map(per_object, batch.to_dict("records")))
    out = []
    now = dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%d")
    for t, po in zip(batch.to_dict("records"), objs):
        sid = int(t["source_id"])
        ev = dict(po)
        for name, cols in (("gaia", ["source_id", "sep", "g_mag", "gal_label", "qso_label", "vari_class"]),
                           ("allwise", ["designation", "sep", "w1mpro", "w2mpro", "w3snr", "w4snr", "w3rchi2", "w4rchi2",
                                        "nb", "ext_flg"]),
                           ("xsc", ["designation", "sep"])):
            tab = ev_tab[name]
            ev[name] = tab if isinstance(tab, str) else _records(tab, sid, cols)
        if not isinstance(ev_tab["gaia"], str):
            ev["gaia_labels_checked"] = bool(ev_tab["gaia"]["labels_checked"].iloc[0]) if len(ev_tab["gaia"]) else True
        # infrared proper motion: CatWISE vs Gaia for the target
        cw, gt = ev_tab["catwise"], ev_tab["gaia"]
        if isinstance(cw, str) or isinstance(gt, str):
            ev["catwise"] = cw if isinstance(cw, str) else "error: Gaia needed"
            ev["ir_motion"] = None
        else:
            ev["catwise"] = _records(cw, sid, ["source_name", "sep"])
            me = gt[gt["source_id"].astype(np.int64) == sid]
            sub = cw[cw["target_id"].astype(np.int64) == sid].sort_values("sep")
            if len(me) and np.isfinite(me["pmra"].iloc[0]):
                g = {k: float(me[k].iloc[0]) for k in ("ra", "dec", "pmra", "pmdec", "pmra_error", "pmdec_error")}
                im = ir_motion.assess(g, sub.iloc[0].to_dict() if len(sub) else None, t.get("chi_W2"))
                if len(sub):
                    im["catwise_source"] = str(sub["source_name"].iloc[0])
                ev["ir_motion"] = {k: _clean(v) for k, v in im.items()}
            else:
                ev["ir_motion"] = {"verdict": "no_gaia_motion"}
        v = assess(t, ev)
        out.append({"source_id": sid, "kind": t["kind"], "unit": t["unit"], "ra": round(t["ra"], 6),
                    "dec": round(t["dec"], 6), "version": VERSION, "date": now, **v, "evidence": ev})
    return out


def reassess(done: dict[int, dict]) -> int:
    """Apply the current rules to evidence saved under an older version, without asking the archives again."""
    n = 0
    for r in done.values():
        if r["version"] in SAME_EVIDENCE_AS and r["status"] != "pending" and not r["missing"]:
            r.update(assess(r, r["evidence"]), version=VERSION)
            n += 1
    return n


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--max", type=int, default=400, help="targets to check this run")
    ap.add_argument("--batch", type=int, default=200)
    ap.add_argument("--controls-only", action="store_true", help="only draw control stars for new units")
    ap.add_argument("--no-controls", action="store_true", help="do not draw controls for new units")
    ap.add_argument("--summary", action="store_true", help="print status counts and exit")
    a = ap.parse_args(argv)
    OUT.mkdir(parents=True, exist_ok=True)
    if a.summary:
        done = load_checks()
        counts = pd.DataFrame([{"kind": r["kind"], "status": r["status"]} for r in done.values()])
        print(counts.value_counts().to_string() if len(counts) else "nothing checked yet")
        fails = pd.DataFrame([{"rule": f, "kind": r["kind"]} for r in done.values() for f in r["failed"]])
        if len(fails):
            print(pd.crosstab(fails["rule"], fails["kind"]).to_string())
        return

    cands = candidates()
    ctrl = pd.read_csv(CONTROLS) if CONTROLS.exists() else pd.DataFrame(columns=["source_id", "ra", "dec", "unit", "kind"])
    if not a.no_controls:
        new_units = sorted(set(cands["unit"]) | {p.stem for p in (ROOT / "results" / "units").glob("A-*.json")})
        new_units = [u for u in new_units if u not in set(ctrl["unit"])]
        if new_units:
            drawn = draw_controls(new_units)
            if len(drawn):
                ctrl = pd.concat([ctrl, drawn], ignore_index=True)
                ctrl.to_csv(CONTROLS, index=False)
    if a.controls_only:
        return
    done = load_checks()
    n_re = reassess(done)
    if n_re:
        print(f"{n_re} saved checks re-assessed with rules version {VERSION}", flush=True)
        CHECKS.write_text("".join(json.dumps(done[k], default=_clean) + "\n" for k in sorted(done)))
    todo = pd.concat([cands, ctrl[ctrl["source_id"] > 0]], ignore_index=True)
    todo = todo.drop_duplicates("source_id")
    todo = todo[[not (int(s) in done and done[int(s)]["status"] != "pending" and done[int(s)]["version"] == VERSION)
                 for s in todo["source_id"]]]
    # candidates first, then controls, interleaved so a partial run still gives both
    todo = todo.assign(_o=np.where(todo["kind"] == "candidate", 0, 1)).sort_values(["_o", "source_id"]).drop(columns="_o")
    todo = todo.head(a.max)
    print(f"{len(todo)} targets to check ({(todo['kind'] == 'candidate').sum()} candidates)", flush=True)
    for i in range(0, len(todo), a.batch):
        res = run_batch(todo.iloc[i:i + a.batch])
        for r in res:
            done[r["source_id"]] = r
        CHECKS.write_text("".join(json.dumps(done[k], default=_clean) + "\n" for k in sorted(done)))
        st = pd.Series([r["status"] for r in res]).value_counts().to_dict()
        print(f"batch {i // a.batch + 1}: {st}", flush=True)
    write_vetting(done)


def write_vetting(done: dict[int, dict]):
    """Candidates get an entry in results/vetting.json unless a person already vetted them."""
    vpath = ROOT / "results" / "vetting.json"
    vetting = json.loads(vpath.read_text()) if vpath.exists() else {}
    n = 0
    for sid, r in done.items():
        if r["kind"] != "candidate":
            continue
        cur = vetting.get(str(sid))
        if cur and not str(cur.get("checked_by", "")).startswith("pipeline.track_a.autovet"):
            continue
        if r["status"] == "pending":  # drop an entry from an older rule version until the re-check completes
            vetting.pop(str(sid), None)
            continue
        opt = r["evidence"].get("optical")
        vetting[str(sid)] = {"status": "rejected" if r["status"] == "fail" else "needs_followup",
                             "reason": reason_text(r, opt.get("catalogue") if isinstance(opt, dict) else None),
                             "checked_by": f"pipeline.track_a.autovet v{VERSION}", "date": r["date"]}
        n += 1
    vpath.write_text(json.dumps(vetting, indent=1) + "\n")
    print(f"vetting.json: {n} automatic entries", flush=True)


if __name__ == "__main__":
    main()
