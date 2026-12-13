"""Find POSS-I sources with no modern counterpart, and flag the known false positives.

Selection (per USNO-B1.0 entry inside the unit):
  * detected on BOTH POSS-I plates (B1 and R1).  The O and E plates were separate exposures taken the same
    night, so a two-plate detection rules out single-plate emulsion flaws and most plate-copy defects
    (Hambly & Blair 2024) and fast asteroids, which move between the exposures.  This deliberately drops
    VASCO's single-plate "transients"; Track V looks for sources that were steady in the 1950s and are gone.
  * R1 <= R1_MAX, bright enough that a non-variable star would be in Gaia DR3 and far above the PS1 limit.

Matching (all radii in arcsec): a source counts as present today if a Gaia DR3 source lies within MATCH_R at
any of three epochs (1954, 2000, 2016, moving both catalogues with their own proper motions), or a PS1 source
lies within PS1_R at 2000 or 2011.5
(PS1 objects with >= 3 detections only; the unit file records the chance-coincidence rate for both radii).  Moving both catalogues catches high-proper-motion stars, the
largest false-positive class in VASCO.

Flags on the unmatched sources (any flag => tier "flagged"; none => "candidate"):
  gaia_loose        a Gaia source within LOOSE_R (astrometry error, blend, mis-propagated PM)
  ps1_loose         a PS1 object within LOOSE_R no more than 2.5 mag fainter than R1 (galaxy centroid offsets,
                    blends; the magnitude limit keeps the chance rate low)
  gaia_2p_nearby    a Gaia source without proper motion within 30" (could be the same high-PM star)
  bright_star       inside the halo / spike zone of a G < 13 star (radius grows with brightness)
  spike             USNO-B flagged it as a diffraction spike
  cluster           >= 3 other unmatched sources within 60" (halo, satellite trail, plate flaw)
  nonstellar        USNO-B star/galaxy index < 6 on both POSS-I plates (0 = galaxy, 11 = star)
  high_usno_pm      USNO-B proper motion > 200 mas/yr (often spurious links, check by eye)
  no_ps1            PS1 returned nothing nearby (outside PS1's footprint), so only Gaia was checked
  poss2_seen        still detected on POSS-II plates (vanished after ~1990, not after the 1950s): kept as info
"""
from __future__ import annotations

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

R1_MAX = 19.0
MATCH_R = 6.0
PS1_R = 5.0
LOOSE_R = 12.0
EPOCH_POSS1, EPOCH_PS1, EPOCH_GAIA = 1954.0, 2011.5, 2016.0
INFO_FLAGS = {"poss2_seen"}


def _xyz(ra, dec):
    ra, dec = np.radians(np.asarray(ra, float)), np.radians(np.asarray(dec, float))
    return np.column_stack([np.cos(dec) * np.cos(ra), np.cos(dec) * np.sin(ra), np.sin(dec)])


def _chord(arcsec):
    return 2 * np.sin(np.radians(arcsec / 3600.0) / 2)


def move(ra, dec, pmra, pmdec, dt):
    """Linear proper-motion shift; pmra includes cos(dec), mas/yr; dt in years."""
    ra, dec = np.asarray(ra, float), np.asarray(dec, float)
    pmra = np.nan_to_num(np.asarray(pmra, float)) if pmra is not None else 0.0
    pmdec = np.nan_to_num(np.asarray(pmdec, float)) if pmdec is not None else 0.0
    d = dec + pmdec * dt / 3.6e6
    r = ra + pmra * dt / 3.6e6 / np.cos(np.radians(np.clip(dec, -89.9, 89.9)))
    return r % 360, d


def nearest(ra, dec, ref_ra, ref_dec):
    """Separation (arcsec) and index of the nearest reference source; inf/-1 when there is none."""
    if len(ref_ra) == 0 or len(ra) == 0:
        return np.full(len(ra), np.inf), np.full(len(ra), -1)
    d, i = cKDTree(_xyz(ref_ra, ref_dec)).query(_xyz(ra, dec), k=1)
    return np.degrees(2 * np.arcsin(np.clip(d / 2, 0, 1))) * 3600.0, i


def _col(df, k):
    return df[k].to_numpy(float) if k in df else np.full(len(df), np.nan)


def select(usno: pd.DataFrame) -> pd.DataFrame:
    b1, r1 = _col(usno, "b1"), _col(usno, "r1")
    return usno[np.isfinite(b1) & np.isfinite(r1) & (r1 <= R1_MAX)].reset_index(drop=True)


def gaia_match(s: pd.DataFrame, gaia: pd.DataFrame) -> np.ndarray:
    """Minimum separation to Gaia over the three epochs (arcsec)."""
    best = np.full(len(s), np.inf)
    for ep in (EPOCH_POSS1, 2000.0, EPOCH_GAIA):
        ura, udec = move(s.ra, s.dec, _col(s, "pmra"), _col(s, "pmdec"), ep - 2000.0)
        gra, gdec = move(gaia.ra, gaia.dec, _col(gaia, "pmra"), _col(gaia, "pmdec"), ep - EPOCH_GAIA)
        best = np.minimum(best, nearest(ura, udec, gra, gdec)[0])
    return best


def ps1_match(s: pd.DataFrame, ps1: pd.DataFrame) -> np.ndarray:
    best = np.full(len(s), np.inf)
    for ep in (2000.0, EPOCH_PS1):
        ura, udec = move(s.ra, s.dec, _col(s, "pmra"), _col(s, "pmdec"), ep - 2000.0)
        best = np.minimum(best, nearest(ura, udec, ps1.ra, ps1.dec)[0])
    return best


def halo_radius(g):
    """Exclusion radius (arcsec) around a star of Gaia magnitude g: 20" at G=12, x10 per 5 mag, max 300"."""
    return np.minimum(300.0, 20.0 * 10 ** (0.2 * (12.0 - np.asarray(g, float))))


def chance(n_ref: int, area_deg2: float, r_arcsec: float) -> float:
    """Expected number of unrelated reference sources inside a match circle."""
    return n_ref / area_deg2 * np.pi * (r_arcsec / 3600.0) ** 2 if area_deg2 else float("nan")


def analyse(usno: pd.DataFrame, gaia: pd.DataFrame, ps1: pd.DataFrame,
            ref_area_deg2: float | None = None) -> tuple[list[dict], dict]:
    s = select(usno)
    counts = {"usno_in_unit": int(len(usno)), "selected": int(len(s))}
    if ref_area_deg2:
        counts["chance_match_gaia"] = round(chance(len(gaia), ref_area_deg2, MATCH_R), 4)
        counts["chance_match_ps1"] = round(chance(len(ps1), ref_area_deg2, PS1_R), 4)
    if not len(s):
        return [], {**counts, "matched_gaia": 0, "matched_ps1_only": 0, "unmatched": 0, "flagged": 0, "candidate": 0}
    g_sep = gaia_match(s, gaia)
    p_sep = ps1_match(s, ps1)
    in_gaia = g_sep <= MATCH_R
    in_ps1 = p_sep <= PS1_R
    un = s[~in_gaia & ~in_ps1].reset_index(drop=True)
    g_un, p_un = g_sep[~in_gaia & ~in_ps1], p_sep[~in_gaia & ~in_ps1]
    counts.update(matched_gaia=int(in_gaia.sum()), matched_ps1_only=int((~in_gaia & in_ps1).sum()),
                  unmatched=int(len(un)))
    rows = []
    if len(un):
        bright = gaia[_col(gaia, "g") < 13].reset_index(drop=True)
        twop = gaia[~np.isfinite(_col(gaia, "pmra"))].reset_index(drop=True)
        tw_sep = nearest(un.ra, un.dec, twop.ra, twop.dec)[0]
        # bright-star zone: test every bright star (few per unit) against every unmatched source
        halo_hit = np.zeros(len(un), bool)
        halo_d = np.full(len(un), np.inf)
        if len(bright):
            ux, bx = _xyz(un.ra, un.dec), _xyz(bright.ra, bright.dec)
            sep = np.degrees(np.arccos(np.clip(ux @ bx.T, -1, 1))) * 3600.0
            halo_hit = (sep <= halo_radius(bright.g.to_numpy())[None, :]).any(axis=1)
            halo_d = sep.min(axis=1)
        tree = cKDTree(_xyz(un.ra, un.dec))
        neigh = np.array([len(x) - 1 for x in tree.query_ball_point(_xyz(un.ra, un.dec), _chord(60.0))])
        ps1_near = nearest(un.ra, un.dec, ps1.ra, ps1.dec)[0] if len(ps1) else np.full(len(un), np.inf)
        ps1_loose = np.zeros(len(un), bool)
        if len(ps1) and "r" in ps1:
            pt = cKDTree(_xyz(ps1.ra, ps1.dec))
            pr = ps1["r"].to_numpy(float)
            for k, idx in enumerate(pt.query_ball_point(_xyz(un.ra, un.dec), _chord(LOOSE_R))):
                ps1_loose[k] = bool(np.any(pr[idx] <= float(un.r1.iloc[k]) + 2.5)) if idx else False
        from pipeline.track_v.units import galactic
        _, glat = galactic(un.ra.to_numpy(), un.dec.to_numpy())
        for k, r in un.iterrows():
            flags = []
            if g_un[k] <= LOOSE_R:
                flags.append("gaia_loose")
            if ps1_loose[k]:
                flags.append("ps1_loose")
            if tw_sep[k] <= 30.0:
                flags.append("gaia_2p_nearby")
            if halo_hit[k]:
                flags.append("bright_star")
            if "s" in str(r.get("flags", "")):
                flags.append("spike")
            if neigh[k] >= 3:
                flags.append("cluster")
            sg = [r.get(c) for c in ("b1sg", "r1sg")]
            sg = [float(x) for x in sg if x is not None and str(x).strip().lstrip("-").isdigit()]
            if len(sg) == 2 and max(sg) < 6:
                flags.append("nonstellar")
            pm = np.hypot(np.nan_to_num(r.get("pmra", 0.0)), np.nan_to_num(r.get("pmdec", 0.0)))
            if pm > 200:
                flags.append("high_usno_pm")
            if not len(ps1) or ps1_near[k] > 600:
                flags.append("no_ps1")
            if any(np.isfinite(r.get(c, np.nan)) for c in ("b2", "r2", "i2")):
                flags.append("poss2_seen")
            real = [f for f in flags if f not in INFO_FLAGS]

            def f(x, n=2):
                return None if x is None or not np.isfinite(x) else round(float(x), n)
            rows.append({"usno_id": str(r["id"]), "ra": round(float(r.ra), 6), "dec": round(float(r.dec), 6),
                         "glat": f(glat[k]), "B1": f(r.get("b1")), "R1": f(r.get("r1")), "B2": f(r.get("b2")),
                         "R2": f(r.get("r2")), "I2": f(r.get("i2")), "pmra": f(r.get("pmra"), 0),
                         "pmdec": f(r.get("pmdec"), 0), "epoch": f(r.get("epoch"), 1),
                         "usno_flags": str(r.get("flags", "")),
                         "sg": [str(r.get("b1sg", "")), str(r.get("r1sg", ""))], "gaia_nearest_arcsec": f(g_un[k], 1),
                         "ps1_nearest_arcsec": f(p_un[k], 1), "bright_star_arcsec": f(halo_d[k], 0),
                         "neighbours_60": int(neigh[k]), "flags": flags,
                         "tier": "flagged" if real else "candidate"})
    counts["flagged"] = sum(r["tier"] == "flagged" for r in rows)
    counts["candidate"] = sum(r["tier"] == "candidate" for r in rows)
    return rows, counts
