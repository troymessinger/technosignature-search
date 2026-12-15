"""Track S analysis: proper-motion anomalies against stellar-engine ceilings and companion masses, infrared
excess, Gaia DR3 acceleration solutions, and hypervelocity-star traceback."""
from __future__ import annotations

import numpy as np
import pandas as pd

from pipeline.track_s import physics as P

CHI2_3SIG, CHI2_5SIG = 11.83, 28.74  # chi^2 with 2 degrees of freedom at 3 and 5 sigma
GAIA_BRIGHT_G = 4.0  # brighter than this, Gaia EDR3 proper motions carry known systematics
DARK_MASS_MSUN = 1.4  # above this, no white dwarf can be the hidden companion
GAIA_SPAN_YR = 34 / 12  # Gaia DR3 observing span


# ------------------------------------------------------------------ Hipparcos-Gaia proper-motion anomalies

def pma_table(hg: pd.DataFrame, kv: pd.DataFrame) -> pd.DataFrame:
    """One row per HGCA star: anomaly, implied acceleration, thruster ceiling, minimum companion mass, class."""
    d = hg.merge(kv, on="HIP", how="left", suffixes=("", "_k"))
    out = pd.DataFrame({"hip": d["HIP"].astype("Int64"), "gaia_edr3": d["Gaia"].astype(str), "name": d.get("Name"),
                        "ra": d["RA_ICRS"], "dec": d["DE_ICRS"], "plx": d["plx"], "e_plx": d["e_plx"],
                        "pmra": d["pmRA"], "pmdec": d["pmDE"], "gmag": d.get("Gmag"), "kmag": d.get("Kmag"),
                        "sptype": d.get("SpType"), "ruwe": d.get("RUWE"), "chi2": d["chi2"],
                        "n_resolved_companions": d.get("L", 0).fillna(0) + d.get("B", 0).fillna(0)})
    out["dist_pc"] = 1000.0 / out["plx"]
    dra = d["pmRA"] - d["pmRAhg"]
    ddec = d["pmDE"] - d["pmDEhg"]
    sra = np.hypot(d["e_pmRA"], d["e_pmRAhg"])
    sdec = np.hypot(d["e_pmDE"], d["e_pmDEhg"])
    out["dpm_masyr"] = np.hypot(dra, ddec)
    out["e_dpm_masyr"] = np.sqrt((sra ** 2 + sdec ** 2) / 2)
    out["pa_deg"] = np.degrees(np.arctan2(dra, ddec)) % 360
    out["accel"] = P.accel_from_pma(out["dpm_masyr"], out["dist_pc"])
    out["e_accel"] = P.accel_from_pma(out["e_dpm_masyr"], out["dist_pc"])
    out["accel_ul3"] = P.accel_from_pma(out["dpm_masyr"] + 3 * out["e_dpm_masyr"], out["dist_pc"])
    out["accel_lo3"] = np.maximum(out["accel"] - 3 * out["e_accel"], 0.0)
    m1 = pd.to_numeric(d.get("M1"), errors="coerce")
    mg = out["gmag"] + 5 * np.log10(out["plx"] / 100.0)
    out["m1_source"] = np.where(m1.notna(), "Kervella2022", "MG_main_sequence")
    out["m1_msun"] = m1.fillna(pd.Series(P.mass_from_mg(mg), index=out.index)).clip(lower=0.08)
    out["ceiling_caplan"] = P.ceiling_accel(out["m1_msun"], "caplan")
    out["ceiling_shkadov"] = P.ceiling_accel(out["m1_msun"], "shkadov")
    out["m2_min_msun"] = P.min_companion_mass(out["accel_lo3"].to_numpy(), out["m1_msun"].to_numpy())
    out["significant"] = out["chi2"] > CHI2_5SIG
    out["caplan_sensitive"] = (out["accel_ul3"] < out["ceiling_caplan"]) & (out["plx"] > 10 * out["e_plx"])
    out["shkadov_sensitive"] = (out["accel_ul3"] < out["ceiling_shkadov"]) & (out["plx"] > 10 * out["e_plx"])
    out["bright_systematics"] = out["gmag"] < GAIA_BRIGHT_G
    out["cls"] = classify(out)
    return out


def classify(t: pd.DataFrame) -> pd.Series:
    cls = pd.Series("no_anomaly", index=t.index)
    sig = t["significant"]
    cls[sig] = "companion_possible"
    cls[sig & (t["m2_min_msun"] >= 0.5 * t["m1_msun"])] = "massive_companion_needed"
    cls[sig & (t["m2_min_msun"] >= np.maximum(DARK_MASS_MSUN, t["m1_msun"]))] = "dark_massive_needed"
    cls[sig & (t["accel_lo3"] <= t["ceiling_caplan"])] = "thruster_range"
    cls[t["chi2"].isna() | t["plx"].isna()] = "no_data"
    return cls


def unexplained(t: pd.DataFrame) -> pd.DataFrame:
    """Accelerations that need a companion at least half the star's mass (or a dark one), or that fall in the range
    a thruster could produce, with no sign of a companion in Gaia (RUWE, resolved pairs) or the spectral type."""
    keep = t["cls"].isin(["massive_companion_needed", "dark_massive_needed", "thruster_range"])
    keep &= (t["ruwe"].fillna(99) < 1.4) & (t["n_resolved_companions"] == 0)
    keep &= ~t["sptype"].fillna("").str.contains(r"\+|SB|D[ABOQZ]", regex=True)
    keep &= ~t["bright_systematics"].fillna(False)
    keep &= t["plx"] > 5 * t["e_plx"]
    return t[keep].sort_values("m2_min_msun", ascending=False)


# ------------------------------------------------------------------ infrared excess (mirror waste heat)

def epoch_2010(t: pd.DataFrame) -> pd.DataFrame:
    """Gaia 2016.0 positions moved back to the AllWISE mean epoch, ~2010.5."""
    dt = -5.5
    cosd = np.cos(np.radians(t["dec"]))
    return pd.DataFrame({"key": t["hip"].astype(str), "ra": t["ra"] + t["pmra"] * dt / 3.6e6 / cosd,
                         "dec": t["dec"] + t["pmdec"] * dt / 3.6e6})


def ir_excess(t: pd.DataFrame, w: pd.DataFrame) -> pd.DataFrame:
    """Ks - W3 and Ks - W4 colours; FGKM and A photospheres sit near zero.  Excess needs S/N >= 5 in the band."""
    if not len(w):
        return t.assign(ks_w3=np.nan, ks_w4=np.nan, ir_excess=False, allwise=None)
    w = w.sort_values("w4snr", ascending=False).drop_duplicates("key")
    m = t.assign(key=t["hip"].astype(str)).merge(w, on="key", how="left")
    m["ks_w3"] = m["kmag"] - m["w3mpro"]
    m["ks_w4"] = m["kmag"] - m["w4mpro"]
    ex3 = (m["w3snr"] >= 5) & (m["ks_w3"] > 0.3)
    ex4 = (m["w4snr"] >= 5) & (m["ks_w4"] > 0.5)
    m["ir_excess"] = (ex3 | ex4) & (m["kmag"] > 3.5)  # 2MASS Ks saturates for brighter stars
    m["ir_bright_unreliable"] = m["kmag"] <= 3.5
    m = m.rename(columns={"designation": "allwise"})
    return m.drop(columns=["key"])


# ------------------------------------------------------------------ Gaia DR3 acceleration solutions

def gaia_accel_table(g: pd.DataFrame) -> pd.DataFrame:
    o = g.copy()
    o["dist_pc"] = 1000.0 / o["parallax"]
    acc = np.hypot(o["accel_ra"], o["accel_dec"])
    e = np.sqrt((o["accel_ra_error"] ** 2 + o["accel_dec_error"] ** 2) / 2)
    o["accel"] = P.accel_from_gaia(acc, o["dist_pc"])
    o["accel_lo3"] = P.accel_from_gaia(np.maximum(acc - 3 * e, 0), o["dist_pc"])
    mg = o["phot_g_mean_mag"] + 5 * np.log10(o["parallax"] / 100.0)
    o["mg"] = mg
    o["m1_msun"] = P.mass_from_mg(mg)
    o["ceiling_caplan"] = P.ceiling_accel(o["m1_msun"], "caplan")
    o["m2_min_msun"] = P.min_companion_mass(o["accel_lo3"].to_numpy(), o["m1_msun"].to_numpy(), GAIA_SPAN_YR)
    o["thruster_range"] = (o["accel_lo3"] > 0) & (o["accel_lo3"] <= o["ceiling_caplan"])  # nonzero at 3 sigma
    # Main sequence only (rough): white dwarfs and giants get wrong masses from M_G
    br = o["bp_rp"]
    o["main_sequence"] = br.notna() & (mg > 2.4 * br - 1.0) & (mg < 3.2 * br + 4.5)
    o["dark_massive_needed"] = o["main_sequence"] & (o["m2_min_msun"] >= np.maximum(DARK_MASS_MSUN, o["m1_msun"]))
    return o


# ------------------------------------------------------------------ hypervelocity stars

def hvs_strict(h: pd.DataFrame) -> pd.Series:
    """Quality cut against the spurious large radial velocities of faint Gaia DR3 stars (Katz et al. 2023) and
    against distance errors: many RVS transits, small RV error, parallax/error > 10, G < 14."""
    return ((h["rv_nb_transits"] >= 10) & (h["radial_velocity_error"] < 5) &
            (h["parallax"] > 10 * h["parallax_error"]) & (h["phot_g_mean_mag"] < 14))


PLX_ZP = -0.017  # Lindegren et al. 2021 median parallax zero point; parallax_true = parallax - PLX_ZP


def mc_draws(h: pd.DataFrame, n: int, rng) -> dict:
    s = (len(h), n)
    return {"ra": np.repeat(h["ra"].to_numpy()[:, None], n, 1), "dec": np.repeat(h["dec"].to_numpy()[:, None], n, 1),
            "plx": (h["parallax"].to_numpy() - PLX_ZP)[:, None] + h["parallax_error"].to_numpy()[:, None] * rng.standard_normal(s),
            "pmra": h["pmra"].to_numpy()[:, None] + h["pmra_error"].to_numpy()[:, None] * rng.standard_normal(s),
            "pmdec": h["pmdec"].to_numpy()[:, None] + h["pmdec_error"].to_numpy()[:, None] * rng.standard_normal(s),
            "rv": h["radial_velocity"].to_numpy()[:, None] + h["radial_velocity_error"].to_numpy()[:, None] * rng.standard_normal(s)}


def nominal_vgc(h: pd.DataFrame) -> np.ndarray:
    """Galactocentric speed at the catalogue values (no errors), for a cheap first cut."""
    _, vel = P.galactocentric(h["ra"].to_numpy(), h["dec"].to_numpy(), (h["parallax"] - PLX_ZP).to_numpy(),
                              h["pmra"].to_numpy(), h["pmdec"].to_numpy(), h["radial_velocity"].to_numpy())
    return np.linalg.norm(vel, axis=1)


def hvs_speeds(h: pd.DataFrame, n=300, seed=1, chunk=2000) -> pd.DataFrame:
    """Monte Carlo Galactocentric speed and probability of being unbound (in chunks to bound memory)."""
    if len(h) > chunk:
        parts = [hvs_speeds(h.iloc[i:i + chunk], n, seed + i, chunk) for i in range(0, len(h), chunk)]
        return pd.concat(parts)
    if not len(h):
        return h.assign(v_gc=np.nan, v_gc_lo=np.nan, v_gc_hi=np.nan, v_esc=np.nan, p_unbound=np.nan)
    rng = np.random.default_rng(seed)
    d = mc_draws(h, n, rng)
    ok = d["plx"] > 0
    plx = np.where(ok, d["plx"], np.nan)
    pos, vel = P.galactocentric(d["ra"].ravel(), d["dec"].ravel(), plx.ravel(), d["pmra"].ravel(), d["pmdec"].ravel(),
                                d["rv"].ravel())
    v = np.linalg.norm(vel, axis=1).reshape(len(h), n)
    vesc = P.v_escape(np.nan_to_num(pos, nan=1e3)).reshape(len(h), n)
    unb = np.where(ok, v > vesc, True)  # a negative parallax draw means "very far": counts as unbound
    o = h.copy()
    o["v_gc"] = np.nanmedian(v, axis=1)
    o["v_gc_lo"] = np.nanpercentile(v, 16, axis=1)
    o["v_gc_hi"] = np.nanpercentile(v, 84, axis=1)
    o["v_esc"] = np.nanmedian(vesc, axis=1)
    o["p_unbound"] = unb.mean(axis=1)
    return o


def lifetime_myr(m_msun):
    return np.minimum(1e4 * np.asarray(m_msun, dtype=float) ** -2.5, 13000.0)


def lmc_track(t_myr, dt_myr=0.5):
    L = P.LMC_OBS
    pos, vel = P.galactocentric(np.array([L["ra"]]), np.array([L["dec"]]), np.array([L["plx"]]), np.array([L["pmra"]]),
                                np.array([L["pmdec"]]), np.array([L["rv"]]))
    return P.integrate_back(pos, vel, t_myr, dt_myr)[1][:, 0, :]


def origins(h: pd.DataFrame, n=40, t_cap_myr=1000.0, dt_myr=0.5, seed=2, chunk=25) -> pd.DataFrame:
    """Trace each star back for min(its main-sequence lifetime, t_cap) and ask where it could have started:
    near the Galactic centre (r < 1 kpc), in the disc (crossed |z| = 0 inside R < 25 kpc), or near the LMC
    (within 10 kpc).  'none' means none of these in that time."""
    if len(h) > chunk:  # the orbit array is steps x stars x draws x 3
        return pd.concat([origins(h.iloc[i:i + chunk], n, t_cap_myr, dt_myr, seed + i, chunk)
                          for i in range(0, len(h), chunk)])
    if not len(h):
        return h.assign(p_gc=np.nan, p_disc=np.nan, p_lmc=np.nan, p_none=np.nan, t_back_myr=np.nan)
    rng = np.random.default_rng(seed)
    d = mc_draws(h, n, rng)
    plx = np.where(d["plx"] > 0, d["plx"], np.nan)
    pos, vel = P.galactocentric(d["ra"].ravel(), d["dec"].ravel(), plx.ravel(), d["pmra"].ravel(), d["pmdec"].ravel(),
                                d["rv"].ravel())
    good = np.isfinite(pos).all(1)
    mg = h["phot_g_mean_mag"] + 5 * np.log10(h["parallax"] / 100.0)
    t_star = np.nan_to_num(np.minimum(lifetime_myr(P.mass_from_mg(mg)), t_cap_myr).astype(float), nan=t_cap_myr)
    giant = ((mg < 2.5) & (h["bp_rp"] > 0.8)).to_numpy()  # old low-mass giants: the main-sequence lifetime is wrong
    t_star = np.where(giant, t_cap_myr, t_star)
    t_max = float(np.max(t_star))
    times, orb = P.integrate_back(np.where(good[:, None], pos, 0.0), np.where(good[:, None], vel, 0.0), t_max, dt_myr)
    lmc = lmc_track(t_max, dt_myr)
    within = times[:, None] <= np.repeat(t_star, n)[None, :]
    r = np.linalg.norm(orb, axis=2)
    R = np.hypot(orb[..., 0], orb[..., 1])
    z = orb[..., 2]
    cross = (np.sign(z[1:]) != np.sign(z[:-1])) & (R[1:] < 25) & within[1:]
    gc = ((r < 1.0) & within).any(0)
    disc = cross.any(0)
    lm = ((np.linalg.norm(orb - lmc[:, None, :], axis=2) < 10.0) & within).any(0)
    none = ~(gc | disc | lm)
    shape = (len(h), n)
    o = h.copy()
    for k, v in (("p_gc", gc), ("p_disc", disc), ("p_lmc", lm), ("p_none", none)):
        o[k] = np.nanmean(np.where(good, v, np.nan).reshape(shape), axis=1) if good.any() else np.nan
    o["t_back_myr"] = t_star
    return o


# ------------------------------------------------------------------ our own Hipparcos-Gaia anomaly (VizieR down)

G_BINS = [-9.0, 9.0, 10.5, 30.0]  # Gaia's bright-star reference frame differs by magnitude (Cantat-Gaudin & Brandt 2021)


def rotation_basis(ra_deg, dec_deg):
    """Proper motion (pmra*, pmdec) induced by a rigid rotation (wx, wy, wz): two rows of a 3-column design."""
    a, d = np.radians(ra_deg), np.radians(dec_deg)
    ba = np.stack([np.sin(d) * np.cos(a), np.sin(d) * np.sin(a), -np.cos(d)], 1)
    bd = np.stack([-np.sin(a), np.cos(a), np.zeros_like(a)], 1)
    return ba, bd


def hgca_like(x: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame, dict]:
    """Build HGCA-style columns from Hipparcos 1991.25 and Gaia 2016.0 positions.  Removes a rigid frame rotation
    per G bin and scales the errors so the 40th percentile of chi^2 matches a 2-dof chi^2 distribution (a third of
    Hipparcos stars are binaries, so the median is pulled up).  Coarser than Brandt's calibration."""
    x = x.dropna(subset=["ra_hip", "dec_hip", "ra", "dec", "pmra", "pmdec"]).copy()
    T = P.BASELINE_YR
    dmean = np.radians((x["dec"] + x["dec_hip"]) / 2)
    dra = (((x["ra"] - x["ra_hip"] + 180) % 360) - 180) * np.cos(dmean) * 3.6e6
    ddec = (x["dec"] - x["dec_hip"]) * 3.6e6
    x["pmRAhg"], x["pmDEhg"] = dra / T, ddec / T
    x["e_pmRAhg"] = np.hypot(x["e_ra_hip"], x["ra_error"]) / T
    x["e_pmDEhg"] = np.hypot(x["e_dec_hip"], x["dec_error"]) / T
    info = {"rotation_masyr": {}, "error_scale": None}
    for lo, hi in zip(G_BINS[:-1], G_BINS[1:]):
        m = (x["phot_g_mean_mag"] >= lo) & (x["phot_g_mean_mag"] < hi)
        if m.sum() < 50:
            continue
        ba, bd = rotation_basis(x.loc[m, "ra"].to_numpy(), x.loc[m, "dec"].to_numpy())
        ya = (x.loc[m, "pmra"] - x.loc[m, "pmRAhg"]).to_numpy()
        yd = (x.loc[m, "pmdec"] - x.loc[m, "pmDEhg"]).to_numpy()
        keep = np.hypot(ya, yd) < 1.0  # leave binaries out of the frame fit
        w = np.zeros(3)
        for _ in range(3):
            A_ = np.vstack([ba[keep], bd[keep]])
            y = np.concatenate([ya[keep], yd[keep]])
            w = np.linalg.lstsq(A_, y, rcond=None)[0]
            res = np.hypot(ya - ba @ w, yd - bd @ w)
            keep = res < 5 * np.median(res[keep]) / 0.83
        x.loc[m, "pmRAhg"] += ba @ w
        x.loc[m, "pmDEhg"] += bd @ w
        info["rotation_masyr"][f"G{lo:g}-{hi:g}"] = [round(float(v), 4) for v in w]
    ra_ = x["pmra"] - x["pmRAhg"]
    de_ = x["pmdec"] - x["pmDEhg"]
    chi2_raw = (ra_ ** 2 / (x["pmra_error"] ** 2 + x["e_pmRAhg"] ** 2) +
                de_ ** 2 / (x["pmdec_error"] ** 2 + x["e_pmDEhg"] ** 2))
    k = float(np.sqrt(np.nanpercentile(chi2_raw, 40) / 1.0217))  # chi2(2 dof) 40th percentile
    info["error_scale"] = round(k, 3)
    out = pd.DataFrame({"HIP": x["hip"].astype(int), "Gaia": x["source_id"], "RA_ICRS": x["ra"], "DE_ICRS": x["dec"],
                        "plx": x["parallax"], "e_plx": x["parallax_error"], "pmRA": x["pmra"], "pmDE": x["pmdec"],
                        "e_pmRA": x["pmra_error"] * k, "e_pmDE": x["pmdec_error"] * k, "pmRAhg": x["pmRAhg"],
                        "pmDEhg": x["pmDEhg"], "e_pmRAhg": x["e_pmRAhg"] * k, "e_pmDEhg": x["e_pmDEhg"] * k,
                        "chi2": chi2_raw / k ** 2})
    kv = pd.DataFrame({"HIP": out["HIP"], "Name": None, "Gmag": x["phot_g_mean_mag"], "Kmag": np.nan, "SpType": None,
                       "RUWE": x["ruwe"], "M1": np.nan, "L": 0, "B": 0})
    return out.reset_index(drop=True), kv.reset_index(drop=True), info


def simbad_flags(t: pd.DataFrame, sb: pd.DataFrame) -> pd.DataFrame:
    """Join SIMBAD types; 'known_multiple' if any object type says double, binary, or white dwarf/compact."""
    if not len(sb):
        return t.assign(simbad=None, simbad_otypes=None, known_multiple=None)
    sb = sb.drop_duplicates("hip")
    m = t.merge(sb[["hip", "main_id", "otype", "sp_type", "otypes"]], on="hip", how="left")
    txt = m["otypes"].fillna("") + "|" + m["otype"].fillna("")
    m["known_multiple"] = txt.str.contains(r"\*\*|SB\*|EB\*|El\*|WD\*|BH|NS|XB|\bPl\b", regex=True)
    m["sptype"] = m["sptype"].fillna(m["sp_type"])
    return m.rename(columns={"main_id": "simbad", "otypes": "simbad_otypes"}).drop(columns=["otype", "sp_type"])
