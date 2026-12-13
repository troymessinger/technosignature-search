# WISEA J093730.45+754515.7: an optically dark mid-infrared source with a 3.11 µm emission line

*Follow-up note from the technosignature-search project (Track D). Archival data only; nothing here is a
detection of anything. Data and code: `results/track_d/followup/`, `pipeline/track_d/followup.py`.*

## Why it was flagged

Track D searches AllWISE for point sources with ~200–600 K blackbody colours and no optical counterpart
(the signature of a fully enclosed star). Of the 105 brightest clean sources, this was the only one at
high latitude with no Legacy Survey DR10 source within 2″. We now think it is a **dust-obscured AGN**, and
we have rejected it as a technosignature candidate. It still looks worth a spectrum: if the line is Hα, it
is among the most luminous obscured quasars known.

## Data

| quantity | value |
|---|---|
| position (AllWISE, J2000) | 09:37:30.45 +75:45:15.7 (144.37689, +75.75439); l = 136.09°, b = +35.95° |
| AllWISE (Vega) | W1 14.80 ± 0.03, W2 12.39 ± 0.02, W3 8.10 ± 0.02, W4 6.01 ± 0.05; `ph_qual` AAAA, `ext_flg` 0, `cc_flags` 0000 |
| colours | W1−W2 = 2.42, W2−W3 = 4.29, W3−W4 = 2.08 |
| proper motion (CatWISE2020) | µα* = −6.8 ± 5.0, µδ = −2.8 ± 5.6 mas/yr (consistent with zero) |
| NEOWISE 2014–2024 (22 visits) | W1 and W2 steady; W2 fades by ~0.05 mag over the decade; no Mira-like variation |
| optical / near-IR | no Gaia DR3 or 2MASS source within 10″; no Pan-STARRS1 DR2 detection within 5″; no Legacy Survey DR10 source within 2″ |
| far-IR / sub-mm | no AKARI IRC/FIS, IRAS PSC/FSC, Herschel point-source or Planck source (all shallower than expected fluxes) |
| radio / X-ray | no NVSS, VLASS epoch 1, WENSS, TGSS, LoTSS DR2, GLEAM or ROSAT 2RXS counterpart |
| literature | SIMBAD: nothing within 60″. NED: AllWISE entry only. VizieR: listed in the Assef et al. (2018) R90 WISE AGN candidate catalogue (colour-selected) |
| foreground dust | E(B−V) = 0.03 (SFD); 0.027 (Schlafly & Finkbeiner 2011) |

## SPHEREx spectrum

We ran aperture photometry (r = 2 px = 12.3″, local annulus background) on 369 SPHEREx DR1 and QR3 spectral
images; 316 have clean apertures. Fluxes agree with W1 and W2 to ~10 % with no aperture correction.
Binned values are in `results/track_d/followup/J093730.45+754515.7_spherex_binned.csv`.

* **Continuum:** steeply rising, Fν ∝ λ^~5 from 2 to 5 µm (0.03 mJy at 2 µm, 2.3 mJy at 4.9 µm). It is
  detected at ~5σ, combined, at 1.5–2.5 µm and not detected below 1.25 µm (< ~0.02 mJy). A 200–600 K
  blackbody would be ~10× fainter than this at 2 µm, so there is a hotter (≳ 800 K) component.
* **Emission line at 3.11 µm:** three independent images at 3.10–3.13 µm give 0.46 ± 0.02 mJy, against a
  continuum of ~0.23 mJy interpolated from 2.85–3.0 and 3.18–3.35 µm (line/continuum ≈ 2.0, ~10σ). Two
  2MASS stars within 5′, measured in the same images, are flat to 3 % at that wavelength, so the feature
  is not instrumental. The line is unresolved at SPHEREx resolution (R ≈ 40).
* **No ice absorption** at 3.0 µm (H₂O) or 4.27 µm (CO₂).

## Interpretation

| option | verdict |
|---|---|
| fully enclosed star (cool thermal shell) | **disfavoured**: a passive 200–600 K emitter makes neither the emission line nor the 1.5–2.5 µm continuum |
| cold brown dwarf | **excluded**: W2−W3 = 4.3 is far too red, and a T/Y dwarf at W2 = 12.4 would be within ~10 pc and would typically move hundreds of mas/yr |
| dusty AGB / post-AGB star | **unlikely**: no large-amplitude variability over 14 years, and at b = 36° a luminous one would sit tens of kpc out in the halo |
| embedded protostar (Class 0/I) | **unlikely**: no ice absorption, no catalogued cloud, E(B−V) = 0.03 |
| **dust-obscured AGN, Hα at z ≈ 3.74** | **preferred if the host is as faint as the optical limits imply**: rest-frame 0.16–1.05 µm in SPHEREx, hot-dust continuum, UV dropout in Legacy Survey. νLν(W4) ≈ 6 × 10⁴⁷ erg/s (no lensing correction), Hot-DOG-like but ~2.5 mag brighter in W1 than Hot DOG selection (Eisenhardt et al. 2012) allows |
| dust-obscured AGN, Paα at z ≈ 0.66 | **possible**: νLν(W4) ≈ 9 × 10⁴⁵ erg/s, a typical obscured quasar, but then the host galaxy must be well below L* to escape Legacy Survey (z ≈ 23 AB) |
| other lines (Paβ z ≈ 1.43, Brγ z ≈ 0.44, He I z ≈ 1.87) | not excluded by SPHEREx alone |

## Suggested follow-up

1. **Near-IR spectrum** (e.g. Keck/MOSFIRE, LBT/LUCI, Gemini/GNIRS; K ≈ 20 AB expected from SPHEREx):
   for z = 3.74, look for Hβ + [O III] near 2.30–2.37 µm; for z = 0.66, look for Paβ at 2.13 µm and
   He I 1.083 µm at 1.80 µm. This settles the redshift.
2. **Deep optical/NIR imaging** (r ≲ 26, K ≲ 22) for the host galaxy and any lensing structure.
3. **Sub-mm/mm continuum and CO** (NOEMA, SMA) if z ≈ 3.7, to measure the cold dust and confirm the redshift.
4. **Radio** deeper than VLASS (< 0.1 mJy) to place it on the radio-loud/quiet divide.

## Why previous work missed it

It is in no targeted study. Gaia-based Dyson-sphere searches (Project Hephaistos, Suazo et al. 2022, 2024)
need a Gaia star. Hot DOG selection needs W1 > 17.4 (Vega); this source has W1 = 14.8. It appears only as an
automatic entry in all-sky catalogues (AllWISE, CatWISE, Assef et al. R90), and SPHEREx spectra of this
part of the sky only became public in 2025–2026.
