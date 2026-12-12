# Track D: fully covered Dyson spheres

## Why a separate track

Tracks A–C start from a Gaia star. A swarm that intercepts essentially all of its star's light (a
"complete" swarm, or nested Matrioshka layers) leaves no optical star: it appears only as a mid-infrared
blackbody at the temperature of its outermost radiating layer, carrying the star's whole luminosity.
A rigid shell is mechanically unstable, but a dense swarm of independently orbiting collectors can persist
for very long times, so this is a reasonable end state for the swarm hypothesis.

Searches for this signature so far: Slysh (1985), Jugaku & Nishimura (1991–2004), Timofeev et al. (2000)
and Carrigan (2009, ApJ 698, 2075) with IRAS; the Ĝ survey (Wright et al. 2014, ApJ 792, 26/27; Griffith
et al. 2015, ApJS 217, 25) for whole galaxies with WISE. Recent Gaia-based searches (Zackrisson et al. 2018;
Suazo et al. 2022, 2024) need a Gaia star and so cannot find complete spheres.

## Method

1. **Pre-selection (IRSA AllWISE).** W3 and W4 S/N ≥ 5, point-like (`ext_flg = 0`), clean W3/W4 artefact
   flags, and loose colours around a 200–600 K blackbody: W3−W4 0.6–2.8, W2−W3 > 2, W1−W2 > 1
   (non-detections kept as upper limits). 112 RA×Dec units of ~400 deg².
2. **No optical counterpart.** Gaia DR3 sources within 10″ are found with an IRSA upload cross-match;
   any within 3″ rejects the source. 2MASS detections also reject it (a ≤ 700 K blackbody is invisible at 2 µm).
   This is where "near-complete" is defined: residual starlight must be below the Gaia limit.
3. **Cool-blackbody test.** One and two blackbodies (150–700 K) are fitted to J, H, Ks, W1–W4 with upper
   limits. Sources that need hot dust or a photosphere fail (most AGB stars, YSOs, AGN). A power law is
   fitted for comparison.
4. **Mimic flags** (kept, but marked): |b| < 5°, ≥ 2 other selected sources within 10′ (star-forming
   regions), WISE variability (AGB/Mira), blending, poor PSF fit, Moon contamination, power-law preferred,
   and hot dust-obscured galaxy (Hot DOG) colours (Eisenhardt et al. 2012).
5. **Tiers.** `rejected` fails 2–3; `flagged` passes but carries a mimic flag; `clean` passes everything.
   A clean source is still almost certainly a galaxy, an obscured AGN or an embedded star until vetted
   (docs/cautions.md).
6. **Upper limits** (`pipeline/track_d/limits.py`). For each stellar class and temperature, the distance at
   which a fully enclosed star still passes W3 and W4 at 5σ, the number of disc stars inside it, and a 95 %
   Poisson limit counting every unexplained source as possibly real.

## Limitations

* Without a parallax the distance and luminosity are unknown, so a faint source at high latitude is
  photometrically degenerate with a distant dusty galaxy. Mid-IR spectra (SPHEREx, JWST) are the real test:
  natural dust shows 9.7/18 µm silicate and PAH features; a solid-state radiator should not.
* Layers colder than ~200 K are not detected in W3 and need AKARI FIS or IRAS 60–100 µm (not done yet).
* Mid-IR extinction and source confusion in the inner Galactic plane are ignored in the reach estimate.
* Stellar densities are rounded local values; the limits are order-of-magnitude.

## Follow-up of single sources

`python -m pipeline.track_d.followup <designation> --ra <deg> --dec <deg>` (workflow `track-d-followup`)
queries AllWISE, CatWISE, NEOWISE, 2MASS, Gaia, Pan-STARRS, Legacy Survey, AKARI/IRAS/Herschel/Planck,
SIMBAD, NED, VizieR (radio, X-ray, AGN and YSO catalogues), the dust map, and measures a SPHEREx
spectrum from every DR1/QR3 image, with two nearby 2MASS stars as instrumental controls.

* **J093730.45+754515.7** (the brightest high-latitude optical dropout): rejected as a probable
  dust-obscured AGN. SPHEREx shows a 3.11 µm emission line and a hot continuum. See
  [track_d_J093730.md](track_d_J093730.md).
