# Track G: galaxy-scale waste heat (Kardashev Type III)

**Question.** Has any civilisation taken over a large share of the starlight in a whole galaxy? If it
captures a fraction *f* of the starlight and re-radiates it as waste heat at roughly 150–600 K, the
galaxy should (1) shine more brightly in the mid-infrared (WISE W3 at 12 µm, W4 at 22 µm) than its
stars and star formation explain, and (2) look too faint in the optical for its stellar dynamics.

**Earlier work.** The G-HAT survey (Wright et al. 2014; Griffith et al. 2015) fitted the WISE colours of
~100,000 resolved and point-like galaxies and found none reprocessing more than ~85% of its starlight,
and ~50 with more than 50%, all with natural explanations. Garrett (2015) used the far-infrared/radio
correlation for a similar test.

## What is new here

1. **A hard per-galaxy limit, G-HAT style.** Treat every W3/W4 photon as waste heat from a blackbody at
   T = 150, 200, 300, 450 or 600 K. The power that could be hidden, `f_max`, is the smaller of the two
   bands' values, worst case over T. It needs no model of natural dust emission, so it is an upper limit
   for each galaxy; for WISE non-detections the All-Sky 95% upper-limit magnitude is used.
2. **Excess over "twins".** For each galaxy we take its 50 nearest neighbours in (MPA-JHU stellar mass,
   MPA-JHU star formation rate, redshift, dereddened g−r, bulge fraction) and use their median W3 and W4
   luminosity as the expected value, with their scatter as the error. Natural mid-infrared emission from
   star formation and old stars is thereby calibrated on ~10⁵ real galaxies instead of a template.
3. **Optical deficit from dynamics.** Starlight cannot be hidden from the gravitational field. Each
   galaxy's r-band luminosity is compared with its neighbours in (velocity dispersion, half-light size in
   kpc, redshift, bulge fraction), a fundamental-plane-like estimate. A galaxy that hides starlight is
   too faint for its dynamics.
4. **Energy balance.** The extra mid-infrared power (as a 300 K blackbody) should roughly equal the
   starlight missing from the optical. Candidates where the two agree within a factor of 3 are listed
   first (`balance_ok`).
5. **Newer data for follow-up.** For the top candidates: Legacy Survey DR10 forced unWISE W3/W4 photometry,
   which is deblended with the optical model and so tests whether a neighbour inside the 12″ W4 beam
   produced the excess; AllWISE; Milliquas, Assef+2018 WISE AGN and radio (NVSS, FIRST); SIMBAD and NED;
   SPHEREx spectra (3.3 µm PAH means ordinary star formation; the Track D J093730 lesson is that a hot
   continuum with a line is an obscured AGN).

## Sample and data

SDSS DR17 SkyServer (`SpecObj` ⨝ `PhotoObj` ⨝ MPA-JHU `galSpecExtra`/`galSpecLine` ⨝ `wise_xmatch` ⨝
`wise_allsky`), class GALAXY, zWarning = 0, 0.01 < z < 0.15, in 72 slices of 5° in RA. One spectrum per
photometric object. Archive access works only from GitHub Actions.

## Cuts for a candidate

Clean WISE photometry (cc_flags 0000, nb = 1, not extended in 2MASS), not an AGN by BPT (MPA-JHU class
3/4/5) or by WISE colour (W1−W2 > 0.5 Vega), W3 S/N ≥ 5, W3 excess > 3σ over twins and W4 not below
its twins. `flag_both` adds an optical deficit > 2σ (velocity dispersion 70–420 km/s, error < 20%).

## Known limitations

- `L_star,bol ≈ 2.5 × νLν(r)` is uncertain by about ±50%; f values scale with it.
- No k-corrections (z < 0.15); W3 at z = 0.15 samples rest-frame 10.5 µm, so twins at similar z are used.
- MPA-JHU SFRs for galaxies without strong lines come from D4000 and are uncertain by ~0.5 dex, which
  widens the twin scatter (conservative).
- SDSS fibre velocity dispersions are reliable mainly for bulge-dominated galaxies; disk galaxies get no
  optical-deficit test.
- WISE All-Sky profile photometry underestimates extended galaxies; these are excluded from the
  candidate list but kept in the limits.
- A civilisation that caps its galaxy's starlight completely would also hide the stellar dynamics
  tracers used here only if it hid the stars themselves; this method does not cover dark galaxies.

Results: `results/track_g/` (`SUMMARY.md`, `summary.json`, `candidates.csv`, `followup_brief.json`,
`vetting.json`). Nothing here is a detection; see [cautions.md](cautions.md).
