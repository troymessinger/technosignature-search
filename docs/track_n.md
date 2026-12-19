# Track N: odd elements in stellar spectra

**Question.** A civilisation that dumps nuclear waste into its star, or uses it as a beacon, could leave
lines of elements that should not be there: technetium (no stable isotope; longest half-life 4.2 Myr),
promethium (17.7 yr) or extra actinides (Th, U). Przybylski's star (HD 101065) is the famous puzzle;
whether it really shows Pm or actinides is still argued (arXiv:2304.13623 finds every tested Pm line
blended).

**Data.** Every public HARPS Phase 3 1D spectrum in the ESO archive with S/N ≥ 50 (R = 115,000,
378–691 nm), one spectrum per star (the highest S/N), about 9,700 stars. Gaia DR3 colour and parallax
come from IRSA (Gaia DR3 cross-match within 60″, brightest source with G < 15; HARPS pointings can be ~40″ off). HARPS mostly observed nearby FGK and M dwarfs for planet searches, the stars where these
lines have no natural source at all.

**Method: spectral twins, not models.** Abundance analyses need a complete line list and a model
atmosphere, and argue for decades about blends. Here each star is compared only with the 30 HARPS stars
most like it (Gaia BP−RP, absolute G, an Fe I line-strength index, and line width from the
cross-correlation function). Whatever blends sit at a Tc line sit there in the twins too. For each line,
the mean depth inside ±½ FWHM of the rest wavelength is compared with the twins' depths:
z = (depth − twin median) / √(twin scatter² + photon noise²).

- A line **hits** when z ≥ 4 and windows 0.3 Å either side do not show comparable excess (which a broad
  blend, a bad continuum or a wrong radial velocity would).
- An element **passes** when ≥ 2 of its lines hit and the mean z of its lines is ≥ 4.
- The same test at ~45 fixed control wavelengths shows how often the star looks odd at random places.
  A star odd at more than 10% of them (chemically peculiar, double-lined binary, poor twins) cannot be a
  candidate.

Lines (air, Å): Tc I 4031.63, 4238.19, 4262.27, 4297.06; Pm II 5546.08, 5576.02; Th II 4019.13, 4086.52,
4094.75; U II 3859.57, 4050.04, 4090.13. Tracers: Eu II (r-process) 4129.70, 4205.04, 6645.10; Ba II
(s-process) 5853.67, 6141.71, 6496.90. Sources are in `pipeline/track_n/lines.py`.

**Natural look-alikes set aside** (flags in `scores.csv`; an element is never a candidate while one of its
blocking flags is set):

| Element | Natural source | How it is set aside |
|---|---|---|
| Tc | s-process in thermally pulsing AGB stars (intrinsic S, MS and C stars) | Gaia M_G < 0 and BP−RP > 1.5; Stephenson S-star and Alksnis carbon-star catalogues |
| Pm, Th, U | Mis-identified rare-earth lines in Ap, HgMn and Am stars | BP−RP < 0.35; Renson & Manfroid Ap/Am/HgMn catalogue |
| Th, U | r-process-enhanced metal-poor stars | Eu II excess passes the same test |
| all | Binaries, peculiar stars, bad twins | control-wavelength oddity, twin distance, missing Gaia match |

**Rest frame (v2).** Line windows sit at the star's rest wavelength, so the radial velocity matters to
±1 km/s. Our Fe I cross-correlation is used unless it is more than 5 km/s from the HARPS pipeline's own
CCF velocity in the file header (or, failing that, Gaia DR3); then the reference velocity is used and the
star is flagged `rv_from_harps_drs` / `rv_from_gaia`. v1 put Przybylski's star at −249 km/s this way.

**Injection-recovery (v2).** In every spectrum, a Gaussian line of 10, 20 and 40 mÅ (width from the
star's own CCF) is added at each Tc, Pm, Th and U line, one at a time, and the depths re-measured. The
element test is then re-run on the injected depths against the same, un-injected twins. The fraction of
stars where the element would have passed is the search's completeness at that strength.

**Limits.** For stars with no blocking flag, the 5σ equivalent-width limit of each element's best line
is reported (the twin scatter, not photon noise, usually sets it). Turning these into abundances needs
model atmospheres and is left for later.

**Controls.** Przybylski's star is in the sample and is expected to be flagged `hot_star`/`cp_star` or
`odd_everywhere`, not to become a candidate. `tests/test_track_n.py` injects Tc lines into one synthetic
star of 40 and checks it is the only candidate.

**Run.** `odd-elements.yml`: dispatch with `units` (about 50 stars each, 16 shards). Results:
`results/track_n/units/N-*.json` (measurements), `scores.csv`, `candidates.csv`, `summary.json`,
`SUMMARY.md`. Vetting decisions go in `results/track_n/vetting.json` keyed by Gaia DR3 source_id.

**Not yet covered.** UVES and FEROS spectra (more hot and evolved stars), odd isotope ratios, Pu and the
heavier actinides claimed for HD 101065 (no lines clean enough at HARPS resolution), APOGEE/GALAH (their
wavelength ranges miss the Tc and actinide lines).

Nothing here is a detection; see [cautions.md](cautions.md).
