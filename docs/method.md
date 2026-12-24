# Method (Track A)

## Hypotheses (to test, not assume)

* **H1** Radiators run at T_rad ≈ 300–380 K whatever the host star or orbit (chip-limited pumped loops).
  Wien peak 7.6–9.7 µm, so the excess shows in WISE W3 (12 µm) and W4 (22 µm).
* **H2** Energy balance: infrared excess = optical deficit. A fraction η ≈ 0.25 of the captured power is
  radiated at T_rad, the rest at the solar-array temperature T_arr.
* **H3** Smooth grey-body spectrum: no silicate (9.7, 18 µm) or PAH features. WISE alone can't test this;
  it is checked in vetting with SPHEREx DR1 spectra.
* **H4** Scale: ~17 kg of hardware per kW of compute; ~5 km² of arrays + radiators per GW.

## Sample and cuts

Gaia stars with parallax > 3.33 mas (within 300 pc), parallax/error > 10, RUWE < 1.4, matched to AllWISE
and 2MASS with the Gaia Archive's best-neighbour tables. Clean W3/W4 contamination flags, not extended,
W3 photometric quality A or B, 2MASS Ks quality A, B or C (since 2026-12-23: Ks predicts the star's infrared light), S/N > 5 in W3 or W4.

## Photosphere

Ks−W2, Ks−W3, Ks−W4 photospheric colours are calibrated as a running median against Gaia BP−RP using the
unit's own stars (with 3σ clipping), and the robust scatter is added to the error budget. Bolometric
flux comes from Ks and Teff (Gaia GSP-Phot, or a BP−RP relation when missing).

## Limits

For each star, each T_rad in 300–380 K and each T_arr in 150–500 K, the largest covering fraction still
consistent with W3 and W4 at 3σ. The worst case over T_arr is kept. Counts of stars sensitive to each f
add across units; with no surviving candidate, the 95 % limit on the fraction of stars hosting a swarm
is about 3/N.

## Candidates

Stars with ≥ 5σ excess in W3 or W4 are fitted with the swarm model (f free on the T_rad × T_arr grid) and
with single-temperature dust (60–1500 K). Automatic flags: AGN-like W1−W2 > 0.8, multiple Gaia sources
in the WISE match, elevated RUWE, WISE variability. Then human/Claude vetting (docs/cautions.md).

`pipeline.vet` also runs an infrared proper-motion check (`pipeline/track_a/ir_motion.py`): the CatWISE2020
source must sit where the Gaia star was in 2015.4 (within 1″) and share its motion (within 3σ, with a
10 mas/yr per-axis floor for CatWISE systematics). A stationary background galaxy fails this when the star
moves fast enough. The check only tests the excess itself when the excess shows in W2 (`chi_W2` ≥ 3); for a
W3/W4-only excess it confirms the cross-match but cannot rule out a background source in the 6–12″ beams,
so the AllWISE profile-fit χ² per band is saved as a blend hint. Idea borrowed from the ELG mid-IR study
(github.com/pharaouk/elg-discoveries). Re-check chosen stars with `python -m pipeline.vet --sources <ids>`.

### Second screen: is the heat at the star?

`pipeline/track_a/centroid.py` fits the position of every candidate in the AllWISE W3 and W4 images.
`pipeline/track_a/screen.py` turns that into a place for the excess: if a share q of the light is excess, a shift d
means its source is d / q from the star. Position errors come from control stars that passed the bulk rules.

* **Rejected**: the shift is larger than in 97 % of control stars and the source lies more than 1.5″ away.
* **Restored**: rejected earlier only for a neighbour, but the image puts the excess on the star and the neighbour is more
  than twice as far away as the largest offset allowed.
* **Ranked**: tier 1 = at the star, no simple explanation found; tier 2 = position unclear; tier 3 = a known or likely
  natural cause (young star, published excess, debris disc, dust cloud, brightness that does not fit a swarm).

Checks: the planted swarms of `blind_tests/track-a-1` that passed the bulk rules are given the offsets of control stars;
the screen prints how many it would reject (2.7 % in the first run). W4 errors rest on only 66 control stars.
A tier 1 place is not proof: about 4-5 chance galaxies per square arcsecond remain in the full candidate list, so roughly
one in 16 of the excesses within 1″ of their star is expected to be one. **Tier 1 is a reading order, not a detection.**

`results/vetting_auto/known.json` was collected once (2026-12-23) by position match in VizieR, not by code in this
repository. Young stars: Zari 2018, Kerr 2021 and 2022, Prisinzano 2022, BANYAN, Kounkel 2018, Hunt 2023 clusters. Published
excess: Cotten 2016, Chen 2014, Patel 2014, McDonald 2017, Moór 2021, Contardo & Hogg 2024, Theissen & West, Mizuki 2024. Spectral types: Skiff.
Lists of young stars chosen by infrared excess are left out, because a swarm would be in them too.

The screen also rejects stars whose 2MASS Ks failed (`bad_ks`): the search predicts W3 from Ks, so a Ks that is too faint makes an
ordinary star look infrared-bright. `pipeline/track_a/hidden.py` subtracts a star from the Pan-STARRS images to show what hides in its
glare; its result is read by eye. The 40 tier 1 stars of 2026-12-23 were vetted one by one with it: docs/track-a-top40.md.

The upper limits still use the bulk rules alone, so this screen does not change them. After `autovet`, run
`python -m pipeline.track_a.centroid`, `python -m pipeline.track_a.screen` and `python -m pipeline.aggregate`.

## Known limitations

* With only W2–W4, swarm and dust often fit equally well; the template mainly acts as a colour test.
  SPHEREx and JWST spectra are what would separate them.
* WISE W4 is shallow with a 12″ beam; bright nearby stars give the most robust limits.
* Gaia DR3 is the default until the DR4 table names are verified (`GAIA_RELEASE=gaiadr4`).

## Prior work

Every search and open object: docs/prior-work.md.

Suazo et al. 2022, 2024 (MNRAS 531, 695; Project Hephaistos); Ren et al. 2026 (arXiv:2607.03619);
Socas-Navarro 2018 (ApJ 855, 110); Sallmen et al. 2019 (arXiv:1909.10061); Zuckerman et al. 2023
(arXiv:2312.07903); Wright et al. 2019 (arXiv:1907.07830).
