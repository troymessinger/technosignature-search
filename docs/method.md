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
W3 photometric quality A or B, S/N > 5 in W3 or W4.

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

## Known limitations

* With only W2–W4, swarm and dust often fit equally well; the template mainly acts as a colour test.
  SPHEREx and JWST spectra are what would separate them.
* WISE W4 is shallow with a 12″ beam; bright nearby stars give the most robust limits.
* Gaia DR3 is the default until the DR4 table names are verified (`GAIA_RELEASE=gaiadr4`).

## Prior work

Suazo et al. 2022, 2024 (MNRAS 531, 695; Project Hephaistos); Ren et al. 2026 (arXiv:2607.03619);
Socas-Navarro 2018 (ApJ 855, 110); Sallmen et al. 2019 (arXiv:1909.10061); Zuckerman et al. 2023
(arXiv:2312.07903); Wright et al. 2019 (arXiv:1907.07830).
