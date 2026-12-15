# Track L: star lifting

**Question.** Has any nearby star been mined by its own civilisation? "Star lifting" (Criswell 1985) means
pulling material off a star, for fuel, for construction, or to make the star last longer. Mining changes two
things we can measure in public survey data:

1. **Surface chemistry.** Removing or stirring the outer layers changes the surface composition. Lithium is
   the most fragile (it burns at about 2.5 million K, so any mixing destroys it), and selective removal of
   heavy elements changes [Fe/H]. Stars born together (wide binaries, open clusters) start with the same
   composition to within a few hundredths of a dex, so a mined star should stand out from its siblings.
2. **Mass against evolutionary state.** A lifted star loses mass but keeps its partly burned core. In a pair
   of stars of the same age, the more massive one always evolves first. A mined star can end up as an evolved
   subgiant whose main-sequence companion is *more* massive than it is: an "inverted" pair.

Both signs also have natural causes, listed below, so every flag is a candidate for vetting, never a detection.

## Data (all public, fetched in GitHub Actions)

| What | Source | Use |
|---|---|---|
| 1.3 million wide binaries, chance-alignment control | El-Badry, Rix & Heintz 2021 (VizieR J/MNRAS/506/2269), `R < 0.1`, both stars G < 16 | birth siblings; the shifted catalogue gives unrelated pairs as a control |
| Open-cluster members | Hunt & Reffert 2023 (VizieR J/A+A/673/A114), membership probability ≥ 0.7, open clusters only (globulars such as ω Cen have real metallicity spreads) | birth siblings |
| GALAH DR4 | allstar FITS (Buder et al. 2025): `flag_sp == 0`, S/N(ccd3) > 30 | [Fe/H], A(Li) (detections and upper limits), mass, age |
| APOGEE DR17 | allStarLite (Abdurro'uf et al. 2022): STAR_BAD unset, `FE_H_FLAG == 0`, S/N > 70 | [Fe/H] |
| Gaia DR3 GSP-Spec | `astrophysical_parameters`, first 13 `flags_gspspec` digits 0 | [M/H] |

LAMOST is not used yet (its full catalogues are served from China and are slow from Actions); it is the
obvious next addition, mainly for lithium.

## Tests

| Test | Flag when | Main natural causes |
|---|---|---|
| `binary_feh` | twins (ΔTeff < 300 K, Δlogg < 0.3) differ by ≥ 0.20 dex and ≥ 5σ, with errors rescaled so twins have unit robust scatter | planet engulfment (typically ≤ 0.1 dex), atomic diffusion, unresolved third star, bad fit of one spectrum, chance alignment |
| `binary_li` | Teff twins (ΔTeff < 150 K) differ in A(Li) by ≥ 1.0 dex and ≥ 4σ; an upper limit counts only on the low side | rotation and spin-down history, engulfment (Li-rich side), one star a short-period binary (tidal mixing) |
| `cluster_feh` | member's [Fe/H] off the median of siblings with similar Teff (±400 K) and logg (±0.5), ≥ 5 of them, by ≥ 0.25 dex and ≥ 5σ (sibling scatter ≥ 0.03 dex). Matching Teff cancels survey systematics such as metal-poor cool dwarfs | non-member (check RV offset), hot Am/Ap star, binary |
| `cluster_li` | A(Li) off the median of same-Teff siblings (±150 K, ≥ 4 detections) by ≥ 1.0 dex and ≥ 4σ | the large real Li spread in young clusters, non-member, blue straggler |
| `inverted_evolution` | within 500 pc, one star is a subgiant (> 1 mag above the empirical main-sequence ridge, BP−RP 0.55–1.3, M_G 1.5–4.5) and its main-sequence companion is ≥ 0.5 mag brighter and ≥ 0.1 bluer | blue straggler (inner-binary merger or mass transfer: expected at the per-cent level), pre-main-sequence star in a young pair, extinction, wrong parallax |

Each flag is also checked for natural explanations that show in the data: RV offset from the companion or
cluster > 5 km/s, Gaia RUWE > 1.4 or a Gaia non-single-star solution (unresolved companion), Teff < 4000 K
(poor spectral fits), vsini > 20 km/s. Flags with any of these are marked `explained`; the rest are `candidate`.

The `control_shifted_feh_*` rows run the same twin selection on unrelated stars: true binaries must be far
more alike than these, which checks that the binary test works at all.

## Running

    python -m pipeline.track_l.run            # in Actions: star-lifting workflow (dispatch on main commits results)

Output: `results/track_l/summary.json` (statistics, thresholds, top 40 per test, provenance),
`candidates.csv` (every flag) and `SUMMARY.md`. Vetting goes in `results/track_l/vetting.json`, keyed by
Gaia DR3 source_id (cluster tests) or `id1+id2` (pair tests), with a reason a person can check.

## Vetting a candidate

1. Same star in another survey: does APOGEE or GSP-Spec agree with GALAH (`other_surveys_delta`)?
2. Spectrum quality: S/N, `flag_sp`, vsini, double lines, RUWE > 1.4 (unresolved companion).
3. Radial velocity: does it match the companion or cluster (`rv_offset`)? A mismatch means a non-member or a
   short-period binary.
4. Literature: known blue straggler, Am/Ap star, engulfment candidate, or chemically peculiar star.
5. For inverted pairs: spectroscopic logg of the evolved star (subgiants 3.5–4.1), lithium and activity of
   both (young pairs), extinction.

A candidate that survives all five is still only a target for new spectra. See docs/cautions.md.
