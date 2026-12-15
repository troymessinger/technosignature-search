# Track G: galaxy-scale waste heat (SDSS DR17 + MPA-JHU + WISE)

Archival search, not a detection. See docs/track_g.md and docs/cautions.md.

- Galaxies (0.01 < z < 0.15, SDSS spectra with MPA-JHU) matched to AllWISE: 557,369; with clean WISE and sane SDSS photometry (the sample below): **438,265**
- Conservative limit (all W3/W4 light treated as waste heat, worst case over 150-600 K): median galaxy f_max = 0.0907; galaxies with f_max < 1%: 11,427, < 10%: 242,678
- Galaxies whose W3/W4 could hold more than 50% / 75% / 85% of their power at 300 K: 40 / 0 / 0
- Clean, non-AGN galaxies with W3 excess > 3 sigma over their twins: 623; of these also > 2 sigma too faint in the optical for their velocity dispersion and size: 8; with infrared excess power within 3x of the missing starlight: 1

Failed slices: none

Top candidates are in candidates.csv (unvetted; most are expected to be dusty starbursts, hidden AGN or blends in the 12 arcsec W4 beam).
