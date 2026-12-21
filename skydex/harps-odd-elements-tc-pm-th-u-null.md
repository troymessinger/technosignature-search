---
id: harps-odd-elements-tc-pm-th-u-null
name: No unexplained technetium, promethium, thorium or uranium lines in 4,591 HARPS stars
batch_count: 4591
short_description: Twin-comparison search of public HARPS spectra finds no star with unexplained Tc, Pm, Th or U lines
claim: 'A search of the best public HARPS spectrum of 4,800 stars (4,591 scored) for excess absorption at lines of technetium,
  promethium, thorium and uranium, each star compared with its 30 nearest spectral twins rather than with a model atmosphere,
  finds no candidate: the 12 element-level excesses are all in 11 stars that are also anomalous at more than 10 % of random
  control wavelengths, so none is isolated to these elements. Injecting synthetic lines into every real spectrum shows that
  a 40 mÅ line at each listed line would have been found in 69 % (Tc) and 73 % (Th) of 3,816 and 3,409 unflagged stars, and
  in about 40 % for Pm and U; 20 mÅ lines are found about half the time for Tc and Th.'
claim_type: null-result
kind: technosignature-null-result
moving: false

discoverer: "Troy (@troymessinger), technosignature-search project"
github: [troymessinger]
discovered_date: "2026-12-19"

viewer: data-plot

images:
  cutout: null
  cutout_label: null
  fov_arcsec: null
  survey: auto
  blink_surveys: []
  scale_label: null
  figure: null
  figure_caption: null

identifiers: []

summary_rows:
  - label: stars with HARPS S/N ≥ 50 / scored / no blocking flag
    value: "4,800 / 4,591 / 3,816 (Tc), 3,409 (Pm, Th, U)"
  - label: element-level excesses / candidates
    value: "12 / 0"
    dim: "all 12 also odd at > 10 % of random control wavelengths"
  - label: completeness for a 40 mÅ line (Tc / Pm / Th / U)
    value: "69 % / 40 % / 73 % / 44 %"
    dim: "synthetic lines injected into every real spectrum"
  - label: median 5σ single-line limit (Tc / Pm / Th / U)
    value: "15.5 / 12.4 / 14.0 / 16.6 mÅ"

viewer_data:
  export_pill: "No odd-element stars in 4,591 HARPS spectra"
  plot:
    mode: scatter
    title: "Fraction of unflagged stars in which an injected line would have been found"
    x_label: "Injected equivalent width per line (mÅ)"
    y_label: "Fraction recovered"
    series:
      - label: "Tc (3,816 stars, 4 lines)"
        points: [[10, 0.061], [20, 0.459], [40, 0.691]]
      - label: "Th (3,409 stars, 3 lines)"
        points: [[10, 0.122], [20, 0.517], [40, 0.734]]
      - label: "U (3,409 stars, 3 lines)"
        points: [[10, 0.005], [20, 0.065], [40, 0.441]]
      - label: "Pm (3,409 stars, 2 lines)"
        points: [[10, 0.005], [20, 0.05], [40, 0.404]]

reproduce:
  command: "Dispatch the odd-elements workflow (python -m pipeline.track_n.run per unit of ~50 stars, then pipeline.track_n.aggregate)"
  files:
    - path: findings/code/harps-odd-elements-tc-pm-th-u-null/summary.json
      label: Pipeline summary (tiers, flag counts, limits, injection-recovery, Przybylski's star control)
  repo: "https://github.com/troymessinger/technosignature-search/tree/7615221b5bb750707a6a585811e38a538c1ad93c"
  data_inputs: "ESO archive HARPS Phase 3 1D spectra (ivoa.ObsCore, S/N ≥ 50, solar-system targets removed, best spectrum per star); Gaia DR3 by IRSA upload cross-match (60 arcsec, G < 15); VizieR III/260 (Ap/HgMn/Am), III/168 (S stars), III/227 (carbon stars). Method: docs/track_n.md; results: results/track_n/."

credit:
  observed_by: "HARPS at the ESO 3.6 m telescope, La Silla (ESO archive, Phase 3); Gaia (ESA/DPAC)"
  measured_by: "technosignature-search pipeline (pipeline/track_n/), run in GitHub Actions by AI agents (Claude) for @troymessinger"
  found_by: "Troy (@troymessinger), technosignature-search Track N"

data:
  survey: "HARPS (ESO Phase 3), Gaia DR3"
  release: "ESO archive HARPS ADP 1D spectra as of 2026-12-19; Gaia DR3"
  usage_rules: "Public archive data (proprietary spectra excluded)."

known_check:
  date: "2026-12-21"
  sources:
    - "Skydex findings (main at c301e218, text search for technetium, promethium, fissile, nuclear waste, Przybylski, HD 101065): no entry searches stellar spectra for Tc, Pm, Th or U as a technosignature. Related: rare-earth-rich Ap stars in GALAH (galah-dr4-four-przybylski-star-analogs, galah-dr4-seven-przybylski-star-analogs, bps-cs-22959-0126-and-ree-ap-r2-survey), which are natural look-alikes, and laser-line searches of ESO spectra (eso-espresso-harps-40star-laser-limits, eso-keplerian-orbital-laser-1001-spectra), which look for emission rather than absorption"
    - "Literature known to us: Tc in AGB/S stars (e.g. Little, Little-Marenin & Bauer 1987; Uttenthaler et al. 2007); Przybylski's star Pm/actinide claims (Cowley et al. 2004; Fivet et al. 2007) and the 2023 re-analysis (arXiv:2304.13623) finding every tested Pm line blended; Whitmire & Wright (1980) proposed fissile-waste dumping into stars as a technosignature"
  result: "We know of no published survey-scale search of high-resolution archival spectra for unexplained Tc, Pm or actinide lines. This was a quick literature check, not a full review."

reported_to: "not yet"
---

## Evidence
- **Lines (air, Å):** Tc I 4031.63, 4238.19, 4262.27, 4297.06; Pm II 5546.08, 5576.02; Th II 4019.13, 4086.52, 4094.75; U II 3859.57, 4050.04, 4090.13. Tracers: Eu II (r-process) and Ba II (s-process), three lines each.
- **Twins, not models:** each star is compared with the 30 HARPS stars nearest in Gaia BP−RP, absolute G, an Fe I line-strength index and line width. Blends at a listed line are shared by the twins. A line hits at z ≥ 4 when windows 0.3 Å either side are not also deep; an element passes with ≥ 2 hits and mean z ≥ 4.
- **Control wavelengths:** the same test at ~45 fixed wavelengths away from listed lines. Stars odd at more than 10 % of them (256) cannot be candidates.
- **Natural look-alikes set aside:** luminous cool giants (M_G < 0, BP−RP > 1.5) and catalogued S and carbon stars for Tc; hot stars (BP−RP < 0.35) and catalogued Ap/HgMn/Am stars for Pm, Th, U; Eu-enhanced stars for Th and U.
- **Rest frame:** a two-pass cross-correlation (strong H, Ca, Na, Mg lines, then Fe I), replaced by the Gaia DR3 velocity when they differ by more than 5 km/s (631 stars). 1,129 stars have no independent velocity to confirm it.
- **Injection-recovery:** in every spectrum, Gaussian lines of 10, 20 and 40 mÅ (width from the star's own lines) were injected at each target line and the full element test re-run against the un-injected twins.

## Measured
- Element passes: Tc 8, Th 3, U 1, Pm 0, in 11 stars; every one also flagged odd at random wavelengths. Several are known chemically peculiar stars (for example HD 217522, a roAp star).
- Control, Przybylski's star (HD 101065): velocity +7.5 km/s (the proposal's target velocity in the file header is +10.2 km/s); strongly anomalous at Eu (mean z 23), Tc, Pm and Th (mean z ≈ 10) and at 68 % of control wavelengths, so it is flagged as peculiar everywhere rather than isolated at any one element. This matches published analyses in which its rare-earth lines blend every Pm and Tc line.
- Median 5σ single-line equivalent-width limits: Tc 15.5, Pm 12.4, Th 14.0, U 16.6 mÅ (10th–90th percentile about 7–66 mÅ).

## Inferred
- An unflagged HARPS star (mostly nearby FGK dwarfs from planet searches) carrying ~40 mÅ lines of Tc or Th would most likely have been found; Pm and U need stronger lines because they have fewer or more blended lines.
- Equivalent widths are not converted to abundances; that needs model atmospheres.

## Confidence
The counts, limits and injection fractions are computed directly by the pipeline. Completeness is measured per star, but only for lines injected at all of an element's listed lines at once; partial-line signals are less likely to be found. Stars that are peculiar everywhere, including any civilisation-polluted star whose spectrum is odd at many wavelengths, are excluded by design, so this search covers isolated anomalies only.

## Left out
- UVES and FEROS spectra (more hot and evolved stars), odd isotope ratios, and Pu and heavier actinides (no lines clean enough at HARPS resolution).
- 1,129 stars whose velocity could not be checked independently are kept in the limits.

## Open questions
- A model-atmosphere analysis of the 11 odd-everywhere stars with element passes, and of Przybylski's star with the same twins.
