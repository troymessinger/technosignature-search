# Track C, transit anomalies: odd dips in Kepler and TESS light curves

**Nothing this search flags is a detection.** Almost every odd dip has an ordinary explanation; see
"Mimics" below and [cautions.md](cautions.md).

## What we look for

Planets and eclipsing binaries make dips that repeat with one period, one depth and a symmetric U or V
shape. This search ranks stars whose dips break those rules:

| Flag | What it means | Natural explanations to rule out first |
|---|---|---|
| `aperiodic_deep_dips` | two or more deep dips (> 0.2 % and > 10× the star's own variability) that fit no period, after up to three periodic families (e.g. primary and secondary eclipses) are removed, as on Boyajian's star (KIC 8462852) | dusty young stars ("dippers"), occulting disks, comet swarms, background blends |
| `multi_day_dips` | an aperiodic deep dip lasting more than half a day | the same, and long-period eclipses |
| `periodic_variable_depth` | dips repeat on one period but the depth changes far more than the noise, counting transits that are missing or too shallow to be found | disintegrating planets (KIC 12557548), spotted EBs, blends |
| `periodic_asymmetric` | the folded dip is lopsided (e.g. sharp ingress, slow egress), as in comet tails or the non-spherical "artificial transiters" of Arnold (2005, ApJ 627, 534) | comet-like tails, gravity darkening, spot crossings, timing variations |
| `equal_dips_in_pattern` | three or more equal dips per orbit at uneven gaps, a possible timing code | several planets by chance, hierarchical binaries |
| `odd_even_mismatch_eb_like` | alternate dips differ in depth: almost always an eclipsing binary | (this one lowers interest) |
| `single_deep_dip` | one deep dip only | systematics, single eclipses, long-period planets |

Down-weighting flags: `strong_stellar_variability` and `mostly_near_gaps` halve the score.

## Method

`pipeline/transits/shapes.py` (pure numpy, tested offline in `tests/test_transits.py`):

1. Bin to 30 min; split at gaps > 0.5 d.
2. Divide each segment by a running median (1-day window for transit-length dips, 10-day for multi-day
   dips). Dips found in a first pass are masked and the trend refitted, so the trend does not eat them.
3. Events: runs of ≥ 2 binned points more than 4 robust σ low, total SNR ≥ 8. Each event keeps depth,
   duration, SNR, an asymmetry statistic and a flag if it touches a data gap.
4. Period finding from the events themselves (trial periods from their gaps, or from their Fourier spectrum when
   there are many, each followed step by step across the whole light curve). A period is accepted only if ≥ 3 events
   lie on one ephemeris, events occur at ≥ 60 % of the predicted epochs that fall on data, and unrelated events would
   rarely line up as well.
5. Events left over are searched again for up to two more periodic families (secondary eclipses, a second
   planet), so only truly aperiodic dips count as aperiodic. Noise for every test is the larger of the
   short-window scatter and the star's 10-day variability.
6. For periodic events: depth at every predicted transit against the noise, odd/even depth ratio, and the folded
   profile's left-vs-mirrored-right χ² after re-centring. Its error comes from the scatter of the points themselves.
   A dip is lopsided when χ² > 6 and the difference is > 1.5 % of the depth: 0 of 170 known Kepler planets pass.
7. **Raw-flux check:** every dip must keep at least half its depth in SAP (raw) flux. Dips that exist only
   after the pipeline's systematics correction (PDCSAP) are set aside as `pdc_only`.
8. **Unit-level systematics filter:** dips that ≥ 3 % of a unit's stars (≥ 4 stars) share at the same
   time are spacecraft systematics; those events are dropped and the stars re-analysed.

The anomaly score only ranks stars for a person to look at. It is not a probability.

## Would it catch a real signal?

In a sealed test (`blind_tests/transits-1`, [blind-test.md](blind-test.md)) 61 % of 1,280 clear planted signals (95 %
interval 58-64 %) got a place in the ranked list; under the older rules (shapes version 3) 44 % did. What is still lost:

| Planted signal | Older rules | Now |
|---|---|---|
| equal dips in coded timing | 63 % | 88 % |
| depth that changes on purpose | 71 % | 85 % |
| irregular swarms | 67 % | 72 % |
| triangular sheets | 24 % | 57 % |
| slatted screens | 19 % | 40 % |
| smooth dips of days to weeks | 27 % | 29 % |

Slow dips are the largest blind spot: the trend removal eats them or they touch data gaps. Fading over months is not
searched for at all, because each quarter is divided by its own median. Being on the list is not enough either: a surviving
signal's median place was 71st among 161 real stars.

Real stars, re-run on 2026-12-23 with these rules (4,000 Kepler stars): 183 were flagged, against 143 before. Every one of them
has been looked at, and Kepler's pixel images were compared in and out of the dips to see where the light is lost (for some stars
this gave no clear answer). Most are ordinary starspot waves; a few are eclipsing pairs, neighbours' light or instrument steps.
Four explanations are only likely (KIC 1570026, 1868457, 2161532, 2451643). Two stars are open, with probably natural causes:
KIC 1430333, which faded once by 0.3 %, and KIC 2155012, with irregular dips of up to 0.6 %. Reasons are in
`results/vetting.json`. With the full eclipsing-binary catalogue, 178 stars remain on the list.

One rejected star is a check on the search. The three dips of KIC 2162635 (KOI-1032) are the ones that
[Uehara et al. (2016)](https://arxiv.org/abs/1602.07848) found by eye and suspected of being detector cross-talk. They are: each
falls in an eclipse of KIC 3644542, a star about 150 times brighter on the same pixels of another output of the same detector module.

## Known eclipsing binaries

`python -m pipeline.transits.known` caches known Kepler EBs (Villanova Kepler EB Catalog, its VizieR copies,
and KOIs flagged as stellar eclipses) in `results/transits/known_ebs.json`. The full catalogue answers only now and
then; it was last read on 2026-12-23, and the list holds 3,710 stars. The summary sets them aside
(`set_aside` counts), as well as KOI false positives with an odd/even depth mismatch. They stay in the
unit files.

## Work units

`work_units/transit_units.csv` (built by the `transit-units` workflow) splits targets into units of 250:
`K-0000`… for Kepler DR25 targets (long cadence, all quarters) and `T014-0003` for TESS sector 14,
chunk 3 (SPOC 2-minute light curves). Each row stores its first and last target id, so a unit always means
the same stars. Light curves come from MAST's public copy on AWS, or from MAST itself (`pipeline/transits/fetch.py`): PDCSAP flux,
quality = 0, each quarter or sector normalised by its median.

```bash
python -m pipeline.transits.summary --next 3          # free units
python -m pipeline.transits.run K-0012 --contributor <you>
python -m pipeline.transits.summary                   # results/transits_summary.json + catalogue CSV
```

GitHub Actions: `run-transits` (several units on 4 machines, commits results), `transit-units` (unit
list), `transit-smoke` (runs on pull requests: Boyajian's star and Kepler-10 as known answers, plus a few
real targets).

## Cross-check with the Gaia DR4 dippers

Track C stage 1 found 8,164 Gaia DR4 "dippers", mostly single bad points. `python -m
pipeline.transits.gaia_dippers --max 300` looks up Kepler/TESS light curves within 8″ of each
unclassified dipper (nearest first) and runs the same analysis. A dipper with continuous coverage and no
dips is not ruled out, since dips can be rare, but it moves down the list.

## First look by fixed rules

The full Kepler list has thousands of flagged stars, too many to look at one by one. `python -m pipeline.transits.autovet
measure` reads each flagged star's light curve and the pixel images of its three deepest dips, and `autovet verdicts` writes
the clear cases to `results/vetting.json`:

* **starspots**: the light repeats with a steady rhythm, and the deepest dip is at least 3.5 days wide, less than 3 times the
  star's usual change at that time, and not lost at another star;
* **variable**: no steady rhythm, but the deepest dip is at least a day wide and none of the three deepest dips reaches 3 times
  the star's usual change;
* **neighbour**: in every measured dip (two or more) the light is lost at least 4″ from the star. Not used for overexposed
  stars: their light spills along the detector column, and changes then show only at the ends of the spill;
* **detector**: the light is missing evenly along one whole detector column;
* anything else is left for a person to look at. The rules never call a star interesting.

Checked on 2026-12-23 against the 184 stars vetted before: the rules settle 140 and leave 44, including both open stars
(KIC 1430333 and 2155012). The thresholds were chosen with these stars in view. Of 545 artificial signals that the search had
flagged in Kepler light curves, the rules dismissed 8 (3 as starspots, 5 as variable) and left 537 to look at. That covers the
light-curve rules only: the artificial signals have no pixel images. The overexposed and detector rules were added on 2026-12-24, after a look at the pixel images showed that
the first version had blamed neighbours for dips of overexposed stars.

### Result for all 801 Kepler units

The search flagged 9,756 of 200,038 stars, besides those already known as eclipsing pairs. The first 184 were vetted one by one,
and the 9,572 others on 2026-12-24: the rules settled 7,795, and the light curves of the other 1,777 were looked at. Eight stars
stay open (`needs_followup`). None is a detection, and an ordinary cause is likely for each:

* **KIC 1430333**, a Sun-like star: one double dip of 0.3 % and 0.2 %.
* **KIC 2155012** and **KIC 4450472**: several irregular dips up to 0.6 % and 0.4 %. Starspots or dust are likely.
* **KIC 8110811** and **KIC 9266912**, red giants: one dip of 3 days each, 0.52 % and 0.3 %. A small companion star is likely.
* **KIC 5023843**, a faint Sun-like star, probably double: one clean 0.33 % dip of 5 hours. A planet or small star is likely.
* **KIC 11246081**, a fast-spinning F star: one clean 0.32 % dip of 11 hours. A red dwarf companion is likely.
* **KIC 9413755**, an F star, probably double: two unequal dips, 0.95 % and 0.18 %, 88 days apart. A small companion star is likely.

As a check, 35 of the 1,777 are on the list of long-period transits by Kawahara & Masuda (2019), and the search also flagged
Boyajian's Star (KIC 8462852) by itself, so it does find such events. The weak point is slow dips: 806 stars were set aside because
a smooth dip of days looks like starspots or drift. The reason in `results/vetting.json` says so, and a slow dip from another
cause could be among them.

## Mimics and vetting

Before calling a star interesting, check and record in `results/vetting.json`:

1. Is it a known KOI/TOI, eclipsing binary, young star or dipper (SIMBAD, VizieR, the Kepler EB catalogue)?
2. Contamination: TESS pixels are 21″; check Gaia neighbours within ~1′ and the difference-image centroid.
3. Do the dips appear in SAP flux too, and not at momentum dumps or sector edges?
4. Is the star very young or does it have an infrared excess (dust)? Cross-check Track A.
5. Literature: has the star's variability already been explained?
