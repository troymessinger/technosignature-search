# Stars that are odd in more than one search

**Archival candidates only: nothing here is a detection (docs/cautions.md).**

Question: does any star look odd in two or more of our searches, more often than chance allows, with no
ordinary explanation?

## Method

1. `pipeline.cross.scores` re-runs the Track A and Track C queries and code for every finished sky unit and keeps
   a score for every star tested, not only the flagged ones. The re-run reproduced 4,829 of 4,830 committed
   infrared-excess stars. 412 of 414 units finished; two (A-0079 and A-0233) stopped with errors in the rescoring code and are missing here.
2. `pipeline.cross.combine` counts, for each pair of searches, only stars tested in both. The chance number is
   summed over cells of alike stars (colour x brightness, or sky unit x colour x brightness), because red or
   crowded or young stars are flagged more often in every search. Stars are ranked by the product of their two
   tail fractions. Shuffling one score inside each cell 200 times gives `expected_by_chance`: how many stars this
   extreme chance alone would produce.
3. Every match gets the fixed Track A vetting rules (docs/method.md). The ones that pass go through
   `pipeline.cross.followup`: VSX, Ritter & Kolb, ROSAT, GALEX, ZTF periods, and a colour test. `pipeline.cross.rank`
   turns these into one verdict per star.

**The colour test.** A white dwarf hidden beside a red dwarf adds blue light. BP - RP then comes out too blue, which
by itself makes the pair look too faint for its colour *and* too bright in the infrared. G - Ks hardly
notices the white dwarf, so both tests are repeated with it.

## Results (2026-12-23)

| pair, both past their own thresholds | stars tested in both | observed | chance, same colour and brightness | chance, same sky unit too |
|---|---|---|---|---|
| infrared excess + too faint | 596,752 | 58 | 12.2 ± 3.2 | 10.4 ± 3.0 |
| infrared excess + dips | 290,833 | 38 | 7.2 ± 2.6 | 9.4 ± 3.0 |
| too faint + dips | 585,468 | 6 | 0.5 ± 0.7 | 0.5 ± 0.7 |
| all three | 290,801 | 1 | 0.002 | - |

Eclipsing binaries named by Gaia are left out of the dips. The searches do overlap more than chance, and ordinary
objects account for it: of 313 stars with at least weak signals in two searches, 221 fail the vetting rules and 77 of the
other 92 have an ordinary explanation or only marginal signals. 15 are left open (`verdict = open` in `ranked.csv`).
None of the 15 is rarer than chance allows: the best has `expected_by_chance` = 3.7.

The one star odd in all three searches, Gaia DR3 1635581274974672768 (74 pc), is most likely a red dwarf in a close
pair with a white dwarf. ZTF shows the same 0.0581 d signal in g, r and i (the orbit would be that or
twice that, about 1.4 or 2.8 h), and with G - Ks it is no longer too faint (5.2 -> 0.9 sigma). Its W3 excess falls from
9.7 to 7.0 sigma, so part of the infrared excess is not explained yet. The next section confirms the white dwarf. VSX lists it as a
pulsating star (DSCT), which its colour and brightness do not fit.

Checks that the method works: it found the known cataclysmic binaries UX UMa, UU Aqr, DO Dra, MR Ser and WX LMi, and
the dusty young star IP Per, without being told about them.

Two of the open stars, 1227155036451758208 and 1382999264817481088, were flagged independently as ELG-4 and ELG-1 by
another project (skydex.org), which now calls them debris-disk candidates.

## A closer look at the open stars (2026-12-23)

The 15 open stars and the star odd in all three searches were examined one by one. Verdict and reason per star are in
`results/cross/deep_vetting.json` and in the last two columns of `ranked.csv`.

| result | stars |
|---|---|
| natural explanation found | 7 |
| both signals weak, probably noise | 2 |
| 12 micron excess only, probably a galaxy hidden behind the star, not proven | 2 |
| also among the 40 stars of the infrared second screen (PR 45), which gives the verdict | 4 |

**The star odd in all three searches is an eclipsing white dwarf binary.** In ZTF, Gaia DR3 1635581274974672768 fades once
per 2.789 h orbit for about 7 minutes, by 0.92 mag in g, 0.33 in r and 0.09 in i. All 91 points that are more than 0.12 mag
faint fall in that window. The light lost in eclipse fits a blackbody of about 8,200 K and 1.3 Earth radii, which is a white
dwarf. VSX lists the star as pulsating with half this period.

**These eclipses were already published; the search recovered a known binary.** An earlier version
of this page said that we had found no published eclipse; both papers below were missed.

| source | period | white dwarf | red dwarf |
|---|---|---|---|
| this search (ZTF) | 2.789 h | about 8,200 K, 1.3 Earth radii | |
| [Rebassa-Mansergas et al. 2025](https://doi.org/10.1051/0004-6361/202554700), Fig. 10 and catalogue J/A+A/699/A153 | 0.11620 d = 2.789 h | not given | not given |
| [Shariat & El-Badry 2026](https://arxiv.org/abs/2601.00439), Table 1 | 2.79 h | 10,734 (+3,835 -2,636) K, 0.89 (+0.70 -0.27) Earth radii | 3,137 K, 0.27 solar radii |

The white dwarf values agree within the errors of Shariat & El-Badry, who had no ultraviolet data for this star.

The 12 micron excess (7 sigma) remains unexplained. Neither paper mentions it: Shariat & El-Badry list W3 among their data, but
their plotted fit for this star shows no point beyond W2 (4.6 micron), where it matches. SPHEREx
matches 2MASS and WISE to 5 % up to 5 micron, and the WISE image allows a source up to 3.1" away.

**Chance of a hidden galaxy.** Around the three faint-excess stars AllWISE has about 180 to 210 galaxy-like sources per square
degree brighter than W3 = 11.5. Within the 3.6" to 4.6" that the images allow, that is a chance of about 1 in 1,000 to 1 in
1,800 per star, or a few hundred among the 596,752 stars searched.

**Looking for the galaxies.** The star's light was subtracted from Pan-STARRS stack images, using nearby stars as the model.
In 120 ordinary stars treated the same way, a comparable galaxy within about 3" showed up in only 1 or 2.
Brightnesses are good to 0.3 mag at best.

* 1088113476063191040: a large galaxy (i about 18.7) centred 2.6" from the star, in all five bands. Now rejected
  (`results/cross/galaxy_behind_1088113476063191040.png`; g, r, i, z, y, north up, east left).
* 1708956221381004928: two faint blobs 2.3" and 2.7" away in r, i and z. Not proven to be the source.
* 1686229006796424960: a hint of a blob 2.2" away, insecure (2 to 3 comparison stars).
* 1635581274974672768 (the eclipsing binary): nothing beyond about 0.8" down to roughly 6 mag fainter than the star, so its
  12 micron excess stays unexplained.

**Tools.** `pipeline/spherex.py` measures a 0.75-5 micron spectrum of any star from the public SPHEREx images in about 35 s.
Against 2MASS and AllWISE it agrees to about 10 % or better for steady stars. One of five control stars seemed
to disagree, but the WISE catalogue gives it the light of a brighter star 4" away; its own 2MASS K flux agrees to 3 %. Binned spectra: `results/cross/spherex/`.

## The smaller searches

* HARPS odd elements: the 11 stars that passed one element were already judged unreliable; none is odd elsewhere.
* Fast stars: 1 of 26 tested has strong dips (0.08 expected), Gaia DR3 298278851573463040; 4 have weak ones (0.6 expected).
* White dwarfs: 5 have both infrared excess and ZTF dips. Four look like stellar companions, one like warm dust
  (3137060403815299584). Track W follows the dips. The 9 also in the Track A excess list are the same excess seen twice.
* None of the 143 flagged Kepler stars is within 6" of a star on the infrared, dip, fast-star, white dwarf or HARPS lists.
  The too-faint list was not compared, because it has no positions.

## Limits

* Two archives were unreliable: SIMBAD never answered, and some VizieR lookups failed (recorded in `followup.json`).
* `expected_by_chance` assumes that the two scores are unrelated among stars of the same colour and brightness. Youth and
  binarity break this, so a small number means "worth a look", not "unnatural".
* Vetting rules remove real objects too: about half of ordinary control stars fail them.
* `motions.csv` holds sky speeds from the proper motions saved by the clustering search (results/clustering/searched, PR 43).

## Files in results/cross

`summary.json` counts, `pairs.csv` every match, `checks.json` vetting, `followup.json` archive checks,
`ranked.csv` the 92 stars that passed vetting, with verdicts.
