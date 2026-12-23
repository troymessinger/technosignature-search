# Track W: white dwarfs

A civilisation could outlive its star by building around the white dwarf left behind. A white dwarf is
Earth-sized and faint (typically 10⁻³ L☉), so a structure that intercepts its light (a) re-radiates it as
infrared waste heat and (b) can block a large fraction of the disk when it passes in front.

**This is an archival search. Nothing here is a detection.** Follow docs/cautions.md.

## Data

* White dwarfs: Gentile Fusillo et al. 2021 (MNRAS 508, 3877; VizieR `J/MNRAS/508/3877`), Gaia EDR3,
  P_WD ≥ 0.75 (about 359,000 objects).
* Infrared: AllWISE (IRSA `allwise_p3as_psd`, includes 2MASS J/H/Ks), position moved by proper motion to
  epoch 2010.5, match ≤ 2″; every AllWISE source within 6″ is counted.
* Neighbours: Gaia DR3 (IRSA `gaia_dr3_source`) within 8″ of every excess source.
* Light curves: ZTF (IRSA light-curve service), epochs with `catflags = 0`.

## Method

1. **Photosphere.** Blackbody at the catalogue Teff (pure-H; pure-He if H is missing) scaled to Gaia BP/G/RP.
   15 % model floor in the infrared (`pipeline/track_w/analysis.py` explains why that is enough).
2. **Excess.** ≥ 2 bands with obs/pred ≥ 1.3 and χ ≥ 3, or one W3/W4 band with S/N ≥ 5 and χ ≥ 5.
3. **Excess spectrum.** One blackbody (150–3000 K) fitted to obs − pred. Classes:
   `companion_like` (≥ 1800 K: M/L-dwarf companion or blended star), `warm_dust_like` (700–1800 K: the known
   natural debris disks, dust near its sublimation temperature), `waste_heat_compatible` (< 700 K).
4. **Rejected automatically:** a Gaia neighbour within 6″ (brighter than G_WD + 2, or within 3″), a second
   AllWISE source within 6″, AllWISE `nb > 1`, artefact flags or extended.
5. **Literature.** SIMBAD (5″) and four published white dwarf infrared-excess catalogues on VizieR
   (Murillo-Ojeda+2026 `J/A+A/707/A268`, Rebassa-Mansergas+2019, Lai+2021, Xu+2020). A hit marks the excess
   `explained`; a DAZ/DBZ type (metal pollution) supports a natural debris disk.
6. **Sensitivity and limits.** For every white dwarf, matched or not, the smallest covering fraction f whose
   energy-balanced emission at T = 300, 500, 700, 1000 K would pass step 2 (or the AllWISE 5σ limit:
   0.054, 0.071, 0.73, 5 mJy). The 95 % upper limit on the fraction of white dwarfs with such a structure counts
   every unexplained source of the matching class as possibly real.
7. **ZTF dips.** The 100 pc sample (dec > −28°) and every non-rejected excess source. A ZTF object is flagged
   when ≥ 3 epochs on ≥ 2 nights are ≥ 0.15 mag and ≥ 5σ fainter than the median (but ≤ 30 % of epochs).
   Natural causes: eclipsing binaries, debris transits (WD 1145+017, ZTF J0328−1219), bad epochs.

8. **Vetting the dips** (`dip_vet.py`). For each flagged star: every ZTF epoch plus the other ZTF stars nearby in
   the same exposures. A faint epoch is distrusted when the comparison stars faded too, when the detection's chi,
   sharpness or position is unlike the star's normal epochs, or when the star was within 1 mag of the exposure's limit.
   The remaining dips are searched for a period (0.05–5 d) that puts them all in one short phase window, against
   20 shuffled controls. Gaia supplies close and bright neighbours.

### Dips: result (2026-12-23)

The 26 stars flagged in the first ZTF pass (4,927 of 13,609 light curves read):

| cause | stars |
|---|---|
| eclipsing binary (cool companion) | 5: PB 8964 (4.007 h), J0410-0834 (1.947 h, published), J0737+0319 (3.429 h), J1106-0410 (3.187 h), J2055-1748 (21.1 h, probable) |
| published debris-transit candidate | 1: WD J0347-1802 (Guidry et al. 2021) |
| blend with a star 0.8-3.0″ away | 4 |
| glare of a G = 9-10.5 star 11-15″ away | 4 |
| distorted star images | 9 |
| noise in shallow exposures | 3 |

None is left unexplained. Reasons per star are in `results/track_w/vetting.json`. The image test separates the two
groups cleanly: about 5 % of normal epochs fail it, 3 of the 58 dips of the six real dippers, and every dip but one
(which is in a shallow exposure) of the nine stars marked as distorted. The eclipses were not checked against van Roestel's catalogue of 1,348 ZTF
eclipsing white dwarfs (doi:10.5281/zenodo.15007293), whose files are restricted, so none is claimed as new.
Two of the five are in the public catalogue of Rebassa-Mansergas et al. 2025 (A&A 699, A153) with the same periods: PB 8964
(0.16696 d, credited to Mowlavi et al. 2023) and J0410-0834 (0.08111 d). The other three are not in it.

## Limitations

* WISE is shallow for white dwarfs, but an energy-balanced structure puts the whole intercepted light into the
  mid-infrared: at 300 K, f ≥ 0.5 is within reach for most catalogue white dwarfs, while f ≈ 0.01 is only
  testable for the nearest few thousand. The limits table says how many white dwarfs each (T, f) is tested on.
* The chance-alignment control skips the Gaia-neighbour rejection (it has no neighbour query), so it overstates
  chance alignments, most of all for `companion_like`.
* The ZTF search stops after 5 h per shard; the summary says how many light curves were read.
* A structure with f → 1 dims the white dwarf, which can move it out of the Gaia white dwarf selection.
* WISE beams are 6–12″, so a background galaxy or a red neighbour can mimic an excess; check images before any
  claim (docs/cautions.md, step 1).
  The Gaia-neighbour check misses galaxies too faint or too extended for Gaia. Both of the strongest
  unexplained W3 excesses (EGGR 298 and LP 549-32, both at 29 pc) turned out on 2026-12-21 to be background
  galaxies 2–8″ away that Legacy Survey DR10 forced photometry assigns the W3 flux to (see
  `results/track_w/vetting.json`). The same check of the other 48 (2026-12-21) rejected 10 (neighbours or
  noise), left 29 `open` (excess persists in forced photometry, which cannot exclude an optically invisible
  background source) and could not test 9 (no Legacy DR10 data). Batch runs: track-d-followup `targets` input.
* TESS is not used: most white dwarfs are too faint for TESS photometry.

Earlier work: Zuckerman 2022 (MNRAS 514, 227) on the detectability of Dyson spheres around white dwarfs.

## Running

`white-dwarfs.yml` (manual dispatch on any branch) runs the 112
units in 8 shards, then the ZTF search in 8 shards, then `pipeline.track_w.known` and
`pipeline.track_w.aggregate`, and commits `results/track_w/`. Vetting decisions go in
`results/track_w/vetting.json` (`gaia_id → {status, reason, checked_by, date}`).

To vet newly flagged dippers, dispatch `white-dwarfs.yml` with `dip_vet: true` (light curves only, committed to the
branch), or run `python -m pipeline.track_w.dip_vet fetch --s3`, which reads the light curves from IRSA's public AWS
copy when the light-curve service is slow. Then run `python -m pipeline.track_w.dip_vet analyse`.
