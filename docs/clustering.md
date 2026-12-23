# Do the unexplained stars cluster?

**Question.** A civilisation that spreads between stars might leave a patch of altered neighbours. Are Track A's
infrared-excess stars closer to each other in 3D than randomly chosen *searched* stars would be?

A clumped result is not evidence of settlement on its own. Young stars have warm dust and are born in groups, and
dust clouds, crowding and an imperfect unit calibration all put excess stars in patches. A smooth result is an upper
limit on patches of the sizes listed under "power".

## Data

| File | What | Made by |
|---|---|---|
| `results/clustering/searched/A-xxxx.npz` | every star that passed Track A's cuts in that unit | `pipeline.clustering.searched` (same query and cuts as the unit run; star count and candidate list are checked against the unit result) |
| `results/clustering/context.npz` | known young stars and cluster members, Gaia source density, dust map | `pipeline.clustering.context` |
| `results/vetting_auto/bulk_checks.jsonl` | automatic vetting verdicts | `pipeline.track_a.autovet` |

Only units whose candidates have *all* been vetted enter the vetted samples, so half-vetted regions cannot make patches.

## Test

1. **Chance models**, from loosest to strictest:
   - `star_and_environment`: a logistic regression gives each searched star its probability of being marked, from
     colour, G, expected W3, distance, ecliptic latitude (WISE depth), Galactic latitude, Gaia source density and dust
     column. The star's *observed* W3 is deliberately left out: compared with G it is the excess itself, and including
     it makes the model re-draw the observed candidates and hides any clustering.
   - `plus_sky_unit_rate`: the same, but matching the observed rate in each 7° sky unit.
   - `sky_matched`: the headline. Every marked star is swapped for a random searched star within 1° on the sky, at any
     distance. This keeps every patch on the *sky* and removes only grouping in *distance*. An effect of the sightline
     (glowing dust behind the stars, crowding, survey depth, calibration) marks stars at all distances; a real group
     shares one distance.
2. **Pairs.** Marked pairs separated by 1–3, 3–10, 10–20 and 20–40 pc, against random draws from the chance model.
   A second table counts pairs close on the sky but more than 40 pc apart in distance: those stars cannot be a group, so an
   excess there measures false patches made by the sky.
   Pairs under 1 pc are left out: most are wide binaries.
3. **Patch scan.** Spheres of radius 7.5, 15 and 30 pc on a 5 pc grid (Kulldorff's Poisson scan statistic). The p-value
   compares the strongest patch with the strongest patch in each random draw, so it covers the whole search volume.
4. **Patches** are listed with known young stars inside, the nearest known star-forming region, and the spread of
   sky motions. Stars born together move together.

## Samples

`all_excess` (every candidate), `passed_vetting`, `passed_vetting_no_known_young` (young stars removed from both
sides; the one that matters), `failed_vetting` (mostly background blends, a comparison) and `control_known_young`
(1 in 5 of the known young stars: must come out strongly clustered, or the test is broken).

## Limits

- The survey is unfinished and its units were done in sky order, so large parts of the sky are missing.
- Settlements are assumed compact (up to about 30 pc). A wide, thin spread, or one covering the whole 300 pc volume, would
  not show up.
- Vetting rejects about half of ordinary control stars, so about half of a real patch would be lost before this test.
- The young-star catalogues are incomplete, mostly for faint stars.

## Re-running

As more units finish: run the **vet** workflow with bulk vetting, then **star-clustering**. It fetches only the units it
has no star list for. Locally, `python -m pipeline.clustering.run` repeats the test on the saved lists.
