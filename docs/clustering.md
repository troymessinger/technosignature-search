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

1. **Chance model.** A logistic regression gives each searched star its probability of being marked, from colour,
   W3 brightness, G−W3, distance, Galactic latitude, Gaia source density and dust column. A second, stricter model also matches
   the rate in each 7° sky unit, which removes line-of-sight effects and unit calibration errors, but also hides
   real patches as large as a unit (about 25 pc at 200 pc).
2. **Pairs.** Marked pairs separated by 1–3, 3–10, 10–20 and 20–40 pc, against random draws from the chance model.
   Pairs under 1 pc are left out: most are wide binaries.
3. **Patch scan.** Spheres of radius 7.5, 15 and 30 pc on a 5 pc grid (Kulldorff's Poisson scan statistic). The p-value
   compares the strongest patch with the strongest patch in each random draw, so it covers the whole search volume.
4. **Patches** are listed with known young stars inside, the nearest known star-forming region, and the spread of
   sky motions. Stars born together move together.

## Samples

`all_excess` (every candidate), `passed_vetting`, `passed_vetting_no_known_young` (young stars removed from both
sides; the one that matters), and `failed_vetting` (mostly background blends, a comparison).

## Re-running

As more units finish: run the **vet** workflow with bulk vetting, then **star-clustering**. It fetches only the units it
has no star list for. Locally, `python -m pipeline.clustering.run` repeats the test on the saved lists.
