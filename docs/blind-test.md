# Blind signal test

Question: if a real signal were in our data, would we have thrown it out?

1. **Plant.** Synthetic Dyson swarms are added to random real stars in a copy of the input table
   (`pipeline/blindtest/track_a.py`). Covering fraction 0.003-0.7; four kinds: the search's own template, colder,
   hotter, and broad (many orbits). The star is dimmed by the same energy that comes back as heat.
2. **Search and vet.** The unchanged search (`track_a/analysis.py`) and vetting rules (`track_a/autovet.py`) run on them.
3. **Review.** Survivors are mixed with real candidates that passed the same rules, under neutral ids, without
   positions. The reviewer writes `verdicts.json` (keep or reject, with a reason).
4. **Unseal and score.** The answer key stays in a GitHub artifact until the verdicts are committed. Its SHA-256 is
   published with the pack (`seal.json`), and the scoring job refuses a key that does not match.

Everything lives in `blind_tests/<name>/`. Nothing is written under `results/`, the site or the Skydex drafts, and
`tests/test_blindtest.py` fails if a planted signal shows up there. **No entry in `blind_tests/` is a candidate.**

To run one: on a `claude/**` branch, commit `blind_tests/<new-name>/config.json`, then review `pack.json`, then commit
`verdicts.json`. Both pushes start `.github/workflows/blind-test.yml`.

Limits of the test: images, WISE profile-fit chi2, variability and Gaia's object classes keep the host star's real
values, so rules based on those are tested only for chance rejections. It covers only the technology we thought to plant.
Another search can reuse `pipeline/blindtest/core.py` (sealing, bookkeeping, scoring, write guard).


## Transit search (Track C)

`pipeline/blindtest/transits.py` does the same for the Kepler and TESS search. `pipeline/blindtest/artificial.py` draws six
kinds of artificial object: triangular sheets (`wedge`), screens of slats that widen (`slats`), objects whose depth changes
(`changing`: growing, or shutters in a pattern), equal dips in coded timing (`timed`), irregular swarms (`swarm`) and smooth dips of days to weeks (`slow`). Depth
0.1-10 %, period 1-150 days (0.7-8 days in TESS). Each hides in one real star that the search had not flagged, in both flux
versions, diluted in raw flux by the neighbours' light as a real dip would be.

A fake survives when the star gets a place in the ranked list. `strong` fakes are those with at least three planted dips
(two for swarms, one for slow dips) well above the search's thresholds. The same fakes also go through the older rules
(`baseline_commit` in the config), and the pack is refused if some number is shared by several fakes and by no real star. The pack also
holds a few known binaries as natural periodic dips, and no entry shows its catalogue status.

The rules were changed on units K-0000 to K-0003 and on 340 known planets and eclipsing binaries; the sealed test uses other
units.

Limits: every quarter or sector is divided by its own median, so a star that fades over months is not searched for or
planted. An object that looks exactly like a planet can't be told from one and is not planted. Dips are added after the
Kepler and TESS pipelines have run, so what those pipelines do to a dip is not tested.

Result of `transits-1` (1,920 fakes in 12 Kepler and 4 TESS units, 1,280 of them strong): 61 % of the strong ones survived the
search and rules, against 44 % under the older rules (17 more could not be finished by the old period search). The blind
reviewer kept all 13 fakes in the pack, and rejected all 19 real flagged stars and 7 of 8 known binaries. The fakes there had
already passed the rules, and the reviewer had written the planting code, so this says little about a fresh reviewer.
