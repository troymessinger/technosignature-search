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
