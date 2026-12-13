# Contributing

Thank you for helping search. There are three ways to help, from no setup to a few minutes.
AI agents: read [CONTINUE.md](CONTINUE.md), which has the exact steps and rules.

## 1. Process sky units (with or without Claude Code)

The sky is split into 768 units. Each takes a few minutes of computer time.

**With Claude Code** (you choose how much of your own usage to donate):

```bash
gh repo fork troymessinger/technosignature-search --clone && cd technosignature-search
claude --settings docs/volunteer-claude-settings.json "/search-unit 3"   # 3 units, then a PR
```

Processing a unit costs few Claude tokens, because Python does the work. Start with one unit, check
your plan's usage page to see what it cost, and pick a number that fits the share you want to give. You can stop at any time. Only use your own account.

**With another AI agent:** point it at [CONTINUE.md](CONTINUE.md); it lists the same steps.

**With the signed release image** (no Python or clone needed, runs in a locked-down container on
Windows, macOS or Linux): follow [docs/volunteer.md](docs/volunteer.md). This works from the first
tagged release; until a release is listed on the repository page, use one of the other routes.

**Without Claude:** `python -m pipeline.next_unit`, open an issue `claim: A-xxxx`,
`python -m pipeline.run_unit A-xxxx --contributor <you>`, then open a pull request with the JSON file
(only `results/units/A-xxxx.json`; the summary files are rebuilt on `main`).

Every pull request is re-run independently by GitHub Actions, using the project's own pipeline, and is
merged only if the results match. On your first pull request a maintainer has to approve the check
run before it starts, so it may wait a little. A results pull request may contain result files only; code changes go
in a separate pull request. See [docs/security.md](docs/security.md) for how volunteer machines are kept safe.

## 2. Review candidates

Infrared-excess candidates are listed in `results/catalogue/ir_excess.csv` (also on the
[results site](https://troymessinger.github.io/technosignature-search/data/ir_excess.csv)); verdicts so
far are in `results/vetting.json`. Pick one without a verdict, follow [docs/cautions.md](docs/cautions.md)
(neighbours in the WISE beam, SIMBAD type, image cutouts) and open a **Candidate review** issue with what
you saw and a reason someone else can check. A maintainer records the verdict in `results/vetting.json`.

## 3. Improve the method

Issues and pull requests to `pipeline/` are welcome; run `python -m pytest -q` first. Only Track A
units are open to volunteer result PRs for now; the other tracks (Clarke belts in
[docs/clarke.md](docs/clarke.md), transits, radio, dark spheres, vanishing stars) run in the project's
own GitHub Actions, and reviews of their methods are very welcome.

Please be careful in public: nothing here is a detection, and candidates are almost always ordinary
astrophysics.
