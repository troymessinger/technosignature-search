# Contributing

Thank you for helping search. There are three ways to help, from no setup to a few minutes.

## 1. Process sky units (with or without Claude Code)

The sky is split into 768 units. Each takes a few minutes of computer time.

**With Claude Code** (you choose how much of your own usage to donate):

```bash
gh repo fork troymessinger/technosignature-search --clone && cd technosignature-search
claude --settings docs/volunteer-claude-settings.json "/search-unit 3"   # 3 units, then a PR
```

Processing a unit costs few Claude tokens, because Python does the work. Start with one unit, check
your plan's usage page to see what it cost, and pick a number that fits the share you want to give. You can stop at any time. Only use your own account.

**With the signed release image** (no Python or clone needed, runs in a locked-down container on
Windows, macOS or Linux): follow [docs/volunteer.md](docs/volunteer.md).

**Without Claude:** `python -m pipeline.next_unit`, open an issue `claim: A-xxxx`,
`python -m pipeline.run_unit A-xxxx --contributor <you>`, then open a pull request with the JSON file.

Every pull request is re-run independently by GitHub Actions, using the project's own pipeline, and is
merged only if the results match. A results pull request may contain result files only; code changes go
in a separate pull request. See [docs/security.md](docs/security.md) for how volunteer machines are kept safe.

## 2. Review candidates

Open issues labelled `candidate` show image cutouts and catalogue checks. Follow
[docs/cautions.md](docs/cautions.md) and comment with what you see (a galaxy in the beam, a known
young star, nothing odd). A maintainer records the verdict in `results/vetting.json`.

## 3. Improve the method

Issues and pull requests to `pipeline/` are welcome; run `python -m pytest -q` first. Track B
(Clarke-belt transits) is described in [docs/clarke.md](docs/clarke.md); its units are `B-xxxx`
(`python -m pipeline.track_b.run --next 1`).

Please be careful in public: nothing here is a detection, and candidates are almost always ordinary
astrophysics.
