# Contributing

Thank you for helping search. There are three ways to help, from no setup to a few minutes.

## 1. Process sky units (with or without Claude Code)

The sky is split into 768 units. Each takes a few minutes of computer time.

**With Claude Code** (you choose how much of your own usage to donate):

```bash
gh repo fork troymessinger/technosignature-search --clone && cd technosignature-search
claude "/search-unit 3"      # processes 3 free units and opens a pull request
```

Processing a unit costs very few Claude tokens, because Python does the work. A rough guide is about
one unit per 1 % of a weekly plan you want to give; check your plan's usage page after the first run
and adjust the number. You can stop at any time. Only use your own account.

**Without Claude:** `python -m pipeline.next_unit`, open an issue `claim: A-xxxx`,
`python -m pipeline.run_unit A-xxxx --contributor <you>`, then open a pull request with the JSON file.

Every pull request is re-run independently by GitHub Actions and is merged only if the results match.

## 2. Review candidates

Open issues labelled `candidate` show image cutouts and catalogue checks. Follow
[docs/cautions.md](docs/cautions.md) and comment with what you see (a galaxy in the beam, a known
young star, nothing odd). A maintainer records the verdict in `results/vetting.json`.

## 3. Improve the method

Issues and pull requests to `pipeline/` are welcome; run `python -m pytest -q` first. Track B
(Clarke-belt transits) is not started yet.

Please be careful in public: nothing here is a detection, and candidates are almost always ordinary
astrophysics.
