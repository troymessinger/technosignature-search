# Weekly run (maintainer)

Goal: steady progress while spending only a small, fixed share of a Claude plan's weekly usage.
The heavy work (queries, fitting, injection tests, catalogue checks) runs on GitHub Actions and costs
no Claude tokens. Claude only starts jobs, reviews the cutouts of the top candidates and writes the report.

| Step | Where | Claude tokens |
|---|---|---|
| 1. `run-units` with `units=next`, `count=30` (about 2–3 h) | GitHub Actions | ~0 |
| 2. `vet` with `max=15` (Gaia neighbours, SIMBAD, Legacy/unWISE cutouts) | GitHub Actions | ~0 |
| 3. Review up to 10 candidates that need review: read `checks.json`, look at the two cutouts, write a verdict in `results/vetting.json` | Claude | most of the budget |
| 4. `python -m pipeline.aggregate`, commit, short report | Claude | small |

Budget rules for the Claude session:
* Never read raw tables or whole unit files; read `results/SUMMARY.md`, `checks.json` and the cutouts.
* Stop reviewing after 10 candidates, even if more are waiting; they roll to next week.
* If the plan's usage page shows the weekly run used more than the target share, lower the review cap.

At 30 units a week the 768-unit sky takes about 6 months; volunteers shorten that.
