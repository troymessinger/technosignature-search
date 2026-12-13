# Skydex submission drafts

Draft entries for [Skydex](https://skydex.org) (`macrogrants/skydex`), prepared from this repo's results.
Not submitted yet: they need Troy's go-ahead first. Every entry is labelled a candidate or a bounded null result.

* `allwise-fully-enclosed-dyson-sphere-null.md`: Track D all-sky null result with order-of-magnitude limits.
* `wisea-j093730-obscured-agn-candidate.md`: J093730, rejected as a Dyson sphere, candidate obscured AGN.
* `clarke-belt-limits-442-kepler-tess-planets.md`: Track B null result for 442 planets with solid limits (vetting in PR #18).

Files mirror Skydex's layout (`findings/<id>.md`, `findings/assets/<id>/`, `findings/code/<id>/`).
`skydex-findings.patch` applies to a fork of macrogrants/skydex with `git am` (two commits).
All three pass `scripts/check_finding.py --offline` (Skydex main at b6ff721, 2026-12-13); catalogue lookups run in Skydex CI.
