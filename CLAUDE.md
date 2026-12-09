# Notes for Claude Code

* Run `python -m pytest -q` before committing changes to `pipeline/`.
* Never hand-edit `results/units/*.json`; they must come from `python -m pipeline.run_unit`.
* Vetting decisions go in `results/vetting.json` with a reason a person can check.
* Never describe a candidate as a detection. Follow docs/cautions.md.
* Keep token use low: the Python pipeline does the heavy work; read JSON summaries, not raw tables.
