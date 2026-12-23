# technosignature-search

An open, crowd-run search of public sky surveys for waste heat from **star-scale orbital computing**:
partial "Dyson swarms" of compute satellites around nearby stars.

The idea comes from first-principles modelling of AI data-center satellites. Their radiators run at a
temperature set by **chip limits (about 300–380 K)**, not by distance from the star. Earlier searches
(e.g. Project Hephaistos) fit dust at any temperature; this one tests a physically motivated template:

* the star is dimmed by the swarm's covering fraction *f*;
* the captured light comes back out as mid-infrared heat in two parts, radiators at 300–380 K and solar
  arrays at a distance-set temperature, and **the infrared excess must balance the optical deficit**.

Even if (as expected) nothing is found, the result is new: upper limits on how common such swarms are,
in physical units (covering fraction, terawatts of compute, kilograms of hardware).

> **Nothing in this repository is a detection.** Infrared excesses are almost always background
> galaxies, dust or bad photometry. See [docs/cautions.md](docs/cautions.md).

## Status

Public results site (for people and AI agents): https://troymessinger.github.io/technosignature-search
(`llms.txt`, `CONTINUE.md`, data files).

See [results/SUMMARY.md](results/SUMMARY.md) for progress across the 768 sky units, candidates and
current limits.

| Track | What | Status |
|---|---|---|
| A | WISE mid-infrared excess around Gaia stars within 300 pc, swarm template vs dust | running |
| A2 | Stars too faint for their colour (optical deficit), checked against infrared excess | running |
| B | "Clarke belt" shoulders around transiting planets (Kepler/TESS); see [docs/clarke.md](docs/clarke.md) | built, first runs pending |
| R | Narrowband radio signals in Breakthrough Listen Green Bank data: wide drift rates, intermittent tones ([docs/track-r.md](docs/track-r.md)) | first slice |
| V | Stars on the 1950s POSS-I plates (USNO-B1.0) missing from Gaia DR3 and Pan-STARRS1, after VASCO ([docs/track_v.md](docs/track_v.md)) | built, first runs pending |
| A3 | Do Track A's unexplained stars cluster in 3D more than the stars searched? ([docs/clustering.md](docs/clustering.md), [results](results/clustering/SUMMARY.md)) | preliminary; re-run as units finish |

## How it works

1. The sky is split into 768 work units (HEALPix level 3), listed in `work_units/track_a_units.csv`.
2. `python -m pipeline.run_unit A-0123` fetches the unit's stars from the Gaia Archive (Gaia + AllWISE +
   2MASS in one query), applies quality cuts, calibrates the photosphere on the unit's own stars, measures
   W3/W4 excesses, computes covering-fraction limits, fits candidates with swarm and dust models, and runs
   an injection–recovery test. Output: `results/units/A-0123.json`, with full provenance.
3. `python -m pipeline.aggregate` combines all units into `results/summary.json` and `results/SUMMARY.md`.
4. Every submitted unit is independently re-run by GitHub Actions before it is merged.

Details: [docs/method.md](docs/method.md).

## Help search

Anyone can lend their own AI agent (Claude Code or another coding agent) to process sky units and
submit them as a pull request. See [CONTRIBUTING.md](CONTRIBUTING.md); agents should read [CONTINUE.md](CONTINUE.md). With Claude Code, `/search-unit 3` claims and processes three
free units and opens a pull request, using only a small part of your own plan's usage.

```bash
pip install -r requirements.txt
python -m pytest -q                    # offline tests
python -m pipeline.next_unit           # which unit is free
python -m pipeline.run_unit A-0123     # process it (needs internet access to gea.esac.esa.int)
```

## Licence and citation

Code: MIT. Results (`results/`): CC BY 4.0. Please cite via [CITATION.cff](CITATION.cff) and cite the
surveys: Gaia (Gaia Collaboration 2016, 2023), AllWISE (Cutri et al. 2013; Wright et al. 2010) and
2MASS (Skrutskie et al. 2006).
