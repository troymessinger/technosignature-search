# Track B: Clarke-belt shoulders around transiting planets

**Nothing produced by this track is a detection.** It sets upper limits; a flag only means a signal that
needs checking. Follow [cautions.md](cautions.md).

## Idea

Socas-Navarro (2018, ApJ 855, 110) noted that a civilisation's geosynchronous satellites form a "Clarke
exobelt". Seen edge-on during a transit, the belt starts covering the star before the planet does and
keeps covering it afterwards, adding faint shoulders to the transit. The belt radius is set by the
planet's mass and rotation, r = (G M P_rot^2 / 4 pi^2)^(1/3) (42 164 km for Earth).

A tidally locked planet's geosynchronous radius is 3^(1/3) Hill radii, outside its Hill sphere, so only
planets that are probably **not** locked are searched (Gladman et al. 1996 despinning time > 1 Gyr).

## Method (`pipeline/track_b`)

| Step | Code |
|---|---|
| Targets: NASA Exoplanet Archive `pscomppars`, transiting, not locked, room for a belt | `targets.py` |
| Light curves: Kepler long cadence, else TESS SPOC 2-min; PDCSAP, QUALITY = 0 | `fetch.py` |
| Belt radii: 10 values from 2 planet radii to min(half the Hill radius, 1 day of orbital motion) | `search.radius_grid` |
| Per-transit quadratic detrend outside a mask covering the transit and the widest shoulder | `search.prepare` |
| Planet fit (Rp/R*, a/R*, b, quadratic limb darkening, time offset); ephemeris/TTV correction from single transits when they are strong | `search.fit_planet`, `apply_timing` |
| Belt amplitude s fitted jointly with every planet parameter (refit at each radius); error scaled by sqrt(reduced chi^2) and by the scatter of single-transit estimates | `search.belt_scan` |
| 95 % upper limit, s_up = max(s, 0) + 1.645 sigma, converted to km^2 | `search.analyse` |
| Injection-recovery of a 5-sigma belt at the middle radius | `search.analyse` |

`s = S / (pi R*^2)`, where S is the belt's total geometric cross-section. The limit is reported as S in
km^2 and as the number of 10 m^2 satellites. For scale, all of Earth's geostationary satellites add up to
well under 0.1 km^2, so these limits test only belts many orders of magnitude denser than ours.

## Assumptions and known limits

* Edge-on belt in the planet's orbital plane (zero obliquity). A tilted belt projects to a thin ellipse
  whose shoulders last as long, so the limits are a fair guide for modest tilts.
* Satellites do not shadow each other (optically thin belt).
* Circular orbits; eccentricity is absorbed into the fitted a/R*.
* Masses from the archive, else the Chen & Kipping (2017) mass-radius relation (r scales as M^(1/3)).
* Detrending leaves a floor of about 1e-5 in s on simulated data with 0.1 % stellar variability.

## Things that make shoulders (check before believing a flag)

Planetary rings (inside about 2.5 planet radii, so they overlap the smallest radii), large moons or
moon systems, Trojan dust, spot crossings, gravity darkening, wrong limb darkening, transit-timing
variations, detrending errors, and contaminating eclipsing binaries in the aperture.

## Running

```bash
python -m pipeline.track_b.targets          # once: builds work_units/track_b_units.csv (needs internet)
python -m pipeline.track_b.run --next 3     # free units
python -m pipeline.track_b.run B-0007 --contributor <you>   # needs MAST access
python -m pipeline.track_b.summarize        # results/clarke/summary.json and SUMMARY.md
```

GitHub Actions: `clarke-smoke` (five units, no commit) and `run-clarke` (a range of units, committed).
