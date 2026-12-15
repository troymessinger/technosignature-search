# Track S: stellar engines

A stellar engine moves a whole star. The two designs in the literature are:

* **Shkadov thruster** (Shkadov 1987; Forgan 2013): a huge curved mirror hovers on one side of the star and
  reflects its light back, so the star feels a net push of at most L/(2c). For the Sun that is
  **3 × 10⁻¹³ m/s²**.
* **Caplan thruster** (Caplan 2019): mirrors heat one spot on the star to drive a strong wind, and the
  collected gas feeds fusion jets. It moves the Sun 50 light-years in a million years, about
  **1 × 10⁻⁹ m/s²**.

Both scale with luminosity over mass, so an A star can be pushed about 8–20 times harder than the Sun, and an
M dwarf hundreds of times less. Track S looks for the side effects such an engine would leave in archival
data. **This is an archival search: nothing here is a detection.** Follow [cautions.md](cautions.md).

## What we test

| Test | Data | What an engine would show | What else shows the same thing |
|---|---|---|---|
| Steady acceleration | Hipparcos–Gaia Catalogue of Accelerations, EDR3 (Brandt 2021; 115k stars), primary masses from Kervella et al. (2022) | Proper motion now (Gaia, 2016) differs from the 25-year mean (Hipparcos 1991 to Gaia 2016) | An orbiting companion: a planet, brown dwarf, star or stellar remnant |
| Short-term acceleration | Gaia DR3 `nss_acceleration_astro` (338k solutions) | Same, over 34 months | Companions, which dominate completely |
| Mirror waste heat | AllWISE W3 (12 µm), W4 (22 µm) vs 2MASS Ks | The mirror's back side glows at a few hundred K | Debris discs, background galaxies |
| Where it has been pushed | Gaia DR3 radial velocities (33M stars) | A star moving faster than the Galaxy's escape speed whose past path never passes the Galactic centre, the disc or the LMC | Supernova runaways, Hills ejections from the central black hole, LMC ejections, bad radial velocities |

### Steady acceleration (the main test)

For a constant acceleration *a*, the Gaia proper motion minus the long-baseline Hipparcos–Gaia proper motion
is *a* × 12.4 yr (half the baseline). From the anomaly Δμ and distance *d*:

    a = 4.74 km/s × Δμ[arcsec/yr] × d[pc] / 12.4 yr

`pipeline/track_s/analysis.py` then asks two questions for every star:

1. **Could we see an engine here?** A star is *Caplan-sensitive* when the 3σ upper limit on its tangential
   acceleration is below what a Caplan thruster could give it. For those stars we can say "no Caplan-class
   engine is pushing this star sideways". HGCA errors (about 20–50 µas/yr) turn into about 10⁻⁹ m/s² only
   within a few parsecs, so this sample is small and made of the nearest and most luminous stars.
2. **Can a companion explain the anomaly?** The smallest companion mass that gives acceleration *a* sits on
   the tightest orbit that the 25-year baseline does not average out (period ≥ 25 yr): *m₂ ≥ a r²/G*. We
   use the 3σ lower end of *a*. Classes:
   * `companion_possible`: m₂ < half the star's mass, easily hidden (planets, brown dwarfs, M dwarfs);
   * `massive_companion_needed`: m₂ ≥ half the star's mass, a near-twin star or a white dwarf;
   * `dark_massive_needed`: m₂ ≥ max(1.4 M☉, the star's mass), so no main-sequence star or white dwarf fits,
     only a neutron star, a black hole, or something else;
   * `thruster_range`: significant (5σ) but small enough (3σ lower end) that an engine could produce it.

   *Unexplained* stars are the last three classes with RUWE < 1.4, no resolved companion in Kervella's
   table, no composite or white-dwarf spectral type, G ≥ 4 (brighter stars have Gaia systematics) and
   parallax/error > 5. They are then checked against WDS and SB9.

Projection matters: only the sideways part of the push changes the proper motion, so every limit is on the
tangential component.

### Infrared

A Shkadov mirror intercepting a large part of the starlight re-radiates whatever it absorbs from its back
side. Ks − W3 > 0.3 or Ks − W4 > 0.5 at S/N ≥ 5 counts as an excess. 2MASS saturates for Ks < 3.5, so the
brightest stars get no infrared verdict. The mirror is static relative to the star (it hovers, it does not
orbit), so it produces no periodic dimming; seen from behind it, the star would look under-luminous for its
type, which this track does not test.

### Hypervelocity stars

Stars with Gaia DR3 radial velocities, parallax/error > 5, RUWE < 1.4 and heliocentric speed > 250 km/s are
moved to the Galactic frame (R₀ = 8.122 kpc, solar motion from Drimmel & Poggio 2018) with 300 Monte Carlo
draws over their errors (parallax zero point −0.017 mas). The potential is a Hernquist bulge, a
Miyamoto–Nagai disc and an NFW halo scaled to v_c(R₀) = 229 km/s; escape speed at the Sun is 538 km/s.
Faint Gaia DR3 stars carry many spurious large radial velocities (Katz et al. 2023), so the headline sample
is the *strict* one: at least 10 RVS transits, RV error < 5 km/s, parallax/error > 10 and G < 14.
Stars more likely unbound than not are traced back (40 draws each) for their main-sequence lifetime or
1 Gyr, whichever is shorter (giants, whose main-sequence lifetime from M_G would be wrong, get 1 Gyr), and checked for passing within 1 kpc of the Galactic centre, crossing the disc
inside 25 kpc, or passing within 10 kpc of the LMC (whose orbit is traced back the same way).

## Running it

    python -m pipeline.track_s.run [--only pma,gaia_accel,hvs]

The workflow `stellar-engines.yml` runs it from GitHub Actions (archives are not reachable from the dev
container) and commits `results/track_s/`:

* `summary.json`: counts and short lists;
* `pma_thruster_limits.csv`: stars sensitive to a Caplan-class thruster, with limits and infrared colours;
* `pma_unexplained.csv`: anomalies no ordinary companion explains, with WDS/SB9 hits;
* `gaia_accel_dark.csv`: Gaia DR3 acceleration solutions needing a dark companion above 1.4 M☉;
* `hvs.csv`: fast and unbound stars with their origin probabilities.

When VizieR is down, the anomaly is built from the ESA archive instead: Hipparcos new-reduction positions
(1991.25) against Gaia DR3 (2016.0), minus a rigid frame rotation fitted per G bin, with errors scaled so the
40th percentile of χ² matches a 2-degree-of-freedom χ² (a third of Hipparcos stars are binaries, so the median
is pulled up). Masses then come from M_G, and SIMBAD object types replace Kervella's resolved-companion counts.
SIMBAD (Harvard mirror first) is checked for every unexplained star either way.

Archive notes: the CDS VizieR mirror returns a 404 page from Actions, so the CfA mirror goes first. The ESA
Gaia Archive aborts anonymous jobs after 60 s, so its queries are split into source_id ranges; the
radial-velocity scan uses IRSA.

## Results (first full run, 2026-12-15)

**No star shows an acceleration that needs a stellar engine.** Everything significant is explained by
companions, or is an astrometric artefact. Counts are in [summary.json](../results/track_s/summary.json);
vetting is in [vetting.json](../results/vetting.json) (entries with `"track": "S"`).

**Hipparcos–Gaia anomalies (115,346 HGCA stars).** 28,537 are significant at 5σ; 28,497 of them can be
explained by a companion lighter than half the star's mass. 12 need a near-twin or white dwarf and 20 a dark
mass above 1.4 M☉; after the RUWE, resolved-pair, spectral-type and brightness cuts, 8 remain, and WDS lists
6 of those as known doubles (Hipparcos and Gaia measuring different photocentres). The other two:
BD+37 1310B is by name a B component (rejected); HIP 30365 (15.7 ± 1.3 mas/yr at 2 kpc, a 150 km/s change)
is most likely an artefact but is marked `needs_followup`. 8 stars fall in `thruster_range` only because
their errors are large (7 have RUWE 3–20, i.e. known binaries; the eighth is the A5Ia hypergiant HD 17378,
a WDS double).

**How tight are the limits?** Only 7 stars have a 3σ limit below the Caplan ceiling, all luminous OB or
yellow supergiants 0.4–3 kpc away, whose large L/M lets an engine push them hard (ceilings ~10⁻⁵ m/s² from a
rough mass–luminosity law; the 43 M☉ mass for AG Per in Kervella's table is likely wrong, which makes that
star's limit too generous). 594 stars are within 10× of the Caplan ceiling and 52,861 within 100×. No star
comes near the Shkadov ceiling (radiation-only thrusters are ~3,000 times weaker than Caplan's). So
Hipparcos–Gaia can exclude Caplan-class engines only for a handful of supergiants and only for the sideways
component; for Sun-like stars it is 10–100 times short. Four of the 7 supergiants have W3/W4 excess, as OB
supergiant winds and dust usually do.

**Gaia DR3 acceleration solutions (338,215 with parallax/error > 5).** The smallest acceleration is
3 × 10⁻⁷ m/s², 300 times the Caplan ceiling for the Sun: Gaia's 34-month baseline cannot see engines at all.
One solution would need a dark companion above 1.4 M☉ (Gaia DR3 4041697094653956736, 12 M☉ minimum); it is
rejected as a spurious solution at the significance threshold in the crowded bulge field.

**Hypervelocity stars.** 688,185 Gaia DR3 stars with radial velocities passed the preselection; 20,633 have
v_GC > 350 km/s at their catalogue values. 762 are unbound with p > 0.5, but 74 % of those have |RV| > 400
km/s, the signature of the spurious faint-star radial velocities in DR3. Only 8 pass the strict cut; all 8 are
distant halo red giants within about 1σ of the escape speed (which itself is uncertain by ±40 km/s between
Galaxy models). 4 of them have no Galactic-centre, disc or LMC origin within 1 Gyr, as expected for accreted
halo stars; they are recorded as rejected in vetting.json.

**What would make this stronger:** Gaia DR4 (66-month baseline, epoch astrometry) will cut acceleration
errors several-fold; a proper mass and luminosity for each Caplan-sensitive star; and the radial component,
from long-baseline RV surveys, which this track does not use.
