# Track V: vanishing POSS-I sources

**Question.** Are there stars that were seen on the 1950s Palomar Observatory Sky Survey (POSS-I) plates and
are gone today? A star cannot simply switch off, so a real, confirmed case would be either a rare natural
event (a failed supernova collapsing to a black hole, an extreme variable) or, far less likely, an artificial
one. This follows the VASCO project (Villarroel et al. 2016, 2020; Solano et al. 2022), with stricter
automatic cuts aimed at the false positives they and others documented.

**Nothing in this track is a detection.** See [cautions.md](cautions.md).

## Data

| Epoch | Catalogue | Access |
|---|---|---|
| 1949-1958 | USNO-B1.0 (POSS-I O = B1, E = R1; POSS-II B2/R2/I) | VizieR `I/284/out` |
| 2016.0 | Gaia DR3 | VizieR `I/355/gaiadr3`, IRSA `gaia_dr3_source` as fallback (the Gaia Archive is often down) |
| ~2011.5 | Pan-STARRS1 DR2 mean objects, ≥ 3 detections (r ≈ 23) | MAST catalogs API, VizieR `II/349/ps1` as fallback |

All queries are VizieR box queries (CDS, then the CfA mirror), run from GitHub Actions.

## Units

About 1 deg² boxes: 1° declination bands from −30° to +80° (POSS-I's southern limit; the polar cap is left for
later), each cut into ⌈360 cos δ⌉ RA slices. 30,682 units, `V-00000` … They are searched highest Galactic
latitude first (`python -m pipeline.track_v.units --next N`), where crowding and extinction are lowest.

## Method (`pipeline/track_v/analysis.py`)

1. **Selection.** USNO-B1.0 sources detected on **both** POSS-I plates (B1 and R1) with R1 ≤ 19. The two
   plates were separate exposures on the same night, so this removes single-plate emulsion flaws and copy-plate
   defects (the explanation Hambly & Blair 2024 give for many VASCO single-plate transients) and fast asteroids.
   The cost: VASCO's single-plate "transients" are out of scope here; this track looks for sources that were
   steady then and are absent now. R1 ≤ 19 keeps sources well above the Gaia and far above the PS1 limit.
2. **Modern counterpart.** Present if a Gaia DR3 source lies within 6″ at 1954, 2000 or 2016 (both catalogues
   moved with their own proper motions), or a PS1 object with at least 3 detections lies within 5″ at 2000 or 2011.5. (Without the detection cut,
   PS1 is so dense, about 240,000 objects per deg² at the Galactic pole, that a 6″ circle almost always holds
   something.) Each unit records the chance-coincidence rate for both catalogues. Moving both
   catalogues removes high-proper-motion stars, VASCO's largest false-positive class.
3. **Flags** on the unmatched sources: `gaia_loose` (Gaia within 12″), `ps1_loose` (a PS1 object within 12″ and no more than 2.5 mag fainter than R1: galaxy
   centroid offsets and blends), `gaia_2p_nearby` (a Gaia source without
   proper motion within 30″, possibly the same moving star), `bright_star` (inside 20″·10^(0.2(12−G)), max
   300″, of a G < 13 star: halos, ghosts, spikes), `spike` (USNO-B diffraction-spike flag), `cluster` (≥ 3 other
   unmatched sources within 60″: trails, flaws, halos), `high_usno_pm` (> 200 mas/yr, often a mislink),
   `no_ps1` (outside PS1's footprint). `poss2_seen` is information only: the source was still on POSS-II.
4. Unflagged sources are **candidates**. Each still needs the image checks below.

## Known false positives still to check by eye

- USNO-B1.0 spurious entries that pass every cut (the catalogue is known to contain many; most VASCO
  USNO-B/PS1 mismatches were artefacts).
- Plate defects that happen to coincide on both plates, or that USNO-B linked across plates.
- Large-amplitude variables: Miras, novae, dwarf novae in outburst, flare stars. These are real astrophysics,
  not technosignatures, and quiescent counterparts are usually in PS1 below R1 = 19, so they mostly drop out.
- Slow solar-system objects near their stationary points.
- Blends: one POSS-I source that Gaia and PS1 resolve into two fainter stars a few arcsec away.

## Vetting a candidate

1. DSS1 red and blue images (STScI or SuperCOSMOS) at the position: is there a stellar image on both plates,
   with a normal stellar profile (not sharper than nearby stars, not elongated)?
2. DSS2 / POSS-II, PS1, Legacy Survey images: anything there now?
3. SIMBAD/VizieR: known variable, nova, or high-proper-motion star?
4. Record the decision in `results/track_v/vetting.json` keyed by USNO-B1.0 id:
   `{"status": "rejected"|"survives"|"unvetted", "reason": ..., "checked_by": ..., "date": ...}`.

## Running

- `python -m pipeline.track_v.run V-19876` processes one unit to `results/track_v/units/V-19876.json`.
- `python -m pipeline.track_v.aggregate` writes `results/track_v/summary.json`, `SUMMARY.md` and
  `candidates.csv`.
- Workflow `vanishing-stars` (dispatch; input `units`, default 24) runs the next units in 4 shards and commits.

## References

- Villarroel et al. 2020, AJ 159, 8 (VASCO: USNO-B1.0 vs Pan-STARRS1), arXiv:1911.05068
- Solano et al. 2022, MNRAS 515, 1380 (POSS-I red vanishing objects with the Virtual Observatory), arXiv:2206.00907
- Hambly & Blair 2024, RAS Techniques & Instruments (copy-plate emulsion defects)

## First vetting (2026-12-19, 24 units around the Galactic poles)

`python -m pipeline.track_v.vet cuts` then `images` (workflow `track-v-vet`) and a visual check of every
image row in `results/track_v/followup/rows/`. Verdicts and reasons are in `results/track_v/vetting.json`.

| Verdict | Count | Meaning |
|---|---|---|
| automatic: stripe | 63 | one of ≥ 4 entries on a line of constant RA or Dec (most at Dec ≈ −26.13°) |
| automatic: too bright | 10 | R1 < 14 with no Gaia/PS1 source |
| automatic: galaxy | 4 | inside 1.5 × D25 of a HyperLEDA galaxy |
| no plate image | 227 | nothing on the DSS1 red or blue scans: spurious USNO-B1.0 entries |
| present now | 26 | the same source is visible a few arcsec away in every epoch (position offsets, galaxies) |
| red plate only | 19 | on the DSS1 red scan only: single-plate events (flaws or VASCO-type transients) |
| blue plate only | 8 | on the DSS1 blue scan only |
| plate defect | 6 | scratch, bubble or emulsion blemish |

The one source that survived a first look, USNO-B1.0 1162-0212279 (RA 194.19122, Dec +26.21084), was
vetted in depth on 2026-12-19 and moved to "red plate only". It appears on only one exposure,
POSS-I red plate E1393 (1955-04-15, 50 min). USNO-B1.0's "blue" detection lies 3.3″ from the red one and
looks like a grain-noise peak on the 12-minute blue plate O1393. On the DSS1 red scan its profile is
narrower than stars of the same brightness (second-moment σ 0.99 px against 1.2–1.5 px), the usual mark of
an emulsion flaw. It lies 0.24° from the plate edge, beside two other red-only sources 25–30″ west (one is
in the SVO `vanish-bruehl26` list), and is absent from DSS2, PS1 and Legacy DR10. No candidate is left
open. Nothing here is a detection.

Lessons: in these fields almost every USNO-B1.0 "two-plate" source missing from Gaia and PS1 is a catalogue
artefact. The next version should require the source on the DSS1 (or SuperCOSMOS) scans of both plates
automatically, before a person looks. The 19 red-only events are VASCO-type single-plate transients, which this
track leaves out by design.
