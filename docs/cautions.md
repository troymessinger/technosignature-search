# Cautions and vetting

**This is an archival search. Nothing here is a detection without independent follow-up.**

Earlier Dyson-sphere candidates from WISE were explained by background galaxies inside the large W3/W4
beams; JWST follow-up of two Project Hephaistos candidates found exactly that.

Before any candidate is marked `survives` in `results/vetting.json`, check and record:

1. unWISE and Legacy Survey images: any galaxy or second source within ~12″ (the W4 beam)?
2. Milliquas and AGN colours (W1−W2 ≳ 0.8).
3. Known young stars, debris disks and YSOs (SIMBAD, VizieR).
4. SPHEREx DR1 spectrum: PAH 3.3 µm, ices, galaxy continuum.
5. Variability: Gaia epoch photometry, NEOWISE.
6. Literature: is the star already known for an infrared excess?

`results/vetting.json` maps Gaia source_id → `{"status": "rejected"|"survives"|"unvetted", "reason": ..., "checked_by": ..., "date": ...}`.
Never announce a candidate publicly; open an issue and let others check it.
