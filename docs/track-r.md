# Track R: narrowband radio search of Breakthrough Listen open data

**Status: first slice, pipeline built and tested on synthetic data and on Voyager 1. Nothing here is a detection.**

## Why

Breakthrough Listen (BL) has published hundreds of terabytes of Green Bank, Parkes and MeerKAT data. Published
searches of it mostly used the same method (turboSETI: summed power along straight drifting tracks, drift rates up
to about ±4 Hz/s, hits matched between ON and OFF scans by list). Three gaps are open and fit donated compute:

1. **Wider drift rates.** A transmitter on a fast-rotating planet or in a tight orbit drifts by up to ~200 nHz
   (Sheikh et al. 2019), about ±280 Hz/s at 1.4 GHz, far outside ±4 Hz/s.
2. **Intermittent signals.** A beacon that is on in only one or two of the 16 integrations of a scan is diluted
   by a factor 4 when power is summed along the track.
3. **Stricter interference rejection.** A hit list with threshold 10 cannot see an SNR 9 copy of the signal in an
   OFF scan, so interference leaks through and fills the candidate lists.

## Method (pipeline/track_r)

* **Data:** fine-resolution "0000" HDF5 products (2.79 Hz × 18.25 s). Files are read over HTTP with range
  requests, one coarse channel (2.93 MHz, one HDF5 chunk) at a time, so a unit reads only the band it searches.
* **Normalisation:** robust per-block bandpass and noise (median/MAD), coarse-channel centre spike blanked.
* **Drift search (dedoppler.py):** level 0 searches ±1 channel per integration at full resolution; level L ≥ 1
  adds boxcars of 2^L channels every 2^(L−1) channels and searches 2^(L−1)–2^L channels per integration. Each
  octave of drift costs the same, so ±200 nHz costs about as much as a ±4 Hz/s search. Along every track two
  statistics are kept: summed SNR (threshold 10) and the sum of the two brightest integrations (robust z ≥ 10).
  Hits whose tracks touch or cross a stronger hit's track are merged.
* **Cadence test (cadence.py):** every ON hit is extrapolated with its drift to the other five scans and the
  track is **measured directly** there. OFF scans must be quiet (summed SNR < 5 and top-two < 6). Classes:
  `continuous` (SNR ≥ 10 in 3 ON scans), `partial` (2), `intermittent` (1, or top-two only).
* **Anomaly rank (anomaly.py):** robust distance of each event from the unit's own hit population (almost all
  interference) in SNR, drift, drift/frequency, top-two/SNR and level. Transparent, no trained model; a learned
  model can be added later using the stored track profiles.
* **Injection–recovery (injection.py):** continuous and intermittent tones at several SNRs and drifts are added
  to real ON scans of each unit and pushed through the whole chain.

Physical limit to keep in mind: above ~0.15 Hz/s a tone's power is spread over several channels per integration,
so for a fixed transmitter power the sensitivity falls as √|drift|. Fast-drift limits are therefore weaker.

## Work units

* `work_units/track_r_units.json`: one unit = one Green Bank L-band ABACAD cadence of a star from the BL
  nearby-star survey (Price et al. 2020), built by `python -m pipeline.track_r.catalog --build`.
* First slice: the protected 1400–1427 MHz band (hydrogen line; transmitting is prohibited, so interference is
  low). About 10 coarse channels, ~0.5–1 GB read per scan, ~15–25 min per unit on a GitHub runner.
  Later passes re-run the same units over other bands.
* `work_units/track_r_checks.json`: known-signal checks. `R-CHECK-VOYAGER1` (the public Voyager 1 cadence) must
  give Voyager's carrier near 8419.92 MHz at about −0.39 Hz/s as a `continuous` event.

```bash
pip install -r requirements.txt -r requirements-radio.txt
python -m pytest -q tests/test_track_r.py
python -m pipeline.track_r.run R-CHECK-VOYAGER1 --out /tmp/voyager.json
python -m pipeline.track_r.run R-0000          # writes results/radio/R-0000.json
python -m pipeline.track_r.summary             # results/radio/SUMMARY.md
```

GitHub Actions: `run-radio` (units=next, count, shards) processes units and commits results;
`radio-probe` checks the archive, Voyager 1 and one trial unit.

## Vetting

`python -m pipeline.track_r.vet R-xxxx <MHz> <drift> --compare R-yyyy ...` (or the `radio-vet` workflow) plots the
six scans around an event and measures the same frequency in other cadences, writing
`results/radio/vetting/`. First use: R-0004 (HIP 105769, 1426.613 MHz) was a wandering interference tone present in
all OFF scans; the OFF test missed it because it assumed a straight drift. Since r0.2.0 OFF scans are also
searched over the whole range the signal could have wandered to. Units run with r0.1.0 (see
`provenance.track_r_version`) used the weaker test, so their events need this check.

Events go to `results/vetting.json` only after a person has looked at them. Before calling any event
interesting, check: is it in a known interference band (GPS, GLONASS, Iridium, aircraft)? Does the same frequency
and drift appear in other units' events (other stars, other days)? That is almost always interference. Is the
drift sign and size plausible for Earth's rotation and orbit toward that star? Then ask BL for a re-observation.
Never announce an event publicly; open an issue. See [cautions.md](cautions.md).

## Related test

[track-r-onoff.md](track-r-onoff.md): do one-scan signals turn up more often toward the target stars than away from them?

## Possible next steps

* Test material: the ~100 SETI@home signals selected for FAST re-observation (if their list is published) and
  the labelled Green Bank snippets of the UCLA "Are We Alone in the Universe?" Zooniverse project could train or
  test a learned anomaly model.
* Truly pulsed (millisecond) narrowband signals need the high-time-resolution "0001" product; not searched yet.
* Parkes and MeerKAT open data use other file layouts; Green Bank first.
