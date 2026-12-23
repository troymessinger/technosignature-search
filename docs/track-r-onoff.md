# Do one-scan radio signals favour the target stars?

The Track R search ([track-r.md](track-r.md)) was built for signals that stay on. It also found thousands of
"intermittent" events, seen in one ON scan and in no OFF scan. One such event cannot be told from a burst of
interference, but their number can be tested: a beacon that blinks or sweeps past would add one-scan events only
when the telescope points at the star, while interference should not care.

**Nothing in this test can be a detection.** An excess would be a reason to look for repeats from the same star on
another date.

## Method

1. `pipeline/track_r/onoff.py` searches **all six** scans of every cadence with the r0.2.0 search, then runs the same
   cadence test twice: ON scans searched with OFF scans as the veto, and the reverse. All 231 cadences are redone,
   because the first search used two versions of the veto and stored at most 100 events per cadence.
2. An event counts if it is seen in one scan and is quiet in the other five.
3. `pipeline/track_r/onoff_stats.py` compares the counts.

The order A B A C A D is its own mirror image with the roles exchanged, so ON and OFF scans have equally many vetoing
scans at the same time separations.

## Rules fixed in advance

The ON-role counts were partly known from the first search. The OFF-role counts were not; these rules were committed
before any were computed.

* **Primary sample:** cadences with at least one OFF scan on a blank position (`<target>_OFF`). Cadences whose OFF
  scans all point at other Hipparcos stars are reported separately, since a transmitter could be there too.
* **Cuts, the same for both roles:** drop coarse channels that hit an event or hit limit in any scan, and frequencies
  that recur within 2 kHz toward two or more other targets in either role.
* **Statistic:** each cadence's ON-minus-OFF contrast, corrected for a steady rise or fall of interference during the
  cadence and weighted by 1/(1 + its total count), so a few noisy sessions cannot decide the result.
* **p-value:** 100,000 random reversals of whole cadences.
* **Hint:** one-sided p < 0.01 toward the star, and p < 0.05 when only the four middle scans are compared (the first
  and last scan have a neighbour on one side only). Otherwise the result is an upper limit on extra one-scan events
  per 5-minute ON scan.
* **Checks:** the ON role must reproduce the stored r0.2.0 event counts, and tones injected into single scans must be
  recovered equally in both roles.

## What it cannot see

* Beacons in interference-flooded channels, outside 1400–1427 MHz, or shorter than one 18 s integration unless strong.
* Interference that depends on where the dish points. The target is observed three times and each OFF position
  usually fewer, so a steady signal tied to one pointing would look like a one-scan event only in an OFF scan. The
  first search found 16 events in two ON scans and none in three, so this effect should be small.

## Run

```bash
python -m pipeline.track_r.onoff R-0000            # results/radio_onoff/R-0000.json
python -m pipeline.track_r.onoff_stats             # results/radio_onoff/SUMMARY.md
```

GitHub Actions: `radio-onoff` runs missing units on up to 8 machines and commits the results to the branch it ran on.
