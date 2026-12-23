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

## Result (2026-12-23): no preference for the target stars

All 231 cadences were run. In the 168 primary cadences the one-sided p-value is **0.49** (0.27 with the four middle
scans only), so there is no hint of an excess. More cadences have extra events in the OFF scans (42) than in the ON
scans (39). None of the secondary samples shows an excess either (one-sided p from 0.20 to 0.79).

* **Raw totals mislead.** The primary sample has 506 ON and 1,196 OFF events, but three cadences (R-0228, R-0160,
  R-0212) hold 944 of these 1,702, each in a single scan. Without the ten busiest cadences it is 149 ON and 125 OFF
  (p = 0.21; this check was added after seeing the counts).
* **Limit:** averaged over these stars, fewer than 0.057 extra one-scan events per 5-minute ON scan (95 %), about one
  per 17 scans. This is for signals that pass the cuts and are strong enough to be found (SNR 15 or more). It is an
  average and does not rule out a rare or unusual single star.
* **Equal sensitivity:** 97.6 % of injected one-scan tones were recovered in ON scans and 96.9 % in OFF scans.
* **Not an exact reproduction:** 58 of the 67 cadences first run with r0.2.0 give the same number of ON events; nine
  differ, by 1 to 3 events in eight of them and by 13 of 871 in R-0160. The search code is the same. Different
  library versions or processors could cause this, but that was not checked. Both roles are measured in the same run.
* 56 of 2,310 coarse channels were dropped as flooded, and 5,719 of 12,516 events as recurring frequencies.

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
