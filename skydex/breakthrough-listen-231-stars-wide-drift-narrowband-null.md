---
id: breakthrough-listen-231-stars-wide-drift-narrowband-null
name: Wide-drift narrowband search of 230 nearby stars in Breakthrough Listen Green Bank data
batch_count: 230
short_description: No narrowband signal in 1399-1428 MHz toward 230 nearby stars, drifts to ±200 nHz; EIRP limits 4e9-3.5e12 W
claim: 'A re-search of public Breakthrough Listen Green Bank L-band data (231 ABACAD cadences, 230 stars within 53 pc from the
  Price et al. 2020 sample) over 1398.9-1428.2 MHz, with drift rates to ±200 nHz (about ±280 Hz/s) and a statistic for
  tones on in only 1-2 of 16 integrations, finds no narrowband signal that is in at least two ON scans, absent from all OFF
  scans and survives vetting: all 16 such events are interference. At SNR 15 (99 % of injected tones with |drift| <= 10 Hz/s
  recovered) the EIRP limits are 4.2e9 W (Barnard''s star) to 3.5e12 W, median 5.5e11 W.'
claim_type: null-result
kind: technosignature-null-result
moving: false

discoverer: "Troy (@troymessinger), technosignature-search project"
github: [troymessinger]
discovered_date: "2026-12-15"

viewer: data-plot

images:
  cutout: null
  cutout_label: null
  fov_arcsec: null
  survey: auto
  blink_surveys: []
  scale_label: null
  figure: null
  figure_caption: null

identifiers: []

summary_rows:
  - label: cadences / stars searched
    value: "231 / 230 (1.8-53 pc)"
  - label: band, channel width, drift range
    value: "1398.9-1428.2 MHz, 2.8 Hz, ±200 nHz (±280 Hz/s)"
  - label: events in >= 2 ON scans and no OFF scan
    value: "16, all rejected as interference"
  - label: EIRP limit (SNR 15), min / median / max
    value: "4.2e9 / 5.5e11 / 3.5e12 W"

viewer_data:
  export_pill: "No narrowband signal toward 230 stars"
  plot:
    mode: scatter
    title: "Minimum detectable EIRP (SNR 15, |drift| <= 10 Hz/s) vs distance, 230 stars"
    x_label: "Distance (pc, Hipparcos)"
    y_label: "EIRP limit (W)"
    x_log: true
    y_log: true
    series:
      - label: "Green Bank L-band cadences (230)"
        points: [[1.82, 4190000000.0], [3.51, 15600000000.0], [4.98, 31300000000.0], [4.98, 31300000000.0], [5.08, 32600000000.0], [6.21, 48600000000.0], [6.66, 55900000000.0], [6.76, 57600000000.0], [7.18, 65000000000.0], [7.45, 69000000000.0], [7.45, 69800000000.0], [7.51, 71000000000.0], [7.66, 73800000000.0], [7.76, 75800000000.0], [8.56, 92200000000.0], [8.71, 95500000000.0], [8.81, 97800000000.0], [9.21, 107000000000.0], [9.27, 108000000000.0], [9.61, 116000000000.0], [9.75, 120000000000.0], [10.11, 129000000000.0], [10.41, 137000000000.0], [10.69, 144000000000.0], [10.91, 150000000000.0], [11.06, 152000000000.0], [11.07, 154000000000.0], [11.1, 155000000000.0], [11.24, 157000000000.0], [11.25, 160000000000.0], [11.68, 172000000000.0], [11.73, 173000000000.0], [11.98, 181000000000.0], [12.12, 182000000000.0], [12.12, 185000000000.0], [12.28, 190000000000.0], [12.29, 187000000000.0], [12.29, 188000000000.0], [12.33, 192000000000.0], [12.44, 195000000000.0], [12.49, 197000000000.0], [12.63, 198000000000.0], [12.76, 205000000000.0], [13.02, 214000000000.0], [13.18, 219000000000.0], [13.25, 221000000000.0], [13.27, 222000000000.0], [13.28, 219000000000.0], [13.31, 223000000000.0], [13.41, 226000000000.0], [13.53, 227000000000.0], [13.58, 232000000000.0], [13.65, 235000000000.0], [13.71, 237000000000.0], [13.89, 243000000000.0], [13.9, 243000000000.0], [14.03, 248000000000.0], [14.08, 250000000000.0], [14.13, 252000000000.0], [14.17, 253000000000.0], [14.18, 253000000000.0], [14.21, 254000000000.0], [14.26, 256000000000.0], [14.39, 257000000000.0], [14.51, 265000000000.0], [14.73, 269000000000.0], [14.88, 275000000000.0], [14.9, 280000000000.0], [14.93, 281000000000.0], [15.18, 290000000000.0], [15.45, 296000000000.0], [15.56, 305000000000.0], [15.62, 307000000000.0], [16.02, 323000000000.0], [16.04, 324000000000.0], [16.04, 324000000000.0], [16.14, 328000000000.0], [16.18, 330000000000.0], [16.31, 335000000000.0], [16.64, 349000000000.0], [16.77, 354000000000.0], [16.93, 361000000000.0], [16.94, 361000000000.0], [17.33, 373000000000.0], [17.39, 381000000000.0], [17.83, 400000000000.0], [17.89, 403000000000.0], [17.95, 400000000000.0], [17.97, 401000000000.0], [18.22, 418000000000.0], [18.44, 428000000000.0], [18.59, 435000000000.0], [18.8, 445000000000.0], [18.82, 446000000000.0], [18.84, 447000000000.0], [18.88, 449000000000.0], [18.9, 450000000000.0], [19.11, 460000000000.0], [19.13, 461000000000.0], [19.25, 460000000000.0], [19.34, 471000000000.0], [19.55, 482000000000.0], [19.92, 500000000000.0], [20.16, 512000000000.0], [20.18, 513000000000.0], [20.43, 518000000000.0], [20.47, 528000000000.0], [20.5, 529000000000.0], [20.53, 531000000000.0], [20.56, 532000000000.0], [20.57, 525000000000.0], [20.66, 538000000000.0], [20.79, 545000000000.0], [20.81, 545000000000.0], [20.82, 538000000000.0], [20.89, 550000000000.0], [20.95, 553000000000.0], [21.25, 561000000000.0], [21.28, 570000000000.0], [21.48, 581000000000.0], [21.61, 580000000000.0], [21.63, 589000000000.0], [21.75, 596000000000.0], [21.76, 596000000000.0], [21.85, 601000000000.0], [21.93, 597000000000.0], [22.0, 610000000000.0], [22.35, 629000000000.0], [22.58, 642000000000.0], [22.73, 651000000000.0], [22.77, 653000000000.0], [22.84, 657000000000.0], [22.97, 665000000000.0], [23.01, 667000000000.0], [23.06, 670000000000.0], [23.25, 681000000000.0], [23.3, 684000000000.0], [23.5, 686000000000.0], [23.55, 699000000000.0], [23.67, 696000000000.0], [23.83, 715000000000.0], [23.83, 716000000000.0], [23.95, 722000000000.0], [23.98, 724000000000.0], [24.03, 728000000000.0], [24.03, 728000000000.0], [24.11, 732000000000.0], [24.26, 741000000000.0], [24.35, 747000000000.0], [24.39, 749000000000.0], [24.4, 750000000000.0], [24.47, 754000000000.0], [24.47, 754000000000.0], [24.53, 758000000000.0], [24.55, 759000000000.0], [24.65, 765000000000.0], [25.01, 788000000000.0], [25.14, 796000000000.0], [25.23, 802000000000.0], [25.24, 802000000000.0], [25.73, 834000000000.0], [25.77, 837000000000.0], [25.89, 844000000000.0], [25.95, 848000000000.0], [26.06, 855000000000.0], [26.1, 858000000000.0], [26.2, 865000000000.0], [26.25, 868000000000.0], [26.29, 871000000000.0], [26.34, 874000000000.0], [26.34, 874000000000.0], [26.34, 874000000000.0], [26.54, 874000000000.0], [26.57, 889000000000.0], [26.62, 892000000000.0], [26.64, 894000000000.0], [26.69, 897000000000.0], [26.7, 898000000000.0], [26.8, 904000000000.0], [26.93, 914000000000.0], [27.04, 921000000000.0], [27.09, 911000000000.0], [27.28, 937000000000.0], [27.37, 944000000000.0], [27.4, 946000000000.0], [27.6, 960000000000.0], [27.65, 963000000000.0], [28.08, 993000000000.0], [28.46, 1020000000000.0], [28.6, 1030000000000.0], [28.94, 1060000000000.0], [28.95, 1040000000000.0], [28.98, 1060000000000.0], [29.53, 1080000000000.0], [29.74, 1110000000000.0], [29.97, 1130000000000.0], [30.08, 1140000000000.0], [31.03, 1210000000000.0], [31.12, 1220000000000.0], [31.52, 1250000000000.0], [33.47, 1410000000000.0], [34.51, 1500000000000.0], [36.34, 1660000000000.0], [36.34, 1660000000000.0], [36.89, 1710000000000.0], [36.98, 1720000000000.0], [37.5, 1740000000000.0], [37.51, 1770000000000.0], [38.17, 1840000000000.0], [38.87, 1900000000000.0], [38.97, 1910000000000.0], [40.32, 2050000000000.0], [44.78, 2530000000000.0], [44.92, 2500000000000.0], [45.09, 2520000000000.0], [45.21, 2540000000000.0], [45.83, 2610000000000.0], [46.13, 2640000000000.0], [46.17, 2680000000000.0], [47.06, 2790000000000.0], [47.08, 2750000000000.0], [47.51, 2800000000000.0], [47.69, 2820000000000.0], [47.89, 2850000000000.0], [48.52, 2920000000000.0], [49.6, 3050000000000.0], [50.18, 3170000000000.0], [52.27, 3390000000000.0], [52.77, 3510000000000.0], [52.97, 3480000000000.0]]

reproduce:
  command: "Dispatch run-radio (python -m pipeline.track_r.run per unit), then radio-vet per event and radio-limits; results in results/radio/"
  files:
    - path: findings/code/breakthrough-listen-231-stars-wide-drift-narrowband-null/limits.csv
      label: "Per cadence: star, distance, band, channel width, scan length, flux and EIRP limits, event counts, pipeline version"
    - path: findings/code/breakthrough-listen-231-stars-wide-drift-narrowband-null/vetting.json
      label: "The 16 vetted events with reasons (from results/vetting.json)"
  repo: "https://github.com/troymessinger/technosignature-search/tree/7a23ce53bb073b1d96b21dd368e04dee515b05e0"
  data_inputs: "Breakthrough Listen Open Data Archive (seti.berkeley.edu/opendata), fine-resolution 0000 HDF5 products, read with HTTP range requests; targets from the Price et al. (2020) L-band event table; Hipparcos parallaxes (van Leeuwen 2007) from the Gaia Archive. Method: docs/track-r.md."

credit:
  observed_by: "Breakthrough Listen, Green Bank Telescope (Green Bank Observatory), 2016-2017; public data"
  measured_by: "technosignature-search pipeline (pipeline/track_r, versions r0.1.0 and r0.2.0), run in GitHub Actions by AI agents (Claude) for @troymessinger"
  found_by: "Troy (@troymessinger), technosignature-search Track R"

data:
  survey: "Breakthrough Listen (GBT L-band)"
  release: "Breakthrough Listen Open Data Archive, as served on 2026-12-11"
  usage_rules: "Public archive data; cite Breakthrough Listen (Lebofsky et al. 2019, Price et al. 2020)."

known_check:
  date: "2026-12-15"
  sources:
    - "Price et al. (2020, AJ 159, 86) searched these 1327-star data with turboSETI, |drift| <= 4 Hz/s, and found no signal; this entry re-searches part of the same data with a wider drift range, an intermittent-tone statistic and a direct OFF-scan test, over a narrower band"
    - "Skydex: breakthrough-listen-soi-rfi-battery (published Breakthrough Listen signals of interest re-checked for interference) and breakthrough-listen-hz-maser-null (masers, 24 files); neither is a wide-drift search of these cadences"
  result: "Not a duplicate: a different method on a subset of the Price et al. data. Quick check only, not a full literature review."

reported_to: "not yet"
---

## Evidence
- **Method:** each cadence is read one 2.9 MHz coarse channel at a time and normalised with robust per-block bandpass and noise estimates. It is then searched for drifting tones at full resolution up to 1 channel per integration, and with boxcars of 2^L channels for faster drifts, up to ±200 nHz. Along every track the search keeps the summed SNR (threshold 10) and the sum of the two brightest integrations (robust z >= 10). Each ON hit is extrapolated to the other five scans and measured there directly. From r0.2.0 on, OFF scans are also searched over the whole range the signal could have wandered to.
- **Known signal:** the public Voyager 1 cadence (R-CHECK-VOYAGER1) gives Voyager's carrier as an ON-only event at SNR ~970.
- **Injection test:** tones are injected into real ON scans of every cadence (about 230 per bin over the 231 cadences). Continuous tones at SNR 15 are recovered at 99 % for |drift| < 1 Hz/s and 99 % for 1-10 Hz/s. Between 10 and 100 Hz/s recovery is 83 % at SNR 15 and 95 % at SNR 50. Above 100 Hz/s it is 12 % at SNR 10, so the stated limits apply only to |drift| <= 10 Hz/s.
- **Vetting of all 16 events seen in >= 2 ON scans and no OFF scan** (radio-vet plots in technosignature-search results/radio/vetting/, reasons in results/vetting.json):
  - 6 are also in OFF scans of their own cadence or in other stars' scans from the same session.
  - 6 recur at the same frequency (within 2 kHz) toward 3-22 other stars. Two of these are exactly 1406.2500 MHz.
  - 4 have drift rates that do not move with the sky: about 0 Hz/s where Earth's rotation should give -0.08 to -0.12 Hz/s.
- **Not done:** no independent second pipeline, no human inspection of the 1-scan "intermittent" events, and no re-observation.

## Measured
- 231 cadences of 230 stars (GJ 166 = HIP 19849 was observed twice). That is 2,310 coarse channels and 1.5 TB read over HTTP.
- 46,988 hits in ON scans became 7,484 events with quiet OFF scans: 0 in all three ON scans, 16 in two, and 7,468 in one ("intermittent").
- Of the 2,835 intermittent events kept in the unit files (up to 100 per cadence), 1,780 recur toward at least 2 other stars within 2 kHz.
- Flux limit at SNR 15: 3.7 Jy in a 2.8 Hz channel over one 288-292 s scan, or about 1.0e-25 W/m².
- Per-cadence table in the attached limits.csv.

## Inferred
- **EIRP limit:** EIRP_min = 4 pi d^2 S_min dnu, with S_min = SNR SEFD/dnu sqrt(dnu/(2 t)), SEFD = 10 Jy (as in Enriquez et al. 2017 and Price et al. 2020) and SNR = 15.
- **For scale:** the old Arecibo planetary radar had an EIRP of about 2e13 W. A transmitter like it, aimed at Earth and drifting less than 10 Hz/s in this band, would have been seen toward every star searched.

## Confidence
The counts and limits are computed. Whether the 16 vetted events are interference is a judgment, based on the checks listed with each one. The EIRP limits assume SEFD = 10 Jy and a tone one channel wide, so they are good to within a factor of ~2. Many of these data were recorded with 2-bit sampling, which this pipeline does not correct for.

## Left out
- **Intermittent (one-scan) events:** 1,055 kept events do not recur toward other stars, and up to 4,600 more beyond the 100 kept per cadence were only counted. They are not vetted one by one and are not part of the claim. Sporadic interference dominates this class.
- **164 cadences were run with r0.1.0,** which has a weaker OFF test. Its events are a superset of r0.2.0's, and all of its two-scan events were vetted by hand.
- **Drifts above 10 Hz/s:** searched, but recovery is incomplete (see Evidence). Injected drifts use the same random draws in every cadence.
- **Only 1398.9-1428.2 MHz** of the 1.1-1.9 GHz L-band recording was searched.
- One star, HIP 30756, has no Hipparcos parallax in the table used, so it has no EIRP limit.

## Open questions
- Extend to the rest of L-band, which is more crowded with interference, and to the S-band and Parkes data.
- Train a learned anomaly model on the stored track profiles, for example with labelled data from the UCLA Zooniverse project.
- Re-run the r0.1.0 cadences with r0.2.0 for uniform event lists.

## Reproduce
Code: github.com/troymessinger/technosignature-search at commit 7a23ce5 (pipeline/track_r; workflows run-radio, radio-vet, radio-limits). One unit per cadence (R-0000 to R-0230, work_units/track_r_units.json). Per-unit JSON is in results/radio/, the summary in results/radio/SUMMARY.md, and the limits in results/radio/limits.json.

## Corrections
None yet.
