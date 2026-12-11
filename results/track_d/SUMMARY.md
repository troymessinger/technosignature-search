# Track D: fully covered Dyson spheres (no optical counterpart)

Units 112/112, 41253 deg² (100.0 % of sky).

**Nothing here is a detection.** See docs/track_d.md and docs/cautions.md.

| stage | sources |
|---|---|
| AllWISE colour pre-selection | 203296 |
| rejected (optical/near-IR counterpart, or not a cool blackbody) | 139500 |
| flagged (passes, but in a mimic-dominated regime) | 24098 |
| clean (passes every automatic check) | 39698 |
| rejected by vetting | 85 |

## Flag counts (a source can carry several)

| flag | n |
|---|---|
| gaia_within_3arcsec | 120537 |
| not_cool_blackbody | 92290 |
| power_law_preferred | 91604 |
| 2mass_detected | 51093 |
| clustered | 25827 |
| blended | 24454 |
| galactic_plane | 14000 |
| hot_dog_colours | 3696 |
| wise_variable | 2103 |
| moon_contamination_possible | 1192 |

## Clean sources per deg² against Galactic latitude

Flat means extragalactic-dominated; a rise towards the plane would point to a Galactic population.

| abs(b) | n | per deg² |
|---|---|---|
| 0-5 | 0 | 0.0 |
| 5-10 | 2413 | 0.6763 |
| 10-20 | 5901 | 0.8496 |
| 20-30 | 6912 | 1.0606 |
| 30-60 | 18023 | 1.1936 |
| 60-90 | 6364 | 1.1515 |

## 95 % upper limits on the fraction of stars that are fully enclosed

Conservative: all 63711 unexplained sources counted as possibly real. Star counts are order-of-magnitude.

| class | L (L☉) | T (K) | reach (pc) | stars searched | f < |
|---|---|---|---|---|---|
| M dwarf | 0.02 | 200 | 810 | 5.8e+07 | 0.0011 |
| M dwarf | 0.02 | 300 | 644 | 3.3e+07 | 0.0019 |
| M dwarf | 0.02 | 400 | 498 | 1.8e+07 | 0.0036 |
| M dwarf | 0.02 | 600 | 320 | 5.6e+06 | 0.012 |
| K dwarf | 0.3 | 200 | 3136 | 2.6e+08 | 0.00024 |
| K dwarf | 0.3 | 300 | 2493 | 1.6e+08 | 0.00041 |
| K dwarf | 0.3 | 400 | 1929 | 9e+07 | 0.00072 |
| K dwarf | 0.3 | 600 | 1238 | 3.4e+07 | 0.0019 |
| G dwarf | 1.0 | 200 | 5725 | 4.7e+08 | 0.00014 |
| G dwarf | 1.0 | 300 | 4551 | 2.6e+08 | 0.00024 |
| G dwarf | 1.0 | 400 | 3522 | 1.4e+08 | 0.00045 |
| G dwarf | 1.0 | 600 | 2260 | 5.3e+07 | 0.0012 |
| F dwarf | 3.5 | 200 | 10710 | 1.1e+09 | 6e-05 |
| F dwarf | 3.5 | 300 | 8514 | 6.9e+08 | 9.3e-05 |
| F dwarf | 3.5 | 400 | 6589 | 3.4e+08 | 0.00019 |
| F dwarf | 3.5 | 600 | 4228 | 1.1e+08 | 0.00058 |
| A star | 20.0 | 200 | 25602 | 2.6e+08 | 0.00025 |
| A star | 20.0 | 300 | 20353 | 2.5e+08 | 0.00026 |
| A star | 20.0 | 400 | 15752 | 2.4e+08 | 0.00027 |
| A star | 20.0 | 600 | 10108 | 1.6e+08 | 0.00041 |

## Brightest clean sources (W3) — unvetted

| designation | W3 | W4 | T_bb (K) | b (deg) | flags |
|---|---|---|---|---|---|
| J044024.40-731441.6 | 5.619 | 4.389 | 480 | -35.1 |  |
| J024626.34-024715.2 | 6.295 | 4.339 | 420 | -53.3 |  |
| J191414.57-104125.5 | 6.818 | 4.329 | 340 | -9.9 |  |
| J190445.04+485308.9 | 6.913 | 4.316 | 340 | 18.0 |  |
| J090841.33-180428.5 | 7.042 | 4.916 | 370 | 19.6 |  |
| J053252.46-010122.6 | 7.166 | 4.594 | 380 | -17.9 |  |
| J122218.60+095254.8 | 7.298 | 5.113 | 440 | 71.4 |  |
| J165218.77-110151.4 | 7.336 | 4.652 | 440 | 20.3 |  |
| J085420.22-182719.6 | 7.429 | 5.161 | 440 | 16.7 |  |
| J074220.31-343141.4 | 7.487 | 4.862 | 400 | -5.6 |  |
| J183821.26+652746.7 | 7.516 | 5.871 | 400 | 25.8 |  |
| J054134.22-214825.4 | 7.576 | 5.83 | 450 | -24.7 |  |
| J212222.77-422134.8 | 7.598 | 5.247 | 380 | -45.2 |  |
| J061819.08-462917.3 | 7.62 | 4.985 | 350 | -24.8 |  |
| J104456.67+264721.1 | 7.658 | 5.233 | 380 | 61.9 |  |
| J161558.30-390907.7 | 7.696 | 4.983 | 490 | 8.3 |  |
| J054719.99-115333.2 | 7.727 | 4.966 | 440 | -19.5 |  |
| J111552.58+525311.8 | 7.79 | 5.444 | 370 | 58.7 |  |
| J031451.13+283729.2 | 7.813 | 5.52 | 470 | -24.5 |  |
| J025824.21-001038.3 | 7.815 | 5.476 | 400 | -49.3 |  |
| J000300.44-221910.2 | 7.821 | 5.951 | 440 | -78.0 |  |
| J040937.68-183757.7 | 7.839 | 5.61 | 370 | -43.9 |  |
| J050408.01-421819.6 | 7.887 | 5.974 | 470 | -37.2 |  |
| J085740.40-554214.2 | 7.906 | 5.793 | 360 | -6.6 |  |
| J104752.50-151006.7 | 7.926 | 5.722 | 460 | 38.2 |  |
| J000008.92-851438.1 | 7.929 | 5.643 | 510 | -31.8 |  |
| J145948.52+484724.7 | 7.961 | 5.683 | 380 | 57.1 |  |
| J183034.57+573426.3 | 7.972 | 5.819 | 400 | 25.4 |  |
| J061702.42+000353.6 | 8.003 | 5.616 | 380 | -7.6 |  |
| J064642.75-130300.8 | 8.021 | 6.132 | 430 | -6.9 |  |
