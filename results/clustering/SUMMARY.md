# Do the unexplained infrared-excess stars cluster?

Archival candidates only: nothing here is a detection (docs/cautions.md, docs/clustering.md).

Run 2026-12-23T21:41:53+00:00: 414 of 414 finished units have a searched-star list, 414 of them are fully vetted. The survey has 768 units, so this is preliminary.

Ratio = observed pairs / pairs expected if the marked stars were random searched stars. 1 means no clustering. `sky_matched` is the headline: it keeps false patches on the sky and tests only for grouping in 3D.

**Vetted stars, known young stars removed, sky-matched:** 353 pairs 3–10 pc apart against 344.7 expected (ratio 1.024, p = 0.3167); strongest patch p = 0.3284. Planted patches of extra marked stars within 10 pc were found this often: 5 stars 42%, 10 stars 95%, 20 stars 100%, 40 stars 100%.

## all_excess

**star_and_environment**: 4843 marked of 600136 searched. Patch scan p = 0.005, 6 patches above the 95 % chance level.

| separation (pc) | observed pairs | expected | ratio | p |
|---|---|---|---|---|
| 1–3 | 268 | 101.3 | 2.646 | 0.0025 |
| 3–10 | 3771 | 2246.1 | 1.679 | 0.0025 |
| 10–20 | 17319 | 12924.0 | 1.34 | 0.0025 |
| 20–40 | 94938 | 82585.7 | 1.15 | 0.0025 |

| angle on the sky (deg), > 40 pc apart in distance | observed pairs | expected | ratio | p |
|---|---|---|---|---|
| 0.05–0.5 | 1584 | 720.5 | 2.199 | 0.005 |
| 0.5–1 | 3259 | 1966.6 | 1.657 | 0.005 |
| 1–2 | 10172 | 7182.0 | 1.416 | 0.005 |
| 2–4 | 29700 | 26036.8 | 1.141 | 0.005 |

**plus_sky_unit_rate**: 4843 marked of 600136 searched. Patch scan p = 0.005, 5 patches above the 95 % chance level.

| separation (pc) | observed pairs | expected | ratio | p |
|---|---|---|---|---|
| 1–3 | 268 | 114.4 | 2.343 | 0.0025 |
| 3–10 | 3771 | 2541.6 | 1.484 | 0.0025 |
| 10–20 | 17319 | 14114.8 | 1.227 | 0.0025 |
| 20–40 | 94938 | 84068.3 | 1.129 | 0.0025 |

| angle on the sky (deg), > 40 pc apart in distance | observed pairs | expected | ratio | p |
|---|---|---|---|---|
| 0.05–0.5 | 1584 | 872.6 | 1.815 | 0.005 |
| 0.5–1 | 3259 | 2356.1 | 1.383 | 0.005 |
| 1–2 | 10172 | 8345.9 | 1.219 | 0.005 |
| 2–4 | 29700 | 28955.6 | 1.026 | 0.1493 |

**sky_matched**: 4843 marked of 600136 searched. Patch scan p = 0.0299, 2 patches above the 95 % chance level.

| separation (pc) | observed pairs | expected | ratio | p |
|---|---|---|---|---|
| 1–3 | 268 | 192.8 | 1.39 | 0.0025 |
| 3–10 | 3771 | 3290.0 | 1.146 | 0.0025 |
| 10–20 | 17319 | 16080.8 | 1.077 | 0.0025 |
| 20–40 | 94938 | 88828.2 | 1.069 | 0.0025 |

| angle on the sky (deg), > 40 pc apart in distance | observed pairs | expected | ratio | p |
|---|---|---|---|---|
| 0.05–0.5 | 1584 | 1349.0 | 1.174 | 0.005 |
| 0.5–1 | 3259 | 3559.9 | 0.915 | 1.0 |
| 1–2 | 10172 | 10559.1 | 0.963 | 1.0 |
| 2–4 | 29700 | 31992.2 | 0.928 | 1.0 |

## passed_vetting

**star_and_environment**: 1697 marked of 600136 searched. Patch scan p = 0.0498, 1 patches above the 95 % chance level.

| separation (pc) | observed pairs | expected | ratio | p |
|---|---|---|---|---|
| 1–3 | 32 | 15.2 | 2.101 | 0.0075 |
| 3–10 | 437 | 272.2 | 1.605 | 0.0025 |
| 10–20 | 1891 | 1445.3 | 1.308 | 0.0025 |
| 20–40 | 10370 | 8975.8 | 1.155 | 0.0025 |

| angle on the sky (deg), > 40 pc apart in distance | observed pairs | expected | ratio | p |
|---|---|---|---|---|
| 0.05–0.5 | 244 | 92.0 | 2.652 | 0.005 |
| 0.5–1 | 417 | 236.1 | 1.766 | 0.005 |
| 1–2 | 1371 | 814.1 | 1.684 | 0.005 |
| 2–4 | 3704 | 2801.2 | 1.322 | 0.005 |

**plus_sky_unit_rate**: 1697 marked of 600136 searched. Patch scan p = 0.5672, 0 patches above the 95 % chance level.

| separation (pc) | observed pairs | expected | ratio | p |
|---|---|---|---|---|
| 1–3 | 32 | 19.7 | 1.626 | 0.0349 |
| 3–10 | 437 | 335.6 | 1.302 | 0.005 |
| 10–20 | 1891 | 1704.2 | 1.11 | 0.0374 |
| 20–40 | 10370 | 9668.4 | 1.073 | 0.0249 |

| angle on the sky (deg), > 40 pc apart in distance | observed pairs | expected | ratio | p |
|---|---|---|---|---|
| 0.05–0.5 | 244 | 122.6 | 1.99 | 0.005 |
| 0.5–1 | 417 | 312.2 | 1.336 | 0.005 |
| 1–2 | 1371 | 1035.8 | 1.324 | 0.005 |
| 2–4 | 3704 | 3369.4 | 1.099 | 0.0547 |

**sky_matched**: 1697 marked of 600136 searched. Patch scan p = 0.3682, 0 patches above the 95 % chance level.

| separation (pc) | observed pairs | expected | ratio | p |
|---|---|---|---|---|
| 1–3 | 32 | 34.2 | 0.936 | 0.6359 |
| 3–10 | 437 | 415.9 | 1.051 | 0.1596 |
| 10–20 | 1891 | 1956.5 | 0.967 | 0.9027 |
| 20–40 | 10370 | 10083.9 | 1.028 | 0.0549 |

| angle on the sky (deg), > 40 pc apart in distance | observed pairs | expected | ratio | p |
|---|---|---|---|---|
| 0.05–0.5 | 244 | 185.4 | 1.316 | 0.005 |
| 0.5–1 | 417 | 461.2 | 0.904 | 0.9751 |
| 1–2 | 1371 | 1269.6 | 1.08 | 0.0149 |
| 2–4 | 3704 | 3725.4 | 0.994 | 0.5871 |

## passed_vetting_no_known_young

**star_and_environment**: 1602 marked of 593008 searched. Patch scan p = 0.0249, 2 patches above the 95 % chance level.

| separation (pc) | observed pairs | expected | ratio | p |
|---|---|---|---|---|
| 1–3 | 19 | 8.4 | 2.254 | 0.0025 |
| 3–10 | 353 | 215.3 | 1.64 | 0.0025 |
| 10–20 | 1680 | 1266.3 | 1.327 | 0.0025 |
| 20–40 | 9199 | 7786.9 | 1.181 | 0.0025 |

| angle on the sky (deg), > 40 pc apart in distance | observed pairs | expected | ratio | p |
|---|---|---|---|---|
| 0.05–0.5 | 214 | 80.4 | 2.662 | 0.005 |
| 0.5–1 | 368 | 210.9 | 1.745 | 0.005 |
| 1–2 | 1250 | 729.4 | 1.714 | 0.005 |
| 2–4 | 3301 | 2509.1 | 1.316 | 0.005 |

**plus_sky_unit_rate**: 1602 marked of 593008 searched. Patch scan p = 0.5473, 0 patches above the 95 % chance level.

| separation (pc) | observed pairs | expected | ratio | p |
|---|---|---|---|---|
| 1–3 | 19 | 11.6 | 1.639 | 0.0175 |
| 3–10 | 353 | 276.4 | 1.277 | 0.0025 |
| 10–20 | 1680 | 1517.4 | 1.107 | 0.0224 |
| 20–40 | 9199 | 8496.3 | 1.083 | 0.0224 |

| angle on the sky (deg), > 40 pc apart in distance | observed pairs | expected | ratio | p |
|---|---|---|---|---|
| 0.05–0.5 | 214 | 107.0 | 2.0 | 0.005 |
| 0.5–1 | 368 | 283.0 | 1.3 | 0.005 |
| 1–2 | 1250 | 929.2 | 1.345 | 0.005 |
| 2–4 | 3301 | 3019.1 | 1.093 | 0.0647 |

**sky_matched**: 1602 marked of 593008 searched. Patch scan p = 0.3284, 0 patches above the 95 % chance level.

| separation (pc) | observed pairs | expected | ratio | p |
|---|---|---|---|---|
| 1–3 | 19 | 17.5 | 1.084 | 0.3791 |
| 3–10 | 353 | 344.7 | 1.024 | 0.3167 |
| 10–20 | 1680 | 1742.7 | 0.964 | 0.8878 |
| 20–40 | 9199 | 8872.9 | 1.037 | 0.0125 |

| angle on the sky (deg), > 40 pc apart in distance | observed pairs | expected | ratio | p |
|---|---|---|---|---|
| 0.05–0.5 | 214 | 161.5 | 1.325 | 0.005 |
| 0.5–1 | 368 | 410.1 | 0.897 | 0.9801 |
| 1–2 | 1250 | 1143.5 | 1.093 | 0.005 |
| 2–4 | 3301 | 3343.2 | 0.987 | 0.7015 |

## failed_vetting

**star_and_environment**: 3146 marked of 600136 searched. Patch scan p = 0.005, 6 patches above the 95 % chance level.

| separation (pc) | observed pairs | expected | ratio | p |
|---|---|---|---|---|
| 1–3 | 144 | 41.8 | 3.448 | 0.0025 |
| 3–10 | 1954 | 1048.1 | 1.864 | 0.0025 |
| 10–20 | 8916 | 6228.3 | 1.432 | 0.0025 |
| 20–40 | 48133 | 39820.8 | 1.209 | 0.0025 |

| angle on the sky (deg), > 40 pc apart in distance | observed pairs | expected | ratio | p |
|---|---|---|---|---|
| 0.05–0.5 | 690 | 335.4 | 2.057 | 0.005 |
| 0.5–1 | 1558 | 927.9 | 1.679 | 0.005 |
| 1–2 | 4909 | 3441.1 | 1.427 | 0.005 |
| 2–4 | 14345 | 12707.0 | 1.129 | 0.005 |

**plus_sky_unit_rate**: 3146 marked of 600136 searched. Patch scan p = 0.005, 4 patches above the 95 % chance level.

| separation (pc) | observed pairs | expected | ratio | p |
|---|---|---|---|---|
| 1–3 | 144 | 48.9 | 2.945 | 0.0025 |
| 3–10 | 1954 | 1217.2 | 1.605 | 0.0025 |
| 10–20 | 8916 | 6922.0 | 1.288 | 0.0025 |
| 20–40 | 48133 | 40815.7 | 1.179 | 0.0025 |

| angle on the sky (deg), > 40 pc apart in distance | observed pairs | expected | ratio | p |
|---|---|---|---|---|
| 0.05–0.5 | 690 | 412.2 | 1.674 | 0.005 |
| 0.5–1 | 1558 | 1131.4 | 1.377 | 0.005 |
| 1–2 | 4909 | 4054.0 | 1.211 | 0.005 |
| 2–4 | 14345 | 14278.1 | 1.005 | 0.4726 |

**sky_matched**: 3146 marked of 600136 searched. Patch scan p = 0.0199, 3 patches above the 95 % chance level.

| separation (pc) | observed pairs | expected | ratio | p |
|---|---|---|---|---|
| 1–3 | 144 | 82.3 | 1.751 | 0.0025 |
| 3–10 | 1954 | 1637.8 | 1.193 | 0.0025 |
| 10–20 | 8916 | 8093.8 | 1.102 | 0.0025 |
| 20–40 | 48133 | 44329.2 | 1.086 | 0.0025 |

| angle on the sky (deg), > 40 pc apart in distance | observed pairs | expected | ratio | p |
|---|---|---|---|---|
| 0.05–0.5 | 690 | 630.8 | 1.094 | 0.01 |
| 0.5–1 | 1558 | 1699.0 | 0.917 | 1.0 |
| 1–2 | 4909 | 5149.0 | 0.953 | 1.0 |
| 2–4 | 14345 | 15912.8 | 0.901 | 1.0 |

## control_known_young

**star_and_environment**: 1423 marked of 600136 searched. Patch scan p = 0.005, 21 patches above the 95 % chance level.

| separation (pc) | observed pairs | expected | ratio | p |
|---|---|---|---|---|
| 1–3 | 649 | 38.9 | 16.7 | 0.0025 |
| 3–10 | 4463 | 403.0 | 11.074 | 0.0025 |
| 10–20 | 2683 | 1727.0 | 1.554 | 0.0025 |
| 20–40 | 10586 | 10328.4 | 1.025 | 0.3117 |

| angle on the sky (deg), > 40 pc apart in distance | observed pairs | expected | ratio | p |
|---|---|---|---|---|
| 0.05–0.5 | 81 | 81.0 | 0.999 | 0.4478 |
| 0.5–1 | 231 | 222.3 | 1.039 | 0.3333 |
| 1–2 | 759 | 796.2 | 0.953 | 0.7363 |
| 2–4 | 2481 | 2909.3 | 0.853 | 0.99 |

**plus_sky_unit_rate**: 1423 marked of 600136 searched. Patch scan p = 0.005, 13 patches above the 95 % chance level.

| separation (pc) | observed pairs | expected | ratio | p |
|---|---|---|---|---|
| 1–3 | 649 | 58.5 | 11.091 | 0.0025 |
| 3–10 | 4463 | 609.9 | 7.318 | 0.0025 |
| 10–20 | 2683 | 1943.7 | 1.38 | 0.0025 |
| 20–40 | 10586 | 11130.5 | 0.951 | 0.8105 |

| angle on the sky (deg), > 40 pc apart in distance | observed pairs | expected | ratio | p |
|---|---|---|---|---|
| 0.05–0.5 | 81 | 90.6 | 0.894 | 0.796 |
| 0.5–1 | 231 | 248.2 | 0.931 | 0.7612 |
| 1–2 | 759 | 916.1 | 0.829 | 0.995 |
| 2–4 | 2481 | 3238.6 | 0.766 | 1.0 |

**sky_matched**: 1423 marked of 600136 searched. Patch scan p = 0.005, 5 patches above the 95 % chance level.

| separation (pc) | observed pairs | expected | ratio | p |
|---|---|---|---|---|
| 1–3 | 649 | 350.9 | 1.849 | 0.0025 |
| 3–10 | 4463 | 1863.6 | 2.395 | 0.0025 |
| 10–20 | 2683 | 2217.0 | 1.21 | 0.0025 |
| 20–40 | 10586 | 11509.7 | 0.92 | 1.0 |

| angle on the sky (deg), > 40 pc apart in distance | observed pairs | expected | ratio | p |
|---|---|---|---|---|
| 0.05–0.5 | 81 | 197.0 | 0.411 | 1.0 |
| 0.5–1 | 231 | 531.8 | 0.434 | 1.0 |
| 1–2 | 759 | 1566.7 | 0.484 | 1.0 |
| 2–4 | 2481 | 3345.8 | 0.742 | 1.0 |

