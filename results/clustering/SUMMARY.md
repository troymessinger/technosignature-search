# Do the unexplained infrared-excess stars cluster?

Archival candidates only: nothing here is a detection (docs/cautions.md, docs/clustering.md).

Run 2026-12-23T08:24:55+00:00: 412 of 414 finished units have a searched-star list, 412 of them are fully vetted. The survey has 768 units, so this is preliminary.

Ratio = observed pairs / pairs expected if the marked stars were random searched stars. 1 means no clustering. `sky_matched` is the headline: it keeps false patches on the sky and tests only for grouping in 3D.

**Vetted stars, known young stars removed, sky-matched:** 353 pairs 3–10 pc apart against 344.8 expected (ratio 1.024, p = 0.3142); strongest patch p = 0.3333. Planted patches of extra marked stars within 10 pc were found this often: 5 stars 33%, 10 stars 100%, 20 stars 100%, 40 stars 100%.

## all_excess

**star_and_environment**: 4834 marked of 597433 searched. Patch scan p = 0.005, 7 patches above the 95 % chance level.

| separation (pc) | observed pairs | expected | ratio | p |
|---|---|---|---|---|
| 1–3 | 268 | 101.8 | 2.631 | 0.0025 |
| 3–10 | 3766 | 2251.8 | 1.672 | 0.0025 |
| 10–20 | 17280 | 12936.3 | 1.336 | 0.0025 |
| 20–40 | 94624 | 82379.3 | 1.149 | 0.0025 |

| angle on the sky (deg), > 40 pc apart in distance | observed pairs | expected | ratio | p |
|---|---|---|---|---|
| 0.05–0.5 | 1584 | 720.4 | 2.199 | 0.005 |
| 0.5–1 | 3257 | 1961.3 | 1.661 | 0.005 |
| 1–2 | 10166 | 7156.8 | 1.42 | 0.005 |
| 2–4 | 29666 | 25970.4 | 1.142 | 0.005 |

**plus_sky_unit_rate**: 4834 marked of 597433 searched. Patch scan p = 0.005, 5 patches above the 95 % chance level.

| separation (pc) | observed pairs | expected | ratio | p |
|---|---|---|---|---|
| 1–3 | 268 | 112.7 | 2.379 | 0.0025 |
| 3–10 | 3766 | 2531.5 | 1.488 | 0.0025 |
| 10–20 | 17280 | 14087.9 | 1.227 | 0.0025 |
| 20–40 | 94624 | 83688.4 | 1.131 | 0.0025 |

| angle on the sky (deg), > 40 pc apart in distance | observed pairs | expected | ratio | p |
|---|---|---|---|---|
| 0.05–0.5 | 1584 | 876.9 | 1.806 | 0.005 |
| 0.5–1 | 3257 | 2363.0 | 1.378 | 0.005 |
| 1–2 | 10166 | 8354.4 | 1.217 | 0.005 |
| 2–4 | 29666 | 28953.6 | 1.025 | 0.1592 |

**sky_matched**: 4834 marked of 597433 searched. Patch scan p = 0.0249, 2 patches above the 95 % chance level.

| separation (pc) | observed pairs | expected | ratio | p |
|---|---|---|---|---|
| 1–3 | 268 | 195.1 | 1.373 | 0.0025 |
| 3–10 | 3766 | 3294.9 | 1.143 | 0.0025 |
| 10–20 | 17280 | 16090.5 | 1.074 | 0.0025 |
| 20–40 | 94624 | 88648.9 | 1.067 | 0.0025 |

| angle on the sky (deg), > 40 pc apart in distance | observed pairs | expected | ratio | p |
|---|---|---|---|---|
| 0.05–0.5 | 1584 | 1351.9 | 1.172 | 0.005 |
| 0.5–1 | 3257 | 3556.4 | 0.916 | 1.0 |
| 1–2 | 10166 | 10542.8 | 0.964 | 0.99 |
| 2–4 | 29666 | 31988.8 | 0.927 | 1.0 |

## passed_vetting

**star_and_environment**: 1695 marked of 597433 searched. Patch scan p = 0.0448, 2 patches above the 95 % chance level.

| separation (pc) | observed pairs | expected | ratio | p |
|---|---|---|---|---|
| 1–3 | 32 | 15.9 | 2.007 | 0.01 |
| 3–10 | 437 | 276.0 | 1.583 | 0.0025 |
| 10–20 | 1887 | 1449.5 | 1.302 | 0.0025 |
| 20–40 | 10347 | 8964.7 | 1.154 | 0.0025 |

| angle on the sky (deg), > 40 pc apart in distance | observed pairs | expected | ratio | p |
|---|---|---|---|---|
| 0.05–0.5 | 244 | 92.5 | 2.637 | 0.005 |
| 0.5–1 | 417 | 239.3 | 1.743 | 0.005 |
| 1–2 | 1371 | 822.2 | 1.667 | 0.005 |
| 2–4 | 3700 | 2812.4 | 1.316 | 0.005 |

**plus_sky_unit_rate**: 1695 marked of 597433 searched. Patch scan p = 0.5522, 0 patches above the 95 % chance level.

| separation (pc) | observed pairs | expected | ratio | p |
|---|---|---|---|---|
| 1–3 | 32 | 19.4 | 1.651 | 0.0249 |
| 3–10 | 437 | 333.6 | 1.31 | 0.0025 |
| 10–20 | 1887 | 1697.7 | 1.111 | 0.02 |
| 20–40 | 10347 | 9645.3 | 1.073 | 0.0299 |

| angle on the sky (deg), > 40 pc apart in distance | observed pairs | expected | ratio | p |
|---|---|---|---|---|
| 0.05–0.5 | 244 | 121.0 | 2.017 | 0.005 |
| 0.5–1 | 417 | 313.3 | 1.331 | 0.005 |
| 1–2 | 1371 | 1030.6 | 1.33 | 0.005 |
| 2–4 | 3700 | 3367.3 | 1.099 | 0.0249 |

**sky_matched**: 1695 marked of 597433 searched. Patch scan p = 0.4527, 0 patches above the 95 % chance level.

| separation (pc) | observed pairs | expected | ratio | p |
|---|---|---|---|---|
| 1–3 | 32 | 34.4 | 0.93 | 0.6633 |
| 3–10 | 437 | 417.8 | 1.046 | 0.1671 |
| 10–20 | 1887 | 1952.9 | 0.966 | 0.8853 |
| 20–40 | 10347 | 10052.4 | 1.029 | 0.0424 |

| angle on the sky (deg), > 40 pc apart in distance | observed pairs | expected | ratio | p |
|---|---|---|---|---|
| 0.05–0.5 | 244 | 186.3 | 1.309 | 0.005 |
| 0.5–1 | 417 | 459.6 | 0.907 | 0.9701 |
| 1–2 | 1371 | 1270.1 | 1.079 | 0.005 |
| 2–4 | 3700 | 3723.7 | 0.994 | 0.6219 |

## passed_vetting_no_known_young

**star_and_environment**: 1600 marked of 590323 searched. Patch scan p = 0.0249, 2 patches above the 95 % chance level.

| separation (pc) | observed pairs | expected | ratio | p |
|---|---|---|---|---|
| 1–3 | 19 | 8.5 | 2.236 | 0.005 |
| 3–10 | 353 | 216.4 | 1.632 | 0.0025 |
| 10–20 | 1676 | 1272.5 | 1.317 | 0.0025 |
| 20–40 | 9178 | 7800.6 | 1.177 | 0.0025 |

| angle on the sky (deg), > 40 pc apart in distance | observed pairs | expected | ratio | p |
|---|---|---|---|---|
| 0.05–0.5 | 214 | 79.2 | 2.701 | 0.005 |
| 0.5–1 | 368 | 210.8 | 1.745 | 0.005 |
| 1–2 | 1250 | 731.4 | 1.709 | 0.005 |
| 2–4 | 3297 | 2517.7 | 1.31 | 0.005 |

**plus_sky_unit_rate**: 1600 marked of 590323 searched. Patch scan p = 0.5821, 0 patches above the 95 % chance level.

| separation (pc) | observed pairs | expected | ratio | p |
|---|---|---|---|---|
| 1–3 | 19 | 12.0 | 1.585 | 0.0324 |
| 3–10 | 353 | 275.4 | 1.282 | 0.005 |
| 10–20 | 1676 | 1516.8 | 1.105 | 0.0449 |
| 20–40 | 9178 | 8520.4 | 1.077 | 0.0299 |

| angle on the sky (deg), > 40 pc apart in distance | observed pairs | expected | ratio | p |
|---|---|---|---|---|
| 0.05–0.5 | 214 | 106.5 | 2.01 | 0.005 |
| 0.5–1 | 368 | 280.5 | 1.312 | 0.005 |
| 1–2 | 1250 | 927.7 | 1.347 | 0.005 |
| 2–4 | 3297 | 3034.4 | 1.087 | 0.0597 |

**sky_matched**: 1600 marked of 590323 searched. Patch scan p = 0.3333, 0 patches above the 95 % chance level.

| separation (pc) | observed pairs | expected | ratio | p |
|---|---|---|---|---|
| 1–3 | 19 | 17.3 | 1.095 | 0.3641 |
| 3–10 | 353 | 344.8 | 1.024 | 0.3142 |
| 10–20 | 1676 | 1740.1 | 0.963 | 0.9177 |
| 20–40 | 9178 | 8851.8 | 1.037 | 0.02 |

| angle on the sky (deg), > 40 pc apart in distance | observed pairs | expected | ratio | p |
|---|---|---|---|---|
| 0.05–0.5 | 214 | 158.5 | 1.35 | 0.005 |
| 0.5–1 | 368 | 410.4 | 0.897 | 0.9851 |
| 1–2 | 1250 | 1145.6 | 1.091 | 0.01 |
| 2–4 | 3297 | 3339.2 | 0.987 | 0.7512 |

## failed_vetting

**star_and_environment**: 3139 marked of 597433 searched. Patch scan p = 0.005, 5 patches above the 95 % chance level.

| separation (pc) | observed pairs | expected | ratio | p |
|---|---|---|---|---|
| 1–3 | 144 | 40.8 | 3.532 | 0.0025 |
| 3–10 | 1952 | 1043.7 | 1.87 | 0.0025 |
| 10–20 | 8899 | 6231.7 | 1.428 | 0.0025 |
| 20–40 | 47965 | 39725.2 | 1.207 | 0.0025 |

| angle on the sky (deg), > 40 pc apart in distance | observed pairs | expected | ratio | p |
|---|---|---|---|---|
| 0.05–0.5 | 690 | 334.2 | 2.065 | 0.005 |
| 0.5–1 | 1557 | 928.5 | 1.677 | 0.005 |
| 1–2 | 4904 | 3427.3 | 1.431 | 0.005 |
| 2–4 | 14326 | 12674.0 | 1.13 | 0.005 |

**plus_sky_unit_rate**: 3139 marked of 597433 searched. Patch scan p = 0.005, 4 patches above the 95 % chance level.

| separation (pc) | observed pairs | expected | ratio | p |
|---|---|---|---|---|
| 1–3 | 144 | 49.1 | 2.932 | 0.0025 |
| 3–10 | 1952 | 1214.2 | 1.608 | 0.0025 |
| 10–20 | 8899 | 6897.1 | 1.29 | 0.0025 |
| 20–40 | 47965 | 40570.2 | 1.182 | 0.0025 |

| angle on the sky (deg), > 40 pc apart in distance | observed pairs | expected | ratio | p |
|---|---|---|---|---|
| 0.05–0.5 | 690 | 410.4 | 1.681 | 0.005 |
| 0.5–1 | 1557 | 1129.8 | 1.378 | 0.005 |
| 1–2 | 4904 | 4044.6 | 1.212 | 0.005 |
| 2–4 | 14326 | 14202.8 | 1.009 | 0.403 |

**sky_matched**: 3139 marked of 597433 searched. Patch scan p = 0.01, 4 patches above the 95 % chance level.

| separation (pc) | observed pairs | expected | ratio | p |
|---|---|---|---|---|
| 1–3 | 144 | 82.7 | 1.742 | 0.0025 |
| 3–10 | 1952 | 1636.7 | 1.193 | 0.0025 |
| 10–20 | 8899 | 8083.4 | 1.101 | 0.0025 |
| 20–40 | 47965 | 44229.7 | 1.084 | 0.0025 |

| angle on the sky (deg), > 40 pc apart in distance | observed pairs | expected | ratio | p |
|---|---|---|---|---|
| 0.05–0.5 | 690 | 626.9 | 1.101 | 0.0149 |
| 0.5–1 | 1557 | 1694.4 | 0.919 | 1.0 |
| 1–2 | 4904 | 5143.9 | 0.953 | 0.995 |
| 2–4 | 14326 | 15862.5 | 0.903 | 1.0 |

## control_known_young

**star_and_environment**: 1415 marked of 597433 searched. Patch scan p = 0.005, 17 patches above the 95 % chance level.

| separation (pc) | observed pairs | expected | ratio | p |
|---|---|---|---|---|
| 1–3 | 649 | 38.6 | 16.815 | 0.0025 |
| 3–10 | 4463 | 400.9 | 11.133 | 0.0025 |
| 10–20 | 2674 | 1703.9 | 1.569 | 0.0025 |
| 20–40 | 10534 | 10238.8 | 1.029 | 0.2843 |

| angle on the sky (deg), > 40 pc apart in distance | observed pairs | expected | ratio | p |
|---|---|---|---|---|
| 0.05–0.5 | 80 | 80.0 | 1.0 | 0.5075 |
| 0.5–1 | 231 | 217.2 | 1.063 | 0.2438 |
| 1–2 | 758 | 783.7 | 0.967 | 0.6468 |
| 2–4 | 2467 | 2868.4 | 0.86 | 1.0 |

**plus_sky_unit_rate**: 1415 marked of 597433 searched. Patch scan p = 0.005, 14 patches above the 95 % chance level.

| separation (pc) | observed pairs | expected | ratio | p |
|---|---|---|---|---|
| 1–3 | 649 | 58.1 | 11.168 | 0.0025 |
| 3–10 | 4463 | 611.4 | 7.299 | 0.0025 |
| 10–20 | 2674 | 1950.2 | 1.371 | 0.0025 |
| 20–40 | 10534 | 11108.2 | 0.948 | 0.8354 |

| angle on the sky (deg), > 40 pc apart in distance | observed pairs | expected | ratio | p |
|---|---|---|---|---|
| 0.05–0.5 | 80 | 90.3 | 0.885 | 0.7811 |
| 0.5–1 | 231 | 246.8 | 0.936 | 0.7313 |
| 1–2 | 758 | 912.2 | 0.831 | 0.995 |
| 2–4 | 2467 | 3219.4 | 0.766 | 1.0 |

**sky_matched**: 1415 marked of 597433 searched. Patch scan p = 0.005, 5 patches above the 95 % chance level.

| separation (pc) | observed pairs | expected | ratio | p |
|---|---|---|---|---|
| 1–3 | 649 | 349.9 | 1.855 | 0.0025 |
| 3–10 | 4463 | 1868.4 | 2.389 | 0.0025 |
| 10–20 | 2674 | 2221.3 | 1.204 | 0.0025 |
| 20–40 | 10534 | 11506.2 | 0.916 | 0.9975 |

| angle on the sky (deg), > 40 pc apart in distance | observed pairs | expected | ratio | p |
|---|---|---|---|---|
| 0.05–0.5 | 80 | 195.0 | 0.41 | 1.0 |
| 0.5–1 | 231 | 527.7 | 0.438 | 1.0 |
| 1–2 | 758 | 1542.1 | 0.492 | 1.0 |
| 2–4 | 2467 | 3329.2 | 0.741 | 1.0 |

