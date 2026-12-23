# Track W: white dwarfs

Units 112/112, 41253 deg². **Nothing here is a detection.** See docs/track_w.md.

| stage | white dwarfs |
|---|---|
| Gentile Fusillo+2021, P_WD ≥ 0.75 | 359051 |
| matched to AllWISE (≤ 2″) | 17196 |
| infrared excess | 3432 |
| rejected (blend or WISE artefact) | 1277 |
| not rejected | 2155 |
| already published / known binary | 102 |

## Unexplained excess sources by spectrum class

| class | n |
|---|---|
| waste_heat_compatible | 38 |
| warm_dust_like | 892 |
| companion_like | 1110 |
| unfit | 0 |

## Observed against chance alignments

The control repeats the AllWISE match 60″ north of every white dwarf, so each control 'excess' is an unrelated source. Where the two numbers are close, the class is dominated by chance alignments.

| class | observed (not rejected) | chance control |
|---|---|---|
| waste_heat_compatible | 61 | 37 |
| warm_dust_like | 980 | 481 |
| companion_like | 1114 | 2039 |

## 95 % upper limits on the fraction of white dwarfs with a structure

A structure intercepting a fraction f of the white dwarf's light and re-radiating it all at T. Every unexplained source in the matching class counts as possibly real.

| T (K) | f | WDs sensitive | unexplained | fraction < |
|---|---|---|---|---|
| 300 | f<=0.01 | 5068 | 38 | 0.0098 |
| 300 | f<=0.1 | 51174 | 38 | 0.00097 |
| 300 | f<=0.5 | 239575 | 38 | 0.00021 |
| 300 | f<=0.9 | 301434 | 38 | 0.00017 |
| 500 | f<=0.01 | 11615 | 38 | 0.0043 |
| 500 | f<=0.1 | 104524 | 38 | 0.00048 |
| 500 | f<=0.5 | 301389 | 38 | 0.00017 |
| 500 | f<=0.9 | 301434 | 38 | 0.00017 |
| 700 | f<=0.01 | 18209 | 892 | 0.052 |
| 700 | f<=0.1 | 142237 | 892 | 0.0066 |
| 700 | f<=0.5 | 301428 | 892 | 0.0031 |
| 700 | f<=0.9 | 301433 | 892 | 0.0031 |
| 1000 | f<=0.01 | 17715 | 892 | 0.053 |
| 1000 | f<=0.1 | 139843 | 892 | 0.0067 |
| 1000 | f<=0.5 | 301427 | 892 | 0.0031 |
| 1000 | f<=0.9 | 301433 | 892 | 0.0031 |

## ZTF dips

4927/13609 light curves read, 332 without data, 103 errors, 26 with repeated deep dips.

| Gaia id | G | sample | flags | status | reason |
|---|---|---|---|---|---|
| 4102050563559953536 | 15.0 | 100pc | repeated_deep_dips;dips_in_two_filters | rejected | Bad data. All 17 dips are single exposures. Those epochs have a distorted star image (chi, sharpness or position far from the star's normal epochs; about 5% of normal epochs fail the same test), while the other stars in the exposure did not fade. Dense Galactic field. |
| 2486041832451829888 | 16.09 | 100pc | repeated_deep_dips;high_scatter | rejected | Glare. A G = 8.9 star lies 11.4" away. The brightness scatters both ways (0.6-0.85 mag brighter as well as 0.7-1.3 mag fainter), the position is 0.6-1.4" off in the dips, and there is no period. |
| 2466766946939761280 | 16.91 | ir_excess | repeated_deep_dips;dips_in_two_filters | explained | Eclipsing binary, so the dips and the infrared excess have an ordinary cause: a cool companion. PB 8964: every dip falls in one ~11 min window of a 0.166964 d (4.007 h) cycle with no normal epoch in the window's interior, the eclipse is nearly total in g, and the light varies by ±2% (g) and ±6% (r) once per cycle, as a heated companion does. Gaia DR3 also classes it as an eclipsing binary, at twice this period (0.33392 d). |
| 2607058965581904512 | 16.64 | 100pc | repeated_deep_dips | rejected | Blend. A co-moving red star of G = 13.95 lies 3.0" away and spoils the ZTF measurement: the 'dips' are all 1.1 mag, and in all 83 the measured position jumps away from the usual one, so ZTF switches between the pair and the white dwarf. |
| 5107322396824711680 | 17.39 | 100pc | repeated_deep_dips;dips_in_two_filters | explained | WD J0347-1802 (WT 1416), a published debris-transit candidate (Guidry et al. 2021, arXiv:2012.00035). One fade of ~27% in g and r from August to October 2019 with clean images, sharp onset and slow recovery, no other dip in ZTF data from 2018 to 2025; no period. Same ~70-day event as in the paper. |
| 3175416381613488768 | 17.58 | 100pc | repeated_deep_dips | rejected | Bad data. All 5 dips are single exposures. Those epochs have a distorted star image (chi, sharpness or position far from the star's normal epochs; about 5% of normal epochs fail the same test), while the other stars in the exposure did not fade. |
| 6882642799298498304 | 18.8 | ir_excess | repeated_deep_dips | explained | Probable eclipsing binary, so the dips and the infrared excess have an ordinary cause: a cool companion. The 4 dips fall in one 3 min window of a 0.88021 d (21.1 h) cycle. Four events alone could line up by chance, but the only 2 other epochs within 5 min of mid-eclipse, not used to find the period, are also faint (chance 4e-5). Follow-up: one timed light curve at a predicted eclipse. |
| 2934162403544715648 | 17.07 | 100pc | repeated_deep_dips;dips_in_two_filters | rejected | Blend. An unrelated star of equal brightness (G = 17.01) lies 2.4" away. All 26 dips have the same depth (0.4 mag g, 0.5 mag r) and a shifted position: the pair was measured as two stars in those exposures and as one in the rest. |
| 2541707185587555584 | 18.36 | 100pc | repeated_deep_dips | rejected | Bad data. All 5 dips are single exposures. Those epochs have a distorted star image (chi, sharpness or position far from the star's normal epochs; about 5% of normal epochs fail the same test), while the other stars in the exposure did not fade. |
| 5168944835239726080 | 15.76 | 100pc | repeated_deep_dips;dips_in_two_filters | rejected | Bad data. All 11 dips are single exposures. Those epochs have a distorted star image (chi, sharpness or position far from the star's normal epochs; about 5% of normal epochs fail the same test), while the other stars in the exposure did not fade. (PHL 1535) |
| 3195473019892503552 | 17.428 | ir_excess | repeated_deep_dips;dips_in_two_filters | explained | Eclipsing binary, so the dips and the infrared excess have an ordinary cause: a cool companion. ZTF J041016.82-083419.5, published by Brown et al. 2023 (arXiv:2302.11392) with P = 0.0811093 d; our blind search returns the same period. |
| 6407197852445440 | 16.94 | 100pc | repeated_deep_dips;dips_in_two_filters | rejected | Bad data. All 8 dips are single exposures. Those epochs have a distorted star image (chi, sharpness or position far from the star's normal epochs; about 5% of normal epochs fail the same test), while the other stars in the exposure did not fade. |
| 3137060403815299584 | 19.086 | ir_excess | repeated_deep_dips;high_scatter | explained | Eclipsing binary, so the dips and the infrared excess have an ordinary cause: a cool companion. All 6 dips fall in one 8 min window of a 0.142869 d (3.429 h) cycle; partly faded epochs sit at the window's edges, and the i/r light varies with the same period (5.6 sigma). |
| 4121925988524164864 | 18.01 | 100pc | repeated_deep_dips | rejected | Blend. A G = 18.99 star lies 0.8" away (Gaia epoch 2016). All 4 dips are ~1.2 mag with the position ~1" off: ZTF measured the fainter neighbour, or the white dwarf without it. |
| 4215194227034205824 | 16.02 | 100pc | repeated_deep_dips | rejected | Bad data. All 4 dips are single exposures. Those epochs have a distorted star image (chi, sharpness or position far from the star's normal epochs; about 5% of normal epochs fail the same test), while the other stars in the exposure did not fade. A Gaia eclipsing binary (G = 18.3, P = 0.90 d) lies 1.9" away, but it gives only ~10% of the light, so it cannot make 15% dips by itself. |
| 4264942214777843712 | 17.4 | 100pc | repeated_deep_dips | rejected | Noise. The 4 dips (~0.27 mag, 3 nights) are in shallow exposures at airmass 1.9-2.5 whose limits are only 0.7-1.2 mag below the star; normal exposures 7-12 minutes away on two of the nights show no dip. |
| 3788606324138190848 | 17.696 | ir_excess | repeated_deep_dips | explained | Eclipsing binary, so the dips and the infrared excess have an ordinary cause: a cool companion. Nearly all usable epochs are i-band (59). The 7 faint ones fall within 3 min of each other in a 0.132809 d (3.187 h) cycle, with equal depth (~73%), and the normal light varies with the same period (9.8 sigma), as a heated companion does. The dip timing alone is not conclusive; the two together are. |
| 19388307008211584 | 18.07 | 100pc | repeated_deep_dips | rejected | Bad data. All 5 dips are single exposures. Those epochs have a distorted star image (chi, sharpness or position far from the star's normal epochs; about 5% of normal epochs fail the same test), while the other stars in the exposure did not fade. |
| 6799271058813651968 | 16.69 | 100pc | repeated_deep_dips | rejected | Glare. A G = 10.5 star lies 10.6" away. The star has more brightenings (8) than dips (5) above the same threshold. |
| 4184140410866696192 | 18.9 | 100pc | repeated_deep_dips | rejected | Bad data. 5 of 6 dips have a distorted or shifted image and the sixth is in a shallow exposure; normal exposures within minutes show no dip. |
| 4182315736960202240 | 18.42 | 100pc | repeated_deep_dips;high_scatter | rejected | Glare. A G = 10.4 star lies 12.3" away. The star has more brightenings (10) than dips (5) above the same threshold, and scatters by 0.1 mag. |
| 4237044301894347392 | 18.13 | 100pc | repeated_deep_dips | rejected | Noise. All 5 dips (~0.25 mag) are in shallow exposures whose limit is less than 1 mag below the star, mostly at airmass above 2.2; normal exposures minutes away show no dip. |
| 3242395606321291136 | 16.79 | 100pc | repeated_deep_dips | rejected | Bad data. All 3 dips are single exposures. Those epochs have a distorted star image (chi, sharpness or position far from the star's normal epochs; about 5% of normal epochs fail the same test), while the other stars in the exposure did not fade. |
| 4098931347795185280 | 18.19 | 100pc | repeated_deep_dips | rejected | Noise. All 3 dips are in shallow exposures (limit less than 1 mag below the star) at airmass 1.8-2.5, on 2 nights. |
| 2673712971070672128 | 18.38 | 100pc | repeated_deep_dips | rejected | Blend. A co-moving red star (G = 18.15) lies 2.3" away; the 4 dips are 0.3-0.5 mag in g with the position shifted by ~0.5"; 3 of 4 fail the image test and one alone is not a repeated dip. |
| 3133329172446540928 | 18.29 | 100pc | repeated_deep_dips;high_scatter | rejected | Glare. A G = 10.2 star lies 15.1" away. The star has more brightenings (9) than dips (4) above the same threshold; 2 of 4 dips have a shifted position, and one was bracketed by a normal exposure 30 s earlier. |

## Unexplained waste-heat-compatible excesses (unvetted)

| Gaia id | G | d (pc) | Teff | bands | T_ex | L_ex/L | flags |
|---|---|---|---|---|---|---|---|
| 254092090595748096 | 12.608 | 127.559 | 64925 | W4 | 150.0 | 0.0 | single_band_excess;galactic_plane |
| 3351822508211529216 | 17.611 | 91.438 | 7899 | W1,W3 | 203.0 | 0.747 | galactic_plane;photosphere_below_wise_limit |
| 4523749036947612928 | 17.795 | 248.546 | 19555 | W1,W2 | 654.0 | 0.008 | photosphere_below_wise_limit |
| 280135805908017920 | 19.532 | 72.914 | 5536 | W1,W2 | 688.0 | 0.119 | photosphere_below_wise_limit |
| 6131648350046165376 | 19.572 | 444.741 | 9586 | W1,W2 | 622.0 | 0.759 | pwd_below_0.9;photosphere_below_wise_limit |
| 1859440674157056128 | 19.811 | 99.53 | 5183 | W3 | 214.0 | 0.936 | single_band_excess;galactic_plane;photosphere_below_wise_limit;chance_alignment_possible |
| 537986542641963648 | 20.21 | 92.5 | 4289 | W1,W2 | 688.0 | 0.45 | cool_wd_model_uncertain;photosphere_below_wise_limit |
| 1118298712378330752 | 20.357 | 450.187 | 9768 | W1,W2 | 688.0 | 0.209 | parallax_snr_below_5;photosphere_below_wise_limit;chance_alignment_possible |
| 1471823273011448064 | 20.404 | 240.801 | 7559 | W1,W2 | 654.0 | 0.338 | photosphere_below_wise_limit;chance_alignment_possible |
| 692795546450243456 | 17.286 | 196.928 | 18908 | W1,W2 | 688.0 | 0.005 | moon_contamination_possible;photosphere_below_wise_limit;chance_alignment_possible |
| 3467515118846864896 | 17.561 | 220.42 | 19155 | W1,W2 | 688.0 | 0.007 | photosphere_below_wise_limit |
| 2360301132943373056 | 17.846 | 503.499 | 33624 | W1,W2 | 622.0 | 0.002 | photosphere_below_wise_limit |
| 5082928219533826560 | 17.856 | 237.124 | 17330 | W1,W2 | 654.0 | 0.007 | photosphere_below_wise_limit |
| 1325886915722917632 | 17.881 | 287.175 | 22363 | W1,W2 | 591.0 | 0.005 | photosphere_below_wise_limit;chance_alignment_possible |
| 6847311363233161088 | 18.145 | 162.382 | 10913 | W1,W2 | 688.0 | 0.032 | photosphere_below_wise_limit |
| 1096942618857945856 | 18.539 | 273.913 | 16277 | W1,W2 | 688.0 | 0.017 | photosphere_below_wise_limit |
| 5494270977073182080 | 18.626 | 344.732 | 24612 | W3 | 203.0 | 0.055 | single_band_excess;photosphere_below_wise_limit;chance_alignment_possible |
| 5474610437855169664 | 18.839 | 188.718 | 10674 | W1,W2 | 688.0 | 0.035 | photosphere_below_wise_limit;chance_alignment_possible |
| 5081407075259752448 | 18.867 | 289.402 | 11584 | W1,W2 | 654.0 | 0.039 | photosphere_below_wise_limit |
| 4456274108589161472 | 18.988 | 169.509 | 8367 | W1,W2 | 622.0 | 0.075 | photosphere_below_wise_limit |
| 5035105644181794304 | 19.067 | 253.981 | 10170 | W1,W2,W3 | 374.0 | 0.32 | photosphere_below_wise_limit |
| 4838454587940090240 | 19.085 | 120.521 | 8156 | W1,W2,W3 | 321.0 | 0.352 | photosphere_below_wise_limit |
| 3088151717130952704 | 19.105 | 200.751 | 8722 | W1,W2 | 688.0 | 0.067 | photosphere_below_wise_limit |
| 4940192570656521856 | 19.152 | 411.98 | 16959 | W1,W2 | 622.0 | 0.027 | photosphere_below_wise_limit |
| 1520396982307524224 | 19.208 | 305.951 | 10572 | W1,W2 | 591.0 | 0.122 | photosphere_below_wise_limit |
| 2664672683388182912 | 19.259 | 213.424 | 9744 | W1,W2 | 688.0 | 0.065 | photosphere_below_wise_limit |
| 771252328224314368 | 19.275 | 136.864 | 8082 | W1,W2 | 688.0 | 0.079 | photosphere_below_wise_limit;chance_alignment_possible |
| 2318275049750676736 | 19.412 | 519.076 | 18208 | W1,W2 | 622.0 | 0.03 | parallax_snr_below_5;photosphere_below_wise_limit |
| 1302890801827295360 | 19.504 | 571.167 | 14906 | W1,W2 | 654.0 | 0.048 | photosphere_below_wise_limit |
| 1078563388646763264 | 19.667 | 163.455 | 8884 | W1,W2 | 622.0 | 0.084 | photosphere_below_wise_limit |
| 1625051041659756672 | 19.759 | 276.014 | 9176 | W1,W2 | 622.0 | 0.06 | photosphere_below_wise_limit |
| 770304171246738432 | 19.76 | 105.68 | 4662 | W1,W2,W3 | 356.0 | 0.473 | cool_wd_model_uncertain;photosphere_below_wise_limit;chance_alignment_possible |
| 772814115772115712 | 20.084 | 289.059 | 7040 | W1,W2 | 622.0 | 0.15 | pwd_below_0.9;photosphere_below_wise_limit |
| 710407141449584512 | 20.142 | 244.182 | 11799 | W1,W2,W3 | 562.0 | 0.669 | photosphere_below_wise_limit |
| 4839381854199347328 | 20.251 | 353.895 | 7903 | W1,W2 | 688.0 | 0.599 | photosphere_below_wise_limit |
| 4638792416026567552 | 20.341 | 220.911 | 7448 | W1,W2 | 688.0 | 0.11 | photosphere_below_wise_limit;chance_alignment_possible |
| 4942988010251289984 | 20.539 | 375.799 | 10912 | W1,W2 | 688.0 | 0.336 | parallax_snr_below_5;photosphere_below_wise_limit |
| 1910373248212796544 | 20.556 | 267.201 | 5669 | W1,W2 | 622.0 | 0.385 | parallax_snr_below_5;pwd_below_0.9;photosphere_below_wise_limit |
