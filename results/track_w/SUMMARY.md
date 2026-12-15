# Track W: white dwarfs

Units 112/112, 41253 deg². **Nothing here is a detection.** See docs/track_w.md.

| stage | white dwarfs |
|---|---|
| Gentile Fusillo+2021, P_WD ≥ 0.75 | 359051 |
| matched to AllWISE (≤ 2″) | 17196 |
| infrared excess | 3432 |
| rejected (blend or WISE artefact) | 1277 |
| not rejected | 2155 |
| already published / known binary | 398 |

## Unexplained excess sources by spectrum class

| class | n |
|---|---|
| waste_heat_compatible | 34 |
| warm_dust_like | 610 |
| companion_like | 1113 |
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
| 300 | f<=0.01 | 5068 | 34 | 0.0089 |
| 300 | f<=0.1 | 51174 | 34 | 0.00088 |
| 300 | f<=0.5 | 239575 | 34 | 0.00019 |
| 300 | f<=0.9 | 301434 | 34 | 0.00015 |
| 500 | f<=0.01 | 11615 | 34 | 0.0039 |
| 500 | f<=0.1 | 104524 | 34 | 0.00043 |
| 500 | f<=0.5 | 301389 | 34 | 0.00015 |
| 500 | f<=0.9 | 301434 | 34 | 0.00015 |
| 700 | f<=0.01 | 18209 | 610 | 0.036 |
| 700 | f<=0.1 | 142237 | 610 | 0.0046 |
| 700 | f<=0.5 | 301428 | 610 | 0.0022 |
| 700 | f<=0.9 | 301433 | 610 | 0.0022 |
| 1000 | f<=0.01 | 17715 | 610 | 0.037 |
| 1000 | f<=0.1 | 139843 | 610 | 0.0047 |
| 1000 | f<=0.5 | 301427 | 610 | 0.0022 |
| 1000 | f<=0.9 | 301433 | 610 | 0.0022 |

## ZTF dips

4927/13609 light curves read, 332 without data, 103 errors, 26 with repeated deep dips.

| Gaia id | G | sample | flags | known | status |
|---|---|---|---|---|---|
| 4102050563559953536 | 15.0 | 100pc | repeated_deep_dips;dips_in_two_filters |  | unvetted |
| 2486041832451829888 | 16.09 | 100pc | repeated_deep_dips;high_scatter |  | unvetted |
| 2466766946939761280 | 16.91 | ir_excess | repeated_deep_dips;dips_in_two_filters |  | unvetted |
| 2607058965581904512 | 16.64 | 100pc | repeated_deep_dips |  | unvetted |
| 5107322396824711680 | 17.39 | 100pc | repeated_deep_dips;dips_in_two_filters |  | unvetted |
| 3175416381613488768 | 17.58 | 100pc | repeated_deep_dips |  | unvetted |
| 6882642799298498304 | 18.8 | ir_excess | repeated_deep_dips | known_binary | explained |
| 2934162403544715648 | 17.07 | 100pc | repeated_deep_dips;dips_in_two_filters |  | unvetted |
| 2541707185587555584 | 18.36 | 100pc | repeated_deep_dips | known_ir_excess | explained |
| 5168944835239726080 | 15.76 | 100pc | repeated_deep_dips;dips_in_two_filters | known_ir_excess | explained |
| 3195473019892503552 | 17.428 | ir_excess | repeated_deep_dips;dips_in_two_filters |  | unvetted |
| 6407197852445440 | 16.94 | 100pc | repeated_deep_dips;dips_in_two_filters |  | unvetted |
| 3137060403815299584 | 19.086 | ir_excess | repeated_deep_dips;high_scatter | known_binary | explained |
| 4121925988524164864 | 18.01 | 100pc | repeated_deep_dips |  | unvetted |
| 4215194227034205824 | 16.02 | 100pc | repeated_deep_dips | known_ir_excess;known_binary | explained |
| 4264942214777843712 | 17.4 | 100pc | repeated_deep_dips |  | unvetted |
| 3788606324138190848 | 17.696 | ir_excess | repeated_deep_dips |  | unvetted |
| 19388307008211584 | 18.07 | 100pc | repeated_deep_dips |  | unvetted |
| 6799271058813651968 | 16.69 | 100pc | repeated_deep_dips |  | unvetted |
| 4184140410866696192 | 18.9 | 100pc | repeated_deep_dips |  | unvetted |
| 4182315736960202240 | 18.42 | 100pc | repeated_deep_dips;high_scatter |  | unvetted |
| 4237044301894347392 | 18.13 | 100pc | repeated_deep_dips |  | unvetted |
| 3242395606321291136 | 16.79 | 100pc | repeated_deep_dips | known_ir_excess | explained |
| 4098931347795185280 | 18.19 | 100pc | repeated_deep_dips |  | unvetted |
| 2673712971070672128 | 18.38 | 100pc | repeated_deep_dips | known_ir_excess | explained |
| 3133329172446540928 | 18.29 | 100pc | repeated_deep_dips;high_scatter |  | unvetted |

## Unexplained waste-heat-compatible excesses (unvetted)

| Gaia id | G | d (pc) | Teff | bands | T_ex | L_ex/L | flags |
|---|---|---|---|---|---|---|---|
| 254092090595748096 | 12.608 | 127.559 | 64925 | W4 | 150.0 | 0.0 | single_band_excess;galactic_plane |
| 1281989124439286912 | 15.498 | 28.573 | 7342 | W2,W3 | 436.0 | 0.016 |  |
| 6625468025993283200 | 16.339 | 109.425 | 16146 | W1,W2 | 688.0 | 0.007 |  |
| 692795546450243456 | 17.286 | 196.928 | 18908 | W1,W2 | 688.0 | 0.005 | moon_contamination_possible;photosphere_below_wise_limit;chance_alignment_possible |
| 1490684952605683456 | 17.388 | 293.204 | 14881 | W1,W2 | 622.0 | 0.01 | photosphere_below_wise_limit;chance_alignment_possible |
| 3875651975353757440 | 17.491 | 29.484 | 4558 | W1,W2,W3 | 436.0 | 0.112 | cool_wd_model_uncertain |
| 3467515118846864896 | 17.561 | 220.42 | 19155 | W1,W2 | 688.0 | 0.007 | photosphere_below_wise_limit |
| 3351822508211529216 | 17.611 | 91.438 | 7899 | W1,W3 | 203.0 | 0.747 | galactic_plane;photosphere_below_wise_limit |
| 4523749036947612928 | 17.795 | 248.546 | 19555 | W1,W2 | 654.0 | 0.008 | photosphere_below_wise_limit |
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
| 6515017921160316416 | 19.113 | 233.94 | 11236 | W1,W2 | 622.0 | 0.056 | photosphere_below_wise_limit |
| 2971117775323543552 | 19.115 | 241.057 | 9126 | W1,W2 | 654.0 | 0.077 | photosphere_below_wise_limit;chance_alignment_possible |
| 4940192570656521856 | 19.152 | 411.98 | 16959 | W1,W2 | 622.0 | 0.027 | photosphere_below_wise_limit |
| 1520396982307524224 | 19.208 | 305.951 | 10572 | W1,W2 | 591.0 | 0.122 | photosphere_below_wise_limit |
| 3996458685152308352 | 19.232 | 153.822 | 8752 | W1,W2 | 688.0 | 0.069 | photosphere_below_wise_limit |
| 2664672683388182912 | 19.259 | 213.424 | 9744 | W1,W2 | 688.0 | 0.065 | photosphere_below_wise_limit |
| 771252328224314368 | 19.275 | 136.864 | 8082 | W1,W2 | 688.0 | 0.079 | photosphere_below_wise_limit;chance_alignment_possible |
| 6803355499694830976 | 19.418 | 203.174 | 8205 | W1,W2 | 591.0 | 0.145 | photosphere_below_wise_limit;chance_alignment_possible |
| 1302890801827295360 | 19.504 | 571.167 | 14906 | W1,W2 | 654.0 | 0.048 | photosphere_below_wise_limit |
| 280135805908017920 | 19.532 | 72.914 | 5536 | W1,W2 | 688.0 | 0.119 | photosphere_below_wise_limit |
| 1859440674157056128 | 19.811 | 99.53 | 5183 | W3 | 214.0 | 0.936 | single_band_excess;galactic_plane;photosphere_below_wise_limit;chance_alignment_possible |
| 772814115772115712 | 20.084 | 289.059 | 7040 | W1,W2 | 622.0 | 0.15 | pwd_below_0.9;photosphere_below_wise_limit |
| 1910373248212796544 | 20.556 | 267.201 | 5669 | W1,W2 | 622.0 | 0.385 | parallax_snr_below_5;pwd_below_0.9;photosphere_below_wise_limit |
