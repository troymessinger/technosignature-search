# Track W: white dwarfs

Units 112/112, 41253 deg². **Nothing here is a detection.** See docs/track_w.md.

| stage | white dwarfs |
|---|---|
| Gentile Fusillo+2021, P_WD ≥ 0.75 | 359051 |
| matched to AllWISE (≤ 2″) | 17196 |
| infrared excess | 3432 |
| rejected (blend or WISE artefact) | 1277 |
| not rejected | 2155 |
| already published / known binary | 0 |

## Unexplained excess sources by spectrum class

| class | n |
|---|---|
| waste_heat_compatible | 61 |
| warm_dust_like | 980 |
| companion_like | 1114 |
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
| 300 | f<=0.01 | 5068 | 61 | 0.015 |
| 300 | f<=0.1 | 51174 | 61 | 0.0015 |
| 300 | f<=0.5 | 239575 | 61 | 0.00032 |
| 300 | f<=0.9 | 301434 | 61 | 0.00025 |
| 500 | f<=0.01 | 11615 | 61 | 0.0065 |
| 500 | f<=0.1 | 104524 | 61 | 0.00072 |
| 500 | f<=0.5 | 301389 | 61 | 0.00025 |
| 500 | f<=0.9 | 301434 | 61 | 0.00025 |
| 700 | f<=0.01 | 18209 | 980 | 0.057 |
| 700 | f<=0.1 | 142237 | 980 | 0.0073 |
| 700 | f<=0.5 | 301428 | 980 | 0.0034 |
| 700 | f<=0.9 | 301433 | 980 | 0.0034 |
| 1000 | f<=0.01 | 17715 | 980 | 0.058 |
| 1000 | f<=0.1 | 139843 | 980 | 0.0074 |
| 1000 | f<=0.5 | 301427 | 980 | 0.0034 |
| 1000 | f<=0.9 | 301433 | 980 | 0.0034 |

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
| 6882642799298498304 | 18.8 | ir_excess | repeated_deep_dips |  | unvetted |
| 2934162403544715648 | 17.07 | 100pc | repeated_deep_dips;dips_in_two_filters |  | unvetted |
| 2541707185587555584 | 18.36 | 100pc | repeated_deep_dips |  | unvetted |
| 5168944835239726080 | 15.76 | 100pc | repeated_deep_dips;dips_in_two_filters |  | unvetted |
| 3195473019892503552 | 17.428 | ir_excess | repeated_deep_dips;dips_in_two_filters |  | unvetted |
| 6407197852445440 | 16.94 | 100pc | repeated_deep_dips;dips_in_two_filters |  | unvetted |
| 3137060403815299584 | 19.086 | ir_excess | repeated_deep_dips;high_scatter |  | unvetted |
| 4121925988524164864 | 18.01 | 100pc | repeated_deep_dips |  | unvetted |
| 4215194227034205824 | 16.02 | 100pc | repeated_deep_dips |  | unvetted |
| 4264942214777843712 | 17.4 | 100pc | repeated_deep_dips |  | unvetted |
| 3788606324138190848 | 17.696 | ir_excess | repeated_deep_dips |  | unvetted |
| 19388307008211584 | 18.07 | 100pc | repeated_deep_dips |  | unvetted |
| 6799271058813651968 | 16.69 | 100pc | repeated_deep_dips |  | unvetted |
| 4184140410866696192 | 18.9 | 100pc | repeated_deep_dips |  | unvetted |
| 4182315736960202240 | 18.42 | 100pc | repeated_deep_dips;high_scatter |  | unvetted |
| 4237044301894347392 | 18.13 | 100pc | repeated_deep_dips |  | unvetted |
| 3242395606321291136 | 16.79 | 100pc | repeated_deep_dips |  | unvetted |
| 4098931347795185280 | 18.19 | 100pc | repeated_deep_dips |  | unvetted |
| 2673712971070672128 | 18.38 | 100pc | repeated_deep_dips |  | unvetted |
| 3133329172446540928 | 18.29 | 100pc | repeated_deep_dips;high_scatter |  | unvetted |

## Unexplained waste-heat-compatible excesses (unvetted)

| Gaia id | G | d (pc) | Teff | bands | T_ex | L_ex/L | flags |
|---|---|---|---|---|---|---|---|
| 254092090595748096 | 12.608 | 127.559 | 64925 | W4 | 150.0 | 0.0 | single_band_excess;galactic_plane |
| 1923682286712356992 | 13.888 | 35.688 | 16664 | W1,W2,W3 | 688.0 | 0.004 |  |
| 6462911897617050240 | 14.273 | 25.058 | 9528 | W2,W3 | 688.0 | 0.009 |  |
| 2239709863001566848 | 14.778 | 105.938 | 33917 | W4 | 150.0 | 0.001 | single_band_excess |
| 1281989124439286912 | 15.498 | 28.573 | 7342 | W2,W3 | 436.0 | 0.016 |  |
| 3455921181049073280 | 15.552 | 22.234 | 6385 | W3 | 305.0 | 0.031 | single_band_excess;galactic_plane |
| 1429618420396285952 | 15.941 | 65.942 | 11981 | W1,W2,W3 | 458.0 | 0.008 |  |
| 3571559292842744960 | 16.031 | 71.26 | 11779 | W1,W2 | 622.0 | 0.038 |  |
| 1145515812758308096 | 16.256 | 150.053 | 23852 | W1,W2,W3 | 356.0 | 0.01 | photosphere_below_wise_limit |
| 6625468025993283200 | 16.339 | 109.425 | 16146 | W1,W2 | 688.0 | 0.007 |  |
| 3338631946385925248 | 16.433 | 73.459 | 8780 | W3 | 276.0 | 0.043 | single_band_excess |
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
| 648437669676020352 | 18.981 | 377.003 | 10177 | W1,W2 | 688.0 | 0.328 | photosphere_below_wise_limit |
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
| 2318275049750676736 | 19.412 | 519.076 | 18208 | W1,W2 | 622.0 | 0.03 | parallax_snr_below_5;photosphere_below_wise_limit |
| 6803355499694830976 | 19.418 | 203.174 | 8205 | W1,W2 | 591.0 | 0.145 | photosphere_below_wise_limit;chance_alignment_possible |
| 3144754786184932864 | 19.45 | 299.985 | 11222 | W1,W2 | 622.0 | 0.09 | photosphere_below_wise_limit |
| 1302890801827295360 | 19.504 | 571.167 | 14906 | W1,W2 | 654.0 | 0.048 | photosphere_below_wise_limit |
| 280135805908017920 | 19.532 | 72.914 | 5536 | W1,W2 | 688.0 | 0.119 | photosphere_below_wise_limit |
| 6131648350046165376 | 19.572 | 444.741 | 9586 | W1,W2 | 622.0 | 0.759 | pwd_below_0.9;photosphere_below_wise_limit |
| 1078563388646763264 | 19.667 | 163.455 | 8884 | W1,W2 | 622.0 | 0.084 | photosphere_below_wise_limit |
| 1625051041659756672 | 19.759 | 276.014 | 9176 | W1,W2 | 622.0 | 0.06 | photosphere_below_wise_limit |
| 770304171246738432 | 19.76 | 105.68 | 4662 | W1,W2,W3 | 356.0 | 0.473 | cool_wd_model_uncertain;photosphere_below_wise_limit;chance_alignment_possible |
| 1859440674157056128 | 19.811 | 99.53 | 5183 | W3 | 214.0 | 0.936 | single_band_excess;galactic_plane;photosphere_below_wise_limit;chance_alignment_possible |
| 6269449489519005184 | 19.816 | 223.125 | 7141 | W1,W2 | 591.0 | 0.187 | photosphere_below_wise_limit;chance_alignment_possible |
| 3953539321776133632 | 19.857 | 99.175 | 4485 | W1,W2,W3 | 374.0 | 1.047 | cool_wd_model_uncertain;photosphere_below_wise_limit |
| 772814115772115712 | 20.084 | 289.059 | 7040 | W1,W2 | 622.0 | 0.15 | pwd_below_0.9;photosphere_below_wise_limit |
| 6530199913291698560 | 20.09 | 146.774 | 5178 | W1,W2 | 591.0 | 0.277 | photosphere_below_wise_limit;chance_alignment_possible |
| 4856194074182554240 | 20.095 | 252.468 | 6347 | W1,W2 | 654.0 | 0.125 | photosphere_below_wise_limit |
| 6325778535361768320 | 20.119 | 116.7 | 5155 | W1,W2 | 591.0 | 0.264 | photosphere_below_wise_limit;chance_alignment_possible |
| 710407141449584512 | 20.142 | 244.182 | 11799 | W1,W2,W3 | 562.0 | 0.669 | photosphere_below_wise_limit |
| 537986542641963648 | 20.21 | 92.5 | 4289 | W1,W2 | 688.0 | 0.45 | cool_wd_model_uncertain;photosphere_below_wise_limit |
| 4839381854199347328 | 20.251 | 353.895 | 7903 | W1,W2 | 688.0 | 0.599 | photosphere_below_wise_limit |
| 4638792416026567552 | 20.341 | 220.911 | 7448 | W1,W2 | 688.0 | 0.11 | photosphere_below_wise_limit;chance_alignment_possible |
| 1118298712378330752 | 20.357 | 450.187 | 9768 | W1,W2 | 688.0 | 0.209 | parallax_snr_below_5;photosphere_below_wise_limit;chance_alignment_possible |
| 1471823273011448064 | 20.404 | 240.801 | 7559 | W1,W2 | 654.0 | 0.338 | photosphere_below_wise_limit;chance_alignment_possible |
| 4942988010251289984 | 20.539 | 375.799 | 10912 | W1,W2 | 688.0 | 0.336 | parallax_snr_below_5;photosphere_below_wise_limit |
