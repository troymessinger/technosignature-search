# Track L: star lifting (chemistry and evolution that do not match a star's siblings)

Archival candidates only: nothing here is a detection (docs/cautions.md, docs/track_l.md).

Run 2026-12-15T12:30:04+00:00, commit 6f8bf9a34a.

| test | stars or pairs tested | flagged |
|---|---|---|
| binary_feh_galah | 59 | 0 |
| control_shifted_feh_galah | 6 | 0 |
| binary_li_galah | 38 | 2 |
| cluster_feh_galah | 497 | 0 |
| cluster_li_galah | 384 | 2 |
| binary_feh_apogee | 49 | 1 |
| control_shifted_feh_apogee | 0 | 0 |
| cluster_feh_apogee | 1304 | 12 |
| binary_feh_gspspec | 11 | 0 |
| control_shifted_feh_gspspec | None | None |
| cluster_feh_gspspec | 0 | 0 |
| inverted_evolution | 6071 | 81 |

Rows with a visible natural explanation are marked `explained` (rv_mismatch |rv_offset| > 5 km/s; ruwe > 1.4; gaia_binary non_single_star > 0; cool_star Teff < 4000 K; fast_rotator vsini > 20 km/s).

## binary_feh_apogee (1)

- 145203159127518336+145203811962545152: delta -0.507, z -7.74,  explained cool_star [unvetted]

## binary_li_galah (2)

- 6814862752168548864+6814862752168548736: delta 1.684, z 11.0,  candidate  [unvetted]
- 5381647558657550464+5381650410515830272: delta 1.336, z 8.57,  candidate  [unvetted]

## cluster_feh_apogee (12)

- 1995060520013181696: delta -1.694, z -50.04, NGC_7789 explained rv_mismatch [unvetted]
- 661190015991474688: delta -1.079, z -30.67, NGC_2632 explained rv_mismatch,fast_rotator [unvetted]
- 5332100369255172736: delta -1.16, z -28.62, BH_56 explained rv_mismatch,ruwe,fast_rotator [unvetted]
- 249358104626695424: delta -0.608, z -17.22, Melotte_20 explained rv_mismatch,fast_rotator [unvetted]
- 604918213470564992: delta -0.977, z -15.68, NGC_2682 explained rv_mismatch,fast_rotator [unvetted]
- 3217277404920232832: delta -0.751, z -14.16, UBC_17a explained rv_mismatch,cool_star,fast_rotator [unvetted]
- 65296357738731008: delta -0.462, z -10.77, Melotte_22 explained rv_mismatch,fast_rotator [unvetted]
- 604917491916095872: delta -0.332, z -10.73, NGC_2682 explained rv_mismatch [unvetted]
- 604911509025877248: delta -0.524, z -10.18, NGC_2682 explained fast_rotator [unvetted]
- 65212107660378880: delta -0.46, z -8.93, Melotte_22 explained rv_mismatch,fast_rotator [unvetted]

## cluster_li_galah (2)

- 661221764391246080: delta 1.063, z 5.88, NGC_2632 candidate  [unvetted]
- 4658388260218178048: delta -1.378, z -8.66, NGC_1901 explained rv_mismatch,gaia_binary [unvetted]

## inverted_evolution_gaia_phot (81)

- 5521648649117883136+5521648649117889664: delta 2.255, z None,  candidate  [unvetted]
- 4115167732928648960+4115167737246865664: delta 2.136, z None,  candidate  [unvetted]
- 4294210488408779648+4294210492744473344: delta 1.882, z None,  candidate  [unvetted]
- 4106878484777255680+4106878484777255040: delta 1.773, z None,  candidate  [unvetted]
- 4141181392063068544+4141181392063068288: delta 1.76, z None,  candidate  [unvetted]
- 5685273640216928000+5685273708937178880: delta 1.622, z None,  candidate  [unvetted]
- 6406144180992923520+6406144180994359424: delta 1.355, z None,  candidate  [unvetted]
- 2388125515929241856+2388125515929640064: delta 1.318, z None,  candidate  [unvetted]
- 3246975935540172928+3246975935538629504: delta 1.277, z None,  candidate  [unvetted]
- 6075548419252913152+6075548419252906368: delta 1.224, z None,  candidate  [unvetted]
