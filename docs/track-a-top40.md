# Track A: the 40 stars at the top of the list, one by one

The second screen (docs/method.md) left 40 stars with heat on the star and no simple explanation. Each was vetted on 2026-12-23,
plus one new candidate from sky unit A-0059. **None is a detection.** Nine are explained and rejected. The rest stay
`needs_followup`, with the likeliest natural cause written down. The verdicts are in `results/vetting.json`.

| Group | Stars |
|---|---|
| Warm dust or something like it: the best open cases | 4 |
| Hot dust close to the star | 9 |
| A galaxy behind the star, seen | 4 |
| A measurement problem | 4 |
| Faint heat at 12 um only: a hidden galaxy is the likeliest cause, but not shown | 20 |

What was used, all public data:

* **Pan-STARRS1 images** with the star subtracted (`python -m pipeline.track_a.hidden`). 120 ordinary stars got the same treatment: one or
  two had a real source within about 3 arcsec.
* **SPHEREx spectra**, 0.75 to 5 um (`python -m pipeline.spherex`), compared with another star of the list of similar colour. The dust temperatures are
  rough: one temperature was fitted to everything above that star.
* **WISE and NEOWISE brightness**, 2010 to 2024, medians per visit.
* **Gaia DR3, 2MASS, VSX, WDS, Legacy Survey and GALEX** through VizieR.
* **Chance galaxies**: the number per square arcsec with at least the same 12 um excess, counted 3 to 6 arcsec from the searched stars. It includes
  neighbours that the bulk rules catch, so it is on the high side.

![Four galaxies found behind stars](img/hidden_galaxies.png)

The four stars with a galaxy behind them, star removed: 1668485569183395456, 1913506272237054464, 3641903980906435456, 1406304341481033216 (top to bottom; g, r, i, z, y).

## Warm dust or something like it: the best open cases

Steady heat centred on the star, too bright for a chance galaxy to be the easy answer. Published discs of colliding rocky bodies look the same.

| Gaia DR3 | Status | Finding |
|---|---|---|
| 437461286893880064 | needs_followup | One of four best open cases. Steady warm excess centred on the star (within 0.8 arcsec), about 400 K and 1.7 % of the starlight; SPHEREx sees it from about 4 um on. The swarm model fits poorly (chi2 17.5 against 4.4 for dust). About 0.05 chance galaxies this bright and this close are expected among the 600,136 searched stars, so a hidden galaxy is unlikely. Published extreme debris discs have similar temperatures and shine at 2 to 5 % of the starlight (400 to 430 K, arXiv 2402.15438), so dust from collisions is favoured. A mid-infrared spectrum (JWST MIRI) would show silicate dust if it is one. Not a detection. |
| 878865864858858752 | needs_followup | One of four best open cases. Steady excess centred on the star (within 0.9 arcsec), 0.8 % of the starlight, about 430 K; W2 constant to 0.02 mag for 14 years and nothing extra below 5 um in SPHEREx. Swarm chi2 5.6, dust 2.0. Gaia sees a spotted, rotating Sun-like star, which suggests youth. About 0.1 chance galaxies this bright and this close are expected among the 600,136 searched stars, so a hidden galaxy is unlikely. Published extreme debris discs have similar temperatures and shine at 2 to 5 % of the starlight (400 to 430 K, arXiv 2402.15438), so dust from collisions is favoured. A mid-infrared spectrum (JWST MIRI) would show silicate dust if it is one. Not a detection. |
| 1281536228726977024 | needs_followup | One of four best open cases. Excess centred on the star (within 1.4 arcsec), 2 % of the starlight. SPHEREx adds that it already reaches 39 % on top of the star at 4.8 um, which needs about 550 K, hotter than the swarm searched for (380 K at most); W2 has faded by about 0.1 mag since 2010. A faint source 3 arcsec north-west does not match the position of the heat. About 0.5 chance galaxies this bright and this close are expected among the 600,136 searched stars, so a hidden galaxy is possible. Published extreme debris discs have similar temperatures and shine at 2 to 5 % of the starlight (400 to 430 K, arXiv 2402.15438), so dust from collisions is favoured. A mid-infrared spectrum (JWST MIRI) would show silicate dust if it is one. Not a detection. |
| 3379144070790097920 | needs_followup | One of four best open cases. Steady excess centred on the star (within 1.1 arcsec), 1 % of the starlight, about 400 K; nothing extra below 5 um in SPHEREx. The neighbour 4.5 arcsec south-east does not match the position of the heat. Swarm chi2 9.1, dust 4.1. About 0.6 chance galaxies this bright and this close are expected among the 600,136 searched stars, so a hidden galaxy is possible. Published extreme debris discs have similar temperatures and shine at 2 to 5 % of the starlight (400 to 430 K, arXiv 2402.15438), so dust from collisions is favoured. A mid-infrared spectrum (JWST MIRI) would show silicate dust if it is one. Not a detection. |

## Hot dust close to the star

SPHEREx shows material far hotter than the swarm searched for, and it changes over the years, except where the text says otherwise.

| Gaia DR3 | Status | Finding |
|---|---|---|
| 21174364863552000 | rejected | Known young star (DDE 159, type YSO in the VSX catalogue). SPHEREx shows hot dust from 2 um on (roughly 1000 K) and WISE brightness changes by 0.3 to 0.4 mag, as in a young star with a disc. |
| 5628404318169472 | needs_followup | Natural dust disc favoured. SPHEREx shows dust at about 1000 K, twice as bright as the star at 4.8 um, far hotter than the swarm searched for (380 K at most). It changes: W2 rose from 10.26 (2016) to 9.87 (2019) and faded to 10.2 by 2023. Published extreme debris discs, dust from collisions of rocky bodies, reach these temperatures and vary like this (arXiv 2402.15438). Not a detection. |
| 1768914166695591296 | needs_followup | Natural dust disc favoured. SPHEREx shows dust at about 1000 K (74 % on top of the star at 4.8 um), too hot for the swarm searched for, and W2 changes by 0.4 mag over ten years. Fits an extreme debris disc around a K dwarf. Not a detection. |
| 246657089893122176 | needs_followup | Natural dust disc favoured. Hot dust from 2 um on in SPHEREx (72 % on top of the star at 4.8 um), and W2 changes by 0.6 mag over ten years. Gaia sees it as a spotted, rotating star, a sign of youth. Too hot and too variable for the swarm searched for. Not a detection. |
| 342099677044782848 | needs_followup | Natural dust disc favoured. Hot dust in SPHEREx (about 1100 K, brighter than the star at 4.8 um) and 0.5 mag changes in W1 and W2. Fits a red dwarf with a remaining young disc. Too hot for the swarm searched for. Not a detection. |
| 1382999264817481088 | needs_followup | Natural dust disc favoured. Dust at about 700 K in SPHEREx (55 % on top of the star at 4.8 um) and 0.5 mag changes in W2. Fits a red dwarf with a disc. No galaxy in the star-subtracted Pan-STARRS images. Not a detection. |
| 2948174957682618624 | needs_followup | Natural dust disc favoured. Hot dust in SPHEREx (about 1100 K, 35 % on top of the star at 4.8 um) and 0.4 to 0.6 mag changes in W1 and W2. Fits a red dwarf with a disc. Not a detection. |
| 2947636987257718400 | needs_followup | Natural dust disc favoured. Strong hot dust in SPHEREx (about 900 K, four times the star at 4.8 um), 0.6 mag changes in W1, and Gaia sees dips of up to 4 mag in visible light (VSX: 14.4 to 18.5). This is how a young star with a disc seen nearly edge-on behaves. A visible-light spectrum would settle it. Not a detection. |
| 1440934486694285056 | needs_followup | Natural dust disc favoured. The excess is fading: W2 went from 13.05 (2010) to 13.8 (2024) and little is left of it. Fits a variable disc or a quasar behind the star that is fading. No galaxy in the star-subtracted Pan-STARRS images. Not a detection. |

## A galaxy behind the star, seen

Found by subtracting the star from the Pan-STARRS images. No catalogue check in the pipeline had found them.

| Gaia DR3 | Status | Finding |
|---|---|---|
| 1668485569183395456 | rejected | Background galaxy. With the star subtracted, the Pan-STARRS images show a galaxy (i about 19) about 1.9 arcsec south, also in the Legacy Survey catalogue as an extended source (photometric redshift 0.07). The WISE image puts the excess 1.5 arcsec south-east, 0.6 arcsec from it. Images: docs/track-a-top40.md. |
| 1913506272237054464 | rejected | Background galaxy. With the star subtracted, the Pan-STARRS images show a galaxy (i about 19) about 2 arcsec north-north-east, in all five bands. The WISE image puts the excess 1.2 arcsec from the star in the same direction. Images: docs/track-a-top40.md. |
| 3641903980906435456 | rejected | Background galaxy. With the star subtracted, the Pan-STARRS images show an edge-on galaxy (i about 19) about 1.3 arcsec south, in all five bands. The WISE image puts the excess 0.9 arcsec south-east (error 0.7), consistent with it. SPHEREx shows no hot dust up to 5 um. Images: docs/track-a-top40.md. |
| 1406304341481033216 | rejected | Background galaxy. With the star subtracted, the Pan-STARRS images show an edge-on galaxy (i about 20) running straight through the position of the star, in g, r, i and z. The WISE image puts the excess within 0.3 arcsec of its centre (error 1.1). SPHEREx shows no hot dust up to 5 um. Images: docs/track-a-top40.md. |

## A measurement problem

There is no real excess in W3, or it is not the star's.

| Gaia DR3 | Status | Finding |
|---|---|---|
| 3203790932732829056 | rejected | Bad input: 2MASS Ks = 13.18 has quality U (failed), 3.7 mag fainter than H. W1, W2 and W3 are all 9.2, the flat colours of a bare star, and SPHEREx shows no excess up to 5 um. |
| 294781094631368320 | rejected | Bad input: 2MASS Ks = 7.66 has quality E (failed) and is 0.6 mag fainter than H. W1 to W4 are all 6.9 to 7.0, the flat colours of a bare star. |
| 3487806777735118848 | rejected | Known close double star (WDS 11589-2555, I 510, 0.2 to 0.4 arcsec, V 7.1 and 7.3), saturated in WISE. Ks, W1, W3 and W4 are all 6.2 to 6.3, so there is no excess in its colours; the search had too few stars this hot to predict its infrared light. |
| 537106933343756672 | rejected | Only W4 is bright (W3 excess 1.9 sigma). HIP 2036, a hot star of V = 6.9, lies 27 arcsec away: its glare fills the Pan-STARRS images and AllWISE flags its halo in W1 and W2. The W4 light is its halo or dust around it. SPHEREx shows no excess up to 5 um. |

## Faint heat at 12 um only: a hidden galaxy is the likeliest cause, but not shown

Several chance galaxies this faint and this close are expected in a sample of 600,136 stars. That argues for the group, not for each star.

| Gaia DR3 | Status | Finding |
|---|---|---|
| 2874792520847581568 | needs_followup | Hidden galaxy favoured. The star-subtracted Pan-STARRS images show a faint source (i about 21) 1.9 arcsec north-north-east, and the WISE image puts the excess 0.9 arcsec to the east-north-east (error 0.6). SPHEREx rises to 28 % on top of the star at 4.8 um, which a dusty galaxy or warm dust could give. Among the 600,136 searched stars, about 58 chance galaxies this bright and this close are expected, so this one is not unusual. The star is steady in W1 and W2 for 14 years. A sharper mid-infrared image or spectrum would be needed to go further. Not a detection. |
| 2621356052717178368 | needs_followup | Hidden galaxy favoured. A second star 7 arcsec away is blended in WISE, and there is a trace of a faint source about 1.5 arcsec north-west in Pan-STARRS. Among the 600,136 searched stars, about 54 chance galaxies this bright and this close are expected, so this one is not unusual. The star is not measured by NEOWISE as a single source. A sharper mid-infrared image or spectrum would be needed to go further. Not a detection. |
| 2981818948336660224 | needs_followup | Hidden galaxy favoured. A second star 6 arcsec north-west (0.9 mag fainter in i) is blended in WISE and explains the double image and part of the light. Among the 600,136 searched stars, about 3 chance galaxies this bright and this close are expected, so this one is not unusual. The star is blended with that neighbour, so its W1 and W2 changes mean little. A sharper mid-infrared image or spectrum would be needed to go further. Not a detection. |
| 3598613016961680000 | needs_followup | Hidden galaxy favoured. The star-subtracted Pan-STARRS images show a faint source (i about 20) 2.4 arcsec west, a little further out than the WISE position allows (0.8 arcsec, error 0.8). Among the 600,136 searched stars, about 93 chance galaxies this bright and this close are expected, so this one is not unusual. The star is steady in W1 and W2 for 14 years. A sharper mid-infrared image or spectrum would be needed to go further. Not a detection. |
| 1700894327247427072 | needs_followup | Hidden galaxy favoured. Two catalogued galaxies lie 4.3 and 4.6 arcsec away (Legacy Survey, photometric redshifts 0.4). They are too far out to match the WISE position, but show that this is a crowded spot. Among the 600,136 searched stars, about 115 chance galaxies this bright and this close are expected, so this one is not unusual. The star is steady in W1 and W2 for 14 years. A sharper mid-infrared image or spectrum would be needed to go further. Not a detection. |
| 3404823645889152768 | needs_followup | Hidden galaxy favoured. SPHEREx shows 5 to 12 % extra light above 3 um. A faint source lies 5.9 arcsec north-west, too far to be the cause. Among the 600,136 searched stars, about 48 chance galaxies this bright and this close are expected, so this one is not unusual. The star is steady in W1 and W2 for 14 years. A sharper mid-infrared image or spectrum would be needed to go further. Not a detection. |
| 3050478501695524480 | needs_followup | Hidden galaxy favoured. SPHEREx shows no clear excess below 5 um. The star-subtracted Pan-STARRS images show no galaxy beyond 0.8 arcsec. Among the 600,136 searched stars, about 17 chance galaxies this bright and this close are expected, so this one is not unusual. The star is steady in W1 and W2 for 14 years. A sharper mid-infrared image or spectrum would be needed to go further. Not a detection. |
| 3116698822857668736 | needs_followup | Hidden galaxy favoured. SPHEREx shows no clear excess below 5 um. The star-subtracted Pan-STARRS images show no galaxy beyond 0.8 arcsec. Among the 600,136 searched stars, about 31 chance galaxies this bright and this close are expected, so this one is not unusual. The star is steady in W1 and W2 for 14 years. A sharper mid-infrared image or spectrum would be needed to go further. Not a detection. |
| 2146092735729226112 | needs_followup | Hidden galaxy favoured. SPHEREx shows no clear excess below 5 um. The star-subtracted Pan-STARRS images show no galaxy beyond 0.8 arcsec. Among the 600,136 searched stars, about 151 chance galaxies this bright and this close are expected, so this one is not unusual. The star is steady in W1 and W2 for 14 years. A sharper mid-infrared image or spectrum would be needed to go further. Not a detection. |
| 1813504379724635264 | needs_followup | Hidden galaxy favoured. SPHEREx shows no clear excess below 5 um. The star-subtracted Pan-STARRS images show no galaxy beyond 0.8 arcsec. Among the 600,136 searched stars, about 164 chance galaxies this bright and this close are expected, so this one is not unusual. The star is too faint for a useful variability check. A sharper mid-infrared image or spectrum would be needed to go further. Not a detection. |
| 3481612782060139136 | needs_followup | Hidden galaxy favoured. SPHEREx shows no excess below 5 um. The star is south of the Pan-STARRS area, so there is no sharp image. Among the 600,136 searched stars, about 92 chance galaxies this bright and this close are expected, so this one is not unusual. The star is steady in W1 and W2 for 14 years. A sharper mid-infrared image or spectrum would be needed to go further. Not a detection. |
| 2509789638638978176 | needs_followup | Hidden galaxy favoured. SPHEREx shows no clear excess below 5 um. The star is too bright in Pan-STARRS to see a galaxy within about 2 arcsec. Among the 600,136 searched stars, about 3 chance galaxies this bright and this close are expected, so this one is not unusual. The star is steady in W1 and W2 for 14 years. A sharper mid-infrared image or spectrum would be needed to go further. Not a detection. |
| 1758112534400771200 | needs_followup | Hidden galaxy favoured. SPHEREx shows no clear excess below 5 um. The star is too bright in Pan-STARRS to see a galaxy within about 2 arcsec. Among the 600,136 searched stars, about 11 chance galaxies this bright and this close are expected, so this one is not unusual. The star is steady in W1 and W2 for 14 years. A sharper mid-infrared image or spectrum would be needed to go further. Not a detection. |
| 3024525801025197312 | needs_followup | Hidden galaxy favoured. SPHEREx shows no clear excess below 5 um. The star is too bright in Pan-STARRS to see a galaxy within about 2 arcsec. Among the 600,136 searched stars, about 14 chance galaxies this bright and this close are expected, so this one is not unusual. The star is steady in W1 and W2 for 14 years. A sharper mid-infrared image or spectrum would be needed to go further. Not a detection. |
| 3189886886644538112 | needs_followup | Hidden galaxy favoured. SPHEREx shows no clear excess below 5 um. The star is too bright in Pan-STARRS to see a galaxy within about 2 arcsec. Among the 600,136 searched stars, about 75 chance galaxies this bright and this close are expected, so this one is not unusual. The star is steady in W1 and W2 for 14 years. A sharper mid-infrared image or spectrum would be needed to go further. Not a detection. |
| 3607670175275264128 | needs_followup | Hidden galaxy favoured. SPHEREx shows no clear excess below 5 um. The star is too bright in Pan-STARRS to see a galaxy within about 2 arcsec. Among the 600,136 searched stars, about 131 chance galaxies this bright and this close are expected, so this one is not unusual. The star is steady in W1 and W2 for 14 years. A sharper mid-infrared image or spectrum would be needed to go further. Not a detection. |
| 2845702844791355648 | needs_followup | Hidden galaxy favoured. SPHEREx shows at most a slight excess (8 % at 4.8 um). The star is too bright in Pan-STARRS to see a galaxy within about 1.5 arcsec. Among the 600,136 searched stars, about 36 chance galaxies this bright and this close are expected, so this one is not unusual. The star is steady in W1 and W2 for 14 years. A sharper mid-infrared image or spectrum would be needed to go further. Not a detection. |
| 2419882126159396352 | needs_followup | Hidden galaxy favoured. SPHEREx shows a slight excess (10 % at 4.8 um). The star is too bright in Pan-STARRS to see a galaxy within about 1.5 arcsec. Among the 600,136 searched stars, about 76 chance galaxies this bright and this close are expected, so this one is not unusual. The star is steady in W1 and W2 for 14 years. A sharper mid-infrared image or spectrum would be needed to go further. Not a detection. |
| 3507313007364356608 | needs_followup | Hidden galaxy favoured. The excess is cold (290 K; swarm chi2 0.5, dust 0.9) and SPHEREx shows nothing extra below 5 um. The star is too bright in Pan-STARRS to see a galaxy within about 2 arcsec. Debris disc also possible. Best fit of the swarm model among the bright stars, but a galaxy is just as likely. Among the 600,136 searched stars, about 3 chance galaxies this bright and this close are expected, so this one is not unusual. The star is steady in W1 and W2 for 14 years. A sharper mid-infrared image or spectrum would be needed to go further. Not a detection. |
| 1227155036451758208 | needs_followup | Hidden galaxy favoured. The excess is about 430 K (swarm chi2 4.2, dust 5.0); SPHEREx shows no clear step up towards 5 um. The star is too bright in Pan-STARRS to see a galaxy within about 2 arcsec. Debris disc also possible. Among the 600,136 searched stars, about 8 chance galaxies this bright and this close are expected, so this one is not unusual. The star is steady in W1 and W2 for 14 years. A sharper mid-infrared image or spectrum would be needed to go further. Not a detection. |

## What this changed in the pipeline

* 2MASS Ks sets the star's expected infrared light, and its quality flag was never checked. 42 candidates had a failed Ks and the colours of a bare star. `screen.py`
  now rejects them (`bad_ks`). The search itself still accepts such Ks values: that needs a fix in `analysis.py` and a re-run.
* The star-subtracted images find galaxies that no catalogue lists. They have not been made for the 170 stars of tier 2.
