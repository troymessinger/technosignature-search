# Results summary

Sky units done: **4 / 768**. Stars analysed: **5,250**.

Candidates with a >= 5 sigma mid-infrared excess: 11 (11 not yet rejected; 1 of those fit the swarm template better than dust).

None of these is a detection. Most infrared excesses are background galaxies, dust or bad photometry; see docs/cautions.md.

## 95 % upper limit on the fraction of nearby stars hosting a swarm

Rows: radiator temperature. Columns: swarm covering fraction at least f. Valid only once every candidate is vetted.

| T_rad (K) | f>=0.0001 | f>=0.0003 | f>=0.001 | f>=0.003 | f>=0.01 | f>=0.03 | f>=0.1 | f>=0.3 |
|---|---|---|---|---|---|---|---|---|
| 300 | 0.13 | 0.014 | 0.0018 | 0.0009 | 0.0006 | 0.00057 | 0.00057 | 0.00057 |
| 320 | 0.13 | 0.014 | 0.0018 | 0.00091 | 0.0006 | 0.00057 | 0.00057 | 0.00057 |
| 340 | 0.13 | 0.015 | 0.0018 | 0.00091 | 0.0006 | 0.00057 | 0.00057 | 0.00057 |
| 360 | 0.13 | 0.015 | 0.0019 | 0.00092 | 0.0006 | 0.00057 | 0.00057 | 0.00057 |
| 380 | 0.13 | 0.016 | 0.0019 | 0.00092 | 0.00061 | 0.00057 | 0.00057 | 0.00057 |

## Candidates

| unit | Gaia DR3 source_id | dist (pc) | chi W3 | chi W4 | swarm f | prefers swarm | flags | vetting |
|---|---|---|---|---|---|---|---|---|
| A-0500 | 4509496449976842496 | 287 | 26.6 | 7.5 | 0.13 | no | - | unvetted |
| A-0500 | 4511526010999580800 | 46 | 10.0 | -0.9 | 0.0027 | no | - | unvetted |
| A-0101 | 915114598561845376 | 226 | 7.4 | 5.5 | 0.041 | no | - | unvetted |
| A-0500 | 4507969670696045568 | 172 | 7.1 | 2.4 | 0.062 | no | - | unvetted |
| A-0500 | 4505690902799634304 | 219 | 3.7 | 7.0 | 0.00015 | no | wise_variability_w3w4 | unvetted |
| A-0500 | 4505507559233325824 | 99 | 7.0 | nan | 0.07 | no | - | unvetted |
| A-0500 | 4512582195009849984 | 203 | 6.6 | nan | 0.024 | no | - | unvetted |
| A-0300 | 2703967206035208576 | 245 | 5.9 | nan | 0.02 | no | - | unvetted |
| A-0101 | 916773138837599232 | 251 | 5.3 | 4.2 | 0.23 | yes | - | needs_followup |
| A-0500 | 4503999166740715136 | 167 | 5.3 | 0.1 | 0.003 | no | wise_variability_w3w4 | unvetted |
| A-0100 | 908055699551626368 | 101 | 5.1 | 1.0 | 0.0078 | no | - | unvetted |

## Stars too faint for their colour

176 stars sit 0.75–3 mag below the main sequence at > 4 sigma (subdwarfs, unresolved white-dwarf pairs and bad parallaxes are the usual causes). See results/catalogue/underluminous.csv.

## Irregular dimming (Gaia DR4)

Sky units searched: 767 / 768. Nearby stars with dip-like light-curve statistics: 8164, of which 4577 are not already classified by Gaia (eclipsing binary, rotation, RR Lyrae, microlensing, AGN). See results/catalogue/dippers.csv.

