# Do one-scan radio signals favour the target stars?

Swap test of the Breakthrough Listen cadences (docs/track-r-onoff.md). **Nothing here is a detection.**

222 cadences. Primary test: p = 0.46806 toward the star (a hint needs p < 0.01), and p = 0.2185 with the four middle scans only (a hint needs p < 0.05). Hint: no.

| sample | cadences | ON events | OFF events | p toward star | p two-sided |
|---|---|---|---|---|---|
| PRIMARY: blank OFF positions | 159 | 498 | 1200 | 0.46806 | 0.93377 |
| OFF scans on other stars | 63 | 124 | 73 | 0.62162 | 0.75656 |
| all cadences | 222 | 622 | 1273 | 0.54357 | 0.9106 |
| blank OFF, recurring frequencies kept | 159 | 869 | 2405 | 0.30573 | 0.61178 |
| blank OFF, found by summed power | 159 | 46 | 882 | 0.77749 | 0.4446 |
| blank OFF, found by two brightest integrations | 159 | 452 | 318 | 0.30042 | 0.60192 |
| blank OFF, drifting (|drift| >= 0.02 Hz/s) | 159 | 480 | 927 | 0.37805 | 0.75615 |
| blank OFF, signal may repeat in its own role | 159 | 514 | 1261 | 0.42332 | 0.84334 |
