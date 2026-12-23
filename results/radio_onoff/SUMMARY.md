# Do one-scan radio signals favour the target stars?

Swap test of the Breakthrough Listen cadences (docs/track-r-onoff.md). **Nothing here is a detection.**

231 cadences. Primary test: p = 0.49046 toward the star (a hint needs p < 0.01), and p = 0.2696 with the four middle scans only (a hint needs p < 0.05). Hint: no.

| sample | cadences | ON events | OFF events | p toward star | p two-sided |
|---|---|---|---|---|---|
| PRIMARY: blank OFF positions | 168 | 506 | 1196 | 0.49046 | 0.97887 |
| OFF scans on other stars | 63 | 122 | 73 | 0.68092 | 0.6356 |
| all cadences | 231 | 628 | 1269 | 0.59822 | 0.80512 |
| blank OFF, recurring frequencies kept | 168 | 929 | 2429 | 0.20051 | 0.40287 |
| blank OFF, found by summed power | 168 | 46 | 875 | 0.79304 | 0.41415 |
| blank OFF, found by two brightest integrations | 168 | 460 | 321 | 0.27519 | 0.5494 |
| blank OFF, drifting (|drift| >= 0.02 Hz/s) | 168 | 488 | 924 | 0.42839 | 0.85578 |
| blank OFF, signal may repeat in its own role | 168 | 523 | 1260 | 0.45356 | 0.90402 |
