# Track B: Clarke-belt shoulders (summary)

Nothing here is a detection. A flag means a shoulder-shaped signal worth checking; rings, moons,
spots, limb darkening and detrending can all make one. See docs/clarke.md.

Units done: 851 of 852. Status: insufficient_data 69, no_light_curve 3, ok 779
Flagged (s/sigma >= 5 with a sound planet fit): 3; fits on a parameter bound (not flagged): 1
Limits passing the injection test: 495 of 779

Tightest limits that pass the injection test (95 % upper limit on the belt's total cross-section, best radius):

| unit | planet | mission | transits | max s/sigma | limit (km^2) | injection recovered |
|---|---|---|---|---|---|---|
| B-0201 | Kepler-62 e | Kepler | 12 | 1.09 | 4.85e+07 | 1.04 |
| B-0042 | Kepler-37 e | Kepler | 25 | 0.17 | 5.29e+07 | 0.99 |
| B-0036 | Kepler-37 d | Kepler | 34 | 2.68 | 6.46e+07 | 0.94 |
| B-0100 | Kepler-538 b | Kepler | 16 | 0.61 | 6.84e+07 | 0.93 |
| B-0160 | Kepler-52 d | Kepler | 29 | 0.55 | 8.1e+07 | 0.75 |
| B-0268 | Kepler-1718 b | Kepler | 10 | -0.04 | 8.15e+07 | 1.04 |
| B-0236 | Kepler-61 b | Kepler | 23 | 0.08 | 8.22e+07 | 1.08 |
| B-0219 | Kepler-888 b | Kepler | 18 | 0.61 | 8.34e+07 | 1.01 |
| B-0018 | HD 95338 b | TESS | 3 | -0.38 | 8.63e+07 | 0.84 |
| B-0202 | Kepler-1185 b | Kepler | 9 | -0.0 | 8.97e+07 | 0.85 |
| B-0000 | LHS 1140 b | TESS | 3 | 1.36 | 9.29e+07 | 1.1 |
| B-0317 | Kepler-1020 b | Kepler | 15 | 0.29 | 9.74e+07 | 1.0 |
| B-0261 | Kepler-440 b | Kepler | 9 | -0.14 | 1.03e+08 | 1.08 |
| B-0521 | Kepler-1341 b | Kepler | 10 | 0.08 | 1.07e+08 | 1.09 |
| B-0111 | Kepler-231 c | Kepler | 67 | 0.71 | 1.08e+08 | 0.99 |
| B-0342 | Kepler-540 b | Kepler | 8 | 0.86 | 1.08e+08 | 0.95 |
| B-0091 | Kepler-1716 b | Kepler | 38 | 0.98 | 1.16e+08 | 0.93 |
| B-0275 | Kepler-152 c | Kepler | 16 | 0.67 | 1.2e+08 | 0.88 |
| B-0177 | Kepler-482 b | Kepler | 19 | 0.31 | 1.21e+08 | 1.01 |
| B-0218 | Kepler-22 b | Kepler | 4 | 1.43 | 1.21e+08 | 0.68 |
| B-0384 | Kepler-782 b | Kepler | 8 | -0.05 | 1.24e+08 | 1.05 |
| B-0769 | Kepler-452 b | Kepler | 4 | -0.02 | 1.24e+08 | 0.94 |
| B-0211 | Kepler-186 f | Kepler | 11 | -0.02 | 1.28e+08 | 1.02 |
| B-0142 | Kepler-533 b | Kepler | 47 | 1.25 | 1.29e+08 | 0.96 |
| B-0156 | Kepler-1709 b | Kepler | 20 | 0.2 | 1.3e+08 | 1.04 |
| B-0165 | Kepler-27 b | Kepler | 88 | -0.07 | 1.32e+08 | 1.29 |
| B-0001 | HD 136352 c | TESS | 5 | 0.18 | 1.35e+08 | 0.91 |
| B-0198 | Kepler-1996 b | Kepler | 39 | 0.24 | 1.35e+08 | 1.06 |
| B-0010 | TOI-6981 b | TESS | 3 | 0.68 | 1.36e+08 | 0.73 |
| B-0830 | Kepler-1533 b | Kepler | 5 | -0.17 | 1.36e+08 | 1.04 |

## Flagged for vetting

Verdicts and reasons are in results/vetting.json, checks in results/clarke/vet/.

- B-0085 TOI-2010 b: s/sigma = 8.6 at 28.2 planet radii; vetting: rejected
- B-0390 TOI-791 c: s/sigma = 5.3 at 19.1 planet radii; vetting: rejected
- B-0679 Kepler-511 b: s/sigma = 5.4 at 50.9 planet radii; vetting: rejected
