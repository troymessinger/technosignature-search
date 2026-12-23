# Track N: odd elements in HARPS spectra

96 units, 4591 stars scored (0 spectra failed). Tiers: {"none": 4580, "natural_or_unreliable": 11}.

Nothing here is a detection; see docs/track_n.md and docs/cautions.md.

## 5-sigma equivalent-width limits (stars with no blocking flag)

| element | stars | median mÅ | 10th pct | 90th pct |
|---|---|---|---|---|
| Tc | 3816 | 15.5 | 8.7 | 66.2 |
| Pm | 3409 | 12.4 | 7.3 | 50.1 |
| Th | 3409 | 14.0 | 6.3 | 63.7 |
| U | 3409 | 16.6 | 6.4 | 61.6 |

## Injection-recovery (fake lines added to each real spectrum, same test, stars with no blocking flag)

| element | stars | 10 mÅ | 20 mÅ | 40 mÅ |
|---|---|---|---|---|
| Tc | 3816 | 6% | 46% | 69% |
| Pm | 3409 | 0% | 5% | 40% |
| Th | 3409 | 12% | 52% | 73% |
| U | 3409 | 0% | 6% | 44% |

## Candidates not rejected

| id | target | passed | flags | vetting |
|---|---|---|---|---|

## Controls

- HD 101065 (Przybylski's star): RV 7.545 km/s (ccf), tier none, flags odd_everywhere;rv_unchecked;cp_star, element mean z: Tc 10.52, Pm 10.84, Th 10.05, U 5.4, Eu 22.93, Ba 5.26
