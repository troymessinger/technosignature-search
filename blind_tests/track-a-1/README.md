# Track A blind signal test 1 (2026-12-23)

**None of these entries is a candidate.** Method: [docs/blind-test.md](../../docs/blind-test.md). Numbers: `score.json`.

1,440 synthetic swarms were planted in random stars of 16 sky units. "Old" is vetting rules version 3, "new" is version 4.

| Share of starlight caught | planted | flagged by the search | pass vetting, old | pass vetting, new |
|---|---|---|---|---|
| 0.3-1 % | 318 | 62 | 31 | 31 |
| 1-3 % | 303 | 95 | 50 | 50 |
| 3-10 % | 331 | 193 | 111 | 114 |
| 10-30 % | 265 | 228 | 110 | 136 |
| 30-70 % | 223 | 206 | 42 | 117 |
| all | 1,440 | 784 | 344 (44 % of flagged) | 448 (57 % of flagged) |

* **Not flagged (656):** 523 fail the quality cuts, 461 of them because the star is too faint at 12 and 22 um, the other 62
  because of an extended source or an artefact flag at the host. 133 are fainter than 5 sigma. This is the survey's reach.
* **A rule that rejected the signal itself:** W1-W2 >= 0.8 was treated as AGN-like. It hit 186 fakes and was the only
  reason for 104, mostly the largest and hottest swarms. Version 4 turns it into a warning. "New" re-applies the rules to the
  same saved fakes, so it measures the change but is not a second blind test.
* **Rejections by chance (336):** the host has an unrelated star or galaxy nearby. The published limits already allow for
  this through the control stars. These rules were kept: they also remove most of the real contaminants.
* **Real candidates rejected only by the colour rule:** 9. Seven had no other verdict and were identified: all natural
  (results/vetting.json). The other two already had a verdict from an earlier review.
* **Review:** 18 of 20 fakes and 10 of 20 real candidates were kept. Seven fakes were recognisable by an identical S/N
  value (`blinding_note.json`), so the blind result is 11 of 13 fakes kept. The two lost ones had an unrelated
  Pan-STARRS source 6.1-6.2" away. The planting code now varies that value.
* **After vetting:** candidates that passed the bulk rules were left out of the weekly review queue, so 1,683 real ones were
  waiting with nobody assigned to look. `pipeline/vet.py` now keeps them in the queue. Ranked with the 4,842 real
  candidates, 23 of the 344 surviving fakes would be in the first 10 and the median would be 751st.

Limits: one reviewer, who also wrote the test; 16 of 768 units; images and variability were not faked.
