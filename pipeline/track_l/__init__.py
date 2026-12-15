"""Track L (star lifting): stars whose surface chemistry or evolutionary state does not match the stars
they were born with.

A civilisation that mines its star ("star lifting", Criswell 1985) removes surface material and lowers the
star's mass.  Two consequences can be tested in archival data:

* the star's surface composition ([Fe/H], A(Li)) drifts away from that of its birth siblings (wide-binary
  companion, open-cluster members), which natural processes otherwise keep within a few hundredths of a dex;
* the star becomes less massive but keeps its evolved core, so in a coeval pair it can be evolved
  (a subgiant) while its main-sequence companion is more massive than the turn-off ("inverted evolution").

Both have well-known natural causes (planet engulfment, atomic diffusion, blue stragglers from inner-binary
mergers, unresolved companions, wrong membership), so every flag is a candidate for vetting, never a detection.
"""
VERSION = 1
