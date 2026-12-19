"""Line list for Track N (air wavelengths, Angstrom).

Target elements have no long-lived isotopes (Tc: longest half-life 4.2 Myr; Pm: 17.7 yr) or are actinides
(Th, U) that a dumped-waste hypothesis would enrich.  Natural sources exist and are tested separately:
Tc is made by the s-process in thermally pulsing AGB stars (Merrill 1952), Th and U appear in
r-process-enhanced metal-poor stars, and chemically peculiar Ap stars show huge rare-earth lines that can
be mistaken for any of these.  Tracer elements (Eu for the r-process, Ba for the s-process) and an Fe
index are measured so those cases can be set aside.

Sources: Tc I resonance lines as used for S stars (e.g. Little, Little-Marenin & Bauer 1987, AJ 94, 981;
Uttenthaler et al. 2007, A&A 463, 251); Pm lines discussed for Przybylski's star (Cowley et al. 2004,
A&A 419, 1087; Fivet et al. 2007, MNRAS 380, 771; arXiv:2304.13623 (2023), which finds every tested
Pm line blended); Th II and U II lines as used for r-process stars (e.g. Cayrel et al. 2001,
Nature 409, 691; Frebel et al. 2007, ApJ 660, L117).  Every listed line is blended in some stars; the
search does not need clean lines because it compares each star with its spectral twins.
"""

TARGET = {
    "Tc": [4031.63, 4238.19, 4262.27, 4297.06],
    "Pm": [5546.08, 5576.02],
    "Th": [4019.13, 4086.52, 4094.75],
    "U": [3859.57, 4050.04, 4090.13],
}

TRACER = {
    "Eu": [4129.70, 4205.04, 6645.10],   # r-process: natural Th/U comes with Eu
    "Ba": [5853.67, 6141.71, 6496.90],   # s-process: natural Tc (AGB) comes with Ba, Zr, ...
}

# Moderately strong, well-studied Fe I lines: metal index (peer matching) and radial velocity.
FE_I = [4383.55, 4404.75, 4415.12, 5225.53, 5247.05, 5250.21, 5269.54, 5328.04, 5434.52, 5446.92,
        5615.64, 5956.69, 6082.71, 6151.62, 6173.33, 6252.56, 6297.79, 6430.85]

# Strong lines present in almost every FGK/A star, including chemically peculiar ones (H, Ca II, Na D,
# Mg b, Ca I): a wide-window first pass of the velocity fit, so an odd metal-line pattern cannot pull it
# onto a wrong peak (v1 put Przybylski's star at -249 km/s from Fe I alone).
STRONG = [3933.66, 3968.47, 4101.74, 4226.73, 4340.47, 4861.33, 5167.32, 5172.68, 5183.60, 5889.95,
          5895.92, 6562.80]

# Elements whose excess makes a candidate (need >= MIN_LINES lines each above Z_LINE).
CANDIDATE_ELEMENTS = ("Tc", "Pm", "Th", "U")


def all_lines() -> list[tuple[str, float]]:
    out = [(el, w) for el, ws in TARGET.items() for w in ws]
    out += [(el, w) for el, ws in TRACER.items() for w in ws]
    return out


def key(el: str, w: float) -> str:
    return f"{el}{w:.2f}"
