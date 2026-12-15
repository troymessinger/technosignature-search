"""Download the Gentile Fusillo et al. 2021 white dwarf catalogue once from the CDS archive (fixed-width
maincat.dat.gz, ~1.3 M rows) and keep P_WD >= 0.75 with the columns Track W uses.  Used when VizieR's query
service is down; byte ranges are from the catalogue ReadMe.

  python -m pipeline.track_w.catalogue out.csv.gz
"""
from __future__ import annotations

import gzip
import sys

import pandas as pd
import requests

from pipeline.track_w.fetch import P_WD_MIN, UA

URLS = ["https://cdsarc.cds.unistra.fr/viz-bin/nph-Cat/txt.gz?J/MNRAS/508/3877/maincat.dat",
        "https://cdsarc.cds.unistra.fr/ftp/J/MNRAS/508/3877/maincat.dat.gz",
        "https://cdsarc.cds.unistra.fr/ftp/J/MN/508/3877/maincat.dat.gz",
        "https://cdsarc.u-strasbg.fr/ftp/J/MNRAS/508/3877/maincat.dat.gz"]
SPECS = {  # label: (first byte, last byte), 1-based inclusive
    "WDJname": (1, 23), "GaiaEDR3": (25, 43), "RAdeg": (95, 109), "DEdeg": (120, 134), "Plx": (145, 154),
    "e_Plx": (156, 161), "Pwd": (184, 191), "pmRA": (252, 260), "pmDE": (268, 276), "Gmag": (698, 704),
    "e_Gmag": (706, 711), "BPmag": (783, 789), "e_BPmag": (791, 798), "RPmag": (838, 844), "e_RPmag": (846, 853),
    "GLON": (938, 951), "GLAT": (953, 966), "TeffH": (1028, 1036), "loggH": (1047, 1054), "MassH": (1065, 1072),
    "chisqH": (1083, 1093), "TeffHe": (1095, 1103), "chisqHe": (1150, 1160),
}


def parse(stream) -> pd.DataFrame:
    names = list(SPECS)
    colspecs = [(a - 1, b) for a, b in SPECS.values()]
    out = []
    for ch in pd.read_fwf(stream, colspecs=colspecs, names=names, dtype={"WDJname": str, "GaiaEDR3": "Int64"},
                          na_values=["-"], chunksize=200000):
        out.append(ch[ch.Pwd >= P_WD_MIN])
    return pd.concat(out, ignore_index=True)


def main(argv=None):
    out = (argv or sys.argv[1:])[0]
    last = None
    for u in URLS:
        try:
            with requests.get(u, stream=True, timeout=600, headers=UA) as r:
                r.raise_for_status()
                r.raw.decode_content = False
                df = parse(gzip.GzipFile(fileobj=r.raw))
            if len(df) < 300000:
                raise RuntimeError(f"only {len(df)} rows")
            df.to_csv(out, index=False, compression="gzip")
            print(f"{u}: {len(df)} white dwarfs with Pwd >= {P_WD_MIN}")
            return
        except Exception as e:
            last = f"{u}: {e}"
            print(last)
    raise SystemExit(last)


if __name__ == "__main__":
    main()
