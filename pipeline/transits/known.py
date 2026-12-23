"""Known eclipsing binaries, cached in results/transits/known_ebs.json so the summary can set them aside.

Sources, each optional (an archive that is down is skipped and recorded):
  * Villanova Kepler Eclipsing Binary Catalog (Kirk et al. 2016), via its CSV export
  * the same catalogue on VizieR (J/AJ/151/68), via TAPVizieR or the Harvard mirror
  * Kepler KOIs flagged as stellar eclipses (koi_fpflag_ss = 1) in the NASA Exoplanet Archive

  python -m pipeline.transits.known          # refresh the cache (needs network; run in GitHub Actions)

Known EBs stay in the unit files; the summary gives them a 0 score and the flag `known_eclipsing_binary`,
so they drop out of the ranking without being hidden.
"""
from __future__ import annotations

import datetime as dt
import json
import pathlib
import re

from pipeline.transits import fetch

ROOT = pathlib.Path(__file__).resolve().parents[2]
CACHE = ROOT / "results" / "transits" / "known_ebs.json"
VILLANOVA = ["https://keplerebs.villanova.edu/results/?q={%22sort%22:%22kic%22,%22incat1%22:true}&format=csv&perpage=all",
             "http://keplerebs.villanova.edu/results/?format=csv&perpage=all"]
TAPVIZIER = "https://tapvizier.cds.unistra.fr/TAPVizieR/tap/sync"


def _ids(text, minimum=50):
    ids = {int(x) for x in re.findall(r"(?m)^\s*\"?(\d{6,9})", text)}
    return ids if len(ids) >= minimum else set()


def villanova():
    err = None
    for url in VILLANOVA:
        try:
            ids = _ids(fetch.get(url, timeout=60, tries=1).text, 1000)
            if ids:
                return ids
        except Exception as e:
            err = e
    raise RuntimeError(err or "no KIC ids in the response")


def vizier():
    q = 'SELECT KIC FROM "J/AJ/151/68/table"'
    r = fetch.get(TAPVIZIER, params={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q}, timeout=60, tries=1)
    return _ids(r.text, 1000)


def vizier_mirror():
    """The same table from VizieR's mirror at Harvard, as tab-separated text."""
    r = fetch.get("https://vizier.cfa.harvard.edu/viz-bin/asu-tsv",
                  params={"-source": "J/AJ/151/68", "-out": "KIC", "-out.max": "unlimited"}, timeout=120, tries=2)
    return _ids(r.text, 1000)


def koi_stellar_eclipses():
    r = fetch.get(fetch.EXOARCHIVE_TAP, params={"query": "select kepid from cumulative where koi_fpflag_ss = 1",
                                                "format": "csv"}, timeout=300)
    return _ids(r.text)


def load() -> set[int]:
    if not CACHE.exists():
        return set()
    return set(json.loads(CACHE.read_text())["kic"])


def main():
    ids, sources = set(), {}
    for name, fn in [("villanova_keb", villanova), ("vizier_J/AJ/151/68", vizier),
                     ("vizier_mirror_J/AJ/151/68", vizier_mirror), ("koi_fpflag_ss", koi_stellar_eclipses)]:
        try:
            got = fn()
            sources[name] = len(got) or "unavailable: no usable answer"
            ids |= got
        except Exception as e:
            sources[name] = f"unavailable: {str(e)[:120]}"
        print(name, sources[name])
    if ids:
        ids |= load()            # a source that is down today keeps the stars it gave before
    if not ids:
        raise SystemExit("no eclipsing-binary source was reachable; cache left unchanged")
    CACHE.parent.mkdir(parents=True, exist_ok=True)
    CACHE.write_text(json.dumps({"sources": sources, "n": len(ids), "kic": sorted(ids),
                                 "updated_utc": dt.datetime.now(dt.timezone.utc).isoformat(timespec="seconds")}) + "\n")
    print(f"{len(ids)} known Kepler eclipsing binaries cached")


if __name__ == "__main__":
    main()
