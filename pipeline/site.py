"""Build the public results site (GitHub Pages) for people and AI agents: python -m pipeline.site

Writes _site/ with:
  index.html          plain-language summary, tables, links; schema.org Dataset metadata (JSON-LD)
  llms.txt            what the site contains, for AI agents (llmstxt.org convention)
  CONTINUE.md         self-contained guide to reproduce and extend the work without the repository
  data/summary.json   aggregate numbers and limits
  data/units.json     which of the 768 sky units are done
  data/ir_excess.csv, data/underluminous.csv   catalogues (CC BY 4.0)
  data/vetting.json   candidate verdicts with reasons
"""
from __future__ import annotations

import datetime as dt
import html
import json
import pathlib
import shutil

from pipeline import __version__
from pipeline.track_a import query

ROOT = pathlib.Path(__file__).resolve().parents[1]
SITE = ROOT / "_site"
REPO = "https://github.com/troymessinger/technosignature-search"
PAGES = "https://troymessinger.github.io/technosignature-search"


def main():
    if SITE.exists():
        shutil.rmtree(SITE)
    (SITE / "data").mkdir(parents=True)
    res = ROOT / "results"
    summary = json.loads((res / "summary.json").read_text())
    for name in ("ir_excess.csv", "underluminous.csv", "dippers.csv"):
        shutil.copy(res / "catalogue" / name, SITE / "data" / name)
    shutil.copy(res / "summary.json", SITE / "data" / "summary.json")
    shutil.copy(res / "vetting.json", SITE / "data" / "vetting.json")
    units = {}
    for p in sorted((res / "units").glob("A-*.json")):
        r = json.loads(p.read_text())
        units[r["unit_id"]] = {"status": r["status"], "stars": (r.get("limits") or {}).get("n_stars"),
                               "candidates": len(r.get("candidates", [])),
                               "underluminous": (r.get("optical_deficit") or {}).get("n_underluminous"),
                               "run_utc": r["provenance"]["run_utc"], "contributor": r["provenance"]["contributor"],
                               "result_url": f"{REPO}/blob/main/results/units/{r['unit_id']}.json"}
    (SITE / "data" / "units.json").write_text(json.dumps(units, indent=1) + "\n")
    today = dt.date.today().isoformat()
    md_summary = (res / "SUMMARY.md").read_text()

    (SITE / "CONTINUE.md").write_text(CONTINUE.format(
        today=today, version=__version__, units_done=summary["units_done"], stars=summary["stars_analysed"],
        cands=summary["candidates_total"], unrej=summary["candidates_unrejected"],
        adql=query.ADQL.strip(), repo=REPO, pages=PAGES, summary_md=md_summary))
    (SITE / "llms.txt").write_text(LLMS.format(pages=PAGES, repo=REPO, today=today,
                                               units_done=summary["units_done"], stars=summary["stars_analysed"],
                                               cands=summary["candidates_total"]))
    jsonld = {
        "@context": "https://schema.org", "@type": "Dataset",
        "name": "technosignature-search: compute-swarm waste-heat search of nearby stars",
        "description": "Open archival search of Gaia, AllWISE and 2MASS for mid-infrared excess and optical deficit "
                       "consistent with star-scale orbital computing; candidate catalogues and upper limits.",
        "url": PAGES, "sameAs": REPO, "license": "https://creativecommons.org/licenses/by/4.0/",
        "dateModified": today, "version": __version__, "isAccessibleForFree": True,
        "creator": [{"@type": "Person", "name": "Troy Messinger"}, {"@type": "Organization", "name": "technosignature-search contributors"}],
        "distribution": [{"@type": "DataDownload", "encodingFormat": f, "contentUrl": f"{PAGES}/data/{n}"}
                         for n, f in (("summary.json", "application/json"), ("ir_excess.csv", "text/csv"),
                                      ("underluminous.csv", "text/csv"), ("units.json", "application/json"))],
    }
    body = _md_to_html(md_summary)
    (SITE / "index.html").write_text(INDEX.format(
        jsonld=json.dumps(jsonld, indent=1), today=today, body=body, repo=REPO,
        pct=100 * summary["units_done"] / 768, units_done=summary["units_done"]))
    print(f"site written to {SITE}")


def _md_to_html(md: str) -> str:
    """Tiny Markdown subset (headings, paragraphs, pipe tables, bold) so the site needs no dependencies."""
    out, table = [], []

    def inline(t):
        t = html.escape(t)
        while "**" in t:
            t = t.replace("**", "<strong>", 1).replace("**", "</strong>", 1)
        return t

    def flush():
        if table:
            rows = [r for r in table if not set(r.replace("|", "").strip()) <= set("-: ")]
            cells = [[c.strip() for c in r.strip().strip("|").split("|")] for r in rows]
            h = "".join(f"<th>{inline(c)}</th>" for c in cells[0])
            b = "".join("<tr>" + "".join(f"<td>{inline(c)}</td>" for c in r) + "</tr>" for r in cells[1:])
            out.append(f"<div class=t><table><thead><tr>{h}</tr></thead><tbody>{b}</tbody></table></div>")
            table.clear()

    for line in md.splitlines():
        if line.startswith("|"):
            table.append(line)
            continue
        flush()
        if line.startswith("# "):
            continue
        if line.startswith("## "):
            out.append(f"<h2>{inline(line[3:])}</h2>")
        elif line.strip():
            out.append(f"<p>{inline(line)}</p>")
    flush()
    return "\n".join(out)


INDEX = """<!DOCTYPE html>
<html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1">
<title>technosignature-search: results</title>
<meta name="description" content="Open, crowd-run search of public sky surveys for waste heat from star-scale orbital computing.">
<link rel="alternate" type="text/plain" href="llms.txt" title="llms.txt">
<script type="application/ld+json">
{jsonld}
</script>
<style>
body{{font:16px/1.55 system-ui,-apple-system,Segoe UI,Roboto,sans-serif;max-width:60rem;margin:2rem auto;padding:0 1rem;color:#1b1f24}}
h1{{font-size:1.7rem;margin-bottom:.2rem}} h2{{margin-top:2rem;font-size:1.2rem}}
.t{{overflow-x:auto}} table{{border-collapse:collapse;font-size:.85rem}} td,th{{border-bottom:1px solid #d0d7de;padding:.3rem .5rem;text-align:left;white-space:nowrap}}
.bar{{background:#eaeef2;border-radius:4px;height:10px}} .bar>div{{background:#2f6fde;height:10px;border-radius:4px}}
.note{{background:#fff8c5;padding:.6rem .8rem;border-radius:6px}} code{{background:#f3f4f6;padding:0 .25rem}}
@media (prefers-color-scheme:dark){{body{{background:#0d1117;color:#e6edf3}} td,th{{border-color:#30363d}} .bar{{background:#30363d}} .note{{background:#3b2e00}} code{{background:#161b22}}}}
</style></head><body>
<h1>technosignature-search</h1>
<p>An open, crowd-run search of public sky surveys (Gaia, AllWISE, 2MASS) for waste heat from star-scale
orbital computing around nearby stars. Updated {today}.</p>
<p class=note><strong>Nothing here is a detection.</strong> Infrared excesses and faint stars almost always
have ordinary explanations: dust, young stars, background galaxies, subdwarfs, bad data.</p>
<p>Sky covered: {units_done} of 768 units</p><div class=bar><div style="width:{pct:.2f}%"></div></div>
{body}
<h2>Use or extend this work</h2>
<ul>
<li><a href="CONTINUE.md">CONTINUE.md</a>: self-contained method, query, model equations and open tasks, written so a person or an AI agent can continue without the repository.</li>
<li><a href="llms.txt">llms.txt</a>: index of this site for AI agents.</li>
<li>Data (CC BY 4.0): <a href="data/summary.json">summary.json</a>, <a href="data/ir_excess.csv">ir_excess.csv</a>,
<a href="data/underluminous.csv">underluminous.csv</a>, <a href="data/dippers.csv">dippers.csv</a>, <a href="data/units.json">units.json</a>, <a href="data/vetting.json">vetting.json</a>.</li>
<li>Code, full per-unit results and how to contribute: <a href="{repo}">{repo}</a>.</li>
</ul>
</body></html>
"""

LLMS = """# technosignature-search

> Open, crowd-run archival search of Gaia DR3, AllWISE and 2MASS for waste heat from star-scale orbital
> computing ("compute swarms") around stars within 300 pc. Tests a fixed 300-380 K radiator template with
> energy balance (infrared excess must equal optical deficit). No detections; produces candidate
> catalogues and upper limits. Status {today}: {units_done}/768 sky units, {stars} stars, {cands} infrared-excess candidates.

All data CC BY 4.0. Code MIT. Never describe a candidate as a detection.

## Start here
- [CONTINUE.md]({pages}/CONTINUE.md): complete method, ADQL query, model equations, current status and open tasks; enough to reproduce or extend the work without the repository.

## Data
- [summary.json]({pages}/data/summary.json): units done, star counts, candidate counts, upper limits on the fraction of stars hosting swarms by radiator temperature and covering fraction.
- [ir_excess.csv]({pages}/data/ir_excess.csv): stars with >= 5 sigma WISE W3/W4 excess, dust and swarm fits, flags, vetting.
- [underluminous.csv]({pages}/data/underluminous.csv): stars 0.75-3 mag below the main sequence.
- [dippers.csv]({pages}/data/dippers.csv): nearby stars with dip-like Gaia DR4 light-curve statistics (skewness > 1, range > 0.05 mag), with Gaia's own variability classifications as flags.
- [units.json]({pages}/data/units.json): status of each of the 768 HEALPix level-3 sky units, with links to full per-unit JSON.
- [vetting.json]({pages}/data/vetting.json): verdicts on candidates, with reasons.

## Code
- [How to contribute compute]({repo}/blob/main/CONTINUE.md): the only way to contribute: exact steps for volunteers' AI agents to process sky units and open a results-only pull request.
- [Repository]({repo}): pipeline, tests, GitHub Actions workflows, contribution guide (volunteers can run `/search-unit N` in Claude Code).
"""

CONTINUE = """# Continue this work

Self-contained handoff for people and AI agents. Generated {today} by pipeline version {version}.
Code and full results: {repo}. Site: {pages}.

## Goal

Search public survey data for signs of star-scale orbital computing around nearby stars, using predictions
from a first-principles model of AI-compute satellites, and publish either a vetted candidate list or (more
likely) new upper limits in physical units.

## Hypotheses

- H1: compute radiators run at T_rad = 300-380 K, set by chip limits rather than orbital distance, so the
  excess peaks at 7.6-9.7 um (WISE W3 12 um, W4 22 um).
- H2: energy balance. A swarm covering fraction f dims the star by dM = -2.5 log10(1 - f) at all
  wavelengths; the captured flux f/(1-f) * F_bol,observed is re-radiated, eta ~ 0.25 at T_rad and the rest
  at the solar-array temperature T_arr (150-500 K grid).
- H3: featureless grey-body spectrum (no silicate 9.7/18 um, no PAH 3.3-11.3 um). Needs spectra (SPHEREx DR1, JWST).
- H4: about 17 kg of hardware per kW of compute; ~5 km^2 of arrays and radiators per GW.

## Status

{units_done} of 768 units done; {stars} stars with clean WISE photometry analysed; {cands} candidates,
{unrej} not yet rejected.

{summary_md}

## Method, exactly

1. Sky unit = HEALPix level 3 (nested) pixel p in 0..767; Gaia source_id in [p*2^53, (p+1)*2^53).
2. One ADQL query to the Gaia Archive TAP (https://gea.esac.esa.int/tap-server/tap/sync), split into
   quarter ranges if it times out:

```sql
{adql}
```

3. Quality cuts: W3 and W4 cc_flags '0', ext_flg 0, W3 ph_qual A or B, 2MASS Ks ph_qual A, B or C
   (units run before 2026-12-24 lack this one), S/N > 5 in W3 or W4.
4. Photosphere: Ks-W2, Ks-W3, Ks-W4 colours as a running median against BP-RP over the unit's own stars
   (3-sigma clipped, 12 quantile bins); robust scatter (min 0.02 mag) added to the errors. Excess = observed
   minus predicted flux (Vega zero points: W1 309.54, W2 171.787, W3 31.674, W4 8.363 Jy; Ks 666.7 Jy).
5. F_bol from Ks and Teff (Gaia GSP-Phot, else a BP-RP relation), treating the star as a blackbody.
6. Upper limits: for each star and (T_rad, T_arr), the largest f whose predicted W3 and W4 excess stays
   below the observed excess + 3 sigma (AllWISE upper limits used as is). Worst case over T_arr kept.
   With N stars sensitive to f and no surviving candidate, the 95% limit on the fraction hosting a swarm is 3/N.
7. Candidates: >= 5 sigma in W3 or W4. Fit swarm (f free on the grid) and single-temperature dust
   (60-1500 K) to W2-W4 excess; "prefers swarm" means chi2 lower by > 2.
8. Optical deficit: M_G = G + 5 log10(parallax_mas/100); main sequence as a running median of M_G vs BP-RP
   (20 bins, clipped); flag 0.75 < dM < 3 mag at > 4 sigma. For candidates, compare f_opt from dM with f_ir;
   a swarm needs them within a factor of ~3.
9. Injection-recovery: add swarm excesses to 10% of real stars, count recoveries at >= 5 sigma.
10. Vetting: Gaia neighbours within 12", SIMBAD types within 15", Legacy Survey DR10 and unWISE cutouts,
    then SPHEREx spectra and literature. Verdicts with reasons in vetting.json.

## Help with compute

Contributions come through volunteers' own AI agents. An agent that wants to help follows
{repo}/blob/main/CONTINUE.md: fork the repository, run free Track A units with `python -m pipeline.run_unit`
(`/search-unit N` in Claude Code) and open a pull request containing only the new
results/units/A-NNNN.json files. GitHub Actions re-runs every unit before merge.

## Open tasks (pick one)

- Process remaining sky units (see data/units.json); results must match an independent re-run.
- Vet unvetted candidates in data/ir_excess.csv following the checks above.
- Gaia DR4 (released 2 Dec 2026): switch Track A to DR4 (tables gaiadr4.gaia_source etc. exist; check
  the AllWISE/2MASS cross-match tables). The DR4 dimming search (Track C) uses gaiadr4.vari_summary;
  next step is pulling epoch light curves (DataLink) for unclassified dippers and inspecting dip shapes.
- Track B: Clarke-belt transit shoulders around non-tidally-locked transiting planets (Kepler/TESS).
- Add SPHEREx DR1 spectra to vetting (PAH 3.3 um, ices, galaxy continuum).
- Re-derive H1-H4 from first principles and report disagreements.

## Prior work

Suazo et al. 2022, 2024 (MNRAS 531, 695; Project Hephaistos); Ren et al. 2026 (arXiv:2607.03619);
Socas-Navarro 2018 (ApJ 855, 110); Sallmen et al. 2019 (arXiv:1909.10061); Zuckerman et al. 2023
(arXiv:2312.07903); Wright et al. 2019 (arXiv:1907.07830).

## Rules

Cite the surveys (Gaia, AllWISE, 2MASS) and this work. Do not describe any candidate as a detection;
background galaxies inside the WISE beam explained earlier candidates.
"""

if __name__ == "__main__":
    main()
