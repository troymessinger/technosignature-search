"""Print the column layout of the catalogues Track S uses (run from GitHub Actions)."""
import requests

from pipeline.track_d import tap

UA = {"User-Agent": "technosignature-search/track-s"}


def viz(src):
    for m in ["https://vizier.cds.unistra.fr", "https://vizier.cfa.harvard.edu"]:
        try:
            r = requests.get(f"{m}/viz-bin/asu-tsv", params={"-source": src, "-out.max": "2", "-out.all": ""},
                             timeout=300, headers=UA)
            r.raise_for_status()
            print(f"== {src} via {m}: HTTP {r.status_code}")
            print("\n".join(ln for ln in r.text.splitlines() if ln and not ln.startswith("#=")
                            and not ln.startswith("#INFO"))[:6000])
            return
        except Exception as e:  # noqa: BLE001
            print(f"{src} {m}: {e}")


def tq(q, url=tap.IRSA_TAP):
    try:
        df = tap.query(q, url=url, timeout_s=600)
        print(f"== {q}\n{df.head(40).to_string()[:5000]}\ncolumns={list(df.columns)}")
    except Exception as e:  # noqa: BLE001
        print(f"== {q} FAILED: {str(e)[:500]}")


if __name__ == "__main__":
    for s in ["J/A+A/657/A7", "J/ApJS/254/42", "I/357/tbooc", "I/357/tboasb1c", "B/wds/wds", "B/sb9"]:
        viz(s)
    g = "https://gea.esac.esa.int/tap-server/tap"
    tq("SELECT TOP 2 * FROM public.hipparcos_newreduction", url=g)
    tq("SELECT TOP 2 * FROM gaiadr3.hipparcos2_best_neighbour", url=g)
    tq("SELECT COUNT(*) FROM gaiadr3.nss_acceleration_astro", url=g)
