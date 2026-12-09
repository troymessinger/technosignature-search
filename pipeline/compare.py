"""Compare a submitted unit result with an independent re-run; exit 1 if they disagree."""
import json
import sys


def key(r):
    return {
        "status": r["status"],
        "input_sha256": r["provenance"]["input_sha256"],
        "counts": r["counts"],
        "candidates": sorted(c["source_id"] for c in r.get("candidates", [])),
        "n_sensitive": (r.get("limits") or {}).get("n_sensitive_by_Trad_and_f"),
    }


def main(a, b):
    ka, kb = key(json.load(open(a))), key(json.load(open(b)))
    bad = [k for k in ka if ka[k] != kb[k]]
    if bad:
        print(f"MISMATCH in {bad}\nsubmitted: { {k: ka[k] for k in bad} }\nre-run:    { {k: kb[k] for k in bad} }")
        sys.exit(1)
    print(f"{a}: verified")


if __name__ == "__main__":
    main(*sys.argv[1:3])
