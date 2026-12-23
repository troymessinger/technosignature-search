#!/usr/bin/env bash
# Checks a built volunteer image before it is published (used by image-check.yml and release.yml).
#   release/test_image.sh <image> [unit]
# 1. offline: version, self-test, sandbox properties (read-only code, unprivileged, no pip, no repo files)
# 2. online, in the same sandbox: run one unit that already has a result on main and compare it with
#    pipeline.compare, the same check verify-results applies to volunteer PRs.
#    The reference unit must have been made by the current analysis code: A-0087 is a v0.2.0 result
#    (units from v0.1.0, such as A-0000, differ because v0.2.0 changed the photosphere calibration).
#    It was re-run on 2026-12-23 after the 2MASS Ks quality cut; results from before that (no count ks_ph_qual_ABC) differ too.
#    When the analysis changes again, pick a unit re-run with the new version.
set -euo pipefail
img=$1
unit=${2:-A-0087}
sandbox=(--rm --read-only --tmpfs /tmp:rw,size=2g --cap-drop ALL --security-opt no-new-privileges
         --user 65534:65534 --pids-limit 256 --memory 4g --cpus 2)

docker run "${sandbox[@]}" --network none "$img" --version
docker run "${sandbox[@]}" --network none "$img" --self-test
docker run "${sandbox[@]}" --network none --entrypoint sh "$img" -c '
  set -e
  [ "$(id -u)" = 65534 ]
  if touch /app/pipeline/x 2>/dev/null; then echo "code is writable"; exit 1; fi
  if command -v pip >/dev/null; then echo "pip is present"; exit 1; fi
  for f in /app/.git /app/.github /app/.claude /app/CLAUDE.md /app/tests /app/results; do
    if [ -e "$f" ]; then echo "$f should not be in the image"; exit 1; fi
  done
  echo "sandbox checks ok"'

out=$(mktemp -d)
chmod 777 "$out"
docker run "${sandbox[@]}" -v "$out:/out" "$img" --units "$unit" --out /out --contributor image-check
python3 -m pipeline.compare "$out/$unit.json" "results/units/$unit.json"
leftovers=$(find "$out" -type f ! -name "$unit.json")
[ -z "$leftovers" ] || { echo "unexpected files written: $leftovers"; exit 1; }
echo "image check passed: $img"
