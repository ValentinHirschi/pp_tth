#!/bin/sh
# Rebuild portable fixed-event products in a separate directory and verify the release.
set -eu
here=$(CDPATH='' cd "$(dirname "$0")" && pwd)
out=${1:?usage: regenerate.sh OUTPUT_DIRECTORY}
mkdir -p "$out"
out=$(cd "$out" && pwd)
if [ "$out" = "$here/fixtures" ]; then
  echo "Use an output directory separate from the reference fixtures." >&2
  exit 2
fi
python3 -B "$here/mixed.py" --out "$out" > "$out/table.txt"
python3 -B "$here/check.py" --results "$out/results.json" --json "$out/checks.json" --cdr "$out/cdr.json" > "$out/check.txt" || { tail -5 "$out/check.txt"; exit 1; }
tail -1 "$out/check.txt"
python3 -B "$here/monomials.py" --results "$out/results.json" --out "$out/monomials.json" > "$out/monomials.txt"
python3 -B "$here/audit.py" --results "$out/results.json" --monomials "$out/monomials.json" --out "$out/audit.json"
python3 -B "$here/positive_cross.py" --out "$out/gg-positive-cross.json"
python3 -B -m unittest discover -s "$here" -p 'test_mixed.py' -v > "$out/unittest.txt" 2>&1 || { tail -12 "$out/unittest.txt"; exit 1; }
tail -4 "$out/unittest.txt"
for name in results.json cdr.json checks.json monomials.json audit.json gg-positive-cross.json; do
  if ! cmp -s "$here/fixtures/$name" "$out/$name"; then echo "DIFFERS $name"; exit 3; fi
  echo "identical $name"
done
python3 -B "$here/manifest.py" --check
