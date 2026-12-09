#!/usr/bin/env bash
# Re-run the twelve partners from this package and compare with the shipped fixtures.
#   PY=/path/to/python3 bash run.sh OUTDIR [all]     (default: census + analytic + one-flavour native, ~1.5 min;
#                                                      'all' adds the 60 five-flavour copies and the controls, ~10 min)
# numpy + mpmath are needed for analytic/native; census and verify.py are standard library only.
set -euo pipefail
cd "$(dirname "$0")"
PY=${PY:-python3}
OUT=${1:?usage: bash run.sh OUTDIR [all]}
mkdir -p "$OUT"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
T() { /usr/bin/env time -f "%e s wall, %U s user: $1" -a -o "$OUT/timings.txt" "${@:2}"; }
T census   $PY -B census_partners.py fixtures/qqbar-native-one.json.gz fixtures/qqbar-native-five.json.gz "$OUT/census-partners.json" > "$OUT/census.log"
T analytic $PY -B analytic.py "$OUT/analytic.json" > "$OUT/analytic.log"
C=fixtures/census-partners.json
T archived-one    $PY -B partners.py --routes fixtures/qqbar-native-one.json.gz --transversality --census $C --out "$OUT/archived-one.json" > "$OUT/archived-one.log"
T authors1tev-one $PY -B partners.py --routes fixtures/qqbar-native-one.json.gz --transversality --census $C --point fixtures/authors1tev-point.json --out "$OUT/authors1tev-one.json" > "$OUT/authors1tev-one.log"
if [ "${2:-}" = all ]; then
  T archived-five    $PY -B partners.py --routes fixtures/qqbar-native-five.json.gz --five --census $C --out "$OUT/archived-five.json" > "$OUT/archived-five.log"
  T authors1tev-five $PY -B partners.py --routes fixtures/qqbar-native-five.json.gz --five --census $C --point fixtures/authors1tev-point.json --out "$OUT/authors1tev-five.json" > "$OUT/authors1tev-five.log"
  T controls-archived    $PY -B controls.py --routes fixtures/qqbar-native-one.json.gz --census $C --native fixtures/run-archived-one.json.gz --out "$OUT/controls-archived.json" > "$OUT/controls-archived.log"
  T controls-authors1tev $PY -B controls.py --point fixtures/authors1tev-point.json --routes fixtures/qqbar-native-one.json.gz --census $C --native fixtures/run-authors1tev-one.json.gz --out "$OUT/controls-authors1tev.json" > "$OUT/controls-authors1tev.log"
fi
$PY -B verify.py --rerun "$OUT"
cat "$OUT/timings.txt"
