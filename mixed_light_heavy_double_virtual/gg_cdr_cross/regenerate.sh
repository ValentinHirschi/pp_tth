#!/bin/sh
# Rebuild the CDR gluon cross products in a separate directory and verify them.
# Usage: regenerate.sh OUTPUT_DIRECTORY [--routes]   (--routes also replays the NumPy routes, about 80 s)
set -eu
here=$(CDPATH='' cd "$(dirname "$0")" && pwd)
out=${1:?usage: regenerate.sh OUTPUT_DIRECTORY [--routes]}
mkdir -p "$out"
out=$(cd "$out" && pwd)
case "$out" in "$here"/fixtures*) echo "Use an output directory separate from the reference fixtures." >&2; exit 2;; esac
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
python3 -B "$here/cdr_cross.py" --out "$out/gg-cdr-positive-cross.json"
python3 -B -c "import json,sys; sys.path.insert(0,'$here'); import light_tensor as t; r=t.run(); open('$out/light-tensor.json','w').write(json.dumps(r,indent=1,sort_keys=True)+'\n'); print('light tensor structure', 'PASS' if t.passes(r) else 'FAIL'); sys.exit(0 if t.passes(r) else 1)"
python3 -B -m unittest discover -s "$here" -p 'test_cdr_cross.py' > "$out/unittest.txt" 2>&1 || { tail -12 "$out/unittest.txt"; exit 1; }
tail -3 "$out/unittest.txt"
for name in gg-cdr-positive-cross.json light-tensor.json; do
  if ! cmp -s "$here/fixtures/$name" "$out/$name"; then echo "DIFFERS $name"; exit 3; fi
  echo "identical $name"
done
for c in flip_W0_sign multiplicity_plus_2eps omit_unequal_axis_pairs drop_box_class use_dV1_for_dV2 swap_scale_labels \
         published_opposite_orientation heavy_sheet_flipped_extra_only omit_cdr_shifts light_not_conjugated; do
  if python3 -B "$here/cdr_cross.py" --out /dev/null --corrupt "$c" > /dev/null; then echo "corruption $c NOT refused"; exit 4; fi
done
echo "10 command-line corruptions refused"
if [ "${2:-}" = "--routes" ]; then
  python3 -B "$here/replay_routes.py" --out "$out/routes"
  python3 -B "$here/cdr_cross.py" --routes "$out/routes" --out "$out/from-routes.json" > /dev/null
  cmp -s "$out/from-routes.json" "$here/fixtures/gg-cdr-positive-cross.json" || { echo "DIFFERS from-routes.json"; exit 3; }
  echo "identical product from replayed routes"
fi
python3 -B "$here/manifest.py" --check
