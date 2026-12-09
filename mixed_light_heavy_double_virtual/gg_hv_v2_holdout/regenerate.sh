#!/usr/bin/env bash
# Check, replay or rebuild the HV eps^2 numerator-holdout release.
#
#   regenerate.sh OUT                 checker, manifest, unit tests (standard-library Python, seconds)
#   regenerate.sh OUT --replay BIN    also: prepare the public inputs, run BIN on the three variant
#                                     specs and compare with fixtures/evidence.json (about 5 min)
#   regenerate.sh OUT --rebuild       also: git archive the pinned source, patch it, build the
#                                     v2_holdout example (about 1 h cold) and replay with it
#
# Run from any directory inside the repository. Cargo's build directory is left as
# configured in the environment; final binaries land under OUT/crate/target.
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
root=$(cd "$here/../.." && pwd)
out=${1:?usage: regenerate.sh OUT [--replay BIN | --rebuild]}
mode=${2:-}
mkdir -p "$out"
out=$(cd "$out" && pwd)
cd "$root"

python3 -B "$here/holdout_check.py" --out "$out" --check
python3 -B "$here/manifest.py" --check
(cd "$here" && python3 -B -m unittest -q test_holdout)

bin=
case "$mode" in
  "") exit 0 ;;
  --replay) bin=$(cd "$(dirname "${3:?--replay needs the v2_holdout binary}")" && pwd)/$(basename "$3") ;;
  --rebuild)
    source_commit=da81c794dbfd6441147e799793e6ec6e8f5ca956
    crate="$out/crate"
    if [[ -e "$crate" ]]; then echo "refusing to overwrite $crate" >&2; exit 2; fi
    mkdir -p "$crate/examples"
    git archive "$source_commit" src data Cargo.toml Cargo.lock \
      benchmarks/master-bank.json benchmarks/one-loop-families.json benchmarks/one-loop-probes.json | tar -x -C "$crate"
    python3 -B "$here/source/patch_source.py" "$crate"
    python3 -B - "$crate" "$here" <<'EOF'
import hashlib, sys
from pathlib import Path
sys.path.insert(0, sys.argv[2])
import manifest
crate = Path(sys.argv[1])
for rel, want in manifest.PROVENANCE["patched_files_sha256"].items():
    got = hashlib.sha256((crate / rel).read_bytes()).hexdigest()
    if got != want:
        raise SystemExit(f"patched {rel}: {got} != {want}")
print("patched sources match the producer")
EOF
    cp "$here/source/v2_holdout.rs" "$crate/examples/v2_holdout.rs"
    (cd "$crate" && cargo build --release --offline --example v2_holdout -j 2)
    bin="$crate/target/release/examples/v2_holdout"
    ;;
  *) echo "unknown mode $mode" >&2; exit 2 ;;
esac

python3 -B benchmarks/renormalization/gg-heavy-mass-insertion/prepare_native.py "$out/inputs"
mkdir -p "$out/runs"
for n in native refits controls; do
  env RAYON_NUM_THREADS=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
    benchmarks/with-symbolica "$bin" "$out/runs/$n.json" --inputs "$out/inputs" \
    --variants "$here/source/specs/$n.json" --root "$root"
done
python3 -B "$here/extract_evidence.py" "$out/runs" --compare "$here/fixtures/evidence.json"
