#!/usr/bin/env bash
# Clean replay of reduction/t1_39_44_direct from a git archive or an extracted release tarball.
#
#   clean_archive_check.sh OUTDIR [SOURCE] [WORKERS]
#
# SOURCE: a git ref of the enclosing repository (default HEAD; `git archive` is extracted to
#         OUTDIR/clean), or an existing directory holding an extracted tarball (used read-only
#         after copying the package-relevant tree to OUTDIR/clean).
# WORKERS: 0 (default) = check-only (a few s); N>0 additionally regenerates with uv + numpy + mpmath
#          offline (see step 3) with N workers.
#
# Steps in the clean copy (no .git, no checks/, no git-ignored anc/):
#   1. verify_package.py (byte pins, inherited checker, routing, cross-checks, results rebuild);
#   2. six mutation controls that verify_package.py must reject, each restored afterwards:
#      one digit of a pinned published benchmark, one fresh direct coefficient,
#      one byte of the e951f88 fresh bank, a row swap in the compiled fixture,
#      one level-6 contour coefficient, a stray sector-118 draft file in the package;
#   3. optional regenerations (WORKERS>0): compiled fixture, fresh receipt, level-6 rescope
#      receipt and inherited receipt (bit for bit), and the reviewer's solver on the blind fixture.
set -euo pipefail
out=$(realpath -m "$1"); src=${2:-HEAD}; workers=${3:-0}
here=$(cd "$(dirname "$0")" && pwd)
rel=reduction/t1_39_44_direct
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
PY="python3 -B"
UV="uv run --no-project --offline --with numpy --with mpmath python -B"
TIMEFORMAT='%R'
mkdir -p "$out"; copy="$out/clean"
[ -e "$copy" ] && { echo "refusing to reuse $copy"; exit 2; }
mkdir -p "$copy"
t0=$(date +%s.%N)
if [ -d "$src" ]; then
  echo "== source: extracted tree $src"
  ( cd "$src" && tar -cf - benchmarks reduction ) | tar -x -C "$copy"
  echo "tree $src" > "$out/source.txt"
else
  repo=$(git -C "$here" rev-parse --show-toplevel)
  sha=$(git -C "$repo" rev-parse "$src^{commit}")
  echo "== source: git archive $sha"
  git -C "$repo" archive "$sha" | tar -x -C "$copy"
  echo "git-archive $sha" > "$out/source.txt"
fi
t1=$(date +%s.%N)
test ! -e "$copy/.git" && test ! -e "$copy/checks" || { echo "clean copy contains .git or checks/"; exit 1; }
cd "$copy/$rel"
( sha256sum $(find . -type f | sort) ) > "$out/package.sha256"
echo "== 1. verify_package.py"
{ time $PY verify_package.py > "$out/verify.log"; } 2> "$out/verify.time"
cat "$out/verify.log"

echo "== 2. mutation controls"
mutate() {  # name, file, python snippet editing sys.argv[1]
  local name=$1 file=$2 code=$3
  cp -p "$file" "$out/backup.bin"
  $PY -c "$code" "$file"
  if $PY verify_package.py > "$out/mutation-$name.log" 2>&1; then echo "MUTATION $name NOT DETECTED"; cp -p "$out/backup.bin" "$file"; exit 1; fi
  cp -p "$out/backup.bin" "$file"; rm -f "$out/backup.bin"
  echo "mutation $name detected: $(grep -m1 -A1 FAILURES "$out/mutation-$name.log" | tail -1 | sed 's/^ *//')"
}
mutate pin_digit published_pins.json 'import json,sys
p=sys.argv[1]; d=json.load(open(p)); a,b=d["benchmarks"]["s1"]["42"][4]
d["benchmarks"]["s1"]["42"][4]=[a[:-1]+str((int(a[-1])+1)%10),b]; json.dump(d,open(p,"w"),indent=1,sort_keys=True)'
mutate fresh_coefficient receipts/fresh_direct.json 'import json,sys
p=sys.argv[1]; d=json.load(open(p)); r=[r for r in d["rows"] if r["row"]==42 and r["tag"]=="main"][0]
r["coefficients"][4][0]*=1+1e-9; open(p,"w").write(json.dumps(d,indent=1,sort_keys=True)+"\n")'
mutate bank_byte ../../benchmarks/oracle/native_planar/bank-fresh.json.gz 'import sys
p=sys.argv[1]; b=bytearray(open(p,"rb").read()); b[-9]^=1; open(p,"wb").write(bytes(b))'
mutate compiled_swap receipts/compiled_rows.json 'import json,sys
p=sys.argv[1]; d=json.load(open(p)); r=d["points"]["fresh_500.774_GeV"]["rows"]; r["42"],r["44"]=r["44"],r["42"]
open(p,"w").write(json.dumps(d,indent=1,sort_keys=True)+"\n")'
mutate rescope_coefficient receipts/rescope.json 'import json,sys
p=sys.argv[1]; d=json.load(open(p)); r=[r for r in d["rows"] if r["point"]=="fixed_mass_paper1" and r["row"]==43][0]
r["coefficients"][4][0]+=1e-4; open(p,"w").write(json.dumps(d,indent=1,sort_keys=True)+"\n")'
echo "# stray draft file" > sector118_direct.py
if $PY verify_package.py > "$out/mutation-extra_file.log" 2>&1; then echo "MUTATION extra_file NOT DETECTED"; exit 1; fi
rm sector118_direct.py  # the stray file created just above
echo "mutation extra_file detected: $(grep -m1 -A1 FAILURES "$out/mutation-extra_file.log" | tail -1 | sed 's/^ *//')"
$PY verify_package.py > "$out/verify-after-mutations.log" && echo "restored tree passes again"

if [ "$workers" -gt 0 ]; then
  echo "== 3. regenerations ($workers workers)"
  { time $UV compiled_rows.py --out "$out/compiled_rows.json" > "$out/compiled_rows.log"; } 2> "$out/compiled_rows.time"
  cmp "$out/compiled_rows.json" receipts/compiled_rows.json && echo "compiled fixture byte-identical ($(cat "$out/compiled_rows.time") s)"
  { time $UV fresh.py run --workers "$workers" --out "$out/fresh_direct.json" > "$out/fresh.log"; } 2> "$out/fresh.time"
  { time $UV rescope.py --workers "$workers" --out "$out/rescope.json" > "$out/rescope.log"; } 2> "$out/rescope.time"
  { time $UV review_replay.py --with-39-40 > "$out/review_replay.log"; } 2> "$out/review_replay.time"
  cat "$out/review_replay.log"
  { time $UV campaign.py direct --workers "$workers" --out "$out/direct.json" > "$out/direct.log"; } 2> "$out/direct.time"
  $PY - "$out" <<'EOF' | tee "$out/regenerated-vs-committed.txt"
import json, sys
out = sys.argv[1]
def tables(d):
    key = lambda r: (r["point"], r["row"], r["tag"])
    rows = {key(r): r["coefficients"] for r in d["rows"] + d["controls"]}
    nat = {(r["point"], r["sector"], r["f"], r["tag"]): r["laurent"] for r in d.get("native", [])}
    return rows, nat
bad = False
for new, old in ((f"{out}/fresh_direct.json", "receipts/fresh_direct.json"), (f"{out}/direct.json", "receipts/direct.json"), (f"{out}/rescope.json", "receipts/rescope.json")):
    (ra, na), (rb, nb) = (tables(json.load(open(x))) for x in (new, old))
    assert ra.keys() == rb.keys() and na.keys() == nb.keys()
    dr = max(abs(complex(*x) - complex(*y)) for k in ra for x, y in zip(ra[k], rb[k]))
    dn = max((abs(complex(*x) - complex(*y)) for k in na for x, y in zip(na[k], nb[k])), default=0.0)
    print(f"{old}: {len(ra)} row jobs max |diff| {dr:.3e}; {len(na)} native jobs max |diff| {dn:.3e}")
    bad |= dr != 0 or dn != 0
sys.exit(1 if bad else 0)
EOF
  echo "fresh regeneration wall $(cat "$out/fresh.time") s, rescope $(cat "$out/rescope.time") s, review replay $(cat "$out/review_replay.time") s, inherited regeneration wall $(cat "$out/direct.time") s"
fi
t2=$(date +%s.%N)
python3 -c "import sys; a,b,c=map(float,sys.argv[1:4]); print(f'extract {b-a:.1f} s, verify {sys.argv[4]} s, total {c-a:.1f} s')" "$t0" "$t1" "$t2" "$(cat "$out/verify.time")"
echo "clean-archive check passed: $out"
