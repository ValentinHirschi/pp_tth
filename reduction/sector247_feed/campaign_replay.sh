#!/usr/bin/env bash
# Historical native-247 producer replay. All regenerated inputs live in a fresh tree.
# Usage: bash campaign_replay.sh CAMPAIGN NEW_WORK [quick|full|prepare]
set -euo pipefail
if (( $#<2 || $#>3 )); then echo "usage: $0 CAMPAIGN NEW_WORK [quick|full|prepare]" >&2; exit 2; fi
driver=$(cd "$(dirname "$0")" && pwd)
reference=$(realpath -e "$1")
work=$(realpath -m "$2")
mode=${3:-quick}
case "$mode" in quick|full|prepare) ;; *) echo "unknown mode: $mode" >&2; exit 2;; esac
case "$work/" in "$reference/"*) echo "give the replay a new directory outside the archived campaign" >&2; exit 2;; esac
repo=$(realpath "$reference/../../..")
native=$work/checks/native-campaign
fresh=$native/$(basename "$reference")
s95=$native/s95-mask215-allspin-SnUxZaqX
mkdir "$work"
mkdir -p "$fresh"/{k,kalt,cprime,scratch} "$fresh/lap247/target/release"
ln -s "$repo/benchmarks" "$work/benchmarks"
ln -s "$repo/reduction" "$work/reduction"
ln -s "$repo/checks/oracle" "$work/checks/oracle"
for dep in mask254-m96HSNLx s95-mask215-allspin-SnUxZaqX s126-allspin-h68a8Tu3; do
    ln -s "$(dirname "$reference")/$dep" "$native/$dep"
done
# Python helpers resolve __file__. Copy their sources so even internal HERE-relative
# reads (e.g. cprime's packed-weight check) resolve to this run. No results are copied.
cp "$reference"/*.py "$reference/run_outer.sh" "$reference/feed215.sh" "$fresh/"
ln -s "$reference/lap247/target/release/lap247" "$fresh/lap247/target/release/lap247"
printf '%s\n' "$fresh"
if [[ $mode == prepare ]]; then exit 0; fi
if [[ ! -x $fresh/lap247/target/release/lap247 ]]; then
    echo "Archived lap247 executable missing. Build the original campaign engine first." >&2; exit 1
fi
cd "$fresh"
export PYTHONDONTWRITEBYTECODE=1
py=(uv run --offline --with mpmath python -B)
# Avoid inheriting switches for single-label subsets or deliberate branch mutations.
export SUBSET= TOP_FLIP= S215_MUTATE=
cmpj() { python3 -B "$driver/campaign_compare.py" "$reference/$1" "$fresh/$1"; }
cmpplan() {
    python3 -B -c 'import pickle,sys; a,b=(pickle.load(open(f,"rb")) for f in sys.argv[1:]); assert all(a[k]==b[k] for k in ("chart","targets","rows","expect","words","first","support")), sys.argv[1]' "$1" "$reference/$1"
}
cmpnf() {
    python3 -B -c 'import pickle,sys; a,b=(pickle.load(open(f,"rb")) for f in sys.argv[1:]); assert a==b, sys.argv[1]' "$1" "$reference/$1"
}
normal_form() {
    local name=$1 plan=$2 weights=$3 degree=$4
    python3 -B nf247.py "$plan" "$weights" "$degree" "$name/nf247.pkl" "$name/nf247.json" 12
    cmpj "$name/nf247.json"; cmpnf "$name/nf247.pkl"
}
compare_fits() {
    local name=$1 file column
    # Use the pinned list of independently produced solutions only to verify coverage.
    for file in "$reference/$name"/feed/results/*-fit.json; do
        column=$(basename "$file" -fit.json)
        python3 -B -c 'import json,sys; a,b=(json.load(open(p)) for p in sys.argv[1:]); assert a["terms"]==b["terms"] and a["primes"]==b["primes"],sys.argv[1]' "$name/feed/results/$column-fit.json" "$file"
        cmpj "$name/feed/results/$column-value.json"; cmpj "$name/feed/results/$column-top.json"
    done
    cmpj "$name/feed/results/assembled.json"
}
source_stage() {
    # The only external inputs to feed215.sh are the earlier S95 basis/plan, binaries
    # and published master tables. The explicit export uses this run's 247 weights.
    local name=$1
    shift
    for flavour in "$@"; do
        python3 -B export215.py "$name/nf247.pkl" "weights247.pkl" "n_l^${flavour#n_l}" "$name/feed/weights-$flavour.json"
    done
}
mkdir -p k/feed kalt/feed cprime/feed
"${py[@]}" weights247.py weights247.pkl weights247.json
cmp weights247.pkl "$reference/weights247.pkl"; cmpj weights247.json
python3 -B witness247.py witness247.json; cmpj witness247.json
for spec in default:plan247 alt:plan247-alt konly:plan247-k konly-alt:plan247-kalt; do
    name=${spec#*:}; order=${spec%%:*}
    python3 -B plan247.py weights247.pkl "$name.pkl" "$name.json" "scratch/$order" 8 "$order"
    cmpplan "$name.pkl"; cmpj "$name.json"
done
python3 -B stability247.py plan247.pkl stability247.json scratch/stability; cmpj stability247.json
python3 -B daughters247.py plan247.pkl daughters247.json scratch/daughters; cmpj daughters247.json
python3 -B check_ibp247.py plan247.pkl check_ibp247.json; cmpj check_ibp247.json
python3 -B check_ibp247.py plan247-k.pkl k/check_ibp247.json; cmpj k/check_ibp247.json
python3 -B degree247.py plan247-k.pkl weights247.pkl k/degree247.json scratch/degree; cmpj k/degree247.json
normal_form k plan247-k.pkl weights247.pkl k/degree247.json
python3 -B checks_nf.py plan247-k.pkl weights247.pkl k/nf247.pkl k/checks_nf.json scratch/checks; cmpj k/checks_nf.json
python3 -B fixture247.py k/nf247.pkl fixture.json.gz; cmp fixture.json.gz "$reference/fixtures/k-subloop-daughters-routeA.json.gz"
if [[ $mode == quick ]]; then exit 0; fi

source_stage k n_l1 n_l0
FLAVOURS='n_l1 n_l0' bash feed215.sh "$fresh/k/feed" "$fresh/k/nf247.pkl" reuse-plan outer merge sources plan fits
compare_fits k
"${py[@]}" summary247.py k/feed/results k/summary.json; cmpj k/summary.json
python3 -B outer_routeB.py weights247.pkl k/feed k/outer-routeB.json; cmpj k/outer-routeB.json

python3 -B degree247.py plan247-kalt.pkl weights247.pkl kalt/degree247.json scratch/degree-alt; cmpj kalt/degree247.json
normal_form kalt plan247-kalt.pkl weights247.pkl kalt/degree247.json
source_stage kalt n_l1 n_l0
FLAVOURS='n_l1 n_l0' bash feed215.sh "$fresh/kalt/feed" "$fresh/kalt/nf247.pkl" reuse-plan outer merge sources plan
S95_DATA="$fresh/kalt/feed" bash "$s95/fits.sh" "$fresh/kalt/feed/results" n_l1-total-16 n_l1-induced-16 n_l0-total-16 n_l0-induced-16
compare_fits kalt
"${py[@]}" summary247.py kalt/feed/results kalt/summary.json; cmpj kalt/summary.json
python3 -B compare_top.py k/feed kalt/feed k/ordering-holdout.json; cmpj k/ordering-holdout.json

"${py[@]}" cprime247.py cprime/weights.pkl cprime/weights.json; cmpj cprime/weights.json
normal_form cprime plan247-k.pkl cprime/weights.pkl k/degree247.json
python3 -B export215.py cprime/nf247.pkl cprime/weights.pkl 'n_l^0' cprime/feed/weights-n_l0.json
FLAVOURS=n_l0 bash run_outer.sh "$fresh/cprime/feed" "$fresh/cprime/feed" total:0,induced:0 total:1,induced:1
bash feed215.sh "$fresh/cprime/feed" "$fresh/cprime/nf247.pkl" reuse-plan merge sources plan
S95_DATA="$fresh/cprime/feed" bash "$s95/fits.sh" "$fresh/cprime/feed/results" n_l0-induced-0 n_l0-total-1 n_l0-induced-1
compare_fits cprime
"${py[@]}" controls247.py k/feed/results cprime/feed/results k/controls.json; cmpj k/controls.json

# native_checks reads the Born projectors via the historical S95 filename.
ln -s "$fresh/weights247.pkl" k/feed/weights215.pkl
S95_DATA="$fresh/k/feed" python3 -B "$s95/native_checks.py" "$fresh/k/feed/results" "$fresh/k/native-checks.json"; cmpj k/native-checks.json
"${py[@]}" "$s95/top7879.py" --d0409-control > k/top-control.json; cmpj k/top-control.json
for root in C2 D5; do
    if TOP_FLIP="$root" "${py[@]}" "$s95/top7879.py" --d0409-control > "k/top-negative-$root.log" 2>&1; then
        echo "root flip escaped D0409 control: $root" >&2; exit 1
    fi
    TOP_FLIP="$root" "${py[@]}" "$s95/top7879.py" k/feed/merged/n_l1-total-16.json "k/top-flip-$root-n_l1.json"
    cmpj "k/top-flip-$root-n_l1.json"
done
