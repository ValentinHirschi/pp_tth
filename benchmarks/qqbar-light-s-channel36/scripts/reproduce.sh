#!/usr/bin/env bash
# Reproduce every published check of this package from the raw fixtures.
# usage (from any directory):  Q36=<path to built q36> <package>/scripts/reproduce.sh OUTDIR
# OUTDIR (relative to the caller's directory) must not exist. Nothing outside OUTDIR is written. The package's
# fixtures and the repository root are found from this script's own location (<package>/scripts/../../..).
# Exit status 0 only if every expectation below holds; any failing command, comparison or count gives a nonzero exit.
set -euo pipefail
: "${Q36:?set Q36 to the built executable (no implicit default)}"
[ $# -eq 1 ] || { echo "usage: Q36=... $0 OUTDIR" >&2; exit 2; }
Q36=$(cd "$(dirname "$Q36")" && pwd)/$(basename "$Q36")
PKG=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
[ -f "$PKG/Cargo.toml" ] && [ -d "$PKG/fixtures" ] && [ -f "$PKG/../../benchmarks/qqbar-bridge-partners/fixtures/archived-point.json" ] \
  || { echo "reproduce: $PKG is not benchmarks/qqbar-light-s-channel36 inside the repository" >&2; exit 2; }
mkdir "$1"; OUT=$(cd "$1" && pwd); mkdir "$OUT/events" "$OUT/results" "$OUT/diag" "$OUT/neg" "$OUT/gen"
cd "$PKG"
R=../..
C=(--channel 'qqbar->ttH' --units GeV --roles q,qbar,t,tbar,H)
fail=0
expect() { # expect CODE LABEL -- cmd...
  local want=$1 lab=$2; shift 3
  set +e; "$@" > "$OUT/neg/$lab.stdout" 2> "$OUT/neg/$lab.stderr"; local got=$?; set -e
  printf '%s\t%s\t%s\t%s\n' "$lab" "$want" "$got" "$([ "$want" = "$got" ] && echo ok || echo UNEXPECTED)" >> "$OUT/neg/results.tsv"
  [ "$want" = "$got" ] || fail=1
}
run_case() { # name raw mt-key mh-key route-args... -- scales...
  local n=$1; shift
  "$Q36" run --repo "$R" --prec 256 --name "$n" "${C[@]}" "$@" --event-out "$OUT/events/$n.json" --out "$OUT/results/$n.json" > "$OUT/results/$n.stdout"
}
S=(--mu2 mu=mt:mt2 --mu2 mu2=1GeV2:1)
# 1. production runs (raw file -> normalized event + result)
run_case E683 --raw fixtures/E683-raw.json --mt-key top_mass --mh-key higgs_mass --momenta-key momenta_GeV "${S[@]}"
run_case E683-chart --raw fixtures/E683-raw.json --mt-key top_mass --mh-key higgs_mass --chart chart_exact 173.3 "${S[@]}"
run_case E683-decimal-mass --raw fixtures/E683-decimal-mass-raw.json --mt-key top_mass --mh-key higgs_mass --momenta-key momenta_GeV "${S[@]}"
run_case E683-decimal-mass-chart --raw fixtures/E683-decimal-mass-raw.json --mt-key top_mass --mh-key higgs_mass --chart chart_exact 173.3 "${S[@]}"
run_case D683x --raw fixtures/D683x-raw.json --mt-key mt_GeV --mh-key mh_GeV --momenta-key momenta_GeV "${S[@]}"
run_case archived --raw "$R/benchmarks/qqbar-bridge-partners/fixtures/archived-point.json" --mt-key mt_GeV --mh-key mh_GeV --momenta-key momenta_GeV "${S[@]}"
run_case authors1tev --raw "$R/benchmarks/qqbar-bridge-partners/fixtures/authors1tev-point.json" --mt-key mt_GeV --mh-key mh_GeV --momenta-key momenta_GeV \
  --mu2 mu=mt:mt2 --mu2 mu2=30625GeV2-authors-literal:30625 --mu2 mu2=1GeV2:1
# expected values (README "Production command"): E683, mu = m_t, raw measure, group all36, eps^0, and the binding
want() { grep -qF -- "$2" "$1" || { echo "reproduce: expected $2 not found in $1" >&2; fail=1; }; }
want "$OUT/results/E683.json" '"2.18692692494021519717309189945e-6"'
want "$OUT/results/E683.json" '"5.27507460830916863029053589158e-6"'
want "$OUT/results/E683.json" '"4058693cb626e79d778fbb31e05ccc157002836173d63c0f1c53e3fcfe924ed6"'
# 2. raw vs normalized: normalize + eval must equal run (same normalized bytes; regress: every chart row, the exact
#    Born overlaps and the binding equal, else exit 30)
"$Q36" normalize --raw fixtures/E683-raw.json --name E683 "${C[@]}" --mt-key top_mass --mh-key higgs_mass --momenta-key momenta_GeV "${S[@]}" --event-out "$OUT/gen/E683.json" > /dev/null
cmp "$OUT/gen/E683.json" "$OUT/events/E683.json" || fail=1
"$Q36" eval --repo "$R" --prec 256 --event "$OUT/gen/E683.json" --out "$OUT/gen/E683-eval.json" > /dev/null
"$Q36" regress --old "$OUT/results/E683.json" --new "$OUT/gen/E683-eval.json" --out "$OUT/gen/E683-regress.json" > "$OUT/gen/E683-regress.stdout" || fail=1
# 3. diagnostics (separate from production): per-graph series and Dirac-matrix Born check
for n in E683 E683-chart D683x archived authors1tev; do
  "$Q36" eval --repo "$R" --prec 256 --diag --born-check --event "$OUT/events/$n.json" --out "$OUT/diag/$n.json" > /dev/null
done
# 4. displaced fixture regenerates byte-identically
"$Q36" displace --event "$OUT/events/E683.json" --name D683x --sqrt-s-ratio 11/10 --ph-ratio 4/5 --h-dtheta 0 --h-dphi 0 --t-dtheta 0 --t-dphi 0 --out "$OUT/gen/D683x-raw.json" > /dev/null
cmp "$OUT/gen/D683x-raw.json" fixtures/D683x-raw.json || fail=1
# 5. published comparison and internal checks. compare exits 30 if any row is not "pass"/"pass_exact_zero_block",
#    if any own-order miss at eps^<=0 is unexplained, or if a zero classification disagrees at working precision;
#    check exits 30 if any check fails. The known outcomes are then asserted exactly (README "Comparison").
"$Q36" compare --repo "$R" --prec 256 --archived "$OUT/events/archived.json" --authors1tev "$OUT/events/authors1tev.json" --out "$OUT/compare.json" > "$OUT/compare.stdout" || fail=1
want "$OUT/compare.stdout" '"n_rows":624'
want "$OUT/compare.stdout" '"rows_not_passing":0'
want "$OUT/compare.stdout" '"unexplained":0'
want "$OUT/compare.stdout" '"n_investigations":4'
want "$OUT/compare.stdout" '"strict_zero_disagreements":4'
want "$OUT/compare.stdout" '"zeros_agree_at_working_precision":true'
"$Q36" check --repo "$R" --events "$OUT/events/E683.json" "$OUT/events/E683-chart.json" "$OUT/events/D683x.json" "$OUT/events/archived.json" "$OUT/events/authors1tev.json" --out "$OUT/checks.json" > "$OUT/checks.stdout" || fail=1
want "$OUT/checks.stdout" '"failed":[]'
# 6. negative controls through the CLI (expected exit codes)
printf 'label\texpected\tgot\tstatus\n' > "$OUT/neg/results.tsv"
for kc in onshell_nonconserving:18 negative_energy_top:15 below_threshold:16 offshell_top:17 massive_incoming_swap:16 nan_component:10 four_momenta:10 \
          units_TeV:12 channel_gg:11 roles_swapped:13 scale_missing:24 scale_inconsistent:24 unknown_key:23 missing_key:29 tamper_no_rebind:25 \
          handedness_claim_flipped:25 duplicate_key_raw:22 parity_image:0; do
  k=${kc%%:*}; c=${kc##*:}
  "$Q36" mutate --event "$OUT/events/E683.json" --kind "$k" --out "$OUT/neg/$k.event.json" > /dev/null
  expect "$c" "eval-$k" -- "$Q36" eval --repo "$R" --prec 256 --event "$OUT/neg/$k.event.json" --out "$OUT/neg/$k.result.json"
done
for kc in chart_unphysical:20 chart_wrong_unit:21; do
  k=${kc%%:*}; c=${kc##*:}
  "$Q36" mutate --event "$OUT/events/E683-chart.json" --kind "$k" --out "$OUT/neg/$k.event.json" > /dev/null
  expect "$c" "eval-$k" -- "$Q36" eval --repo "$R" --prec 256 --event "$OUT/neg/$k.event.json" --out "$OUT/neg/$k.result.json"
done
N=(--raw fixtures/E683-raw.json --name E683 --mt-key top_mass --mh-key higgs_mass)
expect 11 raw-channel -- "$Q36" normalize "${N[@]}" --channel 'gg->ttH' --units GeV --roles q,qbar,t,tbar,H --momenta-key momenta_GeV "${S[@]}" --event-out "$OUT/neg/x1.json"
expect 12 raw-units -- "$Q36" normalize "${N[@]}" --channel 'qqbar->ttH' --units TeV --roles q,qbar,t,tbar,H --momenta-key momenta_GeV "${S[@]}" --event-out "$OUT/neg/x2.json"
expect 13 raw-roles -- "$Q36" normalize "${N[@]}" --channel 'qqbar->ttH' --units GeV --roles qbar,q,t,tbar,H --momenta-key momenta_GeV "${S[@]}" --event-out "$OUT/neg/x3.json"
expect 24 raw-no-scale -- "$Q36" normalize "${N[@]}" "${C[@]}" --momenta-key momenta_GeV --event-out "$OUT/neg/x4.json"
expect 21 raw-chart-nonround -- "$Q36" normalize "${N[@]}" "${C[@]}" --chart chart_exact 173.30000001 "${S[@]}" --event-out "$OUT/neg/x5.json"
expect 21 raw-chart-fraction -- "$Q36" normalize "${N[@]}" "${C[@]}" --chart chart_exact 1733/10 "${S[@]}" --event-out "$OUT/neg/x6.json"
expect 28 raw-chart-and-momenta -- "$Q36" normalize "${N[@]}" "${C[@]}" --momenta-key momenta_GeV --chart chart_exact 173.3 "${S[@]}" --event-out "$OUT/neg/x7.json"
expect 28 repeated-flag -- "$Q36" run --repo "$R" --prec 256 "${N[@]}" --name other "${C[@]}" --momenta-key momenta_GeV "${S[@]}" --event-out "$OUT/neg/x8.json" --out "$OUT/neg/x8r.json"
expect 28 errors-option-removed -- "$Q36" eval --repo "$R" --prec 256 --event "$OUT/events/E683.json" --out "$OUT/neg/x9.json" --errors none
expect 26 wrong-repo -- "$Q36" run --repo "$OUT" --prec 256 "${N[@]}" "${C[@]}" --momenta-key momenta_GeV "${S[@]}" --event-out "$OUT/neg/x10.json" --out "$OUT/neg/x10r.json"
expect 26 no-overwrite -- "$Q36" run --repo "$R" --prec 256 "${N[@]}" "${C[@]}" --momenta-key momenta_GeV "${S[@]}" --event-out "$OUT/events/E683.json" --out "$OUT/neg/x11r.json"
mkdir -p "$OUT/badrepo/benchmarks/qqbar-light-gluon-polarization14" "$OUT/badrepo/benchmarks/qqbar-incoming-nonabelian"
{ cat "$R/benchmarks/qqbar-light-gluon-polarization14/forms.json"; echo; } > "$OUT/badrepo/benchmarks/qqbar-light-gluon-polarization14/forms.json"
cat "$R/benchmarks/qqbar-incoming-nonabelian/coeffs.json" > "$OUT/badrepo/benchmarks/qqbar-incoming-nonabelian/coeffs.json"
expect 27 coefficient-pin -- "$Q36" run --repo "$OUT/badrepo" --prec 256 "${N[@]}" "${C[@]}" --momenta-key momenta_GeV "${S[@]}" --event-out "$OUT/neg/x12.json" --out "$OUT/neg/x12r.json"
# 7b. the negative-control table must be complete (every expect row ok)
[ "$(grep -c $'\tok$' "$OUT/neg/results.tsv")" = 32 ] || { echo "reproduce: negative controls incomplete" >&2; fail=1; }
# 8. inventory
( cd "$OUT" && find . -type f ! -name SHA256SUMS -print0 | sort -z | xargs -0 sha256sum > SHA256SUMS )
echo "reproduce: fail=$fail"
exit $fail
