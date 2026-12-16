#!/usr/bin/env bash
# check-negative.sh SCRATCH_DIR : external negative fixtures. SCRATCH_DIR must not exist (created 0700,
# outside the package, never deleted). A fresh pristine output must verify (rc 0); every tampered copy,
# generated here with sed from that output, must be refused (rc 1); existing outputs are never
# overwritten (rc 2, bytes unchanged); an absent licence gives a silent rc 3. Prints one line per case.
set -uo pipefail
set +x
[[ -n "${SYMBOLICA_LICENSE:-}" ]] || exit 3
[[ $# -eq 1 ]] || { echo "usage: check-negative.sh SCRATCH_DIR (must not exist)" >&2; exit 2; }
tools="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd -P)"; pkg="$(cd "$tools/.." && pwd -P)"
bin="${EMVS_BIN:-${CARGO_TARGET_DIR:-/nonexistent}/debug/emvs}"
[[ -x "$bin" ]] || { echo "emvs binary not found: run tools/build.sh or set EMVS_BIN" >&2; exit 2; }
s="$1"
[[ -e "$s" || -L "$s" ]] && { echo "scratch exists, refusing" >&2; exit 2; }
mkdir -m 0700 -- "$s" || exit 2
s="$(cd -- "$s" && pwd -P)"
case "$s/" in "$pkg"/*) echo "scratch must be outside the package" >&2; exit 2 ;; esac
export EMVS_BIN="$bin"
fail=0; n=0
expect() { # NAME WANT_RC CMD...
  local name=$1 want=$2 rc; shift 2; n=$((n+1))
  "$@" > "$s/$name.stdout" 2> "$s/$name.stderr"; rc=$?
  if [[ $rc == "$want" ]]; then echo "ok   $name rc=$rc $(tail -n1 "$s/$name.stderr")"
  else echo "FAIL $name rc=$rc want=$want"; fail=1; fi
}
p="$s/pristine.json"
expect pristine_run 0 "$tools/run.sh" "$p" "$s/pristine-audit.json"
expect pristine_verify 0 "$tools/verify.sh" "$p"
[[ -s "$p" ]] || { echo "no pristine output"; exit 1; }
h0="$(sha256sum < "$p")"
mk() { local name=$1; shift; "$@" < "$p" > "$s/$name.json"
  if cmp -s "$p" "$s/$name.json" && [[ $name != empty ]]; then echo "FAIL $name fixture equals pristine"; fail=1; fi
  expect "$name" 1 "$tools/verify.sh" "$s/$name.json"; }
mk dup_key            sed '1a\  "D": "19/5",'
mk missing_key        sed '/"D_rule"/d'
mk extra_key          sed '1a\  "zzz": "1",'
mk extra_integral     sed '/"integrals": {/a\    "vacuum_122": {},'
mk reversed_bounds    sed -e '0,/"hi": /s//"HI_": /' -e '0,/"lo": /s//"hi": /' -e 's/"HI_": /"lo": /'
mk hi_sign_flip       sed '0,/"hi": "/s//"hi": "-/'
mk truncated_hi       sed -E '0,/"hi": "[0-9.]+"/s/("hi": "[0-9.]+)[0-9]"/\1"/'
mk widened_lo         sed '0,/"lo": "1/s//"lo": "0/'
mk im_nonzero         sed '0,/"im": "0"/s//"im": "1"/'
mk metric_changed     sed 's/(+,-,-,-)/(-,+,+,+)/'
mk D_changed          sed '0,\|"D": "19/5"|s||"D": "4"|'
mk schema_changed     sed 's/"sr16-vacuum-seeds-v1"/"sr16-vacuum-seeds-v2"/'
mk levels_changed     sed 's/"series_terms": 300/"series_terms": 301/'
mk permuted_dots      sed -e 's/"vacuum_211"/"vacuum_TMP"/' -e 's/"vacuum_121"/"vacuum_211"/' -e 's/"vacuum_TMP"/"vacuum_121"/'
mk swapped_111_211    sed -e 's/"vacuum_211"/"vacuum_TMP"/' -e 's/"vacuum_111"/"vacuum_211"/' -e 's/"vacuum_TMP"/"vacuum_111"/'
mk float_loops        sed '0,/"loops": 1,/s//"loops": 1.0,/'
mk escaped_key        sed 's/"epsilon": /"\\u0065psilon": /'
mk non_ascii          sed 's/no other integrals/no other integrals \xc3\xa9/'
mk trailing_data      sed '$a{}'
mk empty              true
ln -s -- "$p" "$s/symlink.json"; expect symlink 1 "$tools/verify.sh" "$s/symlink.json"
expect no_overwrite 2 "$tools/run.sh" "$p" "$s/new-audit.json"
[[ ! -e "$s/new-audit.json" && "$(sha256sum < "$p")" == "$h0" ]] || { echo "FAIL no_overwrite changed files"; fail=1; }
expect licence_absent_bin 3 env -u SYMBOLICA_LICENSE "$bin" verify "$p"
expect licence_empty_run 3 env SYMBOLICA_LICENSE= "$tools/run.sh" "$s/x.json" "$s/y.json"
expect licence_empty_verify 3 env SYMBOLICA_LICENSE= "$tools/verify.sh" "$p"
expect licence_empty_build 3 env SYMBOLICA_LICENSE= "$tools/build.sh"
for q in licence_absent_bin licence_empty_run licence_empty_verify licence_empty_build; do
  [[ ! -s "$s/$q.stdout" && ! -s "$s/$q.stderr" ]] || { echo "FAIL $q not silent"; fail=1; }
done
[[ ! -e "$s/x.json" && ! -e "$s/y.json" ]] || { echo "FAIL licence_empty_run wrote output"; fail=1; }
[[ "$(sha256sum < "$p")" == "$h0" ]] || { echo "FAIL pristine changed"; fail=1; }
echo "negative_checks_pass=$([[ $fail == 0 ]] && echo true || echo false) cases=$n"
exit "$fail"
