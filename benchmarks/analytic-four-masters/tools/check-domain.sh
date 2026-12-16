#!/usr/bin/env bash
# Domain refusal tests (no Symbolica arithmetic is reached): s<0 and u>2 are required.
# Cases u=2, u=3/2, s=0 and s>0 must exit 5 with the domain message, create no output file and leave
# pre-existing output files byte-identical; run.sh must refuse to overwrite an existing output.
# Scratch files go to a new directory under TMPDIR. Exits 3 silently without SYMBOLICA_LICENSE.
set -euo pipefail
[[ -n "${SYMBOLICA_LICENSE:-}" ]] || exit 3
: "${CARGO_TARGET_DIR:?set CARGO_TARGET_DIR (same as for build.sh)}"
here="$(cd "$(dirname "$0")/.." && pwd)"
bin="$CARGO_TARGET_DIR/debug/sr15a"
tmp="$(mktemp -d "${TMPDIR:-/tmp}/analytic-four-domain.XXXXXX")"
export RAYON_NUM_THREADS=1 OMP_NUM_THREADS=1
s0='-6149756259985921/2251799813685248'
u0='3682216965512563/1125899906842624'
fail=0
check() { # name s u
    local d="$tmp/$1"; mkdir "$d"
    printf '{"s": "%s", "u": "%s"}\n' "$2" "$3" > "$d/fixture.json"
    local rc=0; "$bin" solve "$d/fixture.json" "$d/new-out.json" "$d/new-audit.json" 2> "$d/stderr" || rc=$?
    printf 'sentinel\n' > "$d/old-out.json"; printf 'sentinel\n' > "$d/old-audit.json"
    local rc2=0; "$bin" solve "$d/fixture.json" "$d/old-out.json" "$d/old-audit.json" 2>> "$d/stderr" || rc2=$?
    local ok=1
    [[ $rc -eq 5 && $rc2 -eq 5 ]] || ok=0
    [[ ! -e "$d/new-out.json" && ! -e "$d/new-audit.json" ]] || ok=0
    [[ "$(cat "$d/old-out.json" "$d/old-audit.json")" == $'sentinel\nsentinel' ]] || ok=0
    [[ $(grep -c 'outside validated domain (need s<0, u>2)' "$d/stderr") -eq 2 ]] || ok=0
    echo "$1 rc=$rc,$rc2 refused_without_writing=$([[ $ok -eq 1 ]] && echo true || echo false)"
    [[ $ok -eq 1 ]] || fail=1
}
check u_eq_2 "$s0" 2
check u_eq_3_2 "$s0" 3/2
check s_eq_0 0 "$u0"
check s_positive "${s0#-}" "$u0"
mkdir "$tmp/noclobber"; printf 'sentinel\n' > "$tmp/noclobber/out.json"
rc=0; "$here/tools/run.sh" "$tmp/noclobber/out.json" "$tmp/noclobber/audit.json" 2> /dev/null || rc=$?
ok=$([[ $rc -eq 2 && "$(cat "$tmp/noclobber/out.json")" == sentinel && ! -e "$tmp/noclobber/audit.json" ]] && echo true || echo false)
echo "run_sh_existing_output rc=$rc refused_without_writing=$ok"
[[ $ok == true ]] || fail=1
echo "domain_checks_pass=$([[ $fail -eq 0 ]] && echo true || echo false) scratch=$tmp"
exit $fail
