#!/usr/bin/env bash
# Independent frozen comparator: sha256 and byte comparison only, no physics code. Compares a fresh `run` output
# directory with FROZEN-OUTPUTS.sha256 (exact path set and digests; timing-run.json excluded as non-deterministic),
# optionally a fresh tamper record byte for byte, and checks in the shipped tamper record that the untampered case X0
# reproduces the frozen values digest while the 1 TeV-only sign tamper X25 does not.
# usage: scripts/compare.sh PKG NEW_OUTDIR [NEW_TAMPERS_JSON]      exit 0 = identical, 1 = differs, 2 = usage
set -euo pipefail
die() { echo "compare.sh: $*" >&2; exit 2; }
[[ $# -ge 2 && $# -le 3 ]] || die "usage: scripts/compare.sh PKG NEW_OUTDIR [NEW_TAMPERS_JSON]"
[[ -d $1 && -d $2 ]] || die "PKG and NEW_OUTDIR must be existing directories"
pkg=$(cd "$1" && pwd -P)
new=$(cd "$2" && pwd -P)
frozen=$pkg/FROZEN-OUTPUTS.sha256
[[ -f $frozen && -f $pkg/results/tampers.json ]] || die "missing FROZEN-OUTPUTS.sha256 or results/tampers.json in PKG"
command -v sha256sum >/dev/null || die "sha256sum not found"
want=$(awk '{print $2}' "$frozen")
have=$(cd "$new" && find . -type f ! -name timing-run.json | sed 's#^\./##' | LC_ALL=C sort)
if [[ $want != "$have" ]]; then echo "compare.sh: FAIL output path set differs"; exit 1; fi
(cd "$new" && sha256sum --quiet -c "$frozen") || { echo "compare.sh: FAIL digest mismatch"; exit 1; }
if [[ $# -eq 3 ]]; then
  cmp -s "$3" "$pkg/results/tampers.json" || { echo "compare.sh: FAIL tamper record differs"; exit 1; }
fi
vals=$(awk '$2=="results/values-1tev.json"{print $1}' "$frozen")
row_sha() {
  awk -v want="$1" '/^    "X[0-9]+_[^"]*": \{/ { n = $1; gsub(/[":{]/, "", n) }
    /"values_sha256": "/ { s = $2; gsub(/[",]/, "", s); if (n == want) print s }' "$pkg/results/tampers.json"
}
x0=$(row_sha X0_untampered)
x25=$(row_sha X25_sign_graph_value_D0069_1TeV_only)
[[ ${#vals} -eq 64 && $x0 == "$vals" ]] || { echo "compare.sh: FAIL X0 does not reproduce the frozen values digest"; exit 1; }
[[ ${#x25} -eq 64 && $x25 != "$vals" ]] || { echo "compare.sh: FAIL X25 1 TeV-only sign not rejected against frozen values"; exit 1; }
echo "compare.sh: PASS outputs identical to frozen digests; X0 reproduces, X25 rejected"
