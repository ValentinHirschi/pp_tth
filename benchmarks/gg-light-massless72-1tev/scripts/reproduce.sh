#!/usr/bin/env bash
# Portable reproduction of benchmarks/gg-light-massless72-1tev (offline, locked).
# usage: scripts/reproduce.sh REPO_ROOT EXPECTED_RELEASE_ROOT [NEW_OUTDIR]
#   REPO_ROOT              existing directory holding a checkout or `git archive` extraction of commit
#                          503a5c3bd3480669aef17515ed349cea353e9dd1 with at least the 12 paths of inputs/MANIFEST.json
#   EXPECTED_RELEASE_ROOT  sha256 of MANIFEST.sha256, obtained from the release record (never from this directory)
#   NEW_OUTDIR             optional, must not exist: fresh run, then the independent comparator
# Prerequisites: cargo with a prepared offline registry/git cache for Cargo.lock; the repository Symbolica launcher
# (with-symbolica on PATH or SYMBOLICA_LAUNCHER) providing an active licence. Every invocation goes through the launcher.
set -euo pipefail
die() { echo "reproduce.sh: $*" >&2; exit 2; }
[[ $# -ge 2 && $# -le 3 ]] || die "usage: scripts/reproduce.sh REPO_ROOT EXPECTED_RELEASE_ROOT [NEW_OUTDIR]"
here=$(cd "$(dirname "$0")/.." && pwd -P)
[[ -d $1 ]] || die "REPO_ROOT is not an existing directory: $1"
repo=$(cd "$1" && pwd -P)
root=$2
[[ $root =~ ^[0-9a-f]{64}$ ]] || die "EXPECTED_RELEASE_ROOT must be a lowercase sha256"
launcher=${SYMBOLICA_LAUNCHER:-$(command -v with-symbolica || true)}
[[ -n $launcher && -x $launcher ]] || die "Symbolica launcher not found (set SYMBOLICA_LAUNCHER or put with-symbolica on PATH)"
"$launcher" sh -c 'test -n "${SYMBOLICA_LICENSE:-}"' >/dev/null 2>&1 || die "the launcher provides no active Symbolica licence"
command -v cargo >/dev/null || die "cargo not found"
target=${CARGO_TARGET_DIR:-$here/target}
"$launcher" cargo build --release --offline --locked --manifest-path "$here/Cargo.toml"
bin=$target/release/gg-light-massless72-1tev
[[ -x $bin ]] || die "binary not found: $bin"
"$launcher" "$bin" verify --repo "$repo" --package "$here" --expect-root "$root"
if [[ $# -eq 3 ]]; then
  [[ ! -e $3 ]] || die "NEW_OUTDIR exists: $3"
  "$launcher" "$bin" run --repo "$repo" --outdir "$3"
  "$here/scripts/compare.sh" "$here" "$3"
fi
