#!/usr/bin/env bash
# Can a stranger build this program and get right numbers for new events?
# usage: tests/release_test.sh [NEW_DIRECTORY]
#
# Takes a clean copy of the sources, builds it with locked dependencies into an empty target directory, evaluates one event
# per channel that no other file of the repository contains, and checks: exit code, all orders, exact tree, known poles,
# stored numbers of a 256-bit run, and that an impossible and a planar event are refused with a reason.
# At the end one number is changed on purpose: the check must notice.
set -u
start=$(date +%s)
here=$(cd "$(dirname "$0")/.." && pwd)
work=${1:-$(mktemp -d)}
if [ -e "$work" ] && [ -n "$(ls -A "$work")" ]; then echo "FAIL: $work is not empty"; exit 1; fi
mkdir -p "$work/source"
work=$(cd "$work" && pwd)
fail() { echo "FAIL: $1"; [ -n "${2:-}" ] && [ -s "$2" ] && tail -n 5 "$2"; exit 1; }
trap 'echo "work directory: $work"' EXIT

if [ -n "$(cd "$here" && git ls-files Cargo.toml 2>/dev/null)" ]; then
    (cd "$here" && git archive HEAD .) | tar -x -C "$work/source" || fail "no copy of the committed sources"
    echo "sources: commit $(cd "$here" && git rev-parse HEAD)"
else
    cp -R "$here"/{Cargo.toml,Cargo.lock,src,examples,tests} "$work/source/" || fail "no copy of the sources"
    echo "sources: copy of a directory outside git"
fi

echo "building"
(cd "$work/source" && CARGO_TARGET_DIR="$work/target" cargo build --release --locked --bin oneloop-live --example release_check) > "$work/build.log" 2>&1 || fail "the build failed" "$work/build.log"
built=$(date +%s)
program=$work/target/release/oneloop-live
checker=$work/target/release/examples/release_check
data=$work/source/tests/release

for channel in qqbar gg; do
    echo "== $channel"
    "$program" --summed < "$data/$channel.request.json" > "$work/$channel.json" 2> "$work/$channel.err"
    code=$?
    [ $code -eq 0 ] || fail "$channel: exit code $code" "$work/$channel.err"
    "$checker" "$data/$channel.request.json" "$work/$channel.json" "$data/$channel.expected.json" || fail "$channel: wrong result"
    if "$checker" "$data/$channel.request.json" "$work/$channel.json" "$data/$channel.expected.json" --spoil > "$work/$channel.spoiled"; then fail "$channel: a changed number was not noticed"; fi
    echo "a number changed on purpose is noticed: $(grep -c WRONG "$work/$channel.spoiled") rows wrong"
done

echo "== 20 digits asked for"
for channel in qqbar gg; do
    "$program" --digits 20 --summed < "$data/$channel.request.json" > "$work/$channel.digits.json" 2> "$work/$channel.digits.err"
    code=$?
    [ $code -eq 0 ] || fail "$channel with digits: exit code $code" "$work/$channel.digits.err"
    # The doubles beside the long numbers pass the same check.
    "$checker" "$data/$channel.request.json" "$work/$channel.digits.json" "$data/$channel.expected.json" > "$work/$channel.digits.check" || fail "$channel with digits: wrong result" "$work/$channel.digits.check"
    echo "ok    $channel: $(grep -o '"requested_digits":20,"reached_digits":[0-9]*,"limited_by"' "$work/$channel.digits.json")"
done

echo "== events without an answer"
for bad in impossible planar; do
    "$program" < "$data/$bad.request.json" > "$work/$bad.json" 2> "$work/$bad.err"
    code=$?
    [ $code -eq 3 ] || fail "$bad event: exit code $code instead of 3" "$work/$bad.err"
    grep -q '"status":"refused"' "$work/$bad.json" && grep -q '"reason":"[^"]' "$work/$bad.json" || fail "$bad event: no reason given" "$work/$bad.json"
    if grep -q interference "$work/$bad.json"; then fail "$bad event: refused and still a number"; fi
    echo "ok    $bad event refused: $(grep -o '"reason":"[^"]*"' "$work/$bad.json")"
done
end=$(date +%s)
echo "PASS: build $((built - start)) s, checks $((end - built)) s"
