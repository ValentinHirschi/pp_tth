#!/usr/bin/env bash
# Regenerate D0496 and D0937 eight-line, seven-line and complete scalar numerators.
set -euo pipefail
if (($# != 1)); then
    echo "usage: $0 OUTPUT_DIRECTORY" >&2
    exit 2
fi
mkdir -p "$1"
replay_dir=$(cd "$1" && pwd)
cd "$(dirname "$0")/.."
cargo build --locked --offline --release --example contract_graph
binary="${CARGO_TARGET_DIR:-target}/release/examples/contract_graph"
for name in D0496 D0937; do
    case "$name" in
        D0496)
            id=0506b4a19e9837e954e4db7920bb4796
            mode=two-loop-gg-no-closed-quark
            reference=benchmarks/two-loop-D0496-D0937-family-scalar-requests.json
            contacts=benchmarks/two-loop-D0496-D0937-family-seven-line-contacts.json
            ;;
        D0937)
            id=9c3ea7907140e0a1bf78134d2919657a
            mode=two-loop-gg
            reference=benchmarks/two-loop-D0937-scalar-requests.json
            contacts=benchmarks/two-loop-D0937-seven-line-contacts.json
            ;;
    esac
    out="$replay_dir/$name"
    mkdir -p "$out"
    flock "/tmp/pp-tth-symbolica-$UID.lock" env RAYON_NUM_THREADS=1 SYMBOLICA_HIDE_BANNER=1 \
        PP_TTH_TWO_LOOP_DOTS="$out/dots" PP_TTH_TWO_LOOP_WEIGHTS="$out/weights" \
        "$binary" "$mode" "$id" 8000 > "$out/graph.jsonl"
    jq '.input_chart' "$reference" > "$out/top-chart.json"
    weights="$out/weights/$id.jsonl"
    convert() { "$binary" two-loop-scalar-requests "$out/graph.jsonl" "$weights" "$1" > "$2"; }
    convert "$out/top-chart.json" "$out/top.json"
    for slot in {0..7}; do
        jq --argjson slot "$slot" --arg reference "$out/top.json" \
            '. + {retained_physical_slot:$slot,full_cut_reference:$reference}' \
            "$out/top-chart.json" > "$out/face-$slot-chart.json"
        convert "$out/face-$slot-chart.json" "$out/face-$slot.json"
    done
    jq -sc '{rows:[.[] as $f | $f.rows[] | select(.powers[$f.retained_physical_slot]<=0) | {powers,epsilon_coefficients}]}' \
        "$out"/face-[0-7].json > "$out/seven-line.json"
    jq '. + {retain_all_propagators:true}' "$out/top-chart.json" > "$out/uncut-chart.json"
    convert "$out/uncut-chart.json" "$out/uncut.json"
    gzip -nc "$out/uncut.json" > "$out/uncut.json.gz"
    gzip -dc "benchmarks/two-loop-$name-uncut-scalar-numerator.json.gz" > "$out/published-uncut.json"
    compare() {
        jq -en --arg label "$1" --slurpfile got "$2" --slurpfile reference "$3" '
            def absolute: if . < 0 then -. else . end;
            def cells($r): $r.epsilon_coefficients + ($r.epsilon_coefficients_low // []);
            ($got[0].rows|sort_by(.powers)) as $a | ($reference[0].rows|sort_by(.powers)) as $b |
            if ($a|map(.powers)) != ($b|map(.powers)) then error("different signed support") else
                [range($a|length) as $i | (cells($a[$i])|flatten) as $x | (cells($b[$i])|flatten) as $y |
                 range($x|length) as $j | (($x[$j]-$y[$j])|absolute) /(1+($y[$j]|absolute))] | max as $error |
                if $error>1e-10 then error("native coefficient replay differs: "+($error|tostring))
                else {source:$label, matched_signed_rows:($a|length), maximum_scaled_error:$error} end end'
    }
    compare "$name eight-line" "$out/top.json" "$reference"
    compare "$name all seven-line faces" "$out/seven-line.json" "$contacts"
    compare "$name complete uncut" "$out/uncut.json" "$out/published-uncut.json"
    flock "/tmp/pp-tth-symbolica-$UID.lock" env RAYON_NUM_THREADS=1 SYMBOLICA_HIDE_BANNER=1 \
        "$binary" two-loop-scalar-native-check "$out/dots/$id.dot" "$out/uncut.json" > "$out/direct-D9.json"
    jq '{native_id,spin_dimension,largest_scaled_error}' "$out/direct-D9.json"
done
