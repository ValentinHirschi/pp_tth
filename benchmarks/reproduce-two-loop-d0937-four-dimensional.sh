#!/usr/bin/env bash
# Reproduce the D0937 singlet four-dimensional trace and homogeneous response.
set -euo pipefail
if [[ $# != 1 && $# != 4 ]]; then
    echo "usage: $0 OUTPUT_DIRECTORY [NATIVE_GRAPH_JSONL NATIVE_WEIGHTS_JSONL NATIVE_DOT]" >&2
    exit 2
fi
mkdir -p "$1"
out=$(cd "$1" && pwd)
if [[ $# == 4 ]]; then
    graph=$(realpath "$2")
    weights=$(realpath "$3")
    dot=$(realpath "$4")
fi
cd "$(dirname "$0")/.."
cargo build --locked --offline --release --example contract_graph
binary="${CARGO_TARGET_DIR:-target}/release/examples/contract_graph"
id=9c3ea7907140e0a1bf78134d2919657a
reference=benchmarks/two-loop-D0937-four-dimensional-response.json
fixture=reduction/fixtures/two-loop-gg-d0937-four-dimensional-functional.json.gz
export RAYON_NUM_THREADS=1 SYMBOLICA_HIDE_BANNER=1
if [[ $# == 1 ]]; then
    graph="$out/native-graph.jsonl"
    weights="$out/weights/$id.jsonl"
    dot="$out/dots/$id.dot"
    benchmarks/with-symbolica env PP_TTH_TWO_LOOP_DOTS="$out/dots" PP_TTH_TWO_LOOP_WEIGHTS="$out/weights" \
        "$binary" two-loop-gg "$id" 8000 > "$graph"
fi
gzip -dc "$fixture" > "$out/functional.json"
for hel in {0..15}; do
    jq --argjson hel "$hel" --arg f "$out/functional.json" \
       '.input_chart + {helicity:$hel, d4_box_functional:$f}' \
       benchmarks/two-loop-D0937-scalar-requests.json > "$out/chart-$hel.json"
    "$binary" two-loop-scalar-requests "$graph" "$weights" "$out/chart-$hel.json" > "$out/h-$hel.json"
done
jq '. + {d4_box_native_cartesian_frame:true}' "$out/chart-11.json" > "$out/native-frame-chart.json"
"$binary" two-loop-scalar-requests "$graph" "$weights" "$out/native-frame-chart.json" > "$out/native-frame.json"
cut_input='{native_id,point,helicity_index,ordered_colour_index,
            four_dimensional_maximal_cut:.independent_D4_box_trace.four_dimensional_maximal_cut}'
jq "$cut_input" "$out/h-11.json" > "$out/exact-cut.json"
jq "$cut_input" "$out/native-frame.json" > "$out/native-cut.json"
benchmarks/with-symbolica "$binary" two-loop-scalar-native-check "$dot" "$out/exact-cut.json" > "$out/direct-D4.json"
benchmarks/with-symbolica "$binary" two-loop-scalar-native-check "$dot" "$out/native-cut.json" > "$out/direct-D4-native-frame.json"
benchmarks/with-symbolica "$binary" two-loop-scalar-native-check "$dot" "$out/h-11.json" > "$out/direct-D9.json"
jq -s 'sort_by(.helicity_index) | map({
    helicity_index, helicities:.helicities_beam1_beam2_top_antitop,
    homogeneous_master_weights:.independent_D4_box_trace.homogeneous_master_weights,
    absolute_term_sums:.independent_D4_box_trace.absolute_term_sums,
    relative_to_absolute_term_sums:.independent_D4_box_trace.relative_to_absolute_term_sums,
    cuts:.independent_D4_box_trace.four_dimensional_maximal_cut
})' "$out"/h-[0-9]*.json > "$out/helicities.json"
jq -n --slurpfile spins "$out/helicities.json" --slurpfile native "$out/direct-D4.json" \
   --slurpfile old_native "$out/direct-D4-native-frame.json" --slurpfile d9 "$out/direct-D9.json" \
   --slurpfile raw "$out/native-frame.json" --slurpfile h11 "$out/h-11.json" --slurpfile chart "$out/chart-11.json" --arg id "$id" '
   {native_id:$id, point:$h11[0].point, input_chart:($chart[0]|del(.d4_box_functional)),
    physical_rows:$spins[0], analytic_H11_coefficients:$h11[0].independent_D4_box_trace.analytic_epsilon_zero_source,
    consistent_chart_external_cartesian_maximum_shift:$h11[0].independent_D4_box_trace.exact_chart_external_cartesian_maximum_shift,
    native_frame_H11:$raw[0].independent_D4_box_trace,
    direct_D4:$native[0], direct_D4_native_frame:$old_native[0], direct_D9:$d9[0],
    analytic_D9:$h11[0].independent_D4_box_trace.comparison_with_D9_evaluated_native_polynomial}' > "$out/results.json"
# Compare measured values independently. Absolute sums give the scale at helicity zeros.
jq -en --slurpfile data "$out/results.json" --slurpfile reference "$reference" '
    def modulus: (.re*.re + .im*.im) | sqrt;
    def distance($a;$b): {re:($a.re-$b.re), im:($a.im-$b.im)} | modulus;
    $data[0] as $d | $reference[0] as $ref |
    if ($d.physical_rows|length) != 16 or ($d.direct_D4.checks|length) != 4
       or ($d.direct_D9.points|length) != 4 then error("incomplete helicity or loop controls") else . end |
    [range(16) as $h | $d.physical_rows[$h] as $s | $ref.physical_rows[$h] as $r |
        (range(3) as $j | distance($s.homogeneous_master_weights[$j];$r.homogeneous_master_weights[$j])
                            / (1+$s.absolute_term_sums[$j])),
        (range(4) as $j | distance($s.cuts[$j].analytic_numerator;$r.four_dimensional_on_shell_numerators[$j])
                            / (1+$s.cuts[$j].absolute_scalar_terms))] as $published |
    [range(16) as $h | range(4) as $j | $d.physical_rows[$h].cuts[$j] as $c |
        distance($d.direct_D4.checks[$j].direct_HEPKit_D4_by_helicity[$h];$c.analytic_numerator)
            / (1+$c.absolute_scalar_terms)] as $native |
    [range(4) as $j | $d.analytic_D9[$j] as $a | $d.direct_D9.points[$j] as $n |
        distance($a.analytic_D9;$n.direct_HEPKit)/(1+($n.direct_HEPKit|modulus))] as $d9 |
    [range(3) as $j | distance($d.native_frame_H11.homogeneous_master_weights[$j];
            $ref.physical_rows[11].D4_legacy_Cartesian_binary64_source_integrated_in_106_bits[$j])
            / (1+$d.native_frame_H11.absolute_term_sums[$j])] as $raw_frame |
    $ref.physical_rows[11].analytic_epsilon_zero_source as $source |
    if ($d.analytic_H11_coefficients|map(.powers)) != ($source|map(.powers)) or ($source|length)!=84 then
        error("inconsistent signed ISP source") else . end |
    [range(84) as $i | $d.analytic_H11_coefficients[$i] as $a | $source[$i] as $b |
        (distance($a.real_imaginary;$b.real_imaginary) / (1+($b.real_imaginary|modulus))),
        (distance($a.real_imaginary_low;$b.real_imaginary_low) / (1+($b.real_imaginary|modulus)))] as $source_error |
    [$d.physical_rows[] | select(.helicities[0] != .helicities[1]) | .homogeneous_master_weights[] | modulus] as $opposite |
    [$d.physical_rows[] | select(.helicities[0] != .helicities[1]) | .cuts[].analytic_numerator | modulus] as $zero_cut |
    [$d.physical_rows[] | select(.helicities[0] == .helicities[1]) | .cuts[].analytic_numerator | modulus] as $equal |
    if ($published|max)>1e-12 or ($native|max)>1e-12 or ($d9|max)>1e-8 or ($raw_frame|max)>1e-12 or ($source_error|max)>1e-10
       or $d.direct_D4_native_frame.largest_scaled_error>1e-12
       or ($opposite|max)>1e-16 or ($zero_cut|max)>1e-15 or ($equal|max)<1000 then
        error("D0937 trace, native cut, homogeneous response or nonzero control failed") else
        {published_complex_values:($published|length),maximum_published_scaled_difference:($published|max),
         direct_D4_complex_values:($native|length),maximum_direct_D4_scaled_difference:($native|max),
         archived_frame_H11_weights:($raw_frame|length),maximum_archived_frame_scaled_difference:($raw_frame|max),
         H11_source_rows:($source|length),maximum_H11_source_scaled_difference:($source_error|max),
         maximum_direct_D9_scaled_difference:($d9|max),maximum_opposite_helicity_weight:($opposite|max),
         maximum_opposite_helicity_cut:($zero_cut|max),maximum_equal_helicity_cut:($equal|max)} end' \
    | tee "$out/verification.json"
