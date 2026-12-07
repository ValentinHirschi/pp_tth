use pp_tth_reduction::two_loop_nf::graph::inventory_report;
use serde_json::Value;

const SOURCES: &str = include_str!("../fixtures/two-loop-nf-source-graphs.jsonl");

#[test]
fn native_loop_momenta_reproduce_all_nine_graph_bindings() {
    let actual = inventory_report(&[SOURCES.to_owned()]).unwrap();
    let expected: Value =
        serde_json::from_str(include_str!("../fixtures/two-loop-nf-graph-bindings.json")).unwrap();
    assert_eq!(actual, expected);
    assert_eq!(actual["checked_unique_graphs"], 9);
    for (key, channel, id) in [
        (
            "qqbar-five-point-pentagon-bubble",
            "qqbar",
            "5fc4953de640d93c3a63d5e6da35d5b3",
        ),
        (
            "gg-five-point-pentagon-bubble",
            "gg",
            "fa4a7007a40e8c954e717b493305bcea",
        ),
        ("light-kite", "qqbar", "cd515a2b764694bf161e389525c7cc96"),
        ("light-kite", "gg", "649e54037af8f7055eebf58504df24cc"),
        (
            "qqbar-crossed-five-point-pentagon-bubble",
            "qqbar",
            "e5b7ba44f2f025620a19cae1719f3aed",
        ),
    ] {
        assert!(
            actual["matches"][key]
                .as_array()
                .unwrap()
                .iter()
                .any(|v| v["channel"] == channel
                    && v["native_id"] == id
                    && v["complete_loop_dependent_denominators"] == true)
        );
    }
}
#[test]
fn removing_a_quark_edge_from_the_trace_rejects_the_apparent_kite() {
    let mut g: Value = SOURCES
        .lines()
        .map(|l| serde_json::from_str::<Value>(l).unwrap())
        .find(|g| g["graph"]["id"] == "cd515a2b764694bf161e389525c7cc96")
        .unwrap();
    g["graph"]["closed_quark_edges"][0]
        .as_array_mut()
        .unwrap()
        .retain(|e| *e != 7);
    let result = inventory_report(&[g.to_string()]).unwrap();
    assert!(result["matches"].get("light-kite").is_none());
}
