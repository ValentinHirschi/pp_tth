//! `twoloop-factor-graphs GRAPHS.json FOLDER`: stores the quark graphs that are products of
//! one-loop integrals, or one-loop integrals with a massless bubble inserted, once, as the
//! folder that `factor_live` reads (`index.json`, `tables.gz`).
//!
//! An entry of `routes` has, beside the edges, `kind`, the lines `f1` and `f2` of the factors
//! as `[squared mass, shift]`, and for an insertion `third = [a, b]`, `a b` the sign in
//! `2 k.l = -sign k.k` under the bubble; `top_loops` is the number of closed top loops.
use flate2::{Compression, write::GzEncoder};
use serde_json::{Value, json};
use std::io::Write;
use twoloop_live::graphs::Graph;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let arguments = std::env::args().collect::<Vec<_>>();
    let [_, list, folder] = &arguments[..] else {
        return Err("usage: twoloop-factor-graphs GRAPHS.json FOLDER".into());
    };
    let list: Value = serde_json::from_slice(&std::fs::read(list)?)?;
    let (mut graphs, mut tables) = (vec![], vec![]);
    for entry in list["routes"].as_array().ok_or("graphs: routes")? {
        let graph: Graph = serde_json::from_value(entry.clone())?;
        let lines = |key: &str| -> Option<Value> {
            entry[key].as_array()?.iter().map(|l| Some(json!([l.get(0)?, l.get(1)?]))).collect()
        };
        let first = lines("f1").ok_or("f1")?;
        let (sign, kind) = if entry["kind"] == "insertion" {
            let sign = entry["third"][0].as_i64().ok_or("third")? * entry["third"][1].as_i64().ok_or("third")?;
            (Some(sign), json!({"kind": "insertion", "host": first, "sign": sign}))
        } else {
            (None, json!({"kind": "product", "first": first, "second": lines("f2").ok_or("f2")?}))
        };
        let (mut colours, mut places) = (vec![], vec![]);
        for (colour, table) in graph.tables(sign.map(|s| s as i32))? {
            let colour: serde_json::Map<_, _> =
                colour.iter().map(|(n, x)| (n.to_string(), json!(x.to_string()))).collect();
            colours.push(json!([colour, {}]));
            places.push([tables.len(), table.len()]);
            tables.extend(table);
        }
        let (masses, momenta) = graph.trees();
        let trees = momenta.iter().enumerate().map(|(n, q)| json!([masses >> n & 1, q]));
        let mut out = kind;
        out["name"] = json!(graph.name);
        out["top_loops"] = entry.get("top_loops").cloned().unwrap_or(json!(0));
        out["trees"] = trees.collect();
        out["colour"] = json!(colours);
        out["tables"] = json!(places);
        graphs.push(out);
    }
    println!("{} graphs, {} bytes", graphs.len(), tables.len());
    std::fs::write(format!("{folder}/index.json"), serde_json::to_vec(&json!({"channel": "qqbar", "graphs": graphs}))?)?;
    let mut file = GzEncoder::new(std::fs::File::create(format!("{folder}/tables.gz"))?, Compression::new(6));
    file.write_all(&tables)?;
    file.finish()?;
    Ok(())
}
