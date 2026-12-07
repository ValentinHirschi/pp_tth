use pp_tth_reduction::point_table::{FamilyDemand, Point, PointInput, export_family};
use pp_tth_reduction::routed::{Line, Mass, RoutedFamily};
use serde_json::json;

#[test]
fn point_identity_uses_exact_rationals_and_binary64() -> Result<(), String> {
    let chart = |x| PointInput {
        id: None,
        chart: None,
        coordinates: vec![x, json!(4), json!(-1), json!(-2), json!(-3), json!(-4)],
    };
    assert_eq!(
        Point::new(&chart(json!(0.5)))?.hash,
        Point::new(&chart(json!("3/6")))?.hash
    );
    assert_ne!(
        Point::new(&chart(json!(0.1)))?.hash,
        Point::new(&chart(json!("1/10")))?.hash
    );
    assert!(Point::new(&chart(json!("1/0"))).is_err());
    Ok(())
}

#[test]
fn modular_point_table_preserves_epsilon_and_pinched_zero_rows() -> Result<(), String> {
    let p = Point::new(&PointInput {
        id: None,
        chart: None,
        coordinates: [1, 5, -1, -2, -3, -4].map(|n| json!(n)).to_vec(),
    })?;
    let family = RoutedFamily {
        propagators: vec![
            Line {
                mass: Mass::Zero,
                shift: [-1, -1, 0, 0],
            },
            Line {
                mass: Mass::Zero,
                shift: [0; 4],
            },
        ],
    };
    let request = FamilyDemand {
        coordinates: family.coordinates()?,
        family,
        targets: vec![[2, 1, 0, 0, 0], [1, 1, 0, 0, 0], [0, 1, 0, 0, 0]],
    };
    let table = export_family(&request, &p, 16)?;
    assert_eq!(table["masters"], json!([[1, 1, 0, 0, 0]]));
    assert_eq!(
        table["rows"][0]["terms"],
        json!([{"master":0,"numerator":["-1/5","2/5"],"denominator":["1"]}])
    );
    assert_eq!(
        table["rows"][1]["terms"],
        json!([{"master":0,"numerator":["1"],"denominator":["1"]}])
    );
    assert_eq!(table["rows"][2]["terms"], json!([]));
    assert_eq!(
        table["evidence"]["all_entries_checked"]
            .as_array()
            .unwrap()
            .len(),
        2
    );
    Ok(())
}
