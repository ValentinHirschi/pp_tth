use super::*;
use rustred::algebra::reconstruct::reconstruction_primes;
use std::cell::Cell;
use symbolica::domains::RingOps;
use symbolica::prelude::Ring;

// Software regression for an unknown denominator mixing dimension and
// kinematics. The numerical physics campaigns always use the IBP oracle.
fn mixed(p: u64, coordinates: &[u64]) -> Result<Vec<u64>, String> {
    let field = Zp64::new(p);
    let x = field.to_element(coordinates[0]);
    let y = field.to_element(coordinates[1]);
    let num = field.add(&field.mul(&field.to_element(3), &x), &field.to_element(4));
    let den = field.mul(
        &field.pow(&y, 2),
        &field.add(&field.mul(&x, &y), &field.one()),
    );
    let inverse = field.try_inv(&den).ok_or("synthetic pole")?;
    Ok(vec![field.from_element(&field.mul(&num, &inverse)), 0])
}

#[test]
fn learns_repeated_factors_retains_unknown_mixed_pole_and_counts_failed_probes() {
    let bad_prime = reconstruction_primes(1)[0];
    let count = Cell::new(0);
    let (map, r) = compare(
        &["d", "y"],
        &["mixed", "zero"],
        &[Factor::new("y", [(1, vec![0, 1])])],
        |p, x| {
            let n = count.get() + 1;
            count.set(n);
            if p == bad_prime || n % 7 == 0 {
                return Err("rejected test probe".into());
            }
            mixed(p, x)
        },
    )
    .unwrap();
    assert_eq!(r["shapes"][0]["shape"]["multiplicities"], json!([2]));
    assert_eq!(r["shapes"][0]["shape"]["remaining_denominator"], 2);
    assert_eq!(r["shared_discovery"]["prime_runs"][0]["accepted"], 0);
    assert_eq!(
        map["coefficients"][1]["numerator"],
        json!([{"coefficient":"0","powers":[0,0]}])
    );
    let den = &map["coefficients"][0]["denominator"];
    assert_eq!(
        den,
        &json!([{"coefficient":"1","powers":[0,2]},{"coefficient":"1","powers":[1,3]}])
    );
    assert_eq!(
        r["shared_off_slice_validation"]["prime_runs"][0]["verified"],
        8
    );
    assert_eq!(
        r["shared_off_slice_validation"]["prime_runs"][1]["verified"],
        8
    );
}

#[test]
fn independent_fresh_prime_detects_spurious_stable_lift() {
    let fresh = reconstruction_primes(13)[12];
    let err = compare(&["d", "y"], &["mixed", "zero"], &[], |p, x| {
        let mut out = mixed(p, x)?;
        if p == fresh {
            out[0] = (out[0] + 1) % p;
        }
        Ok(out)
    })
    .unwrap_err();
    assert!(err.contains("held-out mismatch for mixed"));
}

#[test]
fn exact_curvature_detects_mismatched_exported_derivative() {
    let entry = |label: &str, powers: Vec<usize>| {
        json!({
            "label":label,"numerator":[{"powers":powers,"coefficient":"3/7"}],
            "denominator":[{"powers":[0,0],"coefficient":"1"}]
        })
    };
    let mut map = json!({"schema":"pp-tth-rational-map-v1","variables":["a","b"],
        "coefficients":[entry("dT_da_from_T",vec![0,1]),entry("dT_db_from_T",vec![1,0])]});
    assert_eq!(
        check_connection_curvature(&map, &["T"], ["a", "b"]).unwrap()["entries_proved_zero"],
        1
    );
    assert_eq!(
        check_connection_curvature_exact(&map, &["T"], &["a", "b"]).unwrap()["entries_proved_zero"],
        1
    );
    map["coefficients"][0]["numerator"][0]["coefficient"] = json!("-3/7");
    assert!(
        check_connection_curvature(&map, &["T"], ["a", "b"])
            .unwrap_err()
            .contains("nonzero numerator")
    );
    assert!(
        check_connection_curvature_exact(&map, &["T"], &["a", "b"])
            .unwrap_err()
            .contains("nonzero exact curvature")
    );
}

#[test]
fn sparse_geometric_support_keeps_only_the_three_nonzero_terms() {
    use super::sampling::Degrees;
    let primes = reconstruction_primes(4);
    let oracle = |p, u: &[u64]| {
        let f = Zp64::new(p);
        let x = f.to_element(u[0]);
        let y = f.to_element(u[1]);
        let yt = f.pow(&y, 3);
        let numerator = f.add(
            &f.add(&f.pow(&x, 6), &f.mul(&f.to_element(19), &yt)),
            &f.to_element(3),
        );
        Ok(vec![f.from_element(
            &f.mul(&numerator, &f.try_inv(&y).ok_or("pole")?),
        )])
    };
    let shape = Degrees {
        numerator: 6,
        denominator: 1,
        multiplicities: vec![1],
        remaining_denominator: 0,
    };
    let (supports, runs) = discover_support(
        &oracle,
        2,
        &[shape],
        &[Factor::new("y", [(1, vec![0, 1])])],
        &[vec![6, 3]],
        &primes,
        10_000,
        100,
    )
    .unwrap();
    assert_eq!(supports[0], vec![vec![0, 0], vec![0, 3], vec![6, 0]]);
    assert_eq!(runs.len(), 2);
    assert_eq!(runs[0]["max_recurrence_order"], 3);
}

#[test]
fn independently_recovers_two_outputs_with_crossed_unlucky_denominator_pivots() {
    let listed = reconstruction_primes(6);
    let primes = [listed[4], listed[5]];
    let (map, report) = compare(&["x"], &["f", "g"], &[], |p, x| {
        let f = Zp64::new(p);
        primes
            .iter()
            .map(|k| {
                let den = f.add(&f.to_element(k % p), &f.to_element(x[0]));
                Ok(f.from_element(&f.try_inv(&den).ok_or("test pole")?))
            })
            .collect()
    })
    .unwrap();
    let run = &report["dense_total_degree"]["prime_runs"][1];
    assert_eq!(run["outputs_restarted_for_earlier_pivot"], json!(["f"]));
    assert_eq!(run["outputs_skipped_for_later_pivot"], json!(["g"]));
    for (i, p) in primes.iter().enumerate() {
        assert_eq!(
            map["coefficients"][i]["numerator"][0]["coefficient"],
            format!("1/{p}")
        );
    }
}
