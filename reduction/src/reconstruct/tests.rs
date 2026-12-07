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
