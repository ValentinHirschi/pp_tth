//! Symbolica, Numerica and Graphica come from Symbolica's official `community` branch (../SYMBOLICA.md).
//! The series tests do not compile on a kernel without `RationalPolynomial::series`. The lock test fails
//! when a live workspace of this repository resolves a second or an undocumented kernel.
use pp_tth_reduction::{SYMBOLICA_REV, checkpoint::RUSTRED_REV};
use std::{collections::BTreeSet, fs, path::Path};
use symbolica::{domains::integer::IntegerRing, prelude::*};

type Function = RationalPolynomial<IntegerRing, u16>;

/// `f` as a function of eps (index 0) and s (index 1).
fn function(f: Atom) -> Function {
    f.to_rational_polynomial(&Q, &Z, [symbol!("eps"), symbol!("s")])
}

fn known<F: Ring>(s: &Series<F>, orders: std::ops::Range<i64>) -> Vec<Option<F::Element>> {
    orders.map(|k| s.coefficient(k.into())).collect()
}

fn rationals(values: &[(i64, i64)]) -> Vec<Option<Rational>> {
    values.iter().map(|&v| Some(v.into())).collect()
}

#[test]
fn laurent_series_keeps_the_pole_and_states_its_truncation() {
    let f = function(parse!("(1 + 2*eps)/(eps*(1 - 3*eps))"));

    // An absolute depth includes that power; everything above it is unknown, not zero.
    let s: Series<Q> = f.series(0, 0, 2).unwrap();
    assert_eq!(s.get_trailing_exponent(), -1);
    assert_eq!(s.absolute_order(), 3);
    assert_eq!(known(&s, -2..3), rationals(&[(0, 1), (1, 1), (5, 1), (15, 1), (45, 1)]));
    assert_eq!(s.coefficient(3.into()), None);

    // A relative depth counts terms from the pole.
    let s = f.series(0, 0, SeriesDepth::relative(2)).unwrap();
    assert_eq!(s.absolute_order(), 1);
    assert_eq!(known(&s, -1..2), [Some(1.into()), Some(5.into()), None]);

    // A depth below the pole keeps no term but still states what is known.
    let s = f.series(0, 0, -3).unwrap();
    assert!(s.is_zero());
    assert_eq!(s.absolute_order(), -2);

    // Vanishing orders inside the known range are exact zeros.
    let s = function(parse!("1 + eps^2")).series(0, 0, 4).unwrap();
    assert_eq!(known(&s, 0..5), rationals(&[(1, 1), (0, 1), (1, 1), (0, 1), (0, 1)]));
    assert_eq!(s.coefficient(5.into()), None);
}

#[test]
fn laurent_series_handles_shifted_cancelled_and_parametric_poles() {
    // Double pole at eps = 2: 1/(u^2 (3 + u)) with u = eps - 2, also with the denominator kept factorized.
    let f = parse!("1/((eps - 2)^2*(eps + 1))");
    let s = function(f.clone()).series(0, 2, 1).unwrap();
    assert_eq!(known(&s, -3..2), rationals(&[(0, 1), (1, 3), (-1, 9), (1, 27), (-1, 81)]));
    let g: FactorizedRationalPolynomial<IntegerRing, u16> =
        f.to_factorized_rational_polynomial(&Q, &Z, [symbol!("eps"), symbol!("s")]);
    assert_eq!(g.series(0, 2, 1).unwrap(), s);

    // A cancelled factor leaves no pole.
    let s = function(parse!("(eps^2 - eps)/eps")).series(0, 0, 1).unwrap();
    assert_eq!(s.get_trailing_exponent(), 0);
    assert_eq!(known(&s, -1..2), rationals(&[(0, 1), (-1, 1), (1, 1)]));

    // 1/(eps (s - eps)): another active variable must be requested as a parameter.
    let f = function(parse!("1/(eps*(s - eps))"));
    assert!(matches!(f.series(0, 0, 1), Err(SeriesError::NotUnivariateIn(_))));
    let s = f.series_with_parameters(0, &function(Atom::num(0)), 1).unwrap();
    let expected = ["1/s", "1/s^2", "1/s^3"].map(|c| Some(function(parse!(c))));
    assert_eq!(known(&s, -1..2), expected);
    assert_eq!(s.absolute_order(), 2);
}

/// `(name, source)` of every package in a workspace's Cargo.lock.
fn locked(workspace: &str) -> Vec<(String, String)> {
    let path = Path::new(env!("CARGO_MANIFEST_DIR")).join("..").join(workspace).join("Cargo.lock");
    let lock = fs::read_to_string(&path).unwrap_or_else(|e| panic!("{}: {e}", path.display()));
    lock.split("[[package]]")
        .skip(1)
        .map(|package| {
            let field = |key: &str| {
                let value = |l: &str| Some(l.strip_prefix(key)?.strip_prefix(" = ")?.trim_matches('"').to_owned());
                package.lines().find_map(value).unwrap_or_default()
            };
            (field("name"), field("source"))
        })
        .collect()
}

#[test]
fn live_workspaces_lock_one_documented_kernel() {
    const ALL: &[&str] = &["graphica", "numerica", "symbolica"];
    // Not on `community` today; RustFlow does not build with a commit that is (../SYMBOLICA.md).
    const RUSTFLOW: &str = "4b15efef7baa286e41eddf02f72b1088eed0a26b";
    for (workspace, revision, kernel) in [
        ("reduction", SYMBOLICA_REV, ALL),
        ("benchmarks/qqbar-light-s-channel36", SYMBOLICA_REV, ALL),
        ("benchmarks/qqbar-nl1-livered/q44", SYMBOLICA_REV, ALL),
        ("benchmarks/qqbar-nl1-livered/core", SYMBOLICA_REV, &["numerica"]),
        ("benchmarks/qqbar-nl1-livered/finalize", SYMBOLICA_REV, &["numerica"]),
        ("benchmarks/qqbar-nl1-livered/crossline8", SYMBOLICA_REV, &["numerica"]),
        (".", RUSTFLOW, ALL),
        ("benchmarks/qqbar-nl1-livered/lower", RUSTFLOW, ALL),
    ] {
        let source = format!("git+https://github.com/symbolica-dev/symbolica?rev={revision}#{revision}");
        // Every entry with a kernel name, so that a second copy cannot hide behind the first.
        let linked: Vec<_> = locked(workspace).into_iter().filter(|(name, _)| ALL.contains(&name.as_str())).collect();
        let names: BTreeSet<_> = linked.iter().map(|(name, _)| name.as_str()).collect();
        assert_eq!(names, kernel.iter().copied().collect(), "{workspace}: kernel crates");
        assert_eq!(linked.len(), kernel.len(), "{workspace}: more than one kernel copy");
        for (name, found) in &linked {
            assert_eq!(found, &source, "{workspace}: {name}");
        }
    }
}

/// The revision written into checkpoints and tables is the one that is linked.
#[test]
fn recorded_rustred_revision_is_the_locked_one() {
    let source = format!("git+https://github.com/alphal00p/rustred?rev={RUSTRED_REV}#{RUSTRED_REV}");
    let linked: Vec<_> = locked("reduction").into_iter().filter(|(name, _)| name == "rustred").collect();
    assert_eq!(linked, [("rustred".to_owned(), source)]);
}
