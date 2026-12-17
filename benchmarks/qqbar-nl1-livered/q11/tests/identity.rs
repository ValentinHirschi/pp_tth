// fork sr25-LL: P1 identity regression. The released gate demanded 11 distinct event-dependent Y matrices and failed
// on every physical event with s35 = s45 (t13 + t23 = t14 + t24), where D148 {g,B} and D158 {g,D} share Y exactly.
use serde_json::Value;

const A: &str = "NL1v1 171/11 -13/3 -44/13 -44/9 -67/11 1\n";
const B: &str = "NL1v1 3431/220 -841/192 -603/182 -119/24 -5327/880 1\n";
// coincident (t13 + t23 = t14 + t24), generic asymmetric, both orientations; the first is the DD1 bridge event line
const COINC: [&str; 6] = [
    "NL1v1 16/1 -5/1 -7/2 -4/1 -11/2 1\n",
    "NL1v1 16/1 -5/1 -7/2 -4/1 -11/2 -1\n",
    "NL1v1 15/1 -9/2 -3/1 -7/2 -5/1 1\n",
    "NL1v1 21/1 -27/4 -9/2 -5/1 -29/4 -1\n",
    "NL1v1 21/1 -27/4 -9/2 -5/1 -29/4 1\n",
    "NL1v1 16/1 -4999/1000 -3499/1000 -4/1 -11/2 1\n",
];
// off the hypersurface
const OFF: [&str; 5] = [A, B, "NL1v1 17/1 -11/2 -7/2 -9/2 -6/1 1\n", "NL1v1 16/1 -50001/10000 -7/2 -4/1 -11/2 1\n", "NL1v1 16/1 -49999/10000 -7/2 -4/1 -11/2 -1\n"];

fn id(ev: &str) -> Value {
    hepkit_q11::identity_check(ev).unwrap()
}

#[test]
fn coincident_events_pass_with_typed_mirror_coincidence() {
    for ev in COINC {
        let v = id(ev);
        assert_eq!(v["pass"], true, "{ev:?} {v}");
        assert_eq!(v["s35_eq_s45"], true, "{ev:?}");
        assert_eq!(v["legacy_distinct_Y"], 10, "{ev:?}: legacy gate would fail");
        assert_eq!(v["legacy_pass"], false);
        let c = v["kinematic_coincidence"].as_array().unwrap();
        assert_eq!(c.len(), 1, "{ev:?} {v}");
        assert_eq!(c[0]["pair"], serde_json::json!(["D158", "D148"]));
        assert_eq!(c[0]["declared_mirror_pair"], true);
    }
}

#[test]
fn off_hypersurface_events_unchanged() {
    for ev in OFF {
        let v = id(ev);
        assert_eq!(v["pass"], true, "{ev:?} {v}");
        assert_eq!(v["s35_eq_s45"], false);
        assert_eq!(v["legacy_distinct_Y"], 11);
        assert_eq!(v["legacy_pass"], true);
        assert!(v["kinematic_coincidence"].as_array().unwrap().is_empty());
    }
}

#[test]
fn identity_mutants_are_detected() {
    for ev in [A, COINC[0], COINC[3]] {
        let m = hepkit_q11::identity_mutants(ev).unwrap();
        assert_eq!(m["unmodified"], true, "{ev:?}");
        let mut n = 0;
        for (k, v) in m.as_object().unwrap() {
            if k != "unmodified" {
                assert_eq!(*v, false, "{ev:?}: mutant {k} not detected");
                n += 1;
            }
        }
        assert_eq!(n, 13);
    }
}

#[test]
fn identity_checks_are_kind_and_mirror_aware() {
    // sr27-BB optional guards: kind swap, double self-mirror, reordered duplicate set, repeated propagator, record kind
    let m = hepkit_q11::identity_mutants(COINC[0]).unwrap();
    for k in ["M8_kind_swap", "M9_double_self_mirror", "M10_reordered_duplicate_set", "M11_repeated_propagator", "M12_record_kind"] {
        assert_eq!(m[k], false, "{k} not detected: {m}");
    }
}
