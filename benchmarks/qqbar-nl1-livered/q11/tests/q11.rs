// tests: input contract, output shape, odd/even Clifford fit identity via route checks, Taylor vs circle.
const A: &str = "NL1v1 171/11 -13/3 -44/13 -44/9 -67/11 1\n";

#[test]
fn rejects_malformed_inputs() {
    for bad in [
        "NL1v1 171/11 -13/3 -44/13 -44/9 -67/11 1",          // no LF
        "NL1v1 171/11 -13/3 -44/13 -44/9 -67/11 1\n\n",      // extra line
        "NL1v1 171/11 -13/3 -44/13 -44/9 -67/11 2\n",        // orientation
        "NL1v1 342/22 -13/3 -44/13 -44/9 -67/11 1\n",        // not reduced
        "NL1v1 171/11 -13/3 -44/13 -44/9 -67/11\n",          // token count
        "NL1v1 15 -13/3 -44/13 -44/9 -67/11 1\n",            // missing /DEN
        "NL1v1 +171/11 -13/3 -44/13 -44/9 -67/11 1\n",       // plus sign
        "NL1v1 1/1 -13/3 -44/13 -44/9 -67/11 1\n",           // below threshold
        "NL1v0 171/11 -13/3 -44/13 -44/9 -67/11 1\n",        // header
        "NL1v1  171/11 -13/3 -44/13 -44/9 -67/11 1\n",       // double space
    ] {
        assert!(hepkit_q11::check_input(bad).is_err(), "accepted {bad:?}");
        assert!(hepkit_q11::evaluate(bad).is_err(), "evaluate accepted {bad:?}");
    }
    assert!(hepkit_q11::check_input(A).is_ok());
}

#[test]
fn taylor_route_matches_circle_route_cheap_words() {
    // bubbles (n=2), a triangle (n=3) and the soft-subtracted box D126 (n=4) on a coarse grid
    for (id, nq) in [("D148", 12), ("D158", 12), ("D129", 10), ("D126", 10)] {
        let v = hepkit_q11::route_check_word(A, id, nq).unwrap();
        for k in ["rel_vs_circle_r015", "rel_vs_circle_r030", "rel_vs_derivative"] {
            let r = v[k].as_f64().unwrap();
            assert!(r < 1e-8, "{id} {k} {r}");
        }
        assert!(v["circle_zero_orders_rel"].as_f64().unwrap() < 1e-8, "{id} zero orders");
    }
}
