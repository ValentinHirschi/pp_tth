//! Cheap gates: strict input grammar, refusals, event hash, realization and orientation (no masters).
use qqlive_lower::event::{parse_line, realize, sha256_hex};

const A: &str = "NL1v1 171/11 -13/3 -44/13 -44/9 -67/11 1\n";
const B: &str = "NL1v1 3431/220 -841/192 -603/182 -119/24 -5327/880 1\n";

#[test]
fn accepts_contract_events_and_hashes_full_line() {
    for l in [A, B] {
        let ev = parse_line(l).expect("valid");
        assert_eq!(ev.line_sha256, sha256_hex(l.as_bytes()));
        assert_eq!(ev.orientation, 1);
    }
}

#[test]
fn refusals() {
    let bad = [
        ("NL1v1 171/11 -13/3 -44/13 -44/9 -67/11 1", "no LF"),
        ("NL1v1 171/11 -13/3 -44/13 -44/9 -67/11 1\n\n", "two LF"),
        ("NL1v1 171/11 -13/3 -44/13 -44/9 -67/11 1\r\n", "CR"),
        ("NL1v1  171/11 -13/3 -44/13 -44/9 -67/11 1\n", "double space"),
        ("NL1v2 171/11 -13/3 -44/13 -44/9 -67/11 1\n", "tag"),
        ("NL1v1 342/22 -13/3 -44/13 -44/9 -67/11 1\n", "unreduced"),
        ("NL1v1 171/11 -13/3 -44/13 -44/9 -67/11 0\n", "orientation"),
        ("NL1v1 171/11 -13/3 -44/13 -44/9 -67/11 +1\n", "orientation plus"),
        ("NL1v1 +171/11 -13/3 -44/13 -44/9 -67/11 1\n", "plus sign"),
        ("NL1v1 171/-11 -13/3 -44/13 -44/9 -67/11 1\n", "negative denominator"),
        ("NL1v1 171/011 -13/3 -44/13 -44/9 -67/11 1\n", "leading zero"),
        ("NL1v1 171/11 -13/3 -44/13 -44/9 -67/11\n", "six tokens"),
        ("NL1v1 15.5 -13/3 -44/13 -44/9 -67/11 1\n", "decimal"),
        ("NL1v1 171 -13/3 -44/13 -44/9 -67/11 1\n", "missing /1"),
        ("NL1v1 7/2 -13/3 -44/13 -44/9 -67/11 1\n", "s below threshold"),
        ("NL1v1 171/11 13/3 -44/13 -44/9 -67/11 1\n", "positive t"),
        ("NL1v1 171/11 0/1 -44/13 -44/9 -67/11 1\n", "zero t"),
        ("NL1v1 171/11 -0/1 -44/13 -44/9 -67/11 1\n", "minus zero"),
        ("NL1v1 171/11 -13/3 -44/13 -44/9 -67/11 1\u{00a0}\n", "non-ASCII"),
        ("NL1v1 171/11 -13/0 -44/13 -44/9 -67/11 1\n", "zero denominator"),
        ("NL1v1 171/11 -1/1000 -44/13 -44/9 -67/11 1\n", "unphysical Gram"),
    ];
    for (l, why) in bad {
        assert!(parse_line(l).is_err(), "accepted: {why}");
    }
}

#[test]
fn realization_matches_exact_chart_and_orientation() {
    for l in [A, B, "NL1v1 171/11 -13/3 -44/13 -44/9 -67/11 -1\n"] {
        let ev = parse_line(l).unwrap();
        let r = realize(&ev).unwrap();
        assert_eq!(r.det_sign_binary64, ev.orientation);
        assert!(r.chart_offsets.iter().all(|x| x.abs() < 1e-14), "{:?}", r.chart_offsets);
        assert!(r.hp_chart_offsets.iter().all(|x| x.abs() < 1e-60), "{:?}", r.hp_chart_offsets);
        assert!(r.max_shell_rel_hp < 1e-60 && r.max_conservation_rel_hp < 1e-60);
    }
}
