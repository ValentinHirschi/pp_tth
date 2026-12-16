//! Regression tests for famid_portable. Every mutation is generated in Rust, re-encoded, RE-HASHED (manifest file
//! digests and content seal recomputed) and RE-PINNED (test-supplied input pins recomputed from the mutated files), so
//! integrity passes and the named deeper layer must catch it; `release_pins_reject_resealed_mutation` shows that the
//! compiled release pins refuse the same resealed bytes. Mutations of RR cells also recompute the probe residues of the
//! touched cells with the same Symbolica Zp64 arithmetic, so the probe layer stays green and only the projection /
//! exact layers can see the change. All value changes use Symbolica arithmetic (Rational, polynomials, Zp64); Rust
//! only moves, indexes and re-encodes data.
use famid_portable::*;
use std::collections::BTreeMap;
use std::sync::OnceLock;
use symbolica::domains::finite_field::{FiniteFieldCore, Zp64};
use symbolica::domains::rational::Rational;
use symbolica::domains::{Ring, RingOps};

struct Fx { manifest: J, files: BTreeMap<String, Vec<u8>>, manifest_bytes: Vec<u8>, vals: BTreeMap<String, J> }
fn fx() -> &'static Fx {
    static F: OnceLock<Fx> = OnceLock::new();
    F.get_or_init(|| {
        let dir = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("fixture");
        let (mb, files) = read_fixture_dir(&dir).expect("fixture");
        let manifest = parse_json(&mb, "manifest").unwrap();
        let mut vals = BTreeMap::new();
        for (n, b) in &files {
            let raw = if n.ends_with(".br") { brotli_decode(b).unwrap() } else { b.strip_suffix(b"\n").unwrap().to_vec() };
            vals.insert(n.clone(), parse_json(&raw, n).unwrap());
        }
        Fx { manifest, files, manifest_bytes: mb, vals }
    })
}
fn at<'a>(v: &'a mut J, path: &str) -> &'a mut J {
    let mut cur = v;
    for p in path.split('.') {
        cur = match cur {
            J::Obj(o) => &mut o.iter_mut().find(|(k, _)| k == p).unwrap_or_else(|| panic!("key {p}")).1,
            J::Arr(a) => &mut a[p.parse::<usize>().unwrap()],
            _ => panic!("path {p}"),
        };
    }
    cur
}
fn rd<'a>(v: &'a J, path: &str) -> &'a J {
    let mut cur = v;
    for p in path.split('.') {
        cur = match cur { J::Obj(o) => &o.iter().find(|(k, _)| k == p).unwrap().1, J::Arr(a) => &a[p.parse::<usize>().unwrap()], _ => panic!() };
    }
    cur
}
/// Re-encode, reseal and return (manifest bytes, files, recomputed pins) for a mutated fixture.
fn pack(vals: &BTreeMap<String, J>, edit_manifest: impl FnOnce(&mut J)) -> (Vec<u8>, BTreeMap<String, Vec<u8>>, Pins) {
    let mut files = BTreeMap::new(); let mut decoded = BTreeMap::new();
    for (n, v) in vals { let (b, raw) = encode_file(n, v, 1); decoded.insert(n.clone(), sha_hex(&raw)); files.insert(n.clone(), b); }
    let mut m = fx().manifest.clone();
    edit_manifest(&mut m);
    reseal(&mut m, &files).unwrap();
    let pins = Pins { manifest_content: content_seal(&m), decoded, rr_coefficients: compact_sha(rd(&vals["rr.json.br"], "coefficients"), false), release: false };
    ((compact_string(&m, true) + "\n").into_bytes(), files, pins)
}
fn run(vals: BTreeMap<String, J>) -> Report { let (mb, files, pins) = pack(&vals, |_| {}); verify_bytes_with(&mb, &files, &pins) }
fn mutate(f: impl FnOnce(&mut BTreeMap<String, J>)) -> Report { let mut v = fx().vals.clone(); f(&mut v); run(v) }
fn mutate_manifest(f: impl FnOnce(&mut J)) -> Report { let v = fx().vals.clone(); let (mb, files, pins) = pack(&v, f); verify_bytes_with(&mb, &files, &pins) }
/// Symbolica negation of a rational literal.
fn neg(x: &str) -> String { (rat(x, "neg").unwrap() * &Rational::from(-1)).to_string() }
/// Symbolica Zp64 decrement of a residue: (x - 1) mod p.
fn zp_dec(x: i64, p: u64) -> i64 { let f = Zp64::new(p); let e = f.to_element(x as u64); f.from_element(&f.sub(&e, &f.one())) as i64 }
fn expect(rep: &Report, must: &[i32], must_not: &[i32]) {
    let c = rep.codes();
    assert!(rep.code() != 0, "mutation passed");
    for m in must { assert!(c.contains(m), "expected code {m} in {c:?}: {:?}", rep.failures); }
    for m in must_not { assert!(!c.contains(m), "code {m} unexpectedly in {c:?}: {:?}", rep.failures); }
}
fn s(v: &J) -> String { match v { J::Str(s) => s.clone(), _ => panic!("string") } }
fn i(v: &J) -> i64 { match v { J::Int(i) => *i, _ => panic!("int") } }
fn len(v: &J) -> usize { match v { J::Arr(a) => a.len(), _ => panic!("arr") } }
fn poly_of(v: &J) -> Poly { let x = var(); poly_from(match v { J::Arr(a) => a.iter().map(|c| rat(&s(c), "t").unwrap()).collect(), _ => panic!() }, &x) }
fn jpoly(p: &Poly) -> J { if p.is_zero() { jarr(vec![jstr("0")]) } else { jarr(p.coefficients().iter().map(|c| J::Str(c.to_string())).collect()) } }
/// Recompute the probe residues of the given RR cells (Symbolica Zp64), keeping the probe layer consistent.
fn refresh(v: &mut BTreeMap<String, J>, cells: &[(usize, usize)]) {
    for &(t, j) in cells {
        let cell = rd(&v["rr.json.br"], &format!("coefficients.{t}.{j}")).clone();
        let (n, d) = (poly_of(rd(&cell, "0")), poly_of(rd(&cell, "1")));
        for k in 0..3 {
            let pr = i(rd(&v["probes.json.br"], &format!("probes.{k}.prime"))) as u64;
            let dv = rat(&s(rd(&v["probes.json.br"], &format!("probes.{k}.d"))), "d").unwrap();
            let r = cell_residue(&n, &d, &dv, &Zp64::new(pr)).expect("pole");
            *at(v.get_mut("probes.json.br").unwrap(), &format!("probes.{k}.residues.{t}.{j}")) = J::Int(r as i64);
        }
    }
}
fn d3009_index() -> Vec<usize> { match rd(&fx().vals["signed.json.br"], "graphs.D3009.union_index") { J::Arr(a) => a.iter().map(|x| i(x) as usize).collect(), _ => panic!() } }
fn d3009_triple(w: usize) -> Vec<Rational> { match rd(&fx().vals["signed.json.br"], &format!("graphs.D3009.imag_coefficients.{w}")) { J::Arr(a) => a.iter().map(|x| rat(&s(x), "c").unwrap()).collect(), _ => panic!() } }
fn master_col(vector: &J) -> usize { match rd(&fx().vals["rr.json.br"], "masters") { J::Arr(a) => a.iter().position(|m| m == vector).unwrap(), _ => panic!() } }
fn active_cols() -> Vec<usize> { (0..N_ACTIVE).map(|k| master_col(rd(&fx().vals["reference.json"], &format!("active.{k}.vector")))).collect() }
fn zero_cols() -> Vec<usize> {
    let act = active_cols();
    (0..N_MASTERS).filter(|j| !act.contains(j)).collect()
}
fn cell_is_zero(t: usize, j: usize) -> bool { poly_of(rd(&fx().vals["rr.json.br"], &format!("coefficients.{t}.{j}.0"))).is_zero() }
/// D3009 word with all three Born entries nonzero, and its parent row.
fn full_word() -> (usize, usize) {
    let idx = d3009_index();
    let w = (0..N_D3009).find(|w| d3009_triple(*w).iter().all(|c| !c.is_zero())).unwrap();
    (w, idx[w])
}
/// Add delta(eps) / C_w(eps) to RR cell (t, j) so that the D3009 projection of column j changes by exactly delta(eps).
fn add_to_projection(v: &mut BTreeMap<String, J>, w: usize, t: usize, j: usize, delta_num: Poly, delta_den: Poly) {
    let x = var();
    let eps_d = poly_from(vec![Rational::from(2), Rational::new(symbolica::domains::integer::Integer::from(-1i64), symbolica::domains::integer::Integer::from(2u64))], &x);
    let subst = |p: &Poly| { let mut r = eps_d.zero(); for c in p.coefficients().iter().rev() { r = r * &eps_d + eps_d.constant(c.clone()); } r };
    let cw = subst(&poly_from(d3009_triple(w), &x));
    let (dn, dd) = (subst(&delta_num), subst(&delta_den));
    let cell = rd(&v["rr.json.br"], &format!("coefficients.{t}.{j}")).clone();
    let (n, d) = (poly_of(rd(&cell, "0")), poly_of(rd(&cell, "1")));
    // n/d + dn/(dd cw) = (n dd cw + dn d) / (d dd cw)
    let num = n * &dd * &cw + dn * &d;
    let den = d * &dd * &cw;
    *at(v.get_mut("rr.json.br").unwrap(), &format!("coefficients.{t}.{j}")) = jarr(vec![jpoly(&num), jpoly(&den)]);
    let c = compact_sha(rd(&v["rr.json.br"], "coefficients"), false);
    *at(v.get_mut("rr.json.br").unwrap(), "coefficients_compact_sha256") = J::Str(c);
    refresh(v, &[(t, j)]);
}
fn eps_pow(k: i64) -> (Poly, Poly) {
    let x = var();
    let mono = |e: usize| { let mut c = vec![Rational::zero(); e + 1]; c[e] = Rational::from(1); poly_from(c, &x) };
    if k >= 0 { (mono(k as usize), mono(0)) } else { (mono(0), mono((-k) as usize)) }
}
fn rehash_rr(v: &mut BTreeMap<String, J>) {
    let c = compact_sha(rd(&v["rr.json.br"], "coefficients"), false);
    *at(v.get_mut("rr.json.br").unwrap(), "coefficients_compact_sha256") = J::Str(c);
}

// ------------------------------------------------------------------ positive replay
#[test]
fn positive_full_replay() {
    let f = fx();
    let rep = verify_bytes(&f.manifest_bytes, &f.files);
    assert_eq!(rep.code(), 0, "{:?}", rep.failures);
    let v = rep.to_json();
    assert_eq!(v["probe_cells"]["checks"], 82200);
    for p in v["probe_cells"]["per_probe"].as_array().unwrap() {
        assert_eq!(p["cells_equal"], 27400); assert_eq!(p["poles"], 0); assert_eq!(p["nonzero_residue_cells"], 5275);
        assert!(p["shifted_d_control_cells_differ"].as_u64().unwrap() > 0);
    }
    for p in v["modular_projections"].as_array().unwrap() {
        assert_eq!(p["D1314"]["nonzero_projected_masters"], 50); assert_eq!(p["D3009"]["nonzero_projected_masters"], 23);
        assert_eq!(p["D3009_vs_reference_columns_equal"], 50);
    }
    let e = &v["exact_D3009"];
    assert_eq!(e["nonzero_columns"], 23); assert_eq!(e["active_present"], 23);
    assert_eq!(e["present_zero_columns"], 27); assert_eq!(e["absent_structural"], 44); assert_eq!(e["structural_zero_total"], 71);
    for k in ["valuation", "tier0", "tier1", "tier2", "H4", "H5"] { assert_eq!(e["tally_pass_fail"][k], serde_json::json!([23, 0]), "{k}"); }
    for m in e["per_master"].as_array().unwrap() { assert_eq!(m["tier1_ok"], 4); assert_eq!(m["tier2_ok"], 8); assert_eq!(m["tier2_bad_reduction"], 0); }
    assert_eq!(v["signed"]["D1314"]["imaginary"], 1346); assert_eq!(v["signed"]["D3009"]["zero"], 128);
    assert_eq!(v["rr"]["nonzero_cells"], 5275);
    // corrected E6 contract and compiled context
    assert_eq!(v["rr"]["targets_with_negative_isp_tail"], 167); assert_eq!(v["rr"]["master_target_overlaps"], 30);
    assert_eq!(v["signed"]["D3009"]["selected_words_with_isp_tail"], 62);
    assert_eq!(v["signed"]["D1314_words_sha256_compact"], D1314_WORDS_SHA);
    assert_eq!(v["reference"]["union_sha256_compact"], UNION_SHA);
    assert_eq!(v["rr"]["coefficients_compact_sha256"], RELEASE_RR_COEFF_SHA);
    assert_eq!(v["chart_source_gram_unordered_pairs_once"], 10);
    assert_eq!(v["layers_skipped"], serde_json::json!({}));
    assert_eq!(v["input_pins"], "compiled release pins");
    assert_eq!(v["exact_D3009"]["laurent_witness_shared_by_H4_H5"], true);
    assert_eq!(v["fixture_content_sha256"], RELEASE_MANIFEST_CONTENT_SHA);
}
#[test]
fn reencode_roundtrip_is_identity() {
    // compact sorted normal form: decoding and re-encoding reproduces the decoded digests of every file
    let f = fx();
    for (n, v) in &f.vals {
        let (_, raw) = encode_file(n, v, 1);
        let e = get(get(&f.manifest, "files", "m").unwrap(), n, "m").unwrap(); // file names contain '.', no dotted path
        assert_eq!(sha_hex(&raw), s(get(e, "decoded_sha256", "m").unwrap()), "{n}");
    }
}

// ------------------------------------------------------------------ integrity (no re-hash)
#[test]
fn integrity_flipped_byte_missing_and_extra_file() {
    let f = fx();
    let mut files = f.files.clone();
    let b = files.get_mut("rr.json.br").unwrap(); let k = b.len() / 2; b[k] ^= 1;
    assert_eq!(verify_bytes(&f.manifest_bytes, &files).code(), 10);
    let mut files = f.files.clone(); files.remove("probes.json.br");
    assert_eq!(verify_bytes(&f.manifest_bytes, &files).code(), 10);
    let mut files = f.files.clone(); files.insert("extra.json".into(), b"{}\n".to_vec());
    assert_eq!(verify_bytes(&f.manifest_bytes, &files).code(), 10);
    let mut m = f.manifest_bytes.clone(); let k = m.len() - 10; m[k] = if m[k] == b'0' { b'1' } else { b'0' };
    assert!(matches!(verify_bytes(&m, &f.files).code(), 10 | 20));
}

// ------------------------------------------------------------------ event and chart
#[test]
fn event_gram_plus_one_ulp() {
    let r = mutate(|v| {
        let g = rat(&s(rd(&v["event.json"], "gram.2.3")), "g").unwrap();
        let g2 = g.clone() + &ulp(&g).unwrap();
        *at(v.get_mut("event.json").unwrap(), "gram.2.3") = J::Str(g2.to_string());
        *at(v.get_mut("event.json").unwrap(), "gram.3.2") = J::Str(g2.to_string());
    });
    expect(&r, &[21], &[]);
}
#[test]
fn event_mt_changed() {
    let r = mutate(|v| { *at(v.get_mut("event.json").unwrap(), "m_t_GeV_binary64") = jstr("3048725841497295/17592186044416"); });
    expect(&r, &[21], &[]);
}
#[test]
fn event_invariants_swapped() {
    let r = mutate(|v| {
        let e = v.get_mut("event.json").unwrap();
        let (a, b) = (rd(e, "invariants_binary64.2").clone(), rd(e, "invariants_binary64.3").clone());
        *at(e, "invariants_binary64.2") = b; *at(e, "invariants_binary64.3") = a;
    });
    expect(&r, &[21], &[]);
}
#[test]
fn event_source_gram_disagrees() {
    let r = mutate(|v| {
        let src = s(rd(&v["chart.json"], "source"));
        let g = s(rd(&v["event.json"], "gram.2.3"));
        assert!(src.contains(&format!("gram(t,tb,{g})")));
        let src = src.replace(&format!("gram(t,tb,{g})"), "gram(t,tb,1)");
        *at(v.get_mut("chart.json").unwrap(), "source") = J::Str(src);
    });
    expect(&r, &[21], &[]);
}
#[test]
fn chart_lines_swapped() {
    let r = mutate(|v| {
        let c = v.get_mut("chart.json").unwrap();
        let (a, b) = (rd(c, "lines.0").clone(), rd(c, "lines.1").clone());
        *at(c, "lines.0") = b; *at(c, "lines.1") = a;
    });
    expect(&r, &[22], &[]);
}
#[test]
fn chart_line_expr_and_coeff_consistently_changed() {
    // change both bundled expr and coeff of R2 consistently: the chart source prop(...) still disagrees
    let r = mutate(|v| {
        let c = v.get_mut("chart.json").unwrap();
        *at(c, "lines.1.coeff.3") = J::Int(-1);
        *at(c, "lines.1.expr") = jstr("(l-p1-p2)^2");
    });
    expect(&r, &[22], &[]);
}
#[test]
fn chart_label_missing_power_and_id() {
    expect(&mutate(|v| { if let J::Obj(o) = at(v.get_mut("chart.json").unwrap(), "lines.4") { o.retain(|(k, _)| k != "label"); } }), &[20], &[]);
    expect(&mutate(|v| { *at(v.get_mut("chart.json").unwrap(), "lines.8.template_power") = J::Int(1); }), &[22], &[]);
    expect(&mutate(|v| { *at(v.get_mut("chart.json").unwrap(), "graphs.D3009.stable_id") = jstr("9ef4f27c44433e6adc7fc13bd50c3ae4"); }), &[22], &[]);
    expect(&mutate(|v| { *at(v.get_mut("chart.json").unwrap(), "graphs.D1314.powers.0") = J::Int(0); }), &[22], &[]);
}

// ------------------------------------------------------------------ signed sidecars
#[test]
fn signed_d3009_sign_flip() {
    let (w, _) = full_word();
    let r = mutate(|v| { let p = format!("graphs.D3009.imag_coefficients.{w}.1"); let x = s(rd(&v["signed.json.br"], &p)); *at(v.get_mut("signed.json.br").unwrap(), &p) = J::Str(neg(&x)); });
    expect(&r, &[30, 70, 81], &[80]);
}
#[test]
fn signed_d3009_born_scale_x2() {
    let (w, _) = full_word();
    let r = mutate(|v| { for k in 0..3 { let p = format!("graphs.D3009.imag_coefficients.{w}.{k}"); let x = rat(&s(rd(&v["signed.json.br"], &p)), "c").unwrap() * &Rational::from(2); *at(v.get_mut("signed.json.br").unwrap(), &p) = J::Str(x.to_string()); } });
    expect(&r, &[30, 70, 81], &[80]);
}
#[test]
fn signed_d3009_words_swapped() {
    let r = mutate(|v| {
        let g = at(v.get_mut("signed.json.br").unwrap(), "graphs.D3009");
        for key in ["ordered_words", "union_index", "imag_coefficients"] {
            let (a, b) = (rd(g, &format!("{key}.3")).clone(), rd(g, &format!("{key}.4")).clone());
            *at(g, &format!("{key}.3")) = b; *at(g, &format!("{key}.4")) = a;
        }
    });
    expect(&r, &[30], &[]);
}
#[test]
fn signed_d3009_triples_swapped_only() {
    let r = mutate(|v| {
        let g = at(v.get_mut("signed.json.br").unwrap(), "graphs.D3009");
        let (a, b) = (rd(g, "imag_coefficients.3").clone(), rd(g, "imag_coefficients.5").clone());
        *at(g, "imag_coefficients.3") = b; *at(g, "imag_coefficients.5") = a;
    });
    expect(&r, &[30, 70, 81], &[80]);
}
#[test]
fn signed_d3009_missing_row_and_phase() {
    let r = mutate(|v| {
        let g = at(v.get_mut("signed.json.br").unwrap(), "graphs.D3009");
        for key in ["ordered_words", "union_index", "imag_coefficients"] { if let J::Arr(a) = at(g, key) { a.remove(17); } }
    });
    expect(&r, &[35], &[]);
    // an imaginary marker inside a rational q-string is a SYNTAX rejection only (the schema cannot express a real
    // entry); actual phase/convention changes are tested in `convention_and_phase_changes`
    let (w, _) = full_word();
    let r = mutate(|v| { let p = format!("graphs.D3009.imag_coefficients.{w}.0"); let x = s(rd(&v["signed.json.br"], &p)); *at(v.get_mut("signed.json.br").unwrap(), &p) = J::Str(format!("{x}*I")); });
    expect(&r, &[30], &[]);
}
#[test]
fn signed_parent_ordinal_shift() {
    let r = mutate(|v| { let p = "graphs.D3009.union_index.10"; let k = i(rd(&v["signed.json.br"], p)); *at(v.get_mut("signed.json.br").unwrap(), p) = J::Int(k + 1); });
    expect(&r, &[30], &[]);
}

// ------------------------------------------------------------------ RR (consistent probe residues)
#[test]
fn rr_cell_scale_x2_consistent() {
    let (_, t) = full_word();
    let j = *active_cols().iter().find(|j| !cell_is_zero(t, **j)).unwrap();
    let r = mutate(|v| {
        let p = format!("coefficients.{t}.{j}.0");
        let n = poly_of(rd(&v["rr.json.br"], &p)) * &poly_from(vec![Rational::from(2)], &var());
        *at(v.get_mut("rr.json.br").unwrap(), &p) = jpoly(&n);
        rehash_rr(v); refresh(v, &[(t, j)]);
    });
    expect(&r, &[70, 81], &[80, 30]);
}
#[test]
fn rr_cell_scale_x2_residues_stale() {
    let (_, t) = full_word();
    let j = *active_cols().iter().find(|j| !cell_is_zero(t, **j)).unwrap();
    let r = mutate(|v| {
        let p = format!("coefficients.{t}.{j}.0");
        let n = poly_of(rd(&v["rr.json.br"], &p)) * &poly_from(vec![Rational::from(2)], &var());
        *at(v.get_mut("rr.json.br").unwrap(), &p) = jpoly(&n);
        rehash_rr(v);
    });
    expect(&r, &[80, 70], &[]);
}
#[test]
fn rr_cell_sign_flip_consistent() {
    let (_, t) = full_word();
    let j = *active_cols().iter().find(|j| !cell_is_zero(t, **j)).unwrap();
    let r = mutate(|v| {
        let p = format!("coefficients.{t}.{j}.0");
        let n = poly_of(rd(&v["rr.json.br"], &p)) * &poly_from(vec![Rational::from(-1)], &var());
        *at(v.get_mut("rr.json.br").unwrap(), &p) = jpoly(&n);
        rehash_rr(v); refresh(v, &[(t, j)]);
    });
    expect(&r, &[70, 81], &[80]);
}
#[test]
fn rr_rows_swapped_consistent() {
    let idx = d3009_index();
    let (t1, t2) = (idx[3], idx[9]);
    let r = mutate(|v| {
        let rr = v.get_mut("rr.json.br").unwrap();
        let (a, b) = (rd(rr, &format!("coefficients.{t1}")).clone(), rd(rr, &format!("coefficients.{t2}")).clone());
        *at(rr, &format!("coefficients.{t1}")) = b; *at(rr, &format!("coefficients.{t2}")) = a;
        rehash_rr(v);
        let cells: Vec<(usize, usize)> = (0..N_MASTERS).flat_map(|j| [(t1, j), (t2, j)]).collect();
        refresh(v, &cells);
    });
    expect(&r, &[70, 81], &[80]);
}
#[test]
fn rr_alias_and_outside_union_and_missing_row() {
    expect(&mutate(|v| { let m = rd(&v["rr.json.br"], "masters.0").clone(); *at(v.get_mut("rr.json.br").unwrap(), "masters.1") = m; }), &[40], &[]);
    expect(&mutate(|v| { *at(v.get_mut("rr.json.br").unwrap(), "masters.5") = jarr([3, 3, 3, 3, 3, 3, 3, 3, 0, 0, 0].iter().map(|x| J::Int(*x)).collect()); }), &[40], &[]);
    expect(&mutate(|v| {
        let rr = v.get_mut("rr.json.br").unwrap();
        if let J::Arr(a) = at(rr, "targets") { a.pop(); }
        if let J::Arr(a) = at(rr, "coefficients") { a.pop(); }
        rehash_rr(v);
    }), &[35], &[]);
}
#[test]
fn zero_leak_consistent() {
    let idx = d3009_index();
    let (w, t) = full_word();
    let _ = w;
    let j = *zero_cols().iter().find(|j| cell_is_zero(t, **j)).expect("a zero cell in a present-zero column");
    let _ = idx;
    let r = mutate(|v| {
        *at(v.get_mut("rr.json.br").unwrap(), &format!("coefficients.{t}.{j}")) = jarr(vec![jarr(vec![jstr("1")]), jarr(vec![jstr("1")])]);
        rehash_rr(v); refresh(v, &[(t, j)]);
    });
    expect(&r, &[50, 81], &[80, 55]);
}
#[test]
fn missing_active_consistent() {
    let idx = d3009_index();
    let j = active_cols()[0];
    let r = mutate(|v| {
        let mut cells = vec![];
        for t in &idx { *at(v.get_mut("rr.json.br").unwrap(), &format!("coefficients.{t}.{j}")) = jarr(vec![jarr(vec![jstr("0")]), jarr(vec![jstr("1")])]); cells.push((*t, j)); }
        rehash_rr(v); refresh(v, &cells);
    });
    expect(&r, &[55, 81], &[80, 50]);
}
#[test]
fn laurent_windows_discriminate() {
    let (w, t) = full_word();
    let j = active_cols()[2];
    // eps^6: exact tiers fail, both Laurent windows pass
    let (n, d) = eps_pow(6);
    let r = mutate(|v| add_to_projection(v, w, t, j, n, d));
    expect(&r, &[70, 71, 72, 81], &[60, 73, 74, 80]);
    // eps^5: fails the exact and modular tiers; among the Laurent windows only H5 fails, H4 passes
    let (n, d) = eps_pow(5);
    let r = mutate(|v| add_to_projection(v, w, t, j, n, d));
    expect(&r, &[70, 74, 81], &[60, 73, 80]);
    // eps^-8: leading valuation fails
    let (n, d) = eps_pow(-8);
    let r = mutate(|v| add_to_projection(v, w, t, j, n, d));
    expect(&r, &[60, 70, 73, 81], &[80]);
}

// ------------------------------------------------------------------ probes
#[test]
fn probe_d_residue_label_prime() {
    expect(&mutate(|v| { *at(v.get_mut("probes.json.br").unwrap(), "probes.0.d") = jstr("2719/614"); }), &[20], &[80, 81]);
    let (_, t) = full_word();
    let j = *active_cols().iter().find(|j| !cell_is_zero(t, **j)).unwrap();
    expect(&mutate(|v| {
        let p = format!("probes.1.residues.{t}.{j}"); let x = i(rd(&v["probes.json.br"], &p)); let pr = i(rd(&v["probes.json.br"], "probes.1.prime")) as u64;
        *at(v.get_mut("probes.json.br").unwrap(), &p) = J::Int(zp_dec(x, pr));
    }), &[80, 81], &[]);
    expect(&mutate(|v| { if let J::Obj(o) = at(v.get_mut("probes.json.br").unwrap(), "probes.2") { o.retain(|(k, _)| k != "label"); } }), &[20], &[]);
    expect(&mutate(|v| {
        let p = v.get_mut("probes.json.br").unwrap();
        let (a, b) = (rd(p, "probes.0.prime").clone(), rd(p, "probes.1.prime").clone());
        *at(p, "probes.0.prime") = b; *at(p, "probes.1.prime") = a;
    }), &[20], &[80, 81]);
    expect(&mutate(|v| { if let J::Arr(a) = at(v.get_mut("probes.json.br").unwrap(), "probes") { a.pop(); } }), &[35], &[80, 81]);
}

// ------------------------------------------------------------------ public reference
#[test]
fn reference_tamper_refused() {
    expect(&mutate(|v| { let x = s(rd(&v["reference.json"], "active.0.P.0")); *at(v.get_mut("reference.json").unwrap(), "active.0.P.0") = J::Str(neg(&x)); }), &[20], &[]);
    expect(&mutate(|v| { if let J::Obj(o) = at(v.get_mut("reference.json").unwrap(), "laurent_depths") { o.retain(|(k, _)| k != "H5_plus1_order"); } }), &[20], &[]);
    expect(&mutate(|v| { if let J::Arr(a) = at(v.get_mut("reference.json").unwrap(), "structural_zero_union_indices") { a.pop(); } }), &[20], &[]);
    expect(&mutate(|v| { *at(v.get_mut("reference.json").unwrap(), "challenges.tier2_primes.0") = J::Int(4611686018427333823); }), &[20], &[]);
    let n = len(rd(&fx().vals["reference.json"], "union_vectors"));
    assert_eq!(n, 94);
}

// ------------------------------------------------------------------ helpers
#[test]
fn binary64_and_ulp_helpers() {
    assert!(is_binary64(&rat("3048725841497293/17592186044416", "t").unwrap()));
    assert!(!is_binary64(&rat("1733/10", "t").unwrap()));
    assert!(!is_binary64(&rat("18014398509481985/2", "t").unwrap())); // 2^54+1 over 2: 54-bit significand
    assert_eq!(ulp(&rat("1", "t").unwrap()), Some(rat("1/4503599627370496", "t").unwrap()));
    assert_eq!(sha_hex(b"abc"), "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad");
    assert!(rat_ok("-3/4") && !rat_ok("+3") && !rat_ok("03") && !rat_ok("3/0") && !rat_ok("-0"));
}

// ------------------------------------------------------------------ corrective log 2026-12-16: release pins and context
#[test]
fn release_pins_reject_resealed_mutation() {
    // the same resealed Gram mutation that reaches layer 21 with test pins is refused at 10 by the compiled pins
    let mut v = fx().vals.clone();
    let g = rat(&s(rd(&v["event.json"], "gram.2.3")), "g").unwrap();
    let g2 = (g.clone() + &ulp(&g).unwrap()).to_string();
    *at(v.get_mut("event.json").unwrap(), "gram.2.3") = J::Str(g2.clone());
    *at(v.get_mut("event.json").unwrap(), "gram.3.2") = J::Str(g2);
    let (mb, files, pins) = pack(&v, |_| {});
    assert_eq!(verify_bytes(&mb, &files).code(), 10);
    assert!(verify_bytes_with(&mb, &files, &pins).codes().contains(&21));
    // the RR digest pin is separate from the self-declared field
    let mut p2 = Pins::release(); p2.rr_coefficients = "0".repeat(64);
    let f = fx();
    let r = verify_bytes_with(&f.manifest_bytes, &f.files, &p2);
    assert!(r.codes().contains(&10), "{:?}", r.failures);
    assert_eq!(Pins::release(), Pins::release());
    assert!(Pins::release().release);
}
#[test]
fn manifest_extra_key_title_and_provenance() {
    expect(&mutate_manifest(|m| { if let J::Obj(o) = m { o.push(("extra".into(), jstr("x"))); } }), &[20], &[]);
    expect(&mutate_manifest(|m| { *at(m, "title") = jstr("other"); }), &[20], &[]);
    expect(&mutate_manifest(|m| { *at(m, "sources.1.sha256") = jstr(&"0".repeat(64)); }), &[20], &[]);
    expect(&mutate_manifest(|m| { *at(m, "expected.cells") = J::Int(27401); }), &[20], &[]);
}
#[test]
fn convention_and_phase_changes() {
    // actual convention changes (not syntax): drop the factor i from the declared phase; change the dimension scheme
    expect(&mutate(|v| { *at(v.get_mut("event.json").unwrap(), "conventions.phase") = jstr("R_r(eps) = P_r(eps)/Q_r(eps); P,Q exact rational (a or a/b string) coefficient lists ascending in eps; every Born-triple entry is purely real"); }), &[21], &[]);
    expect(&mutate(|v| { *at(v.get_mut("event.json").unwrap(), "conventions.dimension") = jstr("d = 4 - 2 eps, eps = (4 - d)/2; D_s = 4 (FDH)"); }), &[21], &[]);
    expect(&mutate(|v| { *at(v.get_mut("event.json").unwrap(), "units") = jstr("GeV units"); }), &[21], &[]);
    // signed convention: soft finding at 30, semantic layers still run and pass
    expect(&mutate(|v| { *at(v.get_mut("signed.json.br").unwrap(), "convention") = jstr("coefficients are real q"); }), &[30], &[70, 80, 81]);
    expect(&mutate(|v| { *at(v.get_mut("reference.json").unwrap(), "phase") = jstr("R_r(eps) = P_r(eps)/Q_r(eps)"); }), &[20], &[]);
    // global phase pi: every D3009 Born entry negated with Symbolica
    let r = mutate(|v| {
        for w in 0..N_D3009 { for k in 0..3 {
            let p = format!("graphs.D3009.imag_coefficients.{w}.{k}"); let x = s(rd(&v["signed.json.br"], &p));
            *at(v.get_mut("signed.json.br").unwrap(), &p) = J::Str(neg(&x));
        } }
    });
    expect(&r, &[30, 70, 81], &[80]);
}
#[test]
fn parent_born_sign_and_source_provenance() {
    // D1314 is checked modularly only; a parent Born sign change is caught by the compiled parent binding
    let w = (0..N_PARENT).find(|w| rd(&fx().vals["signed.json.br"], &format!("graphs.D1314.imag_coefficients.{w}.0")) != &jstr("0")).unwrap();
    let r = mutate(|v| { let p = format!("graphs.D1314.imag_coefficients.{w}.0"); let x = s(rd(&v["signed.json.br"], &p)); *at(v.get_mut("signed.json.br").unwrap(), &p) = J::Str(neg(&x)); });
    expect(&r, &[30], &[70, 80, 81]);
    expect(&mutate(|v| { *at(v.get_mut("signed.json.br").unwrap(), "graphs.D1314.source_sha256") = jstr(&"1".repeat(64)); }), &[30], &[70, 81]);
    expect(&mutate(|v| { *at(v.get_mut("rr.json.br").unwrap(), "parent_sha256") = jstr(&"2".repeat(64)); }), &[20], &[]);
    expect(&mutate(|v| { *at(v.get_mut("rr.json.br").unwrap(), "producer.rustred_rev") = jstr("0000000000000000000000000000000000000000"); }), &[20], &[]);
    expect(&mutate(|v| { *at(v.get_mut("probes.json.br").unwrap(), "producer.points_replayed") = J::Int(3); }), &[20], &[]);
    expect(&mutate(|v| { if let J::Obj(o) = at(v.get_mut("signed.json.br").unwrap(), "graphs.D1314") { o.push(("extra".into(), jstr("x"))); } }), &[20], &[]);
}
#[test]
fn absent_union_vector_altered() {
    let masters: Vec<J> = match rd(&fx().vals["rr.json.br"], "masters") { J::Arr(a) => a.clone(), _ => panic!() };
    let r0 = (0..94).find(|r| !masters.contains(rd(&fx().vals["reference.json"], &format!("union_vectors.{r}")))).unwrap();
    let r = mutate(|v| { *at(v.get_mut("reference.json").unwrap(), &format!("union_vectors.{r0}.0")) = J::Int(9); });
    expect(&r, &[20], &[]);
}
#[test]
fn chart_coordinated_substitution_and_gram_pair_repeat() {
    // coefficient, bundled expression and source prop(...) all changed consistently: compiled line table refuses
    let r = mutate(|v| {
        let c = v.get_mut("chart.json").unwrap();
        *at(c, "lines.1.coeff.3") = J::Int(-1);
        *at(c, "lines.1.expr") = jstr("(l-p1-p2)^2");
        let src = s(rd(c, "source")).replace("prop(R2,(l-p1)^2,1)", "prop(R2,(l-p1-p2)^2,1)");
        *at(c, "source") = J::Str(src);
    });
    expect(&r, &[22], &[]);
    // ten gram(...) terms with correct values, but (p1,p2) twice and (t,tb) never
    let r = mutate(|v| {
        let (g12, g34) = (s(rd(&v["event.json"], "gram.0.1")), s(rd(&v["event.json"], "gram.2.3")));
        let c = v.get_mut("chart.json").unwrap();
        let src = s(rd(c, "source")).replace(&format!("gram(t,tb,{g34})"), &format!("gram(p2,p1,{g12})"));
        *at(c, "source") = J::Str(src);
    });
    expect(&r, &[22], &[]);
}
#[test]
fn probe_tuple_duplicate_and_swap_before_field() {
    expect(&mutate(|v| { let p = rd(&v["probes.json.br"], "probes.1").clone(); *at(v.get_mut("probes.json.br").unwrap(), "probes.2") = p; }), &[20], &[80, 81]);
    expect(&mutate(|v| {
        let p = v.get_mut("probes.json.br").unwrap();
        let (a, b) = (rd(p, "probes.0").clone(), rd(p, "probes.1").clone());
        *at(p, "probes.0") = b; *at(p, "probes.1") = a;
    }), &[20], &[80, 81]);
    expect(&mutate(|v| { *at(v.get_mut("probes.json.br").unwrap(), "probes.2.prime_index") = J::Int(1302); }), &[20], &[80, 81]);
    expect(&mutate(|v| { *at(v.get_mut("probes.json.br").unwrap(), "probes.0.label") = jstr("fresh-EE-x"); }), &[20], &[80, 81]);
    // a non-lowest-terms d is refused lexically through the Symbolica normal form
    expect(&mutate(|v| { *at(v.get_mut("probes.json.br").unwrap(), "probes.0.d") = jstr("5438/1226"); }), &[20], &[80, 81]);
}
#[test]
fn injected_pole_and_bad_reduction() {
    let (_, t) = full_word();
    let j = *active_cols().iter().find(|j| !cell_is_zero(t, **j)).unwrap();
    // denominator (d - d_a): a pole exactly at probe a
    let da = rat(&s(rd(&fx().vals["probes.json.br"], "probes.0.d")), "d").unwrap();
    let r = mutate(|v| {
        let den = poly_from(vec![da.clone() * &Rational::from(-1), Rational::from(1)], &var());
        *at(v.get_mut("rr.json.br").unwrap(), &format!("coefficients.{t}.{j}.1")) = jpoly(&den);
        rehash_rr(v);
    });
    expect(&r, &[80], &[]);
    // constant denominator equal to the prime of probe a: bad reduction there
    let pa = i(rd(&fx().vals["probes.json.br"], "probes.0.prime"));
    let r = mutate(|v| {
        *at(v.get_mut("rr.json.br").unwrap(), &format!("coefficients.{t}.{j}.1")) = jarr(vec![J::Str(Rational::from(pa).to_string())]);
        rehash_rr(v);
    });
    expect(&r, &[80], &[]);
}
#[test]
fn duplicate_key_and_lowest_terms() {
    expect(&mutate(|v| { if let J::Obj(o) = v.get_mut("event.json").unwrap() { o.push(("sample".into(), jstr("archived500"))); } }), &[20], &[]);
    expect(&mutate(|v| { *at(v.get_mut("event.json").unwrap(), "m_t_GeV_decimal") = jstr("17330/100"); }), &[20], &[]);
}
#[test]
fn zero_event_refused_without_hang() {
    expect(&mutate(|v| { *at(v.get_mut("event.json").unwrap(), "m_t_GeV_binary64") = jstr("0"); }), &[21], &[]);
    expect(&mutate(|v| {
        let e = v.get_mut("event.json").unwrap();
        *at(e, "invariants_binary64.0") = jstr("0"); *at(e, "invariants_binary64.1") = jstr("0");
    }), &[21], &[]);
}
#[test]
fn laurent_h4_boundary() {
    // eps^4: fails exact and modular tiers and H4; H5 (order 5 only) is unaffected
    let (w, t) = full_word();
    let j = active_cols()[2];
    let (n, d) = eps_pow(4);
    let r = mutate(|v| add_to_projection(v, w, t, j, n, d));
    expect(&r, &[70, 71, 72, 73, 81], &[60, 74, 80]);
}
#[test]
fn bounded_reads_symlinks_and_bombs() {
    // decompression bomb: tiny brotli stream expanding past the decoded bound
    let bomb = brotli_encode(&vec![b' '; (MAX_DECODED_BYTES + 1024) as usize], 1);
    assert!((bomb.len() as u64) < MAX_FILE_BYTES);
    assert_eq!(brotli_decode(&bomb).err().map(|f| f.layer.code()), Some(10));
    // oversize raw file refused before hashing or decoding
    let f = fx();
    let mut files = f.files.clone(); files.insert("rr.json.br".into(), vec![0u8; (MAX_FILE_BYTES + 1) as usize]);
    assert_eq!(verify_bytes(&f.manifest_bytes, &files).code(), 10);
    // symlinked fixture entries are refused
    let dir = std::path::Path::new(env!("CARGO_TARGET_TMPDIR")).join(format!("symlinked-fixture-{}", std::process::id()));
    std::fs::create_dir(&dir).unwrap();
    let src = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("fixture");
    for n in ["manifest.json", "event.json", "chart.json", "reference.json", "signed.json.br", "rr.json.br", "probes.json.br"] {
        std::os::unix::fs::symlink(src.join(n), dir.join(n)).unwrap();
    }
    assert_eq!(read_fixture_dir(&dir).err().map(|f| f.layer.code()), Some(10));
}
#[test]
fn cli_refuses_existing_out_and_bad_usage() {
    let exe = env!("CARGO_BIN_EXE_famid_portable");
    let fixture = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("fixture");
    let out = std::path::Path::new(env!("CARGO_TARGET_TMPDIR")).join(format!("existing-report-{}", std::process::id()));
    std::fs::write(&out, b"keep").unwrap();
    let st = std::process::Command::new(exe).arg("verify").arg(&fixture).arg("--out").arg(&out).output().unwrap();
    assert_eq!(st.status.code(), Some(2));
    assert_eq!(std::fs::read(&out).unwrap(), b"keep");
    let st = std::process::Command::new(exe).arg("bogus").output().unwrap();
    assert_eq!(st.status.code(), Some(2));
    let st = std::process::Command::new(exe).args(["verify", "a", "--out"]).output().unwrap();
    assert_eq!(st.status.code(), Some(2));
}
#[test]
fn binary64_range_and_zero_guards() {
    let two = Rational::from(2);
    let tiny = Rational::from(1) / &two.pow(1074);
    assert!(is_binary64(&tiny));
    assert_eq!(ulp(&tiny), Some(tiny.clone()));
    assert!(!is_binary64(&(Rational::from(3) / &two.pow(1075))));
    assert!(!is_binary64(&(Rational::from(1) / &two.pow(1075))));
    assert!(is_binary64(&two.pow(1023)));
    assert!(!is_binary64(&two.pow(1024)));
    assert!(is_binary64(&(Rational::from(3) / &two.pow(1074)))); // subnormal 3 * 2^-1074
    assert_eq!(ulp(&Rational::from(0)), None);
    assert_eq!(floor_log2(&Rational::from(0)), None);
    assert_eq!(floor_log2(&two.pow(5000)), None);
    assert_eq!(floor_log2(&(Rational::from(1) / &two.pow(5000))), None);
    assert!(ulp_distance(&Rational::from(0), &Rational::from(1)).is_none());
}
