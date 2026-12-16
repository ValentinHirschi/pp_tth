//! famid_pack: maintainer-only fixture generator (Rust; no Python). Reads the pinned producer and reference files given
//! on the command line, checks each raw SHA-256 against the compiled pins (all 12, none empty; the provenance labels
//! and digests equal famid_portable::SOURCES), normalizes, and writes a NEW fixture
//! directory (created exclusively; nothing is ever overwritten). Values are copied verbatim as exact strings.
//!
//!   famid_pack --events F --point-rs F --union-manifest F --bind F --family-d3009 F --graphs-d3009 F --graphs-d1314 F \
//!              --ref-manifest F --union-header F --signed F --ff F --points F --out NEW_DIR [--quality Q]
use famid_portable::*;
use std::collections::BTreeMap;
use std::io::Write;

const PINS: [(&str, &str, &str, &str); 12] = [
    // flag, sha256, generic label, class
    ("--events", "e3412ca2d8e98efd17d54cae001f4af49a84226a689115e2333bea05acf498ca", "repo:benchmarks/oracle/native_planar/events.json", "public"),
    ("--point-rs", "c05182b969c67ff7a1539cd4dd8450d9bd2bea9e8aab5463db087630fcf08d24", "repo:src/exact/point.rs (ExactPoint::archived, gram)", "public"),
    ("--union-manifest", "6b0adcd964c2a6ebb5a3d86c147eb68827e80affcc2bab9875e6afb65e32e34d", "producer union manifest (chart source, probe d values)", "project"),
    ("--bind", "41b8a106fee82792a921f6e5b5caf196b4a76704f2ef31301fca8b5aa02a3b83", "producer native bind (lines vs props, Gram)", "project"),
    ("--family-d3009", "f07d67cda75631506733811d7e3c71a3b2324a2ef6520ead18490832640ec075", "historical D3009 FamId family file (lines, convention)", "project"),
    ("--graphs-d3009", "10f86252c1604d875b58d450c67640688cc4fa3a2f039500f3109ff16124c65e", "historical D3009 graphs metadata", "project"),
    ("--graphs-d1314", "90b856fcc2ed063f87c1f57d0599a7073fe8523ea176df1cb942362a7dad793d", "historical D1314 graphs metadata", "project"),
    ("--ref-manifest", "4c98993be762d70d6ac132b78f557093e6de55960b3f3872c650fa88cc56088e", "D3009 reference coefficient manifest (public batch-C reduction)", "project"),
    ("--union-header", "7a5f889455ebd920adb997b8de4fb19bcf63e23e6aeaf16e53436d8c8da9f022", "batch-C union descriptor (leading masters header only)", "project"),
    ("--signed", "d80fb08581b9ed101ff614b66b1343f43624cb52dc9cb8aa0d5f53b924a2d2fe", "producer signed Born sidecars (D1314, D3009)", "project"),
    ("--ff", "f68fd256dbe7859e93a81da9e20f2eb31c85f06cd26b8d2bc36815448496db0d", "RustRed scaling_pilot_v3 FF reduction 548x50", "project"),
    ("--points", "44eab26ae206119f93f3b9ab735903e1a33dda089bc726db6d15231809ed4379", "RustRed fresh-prime probes 1301-1303", "project"),
];

fn die(m: &str) -> ! { eprintln!("famid_pack: {m}"); std::process::exit(2) }
fn ok<T>(r: Result<T, Fail>) -> T { r.unwrap_or_else(|f| die(&format!("{}: {}", f.layer.name(), f.what))) }

fn main() {
    for (i, (_, pin, label, class)) in PINS.iter().enumerate() {
        if SOURCES[i] != (*label, *pin, *class) { die("packer pins differ from the verifier's compiled provenance"); }
    }
    let a: Vec<String> = std::env::args().skip(1).collect();
    let mut kv: BTreeMap<String, String> = BTreeMap::new();
    let mut i = 0;
    while i + 1 < a.len() { if kv.insert(a[i].clone(), a[i + 1].clone()).is_some() { die("repeated flag"); } i += 2; }
    if i != a.len() { die("odd argument count"); }
    let quality: u32 = kv.remove("--quality").map(|q| q.parse().unwrap_or_else(|_| die("quality"))).unwrap_or(11);
    let out = kv.remove("--out").unwrap_or_else(|| die("--out missing"));
    let mut raw: BTreeMap<&str, Vec<u8>> = BTreeMap::new();
    let mut sources = vec![];
    for (flag, pin, label, class) in PINS {
        let p = kv.remove(flag).unwrap_or_else(|| die(&format!("{flag} missing")));
        let b = std::fs::read(&p).unwrap_or_else(|e| die(&format!("read {flag}: {}", e.kind())));
        let h = sha_hex(&b);
        // every input, including the public point.rs at the base revision, is compared with its compiled pin
        if !is_hex64(pin) || h != pin { die(&format!("{flag}: sha256 {h} != pin {pin}")); }
        sources.push(jobj(vec![("label", jstr(label)), ("sha256", jstr(&h)), ("class", jstr(class))]));
        raw.insert(flag, b);
    }
    if !kv.is_empty() { die(&format!("unknown flags {:?}", kv.keys().collect::<Vec<_>>())); }
    let pj = |f: &str| ok(parse_json(&raw[f], f));

    // ---------------- event (shared input)
    let events = pj("--events");
    let arch = ok(get(&events, "archived", "events"));
    let native = ok(get(arch, "native", "archived")).clone();
    let refm = pj("--ref-manifest");
    let ev = ok(get(&refm, "event", "ref"));
    let inv_aa = ok(arr(ok(get(ev, "invariants_s12_t13_t14_t23_t24_exact_binary64", "")), ""));
    let nat = ok(arr(&native, "native"));
    if nat.len() != 6 || &nat[1..] != inv_aa || nat[0] != *ok(get(ev, "higgs_mass_squared_exact_binary64", "")) { die("events.json archived != reference manifest event"); }
    let um = pj("--union-manifest");
    let src = ok(st(ok(get(&um, "source", "um")), "")).to_string();
    let mut gram = vec![vec![String::new(); 4]; 4];
    let mut k = 0;
    for part in src.split("gram(").skip(1) {
        let body = &part[..part.find(')').unwrap_or_else(|| die("gram parse"))];
        let f: Vec<&str> = body.split(',').collect();
        let ix = |s: &str| GRAM_LABELS.iter().position(|x| *x == s).unwrap_or_else(|| die("gram label"));
        let (x, y) = (ix(f[0]), ix(f[1]));
        gram[x][y] = f[2].to_string(); gram[y][x] = f[2].to_string(); k += 1;
    }
    if k != 10 { die("gram count"); }
    let event = jobj(vec![
        ("schema", jstr("famid-portable-event/1")), ("sample", jstr("archived500")), ("point", jstr("archived")),
        ("units", jstr("top-mass units: m_t = 1 for C_a, R_r, Gram and masters; invariants are binary64 rationals of (GeV^2)/m_t^2")),
        ("m_t_GeV_binary64", ok(get(ev, "m_t_GeV_binary64", "")).clone()), ("m_t_GeV_decimal", jstr("1733/10")),
        ("m_H_over_m_t", jstr("1250/1733")), ("sqrt_s_over_m_H", jstr("4")),
        ("invariant_names", jarr(INVARIANT_NAMES.iter().map(|s| jstr(s)).collect())), ("invariants_binary64", native),
        ("gram_labels", jarr(GRAM_LABELS.iter().map(|s| jstr(s)).collect())),
        ("gram", jarr(gram.iter().map(|r| jarr(r.iter().map(|s| jstr(s)).collect())).collect())),
        ("conventions", jobj(vec![
            ("family", ok(get(&pj("--family-d3009"), "convention", "family")).clone()),
            ("reduction", ok(get(ok(get(&refm, "normalization_sign_phase", "")), "reduction_convention_verbatim", "")).clone()),
            ("phase", ok(get(ok(get(&refm, "normalization_sign_phase", "")), "phase", "")).clone()),
            ("dimension", jstr("d = 4 - 2 eps, eps = (4 - d)/2; D_s = D (tHV)")),
            ("gram_formula", jstr("p1.p2 = s12/2, p1.t = (1-t13)/2, p1.tb = (1-t14)/2, p2.t = (1-t23)/2, p2.tb = (1-t24)/2, t.tb = (mH2+2-s12-t13-t14-t23-t24)/2, p1^2 = p2^2 = 0, t^2 = tb^2 = 1")),
            ("kinematic_rounding", jstr("invariants and m_t are binary64 values read as exact rationals; m_t = nearest binary64 to 173.3 GeV"))])),
        ("public_sources", jarr(vec![jstr("repo:benchmarks/oracle/native_planar/events.json archived.native"), jstr("repo:src/exact/point.rs ExactPoint::archived and gram")])),
    ]);

    // ---------------- chart (shared input)
    let fam = pj("--family-d3009");
    let flines = ok(arr(ok(get(&fam, "lines", "")), ""));
    let bind = pj("--bind");
    if ok(get(&bind, "ok", "")) != &J::Bool(true) { die("bind not ok"); }
    let lvp = ok(arr(ok(get(&bind, "lines_vs_props", "")), ""));
    if flines.len() != 11 || lvp.len() != 11 { die("lines count"); }
    let mut lines = vec![];
    for (fl, b) in flines.iter().zip(lvp.iter()) {
        if ok(get(b, "match", "")) != &J::Bool(true) { die("bind line mismatch"); }
        let tp: i64 = ok(st(ok(get(b, "template_power", "")), "")).parse().unwrap_or_else(|_| die("template power"));
        lines.push(jobj(vec![("label", ok(get(b, "prop", "")).clone()), ("coeff", ok(get(fl, "coeff", "")).clone()),
            ("mass", ok(get(fl, "mass", "")).clone()), ("expr", ok(get(b, "rendered", "")).clone()), ("template_power", J::Int(tp))]));
    }
    let graph_meta = |flag: &str, name: &str| -> J {
        let g = pj(flag);
        let gs = ok(arr(ok(get(&g, "graphs", "")), ""));
        let sel: Vec<&J> = gs.iter().filter(|x| get(x, "name", "").ok() == Some(&jstr(name))).collect();
        if sel.len() != 1 { die("graph select"); }
        jobj(vec![("stable_id", ok(get(sel[0], "id", "")).clone()), ("powers", ok(get(sel[0], "powers", "")).clone()), ("words", ok(get(sel[0], "words", "")).clone())])
    };
    let chart = jobj(vec![
        ("schema", jstr("famid-portable-chart/1")), ("chart", jstr(CHART)), ("cell", jstr(CELL)), ("family", jstr(FAMILY)),
        ("loops", jarr(vec![jstr("k"), jstr("l")])), ("externals", jarr(["p1", "p2", "t", "tb"].iter().map(|s| jstr(s)).collect())),
        ("parameters", jarr(vec![jstr("d")])), ("lines", jarr(lines)), ("source", jstr(&src)),
        ("graphs", jobj(vec![("D1314", graph_meta("--graphs-d1314", "D1314")), ("D3009", graph_meta("--graphs-d3009", "D3009"))])),
        ("parent", jstr("D1314")),
    ]);

    // ---------------- reference (public reference)
    let union = ok(leading_member(&raw["--union-header"], "masters"));
    let ms = ok(get(&refm, "masters", ""));
    let mut active = vec![];
    for e in ok(arr(ok(get(ms, "entries", "")), "")) {
        active.push(jobj(vec![("r", ok(get(e, "r", "")).clone()), ("vector", ok(get(e, "vector", "")).clone()),
            ("P", ok(get(e, "P_num_eps_ascending", "")).clone()), ("Q", ok(get(e, "Q_den_eps_ascending", "")).clone())]));
    }
    let fc = ok(get(ok(get(&refm, "protocol", "")), "fixed_challenge", ""));
    let t2 = ok(get(fc, "tier2_historical_GFp", ""));
    let reference = jobj(vec![
        ("schema", jstr("famid-portable-reference/1")), ("graph", jstr("D3009")),
        ("class_note", jstr("public reference: publicly known historical batch-C D3009 reduction R_r = i P_r/Q_r over the 94-master union header; custody separation only, never blind or independent")),
        ("union_vectors", union), ("active", jarr(active)),
        ("structural_zero_union_indices", ok(get(ms, "structural_zero_union_indices", "")).clone()),
        ("R_sha256_compact_sorted", jstr(R_SHA)), ("words_sha256_compact", jstr(WORDS_SHA)),
        ("challenges", jobj(vec![("tier1_eps", ok(get(fc, "tier1_four_eps_points", "")).clone()),
            ("tier2_primes", ok(get(t2, "verification_primes", "")).clone()), ("tier2_eps", ok(get(t2, "eps_points", "")).clone())])),
        ("laurent_depths", jobj(vec![("H4_finite_max_order", J::Int(4)), ("H5_plus1_order", J::Int(5))])),
        ("phase", jstr("R_r(eps) = i * P_r(eps)/Q_r(eps), P and Q ascending in eps; comparison is on P/Q after dividing the Born coefficient by i")),
    ]);

    // ---------------- signed sidecars (shared input)
    let sg = pj("--signed");
    let mut sgr = vec![];
    for name in ["D1314", "D3009"] {
        let g = ok(get(ok(get(&sg, "graphs", "")), name, ""));
        sgr.push((name, jobj(vec![("source_sha256", ok(get(g, "source_sha256", "")).clone()), ("ordered_words", ok(get(g, "ordered_words", "")).clone()),
            ("union_index", ok(get(g, "union_index", "")).clone()), ("imag_coefficients", ok(get(g, "imag_coefficients", "")).clone())])));
    }
    let signed = jobj(vec![("schema", jstr("famid-portable-signed/1")), ("convention", ok(get(&sg, "note", "")).clone()),
        ("graphs", J::Obj(sgr.into_iter().map(|(k, v)| (k.to_string(), v)).collect()))]);

    // ---------------- RR (fresh independent)
    let ff = pj("--ff");
    let ck = ok(get(&ff, "checkpoint", ""));
    let rep = ok(get(&ff, "report", ""));
    let coeffs = ok(get(&ff, "coefficients", "")).clone();
    let rr = jobj(vec![
        ("schema", jstr("famid-portable-rr/1")), ("free", ok(get(&ff, "free", "")).clone()),
        ("producer", jobj(vec![("solver", ok(get(ck, "solver", "")).clone()), ("rustred_rev", ok(get(ck, "rustred_rev", "")).clone()),
            ("mode", ok(get(&ff, "mode", "")).clone()), ("entries", ok(get(rep, "entries", "")).clone()), ("nonzero_entries", ok(get(rep, "nonzero_entries", "")).clone()),
            ("zero_functions", ok(get(rep, "zero_functions", "")).clone()), ("reconstruction_primes", J::Int(ok(arr(ok(get(rep, "primes", "")), "")).len() as i64))])),
        ("parent_sha256", jstr(PINS[10].1)), ("coefficients_compact_sha256", jstr(&compact_sha(&coeffs, false))),
        ("masters", ok(get(&ff, "masters", "")).clone()), ("targets", ok(get(&ff, "targets", "")).clone()), ("coefficients", coeffs),
    ]);

    // ---------------- probes (fresh independent)
    let pts = pj("--points");
    let dpts = ok(arr(ok(get(&um, "points", "")), ""));
    let mut probes = vec![];
    for p in ok(arr(ok(get(&pts, "points", "")), "")) {
        if ok(get(p, "ok", "")) != &J::Bool(true) || ok(get(p, "first_refusal", "")) != &J::Null || ok(get(p, "reference", "")) != &J::Bool(false) { die("probe not ok"); }
        let label = ok(get(p, "label", "")).clone();
        let pi = ok(get(p, "prime_index", "")).clone();
        let m: Vec<&J> = dpts.iter().filter(|x| get(x, "label", "").ok() == Some(&label) && get(x, "prime_index", "").ok() == Some(&pi)).collect();
        if m.len() != 1 { die("probe d lookup"); }
        probes.push(jobj(vec![("label", label), ("prime_index", pi), ("prime", ok(get(p, "prime", "")).clone()),
            ("d", ok(get(ok(get(m[0], "values", "")), "d", "")).clone()), ("residues", ok(get(p, "residues", "")).clone())]));
    }
    let pck = ok(get(&pts, "checkpoint", ""));
    let probes = jobj(vec![("schema", jstr("famid-portable-probes/1")), ("parent_sha256", jstr(PINS[11].1)),
        ("producer", jobj(vec![("solver", ok(get(pck, "solver", "")).clone()), ("rustred_rev", ok(get(pck, "rustred_rev", "")).clone()),
            ("points_computed", ok(get(pck, "points_computed", "")).clone()), ("points_replayed", ok(get(pck, "points_replayed", "")).clone())])),
        ("probes", jarr(probes))]);

    // ---------------- write
    let values: [(&str, &J); 6] = [("event.json", &event), ("chart.json", &chart), ("reference.json", &reference),
        ("signed.json.br", &signed), ("rr.json.br", &rr), ("probes.json.br", &probes)];
    let mut files: BTreeMap<String, Vec<u8>> = BTreeMap::new();
    let mut fentries = vec![];
    for (name, v) in values {
        let (bytes, _) = encode_file(name, v, quality);
        let class = match name { "reference.json" => "public_reference", "rr.json.br" | "probes.json.br" => "fresh_independent", _ => "shared_input" };
        fentries.push((name.to_string(), jobj(vec![("sha256", jstr("")), ("bytes", J::Int(0)), ("decoded_sha256", jstr("")), ("class", jstr(class))])));
        files.insert(name.to_string(), bytes);
    }
    let mut manifest = jobj(vec![
        ("schema", jstr(FIXTURE_SCHEMA)), ("version", jstr(VERSION)),
        ("title", jstr("M0d83a1568c FamId portable exact regression: D3009 213-word projection of the D1314 548x50 RustRed reduction")),
        ("files", J::Obj(fentries)), ("sources", jarr(sources)),
        ("expected", jobj(vec![("parent_targets", J::Int(548)), ("masters", J::Int(50)), ("cells", J::Int(27400)), ("probe_cell_checks", J::Int(82200)),
            ("D3009_words", J::Int(213)), ("union_header", J::Int(94)), ("active", J::Int(23)), ("structural_zero", J::Int(71)),
            ("tier1_eps", J::Int(4)), ("tier2_checks", J::Int(8)), ("laurent_H4_max_order", J::Int(4)), ("laurent_H5_order", J::Int(5))])),
        ("not_included", jstr("no master values, no bank digits, no physical values, no graph credit; use_authorized false")),
        ("content_sha256", jstr("")),
    ]);
    ok(reseal(&mut manifest, &files));
    std::fs::create_dir(&out).unwrap_or_else(|e| die(&format!("create {out}: {}", e.kind())));
    let w = |name: &str, b: &[u8]| {
        use std::os::unix::fs::OpenOptionsExt;
        let mut f = std::fs::OpenOptions::new().write(true).create_new(true).mode(0o600).open(std::path::Path::new(&out).join(name))
            .unwrap_or_else(|e| die(&format!("write {name}: {}", e.kind())));
        f.write_all(b).and_then(|_| f.sync_all()).unwrap_or_else(|e| die(&format!("write {name}: {}", e.kind())));
    };
    for (n, b) in &files { w(n, b); }
    let mut m = compact_string(&manifest, true); m.push('\n');
    w("manifest.json", m.as_bytes());
    println!("famid_pack: wrote {} files, manifest content_sha256 {}", files.len() + 1, content_seal(&manifest));
}
