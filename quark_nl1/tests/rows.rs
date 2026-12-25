//! The section "From the rows to F" of README.md: its numbers are those of the program, and its formulas give F from the printed rows.
//! Only ordinary doubles and an own copy of the formulas of the page, nothing of the assembly of the crate.
use quark_nl1::api;
use std::collections::BTreeMap;
use std::f64::consts::PI;

const PAGE: &str = include_str!("../README.md");
const HEADING: &str = "## From the rows to F";

type Z = (f64, f64);
fn add(a: Z, b: Z) -> Z { (a.0 + b.0, a.1 + b.1) }
fn mul(a: Z, b: Z) -> Z { (a.0 * b.0 - a.1 * b.1, a.0 * b.1 + a.1 * b.0) }
fn times(a: Z, x: f64) -> Z { (a.0 * x, a.1 * x) }

/// `row NAME k re im err_re err_im` and `result NAME value error VALUE`.
#[derive(Default)]
struct Rows { line: String, row: BTreeMap<(String, i32), [f64; 4]>, result: BTreeMap<String, (f64, f64)> }
fn read(text: &str) -> Rows {
    let mut r = Rows::default(); let x = |s: &str| s.parse::<f64>().unwrap();
    for l in text.lines() {
        let w: Vec<&str> = l.split_whitespace().collect();
        match w.first() {
            Some(&"line") => r.line = w[1..].join(" "),
            Some(&"row") => { r.row.insert((w[1].into(), w[2].parse().unwrap()), [x(w[3]), x(w[4]), x(w[5]), x(w[6])]); }
            Some(&"result") => { r.result.insert(w[1].into(), (x(w[2]), x(w[4]))); }
            _ => (),
        }
    }
    r
}
fn section() -> &'static str { PAGE.split(HEADING).nth(1).unwrap().split("\n## ").next().unwrap() }
fn printed() -> Rows { read(section().split("```").find(|b| b.contains("\nline NL1v1")).unwrap()) }

/// The formulas of the page from which `constants` and `form` were written by hand; nothing here reads a formula.
/// If one changes on the page, change it here and in these two functions.
const FORMULAS: &str = "**Constants**, for mu = m_t. s, t13, t14, t23, t24 are the numbers of the event line, l = i pi - ln s, y_ij = 1 - t_ij, z2 = pi^2/6,
z3 = 1.2020569031595942853997381615114499907649862923404988817922715553418382.
| `a` | 1/(16 pi^2)
| `rho0` | -10/9 - 2/3 l
| `rho1` | b1 - 10/9 l - 1/3 l^2, b1 = -2/3 (28/9 - z2/2)
| `rho2` | b2 + b1 l - 5/9 l^2 - 1/9 l^3, b2 = -2/3 (164/27 - 5 z2/6 - 7 z3/3)
| `c` | ((125/173.3)^2 - s + y13 + y14 + y23 + y24)/2 - 1
| `Gamma0` | 4 [l/6 + 7/6 ln(y13 y24) + 1/3 ln(y14 y23) - (arccosh(c) - i pi) c/(6 sqrt(c^2 - 1))] - 40/3
| `cN` | Re[8/3 rho2 - (30 + Gamma0/2) rho1 - 32/3 rho0] + 2/3 (71/6 + 8 z2) + 2/3 (113/6 + 8 z2)
| `cN'` | Re[-4 rho1 - 16/3 rho0] + 2/3 (71/6 + 8 z2)
| `cH` | 4/3 Re rho1
    interference_light       = Re[q36(0) + q11(0) + topline8(0) + topside6(0) + crossline8(0) + penta4(0) + triangle6(0)] + 4/3 a Re G(1) + a^2 (cN N + cN' N')
    interference_light_heavy = Re mixed8(0) + 4/3 a Re H(1) + a^2 cH N
    square_light             = a Re[conj(rho0) (G(0) - 16/3 a (2 N + N'))]
    square_light_heavy       = a Re[conj(rho0) H(0)]
    interference = interference_light + interference_light_heavy        square = square_light + square_light_heavy
    finite = interference + square                                      ratio_to_tree = finite / (N/2) / a^2";

/// The constants of the page at an event, under the names used there.
fn constants(line: &str) -> BTreeMap<&'static str, Z> {
    let v: Vec<f64> = line.split(' ').skip(1).map(|t| match t.split_once('/') { Some((a, b)) => a.parse::<f64>().unwrap() / b.parse::<f64>().unwrap(), None => t.parse().unwrap() }).collect();
    let (s, y13, y14, y23, y24) = (v[0], 1.0 - v[1], 1.0 - v[2], 1.0 - v[3], 1.0 - v[4]);
    let (z2, z3) = (PI * PI / 6.0, 1.2020569031595942);
    let c = ((125.0f64 / 173.3).powi(2) - s + y13 + y14 + y23 + y24) / 2.0 - 1.0;
    let l = (-s.ln(), PI);
    let (l2, l3) = (mul(l, l), mul(l, mul(l, l)));
    let rho0 = add((-10.0 / 9.0, 0.0), times(l, -2.0 / 3.0));
    let b1 = -2.0 / 3.0 * (28.0 / 9.0 - z2 / 2.0);
    let rho1 = add((b1, 0.0), add(times(l, -10.0 / 9.0), times(l2, -1.0 / 3.0)));
    let b2 = -2.0 / 3.0 * (164.0 / 27.0 - 5.0 * z2 / 6.0 - 7.0 * z3 / 3.0);
    let rho2 = add(add((b2, 0.0), times(l, b1)), add(times(l2, -5.0 / 9.0), times(l3, -1.0 / 9.0)));
    let coth = c / (c * c - 1.0).sqrt();
    let cusp = add(add(times(l, 1.0 / 6.0), times((c.acosh(), -PI), -coth / 6.0)), (7.0 / 6.0 * (y13 * y24).ln() + (y14 * y23).ln() / 3.0, 0.0));
    let gamma = add(times(cusp, 4.0), (-40.0 / 3.0, 0.0));
    let mass = 2.0 / 3.0 * (71.0 / 6.0 + 8.0 * z2); let field = 2.0 / 3.0 * (113.0 / 6.0 + 8.0 * z2);
    let cn = add(add(times(rho2, 8.0 / 3.0), times(mul(add((30.0, 0.0), times(gamma, 0.5)), rho1), -1.0)), add(times(rho0, -32.0 / 3.0), (mass + field, 0.0)));
    let cp = add(add(times(rho1, -4.0), times(rho0, -16.0 / 3.0)), (mass, 0.0));
    BTreeMap::from([("a", (1.0 / (16.0 * PI * PI), 0.0)), ("rho0", rho0), ("rho1", rho1), ("rho2", rho2), ("c", (c, 0.0)), ("Gamma0", gamma), ("cN", (cn.0, 0.0)), ("cN'", (cp.0, 0.0)), ("cH", (4.0 / 3.0 * rho1.0, 0.0))])
}
/// The parts of F from the rows, and the size of the largest term.
fn form(r: &Rows, k: &BTreeMap<&str, Z>) -> (BTreeMap<&'static str, f64>, f64) {
    let at = |n: &str, e: i32| { let x = r.row[&(n.to_string(), e)]; (x[0], x[1]) };
    let a = k["a"].0; let (n, np) = (at("N", 0).0, at("N'", 0).0);
    let mut terms: Vec<f64> = ["q36", "q11", "topline8", "topside6", "crossline8", "penta4", "triangle6"].iter().map(|g| at(g, 0).0).collect();
    terms.extend([4.0 / 3.0 * a * at("G", 1).0, a * a * (k["cN"].0 * n + k["cN'"].0 * np)]);
    let light = terms.iter().sum::<f64>();
    let heavy = at("mixed8", 0).0 + 4.0 / 3.0 * a * at("H", 1).0 + a * a * k["cH"].0 * n;
    let bar = (k["rho0"].0, -k["rho0"].1);
    let rest = add(at("G", 0), (-16.0 / 3.0 * a * (2.0 * n + np), 0.0));
    let (ql, qh) = (a * mul(bar, rest).0, a * mul(bar, at("H", 0)).0);
    let f = light + heavy + ql + qh;
    (BTreeMap::from([("graphs", terms[..7].iter().sum()), ("g1", terms[7]), ("tree", terms[8]), ("interference_light", light), ("interference_light_heavy", heavy), ("interference", light + heavy), ("square_light", ql), ("square_light_heavy", qh), ("square", ql + qh), ("finite", f), ("ratio_to_tree", f / (n / 2.0) / (a * a))]),
        terms.iter().fold(0.0, |m, t| t.abs().max(m)))
}
fn compare(r: &Rows, k: &BTreeMap<&str, Z>, digits: f64) {
    let (x, big) = form(r, k); let tree = r.row[&("N".to_string(), 0)][0] / 2.0;
    assert_eq!((x.len(), r.result.len()), (11, 8));
    for (name, v) in &x {
        let Some(&(value, error)) = r.result.get(*name) else { continue }; let scale = if *name == "ratio_to_tree" { big / tree / k["a"].0.powi(2) } else { big };
        assert!((v - value).abs() <= error + digits * scale, "{name}: {v:e} from the rows, printed {value:e}");
    }
}

/// The number in the last cell of the row of the section that starts with `name`: `x`, `x + y i` or `x - y i`.
fn cell(name: &str) -> Z {
    let row = section().lines().find(|l| l.starts_with(&format!("| {name} |"))).unwrap_or_else(|| panic!("{name} is not on the page"));
    let w: Vec<&str> = row.trim_end_matches(" |").rsplit("| ").next().unwrap().split(' ').collect(); let x = |s: &str| s.parse::<f64>().unwrap();
    match w[..] { [re] => (x(re), 0.0), [re, "+", im, "i"] => (x(re), x(im)), [re, "-", im, "i"] => (x(re), -x(im)), _ => panic!("{row}") }
}

/// The formulas on the page are those from which this test was written.
#[test]
fn the_page_has_the_formulas_of_this_test() {
    let names = constants(&printed().line);
    let constant = |l: &str| l.strip_prefix("| `").and_then(|l| l.split_once("` |")).is_some_and(|(name, _)| names.contains_key(name));
    let page: Vec<&str> = section().lines().filter(|l| constant(l) || ["**Constants**", "z3 = ", "    "].iter().any(|s| l.starts_with(s)))
        .map(|l| if constant(l) { l.rsplit_once(" | ").unwrap().0 } else { l }).collect();
    for (page, test) in page.iter().zip(FORMULAS.lines()) { assert_eq!(*page, test); }
    assert_eq!(page.len(), FORMULAS.lines().count());
}

/// With the rows and the constants as they stand on the page, the sums on the page come out.
#[test]
fn the_page_gives_f() {
    let r = printed(); let exact = constants(&r.line);
    let mut k = exact.clone();
    for (name, x) in k.iter_mut() {
        let given = cell(&format!("`{name}`"));
        assert!((given.0 - x.0).hypot(given.1 - x.1) <= 1e-9 * x.0.hypot(x.1), "{name}: {given:?} on the page, {x:?} from the formulas");
        *x = given;
    }
    compare(&r, &k, 1e-8);
    compare(&r, &exact, 1e-12);
    let (x, big) = form(&r, &exact);
    for (name, label) in [("graphs", "seven groups, k = 0, real parts"), ("g1", "4/3 a Re G(1)"), ("tree", "a^2 (cN N + cN' N')"), ("interference_light", "`interference_light`"),
        ("interference_light_heavy", "`interference_light_heavy`"), ("square_light", "`square_light`"), ("square_light_heavy", "`square_light_heavy`"), ("finite", "`finite`"), ("ratio_to_tree", "`ratio_to_tree`")] {
        assert!((cell(label).0 - x[name]).abs() <= 1e-9 * big.max(x[name].abs()), "{label}");
    }
    // The error of I: the errors of the rows are added, not their squares.
    let sum: f64 = ["q36", "q11", "topline8", "topside6", "crossline8", "penta4", "triangle6"].iter().map(|g| r.row[&(g.to_string(), 0)][2]).sum();
    assert!((sum / r.result["interference_light"].1 - 1.0).abs() < 0.01);
}

/// The program prints the rows of the page, by default and with digits, and its rows give its F, also at another event.
#[test]
fn the_program_gives_the_page() {
    let page = printed();
    for (line, digits) in [(page.line.as_str(), None), (page.line.as_str(), Some(8)), ("NL1v1 25 -8 -5 -6 -9 1", None)] {
        let a = api::evaluate(line, digits).unwrap(); let r = read(&a.record);
        compare(&r, &constants(line), 1e-12);
        if line != page.line { continue; }
        for (key, x) in &page.row { let y = r.row[key]; for i in 0..2 { assert!((x[i] - y[i]).abs() <= x[i + 2] + y[i + 2] + 1e-14 * x[i].abs(), "{key:?}"); } }
        for (key, x) in &page.result { let y = r.result[key]; assert!((x.0 - y.0).abs() <= x.1 + y.1 + 1e-14 * x.0.abs(), "{key}"); }
    }
}
