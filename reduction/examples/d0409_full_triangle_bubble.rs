//! Full light-triangle campaign, stage 3: integrate the dotted light bubble left by the exact
//! light-triangle identities on words that keep both outer gluon lines e8 and e12.
//!
//! mode x (Euler first): e9 cancelled, inner A=(l+p1)^2 (e10), B=(k+l+p1)^2 (e11), K=k, X=D4.
//!   The composed outer words [c,e5,e6,e7,e12] use the edge-9 schema read by d0409_t2_input.
//! mode y ((l+p1) shift first): e10 cancelled, inner A=l^2 (e9), B=(l+K)^2 (e11), K=k+p1, Y=D8.
//!   The composed outer words [c,D1,D2,D3,D4] use the sector-95 schema read by d0409_s95_input.
//! Inner powers (a,b) may be dotted; each word's tensor is projected with its own caps and is
//! checked against an independent full-D Feynman-parameter integral at three rational points.
//! Pure rational arithmetic; no Symbolica session.
#[path = "d0409_bubble/algebra.rs"]
#[allow(dead_code)]
mod algebra;
#[path = "d0409_bubble/feynman.rs"]
#[allow(dead_code)]
mod feynman;
#[path = "d0409_outer_weights/poly.rs"]
#[allow(dead_code)]
mod poly;
#[path = "d0409_bubble/project.rs"]
#[allow(dead_code)]
mod project;
#[path = "d0409_e12/weight.rs"]
#[allow(dead_code)]
mod weight;
use feynman::Test;
use project::{Chart, Directions, Outer, Projector};
use rug::Rational as Q;
use serde::Deserialize;
use serde_json::{Value, json};
use std::{collections::BTreeMap, path::Path, time::Instant};
use weight::Frac;

type Powers = [i16; 11];
const D0409: &str = "03d24d5e579365973675dfdb14728450";

#[derive(Deserialize)]
struct Form {
    numerator: Vec<String>,
    denominator: Vec<String>,
}
#[derive(Deserialize)]
struct Term {
    powers: Powers,
    coefficient: [Form; 2],
}
#[derive(Deserialize)]
struct Input {
    event: [String; 6],
    route: String,
    lane: String,
    terms: Vec<Term>,
}

/// Sector-95 chart (bubble momentum K=k+p1, Y=D8, spectators D1..D4), as in d0409_e10_bubble.
fn chart95(values: &[Q; 6]) -> Chart {
    use algebra::*;
    let mut c = Chart::new(values);
    let [_, _, t13, _, _, t24] = values;
    let (y, t1, t2, t3, t4) = (atom(0, 1), atom(1, 1), atom(2, 1), atom(3, 1), atom(4, 1));
    c.longitudinal = [
        sum(&[(&t3, 1), (&y, -1)]),
        sum(&[(&t2, 1), (&t4, -1), (&term(ZERO, Q::from(1) - t13), 1)]),
        sum(&[(&t3, 1), (&t1, -1), (&term(ZERO, t24.clone() - 1), 1)]),
        sum(&[(&y, 1), (&t4, -1)]),
    ];
    c.offset = std::array::from_fn(|_| Q::new());
    c
}
fn frac(f: &Form) -> Result<Frac, String> {
    Ok(Frac::new(
        poly::from_strings(&f.numerator)?,
        poly::from_strings(&f.denominator)?,
    ))
}
fn form(f: &Frac) -> Value {
    json!({"numerator":poly::text(&f.n),"denominator":poly::text(&f.d)})
}
fn main() -> Result<(), String> {
    let a = std::env::args().skip(1).collect::<Vec<_>>();
    if a.len() != 3 || !matches!(a[0].as_str(), "x" | "y") {
        return Err("usage: d0409_full_triangle_bubble x|y bubble-words.json composed.json".into());
    }
    let begin = Instant::now();
    let x = a[0] == "x";
    let bytes = std::fs::read(&a[1]).map_err(|e| e.to_string())?;
    let input: Input = serde_json::from_slice(&bytes).map_err(|e| e.to_string())?;
    let want = if x { "X_bubble_integration" } else { "Y_bubble_integration" };
    if input.route != want {
        return Err(format!("expected route {want}, found {}", input.route));
    }
    let ev: [Q; 6] = input
        .event
        .iter()
        .map(|s| algebra::q(s))
        .collect::<Result<Vec<_>, _>>()?
        .try_into()
        .map_err(|_| "six invariants")?;
    let chart = if x { Chart::new(&ev) } else { chart95(&ev) };
    let specifications = [
        ("37/10", [7, 0, 0, 0, 0]),
        ("29/7", [-2, 3, -5, 11, -7]),
        ("17/5", [13, -1, 7, 4, 5]),
    ];
    let mut tests = specifications
        .iter()
        .map(|(d, pt)| Ok(Test::new(algebra::q(d)?, pt.map(Q::from), &chart)))
        .collect::<Result<Vec<_>, String>>()?;
    let mut projectors = BTreeMap::<[i8; 2], Projector>::new();
    let mut frame = BTreeMap::<Outer, [Frac; 2]>::new();
    let (mut checks, mut outer_terms, mut max_rank) = (0usize, 0usize, 0usize);
    let (mut controls, mut controls_failing) = (0usize, 0usize);
    let mut caps_count = BTreeMap::<String, usize>::new();
    let (mut projection_seconds, mut check_seconds) = (0., 0.);
    for t in &input.terms {
        let p = t.powers;
        // (inner A index, cancelled light line, central outer, spectator order)
        let (ia, cancelled, central, spect) = if x {
            (5, 4, 3, [0, 1, 2, 7])
        } else {
            (4, 5, 7, [0, 1, 2, 3])
        };
        let (ca, cb) = (p[ia], p[6]);
        if ca < 1 || cb < 1 || p[cancelled] > 0 || p[central] < 1 {
            return Err(format!("not a {want} word: {p:?}"));
        }
        let m = -p[cancelled];
        if m > 0 {
            // D5=(A-2q.p1) [x] or D6=A+2l.p1 [y]: only valid when A is undotted (A terms scaleless).
            return Err(format!("cancelled-line numerator with dotted inner line: {p:?}"));
        }
        let caps = [ca as i8, cb as i8];
        *caps_count.entry(format!("{ca},{cb}")).or_default() += 1;
        let ns: Directions = [-p[8], -p[9], -p[10], m].map(|v| v as u8);
        let rank = ns.iter().map(|&v| usize::from(v)).sum::<usize>();
        max_rank = max_rank.max(rank);
        let projector = projectors
            .entry(caps)
            .or_insert_with(|| Projector::new(caps, &chart));
        let s = Instant::now();
        let expanded = projector.expand(ns);
        projection_seconds += s.elapsed().as_secs_f64();
        let s = Instant::now();
        for test in tests.iter_mut() {
            let actual = test.actual(&expanded, rank);
            if actual != test.expected(ns, [ca as i8, cb as i8]) {
                return Err(format!("Feynman-parameter check failed for {p:?}"));
            }
            checks += 1;
            // Falsifying control: the same projection read as the opposite dot placement.
            if ca != cb {
                controls += 1;
                if actual != test.expected(ns, [cb as i8, ca as i8]) {
                    controls_failing += 1;
                }
            }
        }
        check_seconds += s.elapsed().as_secs_f64();
        let w = [frac(&t.coefficient[0])?, frac(&t.coefficient[1])?];
        let shift: [i8; 5] = [
            (p[central] - 1) as i8,
            (p[spect[0]] - 1) as i8,
            (p[spect[1]] - 1) as i8,
            (p[spect[2]] - 1) as i8,
            (p[spect[3]] - 1) as i8,
        ];
        let h = (0..rank / 2).map(|j| 2 * j as i32 - 1).collect::<Vec<_>>();
        let den = poly::factors(&h); // prod (d+2j-1), already in epsilon
        for (k, d_poly) in &expanded {
            let key: Outer = std::array::from_fn(|i| k[i] + shift[i]);
            let f = Frac::new(poly::affine_d(d_poly), den.clone());
            let slot = frame
                .entry(key)
                .or_insert_with(|| [Frac::zero(), Frac::zero()]);
            for j in 0..2 {
                slot[j] = slot[j].plus(&w[j].product(&f));
            }
            outer_terms += 1;
        }
    }
    frame.retain(|_, w| w.iter().any(|f| !f.is_zero()));
    let full = frame.keys().filter(|k| k[1..] == [1; 4]).count();
    if full != 0 {
        return Err("full-spectator outer word: needs the archived six-line recurrence".into());
    }
    let out = if x {
        let terms = frame
            .iter()
            .map(|(k, w)| {
                let d = poly::lcm(&w[0].d, &w[1].d).unwrap();
                let num = |f: &Frac| poly::mul(&f.n, &poly::exact(&d, &f.d).unwrap());
                json!({"powers":k,"real_numerator":poly::text(&num(&w[0])),"imaginary_numerator":poly::text(&num(&w[1])),"denominator":poly::text(&d)})
            })
            .collect::<Vec<_>>();
        json!({"schema":"pp-tth.d0409.next-e9-daughter-composed-scalar.v1","campaign":"d0409-full-triangle stage 3, Euler first","graph":D0409,"event":input.event,"lane":input.lane,
            "outer_order":["e8","e5","e6","e7","e12"],"variable":"epsilon","d":"4-2*epsilon","input_blake3":blake3::hash(&bytes).to_hex().to_string(),
            "normalization":"Dotted light bubble e10,e11 integrated; B(1,1;X) with X=k^2 factored out; powers [c,a1..a4] mean X^-c and native outer powers on e5,e6,e7,e12. Weights include the exact light-triangle identity coefficients.",
            "terms":terms})
    } else {
        let terms = frame
            .iter()
            .map(|(k, w)| json!({"powers":k,"coefficient":[form(&w[0]),form(&w[1])]}))
            .collect::<Vec<_>>();
        json!({"schema":"pp-tth.d0409.e12-paper95.v1","campaign":"d0409-full-triangle stage 3, (l+p1) shift first","event":input.event,"lane":input.lane,
            "outer_order":["e12","e5","e6","e7","e8"],"input_blake3":blake3::hash(&bytes).to_hex().to_string(),
            "normalization":"Dotted light bubble e9,e11 integrated; B(1,1;Y) with Y=(k+p1)^2 factored out; powers [c,a1..a4] mean Y^-c and native outer powers on D1..D4. Weights include the exact light-triangle identity coefficients.",
            "proper_terms":terms})
    };
    let mut b = serde_json::to_vec(&out).map_err(|e| e.to_string())?;
    b.push(b'\n');
    std::fs::write(Path::new(&a[2]), b).map_err(|e| e.to_string())?;
    println!(
        "{}",
        json!({"mode":a[0],"lane":input.lane,"words":input.terms.len(),"inner_caps":caps_count,"maximum_rank":max_rank,"outer_terms_before_merging":outer_terms,
            "outer_words":frame.len(),"exact_feynman_parameter_checks":checks,"exchanged_dot_controls":controls,"exchanged_dot_controls_failing":controls_failing,
            "seconds":{"projection":projection_seconds,"feynman_checks":check_seconds,"total":begin.elapsed().as_secs_f64()}})
    );
    Ok(())
}
