//! Event realization report: exact algebraic momenta, exact identities, certified binary64 momenta,
//! masses and invariants (nearest, ties-to-even), exactly recomputed invariants of the ROUNDED momenta with
//! exact relative shifts (rendered upward), and the exact orientation of the rounded momenta.
use crate::event::*;
use crate::radical::*;
use crate::round::{Mode, q_of};
use crate::util::*;
use numerica::domains::rational::Rational;
use serde_json::{Value, json};

pub const SCHEMA: &str = "qqlive-core-event-v2";

pub struct Realization {
    pub event: Nl1Event,
    pub exact: ExactMom,
    pub identities: Value,
    /// certified binary64 momenta (GeV), legs q, qbar, t, tbar, H; components (E,x,y,z)
    pub p64: [[f64; 4]; 5],
    pub proofs_strict: usize,
    pub proofs_tie: usize,
    pub proofs_zero: usize,
    /// exact upper bound of |f - x| / |x| over all nonzero momentum components (see `BinProof::rel_err_bound`)
    pub max_component_rel_err: Rational,
    pub native_rel_shift_rounded: [Rational; 6],
    pub chart_abs_shift_rounded: [Rational; 7],
    pub shell_rel_rounded: [Rational; 5],
    pub conservation_rel_rounded: [Rational; 4],
    pub det_sign_rounded: i32,
    pub mt64: f64,
    pub mh64: f64,
    pub native64: [f64; 6],
    pub chart64: [f64; 7],
}

fn mdot(a: &[Rational; 4], b: &[Rational; 4]) -> Rational {
    &(&(&(&a[0] * &b[0]) - &(&a[1] * &b[1])) - &(&a[2] * &b[2])) - &(&a[3] * &b[3])
}

fn tally_kind(kind: &str, st: &mut usize, ti: &mut usize, ze: &mut usize) {
    match kind {
        "strict_interior" => *st += 1,
        "tie_to_even" => *ti += 1,
        "exact_zero" => *ze += 1,
        _ => {}
    }
}

fn tally(p: &Value, st: &mut usize, ti: &mut usize, ze: &mut usize) {
    tally_kind(p["kind"].as_str().unwrap_or(""), st, ti, ze)
}

pub fn realize(ev: &Nl1Event) -> Result<Realization, String> {
    let m = exact_momenta(ev)?;
    let identities = exact_identities(ev, &m)?;
    let (mut st, mut ti, mut ze) = (0usize, 0usize, 0usize);
    let mut p64 = [[0f64; 4]; 5];
    let mut pq: [[Rational; 4]; 5] = Default::default();
    let mut max_rel = rz();
    for i in 0..5 {
        for mu in 0..4 {
            let pr = certified_bin(&m.p[i][mu], Mode::NearestEven)?;
            tally_kind(pr.kind, &mut st, &mut ti, &mut ze);
            p64[i][mu] = pr.f;
            pq[i][mu] = q_of(pr.f);
            // exact bound of |f - x| / |x| from the proven bin [lo, hi] (typed rationals, no text round trip):
            // max(|f - lo|, |hi - f|) / min(|lo|, |hi|); asymmetric bins at binade boundaries use the larger side
            if m.p[i][mu].sign() != 0 {
                let r = pr.rel_err_bound().ok_or_else(|| "rounding_proof: nonzero component without a one-signed bin".to_string())?;
                if r > max_rel {
                    max_rel = r;
                }
            }
        }
    }
    let (mt64, pm) = certified_f64(&m.mt, Mode::NearestEven)?;
    tally(&pm, &mut st, &mut ti, &mut ze);
    let (mh64, ph) = certified_f64(&m.mh, Mode::NearestEven)?;
    tally(&ph, &mut st, &mut ti, &mut ze);
    let native = ev.native();
    let chart = ev.chart();
    let mut native64 = [0f64; 6];
    for i in 0..6 {
        let (f, p) = certified_f64(&Rad::rat(native[i].clone()), Mode::NearestEven)?;
        tally(&p, &mut st, &mut ti, &mut ze);
        native64[i] = f;
    }
    let mut chart64 = [0f64; 7];
    for i in 0..7 {
        let (f, p) = certified_f64(&Rad::rat(chart[i].clone()), Mode::NearestEven)?;
        tally(&p, &mut st, &mut ti, &mut ze);
        chart64[i] = f;
    }
    // exact invariants of the rounded momenta (masses exact rationals, never from f64)
    let mt2 = mt2();
    let m2 = [rz(), rz(), mt2.clone(), mt2.clone(), ri(MH * MH)];
    let escale = pq.iter().map(|v| v[0].abs()).fold(rz(), |a, b| if b > a { b } else { a });
    let e2 = &escale * &escale;
    let mut shell: [Rational; 5] = Default::default();
    for i in 0..5 {
        shell[i] = (&mdot(&pq[i], &pq[i]) - &m2[i]).abs() / &e2;
    }
    let mut cons: [Rational; 4] = Default::default();
    for mu in 0..4 {
        let r = &(&(&(&pq[0][mu] + &pq[1][mu]) - &pq[2][mu]) - &pq[3][mu]) - &pq[4][mu];
        cons[mu] = r.abs() / &escale;
    }
    let add = |a: &[Rational; 4], b: &[Rational; 4], sg: i64| -> [Rational; 4] {
        let k = ri(sg);
        [&a[0] + &(&k * &b[0]), &a[1] + &(&k * &b[1]), &a[2] + &(&k * &b[2]), &a[3] + &(&k * &b[3])]
    };
    let inv = |v: [Rational; 4]| &mdot(&v, &v) / &mt2;
    let nat_r = [
        &mdot(&pq[4], &pq[4]) / &mt2,
        inv(add(&pq[0], &pq[1], 1)),
        inv(add(&pq[0], &pq[2], -1)),
        inv(add(&pq[0], &pq[3], -1)),
        inv(add(&pq[1], &pq[2], -1)),
        inv(add(&pq[1], &pq[3], -1)),
    ];
    let mut nrel: [Rational; 6] = Default::default();
    for i in 0..6 {
        let sc = native[i].abs();
        nrel[i] = if sc.is_zero() { (&nat_r[i] - &native[i]).abs() } else { (&nat_r[i] - &native[i]).abs() / &sc };
    }
    // chart from the rounded momenta, absolute shift in mt^2 units (chart entries may vanish)
    let chart_r = chart_from_native(&nat_r);
    let mut cabs: [Rational; 7] = Default::default();
    for i in 0..7 {
        cabs[i] = (&chart_r[i] - &chart[i]).abs();
    }
    let d = det4([&pq[0], &pq[1], &pq[2], &pq[3]]);
    let det_sign_rounded = sign(&d);
    if det_sign_rounded != ev.orientation {
        return Err("certified orientation failed: det of rounded binary64 momenta has wrong sign".into());
    }
    if !(0..5).all(|i| p64[i][0] > 0.0) {
        return Err("rounded energies not positive".into());
    }
    Ok(Realization {
        event: ev.clone(),
        exact: m,
        identities,
        p64,
        proofs_strict: st,
        proofs_tie: ti,
        proofs_zero: ze,
        max_component_rel_err: max_rel,
        native_rel_shift_rounded: nrel,
        chart_abs_shift_rounded: cabs,
        shell_rel_rounded: shell,
        conservation_rel_rounded: cons,
        det_sign_rounded,
        mt64,
        mh64,
        native64,
        chart64,
    })
}

fn up(q: &Rational) -> String {
    render_decimal(q, 4, 1).0
}
fn maxq<'a>(v: impl Iterator<Item = &'a Rational>) -> Rational {
    v.fold(rz(), |a, b| if b > &a { b.clone() } else { a })
}
pub fn f64s(f: f64) -> Value {
    json!({"repr": format!("{f:e}"), "bits": format!("{:016x}", f.to_bits())})
}

impl Realization {
    pub fn to_json(&self) -> Value {
        let ev = &self.event;
        let native = ev.native();
        let chart = ev.chart();
        let legs = ["q", "qbar", "t", "tbar", "H"];
        let mut exact = serde_json::Map::new();
        let mut b64 = serde_json::Map::new();
        for i in 0..5 {
            exact.insert(legs[i].into(), Value::Array(self.exact.p[i].iter().map(|x| x.to_json()).collect()));
            b64.insert(legs[i].into(), Value::Array(self.p64[i].iter().map(|f| f64s(*f)).collect()));
        }
        let margin = &self.exact.planarity_margin;
        json!({
            "schema": SCHEMA,
            "event_sha256": ev.sha256,
            "event_line": ev.line.trim_end_matches('\n'),
            "orientation": ev.orientation,
            "units": "GeV for momenta and masses; invariants in units of mt^2",
            "frame": "metric (+,-,-,-), components (E,x,y,z); CM frame; p1=q along +z, p2=qbar along -z, p3=t with x>0,y=0, \
p4=tbar with sign(y4) = -orientation, p5=H by conservation; orientation = sign det[p1;p2;p3;p4]",
            "masses_exact": {"mt_GeV": rstr(&mt()), "mH_GeV": rstr(&ri(MH)), "h": rstr(&h())},
            "native_exact": native_names().iter().zip(native.iter()).map(|(n, q)| (n.to_string(), Value::String(rstr(q)))).collect::<serde_json::Map<_,_>>(),
            "chart_crossed_T1_exact": chart_names().iter().zip(chart.iter()).map(|(n, q)| (n.to_string(), Value::String(rstr(q)))).collect::<serde_json::Map<_,_>>(),
            "momenta_exact_c_sqrt_r": exact,
            "exact_identities": self.identities,
            "planarity_margin_y4sq_over_E4sq": {"exact": rstr(margin), "approx": up(margin), "below_reference_1e-3": margin < &rq(1, 1000)},
            "binary64": {
                "rounding": "nearest ties-to-even, every value proven by exact signed squared inequalities at bin midpoints",
                "proofs": {"strict_interior": self.proofs_strict, "tie_to_even": self.proofs_tie, "exact_zero": self.proofs_zero},
                "momenta": b64,
                "mt": f64s(self.mt64), "mH": f64s(self.mh64),
                "native": self.native64.iter().map(|f| f64s(*f)).collect::<Vec<_>>(),
                "chart": self.chart64.iter().map(|f| f64s(*f)).collect::<Vec<_>>(),
                "max_component_rel_err_upper": up(&self.max_component_rel_err),
                "rounded_momenta_exact_checks": {
                    "det_sign": self.det_sign_rounded,
                    "orientation_certified": self.det_sign_rounded == ev.orientation,
                    "max_shell_rel_over_Emax2_upper": up(&maxq(self.shell_rel_rounded.iter())),
                    "max_conservation_rel_over_Emax_upper": up(&maxq(self.conservation_rel_rounded.iter())),
                    "native_rel_shift_upper": self.native_rel_shift_rounded.iter().map(up).collect::<Vec<_>>(),
                    "chart_abs_shift_mt2_upper": self.chart_abs_shift_rounded.iter().map(up).collect::<Vec<_>>(),
                },
            },
            "provenance": "computed by qqlive-core from the input line only; no lookup, cache or historic values",
        })
    }
}

/// realize one NL1v1 line and return the compact JSON report
pub fn realize_line(line: &str) -> Result<String, String> {
    let ev = parse_line(line)?;
    let r = realize(&ev)?;
    serde_json::to_string(&r.to_json()).map_err(|e| e.to_string())
}
