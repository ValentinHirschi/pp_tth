//! Embedded inner-loop IBPs for the massless bubble on the gluon of a four-top pentagon.
//! The outer momentum is sampled at explicit points in the physical external span.
use super::{GeneratedRows, Zp, image};
use crate::ibp::Laporta;
use crate::routed::ROUTED_VARS;
use serde_json::{Value, json};
use std::time::Instant;
use symbolica::domains::finite_field::{FiniteFieldCore, Zp64};
use symbolica::domains::{Field, Ring, RingOps};
use symbolica::prelude::Rational;

#[derive(Clone, Copy)]
pub enum PentagonRoute {
    Gg,
    Quark,
    QuarkCrossed,
    /// After pinching D0409 edges 12 and 10, the remaining inner bubble carries K=k+p1.
    D0409Paper95,
}
impl PentagonRoute {
    fn physical_corner(self) -> [i16; 11] {
        let central = match self {
            Self::D0409Paper95 => 0,
            Self::Gg | Self::Quark | Self::QuarkCrossed => 2,
        };
        [1, 1, central, 1, 1, 1, 1, 0, 0, 0, 0]
    }
    pub fn lines(self) -> [([i16; 4], i64); 4] {
        match self {
            Self::Gg => [
                ([0, 0, 0, -1], 6),
                ([0, 0, 1, 0], 6),
                ([0, 1, 0, -1], 6),
                ([1, 1, 0, -1], 6),
            ],
            Self::QuarkCrossed => Self::Quark
                .lines()
                .map(|([a, b, c, d], pdg)| ([b, a, d, c], pdg)),
            Self::Quark => [
                ([1, 1, -1, 0], 6),
                ([0, 0, 0, 1], 6),
                ([1, 1, 0, 0], 21),
                ([1, 0, 0, 0], 1),
            ],
            Self::D0409Paper95 => [
                ([0, 1, 0, -1], 6),
                ([-1, 0, 1, 0], 6),
                ([0, 1, 0, 0], 21),
                ([-1, 0, 0, 0], 21),
            ],
        }
    }
    pub(super) fn name(self) -> &'static str {
        match self {
            Self::Gg => "gg-five-point-pentagon-bubble",
            Self::Quark => "qqbar-five-point-pentagon-bubble",
            Self::QuarkCrossed => "qqbar-crossed-five-point-pentagon-bubble",
            Self::D0409Paper95 => "gg-D0409-e12-e10-T1-mask95-bubble",
        }
    }
    pub(super) fn source(self) -> String {
        let specs = match self {
            Self::Gg => {
                "prop(T1,(q-tb)^2-1,1),prop(T2,(q+t)^2-1,1),prop(T3,(q+p2-tb)^2-1,1),prop(T4,(q+p1+p2-tb)^2-1,1),"
            }
            Self::QuarkCrossed => {
                "prop(T1,(q+p1+p2-tb)^2-1,1),prop(T2,(q+t)^2-1,1),prop(T3,(q+p1+p2)^2,1),prop(T4,(q+p2)^2,1),"
            }
            Self::Quark => {
                "prop(T1,(q+p1+p2-t)^2-1,1),prop(T2,(q+tb)^2-1,1),prop(T3,(q+p1+p2)^2,1),prop(T4,(q+p1)^2,1),"
            }
            Self::D0409Paper95 => {
                "prop(T1,(q+p2-tb)^2-1,1),prop(T2,(q-p1+t)^2-1,1),prop(T3,(q+p2)^2,1),prop(T4,(q-p1)^2,1),"
            }
        };
        format!(
            concat!(
                "I(name(embedded_nf),loops(k,q),externals(p1,p2,t,tb),parameters(d,h,s,t13,t14,t23,t24),dimension(d),",
                "prop(A,k^2,1),prop(B,(k-q)^2,1),prop(X,q^2,1),{}",
                "prop(Z1,2*sp(k,p1),0),prop(Z2,2*sp(k,p2),0),prop(Z3,2*sp(k,t),0),prop(Z4,2*sp(k,tb),0),",
                "gram(p1,p1,0),gram(p2,p2,0),gram(t,t,1),gram(tb,tb,1),gram(p1,p2,s/2),",
                "gram(p1,t,(1-t13)/2),gram(p1,tb,(1-t14)/2),gram(p2,t,(1-t23)/2),gram(p2,tb,(1-t24)/2),",
                "gram(t,tb,(h+2-s-t13-t14-t23-t24)/2))"
            ),
            specs
        )
    }
}
const FIBRE_VARS: [&str; 4] = ["d", "x", "t", "u"];
const FIBRE_TARGETS: [[i16; 3]; 8] = [
    [1, 1, 0],
    [2, 1, 0],
    [1, 2, 0],
    [2, 2, 0],
    [1, 1, -1],
    [1, 1, -2],
    [2, 1, -1],
    [1, 2, -2],
];

fn fibre_source(fixed: Option<[u64; 4]>) -> String {
    let (decl, vals) = if let Some(v) = fixed {
        ("", v.map(|a| a.to_string()))
    } else {
        ("parameters(d,x,t,u),", FIBRE_VARS.map(str::to_string))
    };
    let [d, x, t, u] = vals;
    format!(
        "I(name(inner),loops(k),externals(q,w),{decl}dimension({d}),prop(A,k^2,1),prop(B,(k-q)^2,1),prop(Z,2*sp(k,w),0),gram(q,q,{x}),gram(w,w,{t}),gram(q,w,({u})/2))"
    )
}
fn signed(f: &Zp64, n: i16) -> Zp {
    if n < 0 {
        f.neg(&f.to_element(n.unsigned_abs().into()))
    } else {
        f.to_element(n as u64)
    }
}
fn power(f: &Zp64, v: Zp, n: i16) -> Result<Zp, String> {
    if n < 0 && f.is_zero(&v) {
        return Err("outer line vanishes at sampled loop momentum".into());
    }
    Ok(if n < 0 {
        f.pow(&f.inv(&v), n.unsigned_abs().into())
    } else {
        f.pow(&v, n as u64)
    })
}
pub(super) fn external_gram(f: &Zp64, point: [Zp; 7]) -> [[Zp; 4]; 4] {
    let [_, h, s, t13, t14, t23, t24] = point;
    let one = f.one();
    let two = f.to_element(2);
    let half = f.inv(&two);
    let mut g = [[f.zero(); 4]; 4];
    let tt = [s, t13, t14, t23, t24]
        .iter()
        .fold(f.add(&h, &two), |a, b| f.sub(&a, b));
    for (i, j, dot2) in [
        (0, 1, s),
        (0, 2, f.sub(&one, &t13)),
        (0, 3, f.sub(&one, &t14)),
        (1, 2, f.sub(&one, &t23)),
        (1, 3, f.sub(&one, &t24)),
        (2, 3, tt),
        (2, 2, two),
        (3, 3, two),
    ] {
        g[i][j] = f.mul(&half, &dot2);
        g[j][i] = g[i][j];
    }
    g
}
struct Fibre<'a> {
    f: &'a Zp64,
    d: Zp,
    x: Zp,
    u: [Zp; 4],
    g: [[Zp; 4]; 4],
    outer: [Zp; 5],
}
impl<'a> Fibre<'a> {
    fn new(f: &'a Zp64, point: [Zp; 7], q: [i16; 4], route: PentagonRoute) -> Result<Self, String> {
        let d = point[0];
        let one = f.one();
        let two = f.to_element(2);
        let g = external_gram(f, point);
        let bilinear = |a: [i16; 4], b: [i16; 4]| {
            let mut r = f.zero();
            for i in 0..4 {
                for j in 0..4 {
                    f.add_mul_assign(&mut r, &signed(f, a[i] * b[j]), &g[i][j]);
                }
            }
            r
        };
        let x = bilinear(q, q);
        let u = std::array::from_fn(|j| {
            f.mul(
                &two,
                &bilinear(q, std::array::from_fn(|i| i16::from(i == j))),
            )
        });
        let mut outer = [x; 5];
        for (i, (r, pdg)) in route.lines().into_iter().enumerate() {
            let qr = std::array::from_fn(|j| q[j] + r[j]);
            outer[1 + i] = f.sub(&bilinear(qr, qr), &f.to_element(u64::from(pdg == 6)));
        }
        if outer.iter().any(|v| f.is_zero(v)) || d == one {
            return Err("singular outer momentum or angular dimension".into());
        }
        Ok(Self {
            f,
            d,
            x,
            u,
            g,
            outer,
        })
    }
    // Independent radial reduction by the contiguous massless two-point beta integral.
    fn radial(&self, a: i16, b: i16) -> Result<Zp, String> {
        let f = self.f;
        if a <= 0 || b <= 0 {
            return Ok(f.zero());
        }
        let halfd = f.div(&self.d, &f.to_element(2));
        let mut c = f.one();
        for (a0, b0) in (1..a).map(|i| (i, 1)).chain((1..b).map(|j| (j, a))) {
            let sum = signed(f, a0 + b0);
            let num = f.mul(
                &f.sub(&sum, &halfd),
                &f.sub(&f.sub(&self.d, &sum), &f.one()),
            );
            let den = f.mul(
                &self.x,
                &f.mul(
                    &signed(f, a0),
                    &f.sub(&f.sub(&halfd, &signed(f, a0)), &f.one()),
                ),
            );
            if f.is_zero(&den) {
                return Err("singular radial index recurrence".into());
            }
            c = f.mul(&c, &f.div(&num, &den));
        }
        Ok(c)
    }
    // Angular projection of (2 k.v) and (2 k.v)(2 k.w); each supplied entry is 2q.v.
    fn moment(&self, a: i16, b: i16, axes: &[Zp], vw: Zp) -> Result<Zp, String> {
        let f = self.f;
        let x = self.x;
        let r = self.radial(a, b)?;
        if a <= 0 || b <= 0 || axes.is_empty() {
            return Ok(r);
        }
        let ra = self.radial(a - 1, b)?;
        let rb = self.radial(a, b - 1)?;
        let two = f.to_element(2);
        let four = f.to_element(4);
        let tx = f.add(&f.sub(&ra, &rb), &f.mul(&x, &r));
        if axes.len() == 1 {
            return Ok(f.div(&f.mul(&tx, &axes[0]), &f.mul(&two, &x)));
        }
        if axes.len() != 2 {
            return Err("embedded checker accepts tensor rank through two".into());
        }
        let mut t2 = f.add(&self.radial(a - 2, b)?, &self.radial(a, b - 2)?);
        f.add_mul_assign(&mut t2, &f.mul(&x, &x), &r);
        f.add_mul_assign(&mut t2, &f.mul(&two, &x), &f.sub(&ra, &rb));
        f.sub_mul_assign(&mut t2, &two, &self.radial(a - 1, b - 1)?);
        let uv = f.mul(&axes[0], &axes[1]);
        let proj = f.div(&uv, &f.mul(&four, &x));
        let parallel = f.div(&f.mul(&t2, &proj), &x);
        let perp = f.div(
            &f.mul(
                &f.sub(&f.mul(&four, &ra), &f.div(&t2, &x)),
                &f.sub(&vw, &proj),
            ),
            &f.sub(&self.d, &f.one()),
        );
        Ok(f.add(&parallel, &perp))
    }
    fn integral(&self, n: [i16; 11], corner: &[i16; 11]) -> Result<Zp, String> {
        if n[7..].iter().any(|i| *i > 0) {
            return Err("unexpected positive ISP power".into());
        }
        let isps: Vec<_> = n[7..]
            .iter()
            .enumerate()
            .flat_map(|(i, n)| std::iter::repeat_n(i, n.unsigned_abs() as usize))
            .collect();
        let axes: Vec<_> = isps.iter().map(|&i| self.u[i]).collect();
        let vw = if isps.len() == 2 {
            self.g[isps[0]][isps[1]]
        } else {
            self.f.zero()
        };
        let mut m = self.moment(n[0], n[1], &axes, vw)?;
        for j in 0..5 {
            m = self
                .f
                .mul(&m, &power(self.f, self.outer[j], corner[j + 2] - n[j + 2])?);
        }
        Ok(m)
    }
}

pub fn measure(route: PentagonRoute, events: &[(String, [Rational; 6])]) -> Result<Value, String> {
    if events.len() < 2 {
        return Err("two real external charts required".into());
    }
    let start = Instant::now();
    let corner = route.physical_corner();
    let source = route.source();
    let full = GeneratedRows::<11>::compile(&source, &ROUTED_VARS, 12)?;
    let native = Laporta::new(&fibre_source(None), &FIBRE_VARS, &FIBRE_TARGETS)?;
    let setup_seconds = start.elapsed().as_secs_f64();
    let mut samples = vec![];
    for (event, chart) in events {
        for dim in ["7/2", "23/5"] {
            let d = Rational::from(dim.parse::<rug::Rational>().map_err(|e| e.to_string())?);
            for p in [2_147_483_647, 1_000_000_007] {
                let f = Zp64::new(p);
                let mut point = [f.zero(); 7];
                point[0] = image(&f, &d)?;
                for (v, r) in point[1..].iter_mut().zip(chart) {
                    *v = image(&f, r)?;
                }
                for q in [[2, 1, 1, -1], [1, -2, 2, 1]] {
                    let fibre = Fibre::new(&f, point, q, route)?;
                    let analytic_start = Instant::now();
                    let mut full_rows = 0;
                    let mut terms = 0;
                    let mut nonempty = 0;
                    for (a, b) in [(1, 1), (2, 1), (1, 2)] {
                        for axis in [None, Some(0), Some(1), Some(2), Some(3)] {
                            let mut seed = corner;
                            seed[0] = a;
                            seed[1] = b;
                            if let Some(i) = axis {
                                seed[7 + i] = -1;
                            }
                            for op in [0, 2, 4, 6, 8, 10] {
                                let row = full.row(&f, &point, seed, &[(op, 1)])?;
                                let mut sum = f.zero();
                                let mut live = 0;
                                for (&n, c) in &row {
                                    let value = fibre.integral(n, &corner)?;
                                    f.add_mul_assign(&mut sum, c, &value);
                                    live += usize::from(!f.is_zero(&value));
                                }
                                if !f.is_zero(&sum) {
                                    return Err(format!(
                                        "full embedded inner IBP {op} on {seed:?} gives residue {} at {event}, d={dim}, q={q:?}, p={p}",
                                        f.from_element(&sum)
                                    ));
                                }
                                terms += row.len();
                                full_rows += 1;
                                nonempty += usize::from(live > 0);
                            }
                        }
                    }
                    let full_seconds = analytic_start.elapsed().as_secs_f64();
                    let mut views = vec![];
                    let mut fit_seconds = 0.;
                    let mut select_seconds = 0.;
                    for a in 0..4 {
                        for b in a..4 {
                            // Diagonal moments and polarization of p_a+p_b cover all ten rank-two contractions.
                            let u = if a == b {
                                fibre.u[a]
                            } else {
                                f.add(&fibre.u[a], &fibre.u[b])
                            };
                            let t = if a == b {
                                fibre.g[a][a]
                            } else {
                                f.add(
                                    &f.add(&fibre.g[a][a], &fibre.g[b][b]),
                                    &f.mul(&f.to_element(2), &fibre.g[a][b]),
                                )
                            };
                            let coords = [point[0], fibre.x, t, u].map(|x| f.from_element(&x));
                            let time = Instant::now();
                            let table = native.residue_table(p, &coords, false)?;
                            fit_seconds += time.elapsed().as_secs_f64();
                            let time = Instant::now();
                            let fixed = Laporta::fixed_point(
                                &fibre_source(Some(coords)),
                                &FIBRE_TARGETS,
                                p,
                            )?;
                            let check = fixed.residue_table(p, &[], true)?;
                            select_seconds += time.elapsed().as_secs_f64();
                            if table.masters != [[1, 1, 0]]
                                || table.masters != check.masters
                                || table.values != check.values
                            {
                                return Err("conditional Laporta selection disagrees".into());
                            }
                            let mut residues = vec![];
                            for (&[ai, bi, z], r) in FIBRE_TARGETS.iter().zip(&table.values) {
                                let axes = vec![u; z.unsigned_abs() as usize];
                                let expected = f.from_element(&fibre.moment(ai, bi, &axes, t)?);
                                if r != &[expected] {
                                    return Err(format!(
                                        "conditional rank target {:?} differs at {event}",
                                        [ai, bi, z]
                                    ));
                                }
                                residues.push(expected);
                            }
                            views.push(json!({"axes":[a,b],"conditional_gram_d_x_t_u":coords,"values":residues,"new_pivots":fixed.stats.closure_pivots,"new_rank":fixed.stats.rank}));
                        }
                    }
                    samples.push(json!({"event":event,"external_chart":chart.iter().map(ToString::to_string).collect::<Vec<_>>(),"d":dim,"prime":p,"outer_momentum_in_p1_p2_pt_ptbar":q,
                        "outer_denominator_residues":fibre.outer.map(|v|f.from_element(&v)),"full_dk_rows":full_rows,"full_rows_with_nonzero_integrals":nonempty,"full_raw_terms":terms,"full_row_and_angular_seconds":full_seconds,
                        "conditional_laporta_probe_seconds":fit_seconds,"conditional_fresh_selections_and_probes_seconds":select_seconds,"conditional_views":views}));
                }
            }
        }
    }
    Ok(
        json!({"schema":"pp-tth-two-loop-five-point-inner-ibp-v1","sector":route.name(),"source":source,"conditional_master":"I_inner(1,1,0)","conditional_targets":FIBRE_TARGETS,"full_corner":corner,
        "full_ordinary_templates":12,"tested_inner_differentiation_ordinals":[0,2,4,6,8,10],"conditional_selection":native.stats,"scope":"Full embedded inner IBPs at sampled outer momentum; the q integral and its outer master reduction are unevaluated.","setup_seconds":setup_seconds,"samples":samples,"total_seconds":start.elapsed().as_secs_f64()}),
    )
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn d0409_paper95_matches_native_shifted_outer_and_remaining_bubble_edges() {
        let source: Value =
            serde_json::from_str(include_str!("../../fixtures/two-loop-gg-d0409-source.json"))
                .unwrap();
        let graph = &source["native_graph"];
        assert_eq!(graph["id"], "03d24d5e579365973675dfdb14728450");
        assert_eq!(graph["closed_quark_edges"], json!([[9, 10, 11]]));
        let check = |id: usize, species: i64, loops: [i16; 2], shift: [i16; 4]| {
            let edge = graph["edges"]
                .as_array()
                .unwrap()
                .iter()
                .find(|v| v["edge"].as_u64() == Some(id as u64))
                .unwrap();
            assert_eq!(edge["pdg"].as_i64().unwrap().abs(), species);
            let native_loops: [i16; 2] = serde_json::from_value(edge["loops"].clone()).unwrap();
            let native_shift: [i16; 4] = serde_json::from_value(edge["shift"].clone()).unwrap();
            assert!(
                (native_loops == loops && native_shift == shift)
                    || (native_loops == loops.map(|v| -v) && native_shift == shift.map(|v| -v)),
                "wrong native momentum on edge {id}"
            );
        };
        // K=k+p1. The trace is pinched on edge 10, leaving l² and (l+K)².
        check(9, 1, [0, 1], [0; 4]);
        check(10, 1, [0, 1], [1, 0, 0, 0]);
        check(11, 1, [1, 1], [1, 0, 0, 0]);
        check(12, 21, [1, 0], [1, 0, 0, 0]);
        let route = PentagonRoute::D0409Paper95;
        for (id, (mut shift, pdg)) in [5, 6, 7, 8].into_iter().zip(route.lines()) {
            shift[0] += 1;
            check(id, pdg, [1, 0], shift);
        }
        assert_eq!(route.physical_corner()[2], 0);
    }
}
