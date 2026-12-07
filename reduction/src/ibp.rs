//! Modular Laporta tables. The only symbolic inputs are the unreduced family and ordinary IBP identities.
use std::cell::RefCell;
use std::sync::Arc;
use std::time::Instant;

use rustred::family::IntegralFamily;
use rustred::input::{Compiler, Limits, LoweringLimits};
use rustred::sector::CutConstraint;
use rustred::solver::sector_box::{
    BoxLaportaSession, BoxOptions, ExplicitSample, ExplicitTable, IdentityRouter, SectorRouter,
    Seeding,
};
use serde::Serialize;
use symbolica::domains::finite_field::{FiniteFieldCore, Zp64};
use symbolica::domains::{Field, Ring, RingOps};
use symbolica::prelude::{Integer, Rational};

pub const BUBBLE_VARS: [&str; 2] = ["d", "s"];
pub const BUBBLE_OUTPUTS: [&str; 4] = [
    "raised_first",
    "raised_second",
    "dB_ds",
    "vacuum_polarization",
];
pub const BUBBLE_TARGETS: [[i16; 2]; 9] = [
    [2, 1],
    [1, 2],
    [1, 1],
    [0, 2],
    [0, 1],
    [1, 0],
    [-1, 1],
    [1, -1],
    [0, 0],
];
pub const TRIANGLE_VARS: [&str; 3] = ["d", "a", "b"];
pub const TRIANGLE_OUTPUTS: [&str; 3] = ["raised_0_top", "raised_1_top", "raised_2_top"];
pub const TRIANGLE_TARGETS: [[i16; 3]; 3] = [[2, 1, 1], [1, 2, 1], [1, 1, 2]];
pub const BOX_VARS: [&str; 4] = ["d", "s", "a", "b"];
pub const BOX_OUTPUTS: [&str; 4] = [
    "raised_0_top",
    "raised_1_top",
    "raised_2_top",
    "raised_3_top",
];
pub const BOX_TARGETS: [[i16; 4]; 4] = [[2, 1, 1, 1], [1, 2, 1, 1], [1, 1, 2, 1], [1, 1, 1, 2]];
pub const PENTAGON_VARS: [&str; 6] = ["d", "s", "x13", "x14", "x23", "x24"];
pub const PENTAGON_OUTPUTS: [&str; 5] = [
    "raised_0_top",
    "raised_1_top",
    "raised_2_top",
    "raised_3_top",
    "raised_4_top",
];
pub const PENTAGON_TARGETS: [[i16; 5]; 5] = [
    [2, 1, 1, 1, 1],
    [1, 2, 1, 1, 1],
    [1, 1, 2, 1, 1],
    [1, 1, 1, 2, 1],
    [1, 1, 1, 1, 2],
];
/// Fixed m_H²/m_t² for the compact reconstruction campaign.
pub const MASS_RATIO: (i64, i64) = (12, 23);

#[derive(Clone, Debug, Serialize)]
pub struct SelectionStats {
    pub seeds: usize,
    pub candidate_rows: usize,
    pub nonzero_terms: usize,
    pub columns: usize,
    pub rank: usize,
    pub selected_rows: usize,
    pub closure_pivots: usize,
    pub zero_targets: usize,
    pub master_count: usize,
    pub selection_wall_seconds: f64,
}

fn family(source: &str) -> Result<Arc<IntegralFamily>, String> {
    let fail = |error: rustred::input::Error| error.to_string();
    let compiler = Compiler::new(Limits::default()).map_err(fail)?;
    let def = compiler.compile_compact(source, None).map_err(fail)?;
    Ok(Arc::new(
        def.into_lowered(LoweringLimits::default())
            .map_err(|e| e.to_string())?
            .into_family(),
    ))
}

pub struct Laporta<const N: usize> {
    session: RefCell<BoxLaportaSession<N>>,
    coordinates: &'static [&'static str],
    pub targets: Vec<[i16; N]>,
    pub masters: Vec<[i16; N]>,
    pub stats: SelectionStats,
}

// The sector-box backend accepts a public router. This implements the quotient by all
// proper pinches, so both timed lanes can solve exactly the same maximal-cut problem.
struct TopRouter {
    one: rustred::algebra::Coefficient,
    fingerprint: [u8; 32],
}
impl<const N: usize> SectorRouter<N> for TopRouter {
    fn representative(&self, sector: &[bool; N]) -> Option<[bool; N]> {
        sector.iter().all(|&active| active).then_some(*sector)
    }
    fn route(
        &self,
        n: &[i16; N],
    ) -> Result<Vec<([i16; N], rustred::algebra::Coefficient)>, rustred::solver::SolverError> {
        Ok(if n.iter().all(|&v| v > 0) {
            vec![(*n, self.one.clone())]
        } else {
            vec![]
        })
    }
    fn automorphism_rows(
        &self,
        _: &[i16; N],
    ) -> Result<Vec<Vec<([i16; N], rustred::algebra::Coefficient)>>, rustred::solver::SolverError>
    {
        Ok(vec![])
    }
    fn fingerprint(&self) -> [u8; 32] {
        self.fingerprint
    }
}

impl<const N: usize> Laporta<N> {
    pub fn new(
        source: &str,
        coordinates: &'static [&'static str],
        targets: &[[i16; N]],
    ) -> Result<Self, String> {
        Self::prepare(family(source)?, coordinates, targets, false, None)
    }

    pub(crate) fn fixed_point(
        source: &str,
        targets: &[[i16; N]],
        prime: u64,
    ) -> Result<Self, String> {
        Self::prepare(family(source)?, &[], targets, false, Some(prime))
    }

    /// Restrict an unchanged IBP system to its top-sector quotient (all proper pinches vanish).
    pub fn maximal_cut(&self) -> Result<Self, String> {
        Self::prepare(
            self.session.borrow().family().clone(),
            self.coordinates,
            &self.targets,
            true,
            None,
        )
    }

    pub fn for_targets(&self, targets: &[[i16; N]]) -> Result<Self, String> {
        Self::prepare(
            self.session.borrow().family().clone(),
            self.coordinates,
            targets,
            false,
            None,
        )
    }

    fn prepare(
        family: Arc<IntegralFamily>,
        coordinates: &'static [&'static str],
        targets: &[[i16; N]],
        cut: bool,
        learning_prime: Option<u64>,
    ) -> Result<Self, String> {
        let start = Instant::now();
        let identity = IdentityRouter::shared(&family).map_err(|e| e.to_string())?;
        let router: Arc<dyn SectorRouter<N>> = if cut {
            let mut fingerprint = <IdentityRouter as SectorRouter<N>>::fingerprint(&identity);
            // Tag the physical routing convention for this family and quotient.
            for (byte, tag) in fingerprint.iter_mut().zip(b"pp-ttH maximal cut v1") {
                *byte ^= *tag;
            }
            Arc::new(TopRouter {
                one: family.coefficient_context().one(),
                fingerprint,
            })
        } else {
            identity
        };
        let dots = targets
            .iter()
            .map(|n| {
                n.iter()
                    .map(|&v| usize::from(v.saturating_sub(1).max(0) as u16))
                    .sum::<usize>()
            })
            .max()
            .unwrap_or(0)
            .max(1);
        let dots = u8::try_from(dots).map_err(|_| "too many dots for the Kira seed box")?;
        let numerator_rank = targets
            .iter()
            .map(|n| {
                n.iter()
                    .filter(|&&v| v < 0)
                    .map(|v| usize::from(v.unsigned_abs()))
                    .sum::<usize>()
            })
            .max()
            .unwrap_or(0)
            .max(1);
        let numerator_rank =
            u8::try_from(numerator_rank).map_err(|_| "numerator rank exceeds the Kira seed box")?;
        let mut options = BoxOptions {
            workers: 1,
            seeding: Seeding::KiraBox {
                r: (N as u8).checked_add(dots).ok_or("seed box exceeds u8")?,
                s: numerator_rank,
                d: dots,
            },
            ..BoxOptions::default()
        };
        if let Some(prime) = learning_prime {
            options.sample.prime = prime;
        }
        let cuts = CutConstraint::none(N).map_err(|e| e.to_string())?;
        let mut session =
            BoxLaportaSession::new(family, &cuts, router, options).map_err(|e| e.to_string())?;
        let report = session.extend(targets, &[]).map_err(|e| e.to_string())?;
        let stats = session.stats();
        let stats = SelectionStats {
            seeds: stats.seeds,
            candidate_rows: stats.rows,
            nonzero_terms: stats.terms,
            columns: stats.columns,
            rank: stats.rank,
            selected_rows: report.selected_rows,
            closure_pivots: report.closure_pivots,
            zero_targets: report.zero_demand,
            master_count: report.masters.len(),
            selection_wall_seconds: start.elapsed().as_secs_f64(),
        };
        Ok(Self {
            session: RefCell::new(session),
            coordinates,
            targets: targets.to_vec(),
            masters: report.masters,
            stats,
        })
    }

    /// The point accepts ordinary rational numbers, reduced by RustRed independently in each prime.
    pub fn rational_table(
        &self,
        prime: u64,
        point: &[Rational],
        reference: bool,
    ) -> Result<ExplicitTable<N>, String> {
        if point.len() != self.coordinates.len() {
            return Err(format!(
                "expected coordinates {:?}, got {} values",
                self.coordinates,
                point.len()
            ));
        }
        let sample = ExplicitSample {
            prime,
            point: self
                .coordinates
                .iter()
                .zip(point)
                .map(|(k, v)| (k.to_string(), v.clone()))
                .collect(),
        };
        let table = self
            .session
            .borrow_mut()
            .probe_explicit_zp(&self.targets, &sample, reference)
            .map_err(|e| e.to_string())?;
        if table.masters != self.masters || table.targets != self.targets {
            return Err("modular basis or target order changed at the sample".into());
        }
        Ok(table)
    }

    pub fn table(&self, prime: u64, coordinates: &[u64]) -> Result<ExplicitTable<N>, String> {
        self.residue_table(prime, coordinates, false)
    }
    pub fn residue_table(
        &self,
        prime: u64,
        coordinates: &[u64],
        reference: bool,
    ) -> Result<ExplicitTable<N>, String> {
        if coordinates.iter().any(|x| *x >= prime) {
            return Err("expected canonical field residues".into());
        }
        let point: Vec<_> = coordinates
            .iter()
            .map(|&x| Rational::from(Integer::from(x)))
            .collect();
        self.rational_table(prime, &point, reference)
    }

    pub fn top(&self, prime: u64, coordinates: &[u64]) -> Result<Vec<u64>, String> {
        let tab = self.table(prime, coordinates)?;
        let top = tab
            .masters
            .iter()
            .position(|m| m == &[1; N])
            .ok_or("scalar top sector is absent from this basis")?;
        Ok(tab.values.iter().map(|row| row[top]).collect())
    }
}

/// Project a massless closed-quark trace and differentiate its two-point master at fixed dimension.
/// The input is the reduced scalar column in BUBBLE_TARGETS order.
pub(crate) fn bubble_outputs(
    prime: u64,
    point: &[u64],
    values: &[u64],
) -> Result<Vec<u64>, String> {
    let f = Zp64::new(prime);
    let [d, s]: [u64; 2] = point.try_into().map_err(|_| "expected d,s")?;
    let [r0, r1, b, i02, i01, i10, im11, i1m1, i00] = <[u64; 9]>::try_from(values)
        .map_err(|_| "expected nine bubble targets")?
        .map(|v| f.to_element(v));
    let d = f.to_element(d);
    let s = f.to_element(s);
    let three = f.to_element(3);
    let four = f.to_element(4);
    let two = f.to_element(2);
    let one = f.one();
    if f.is_zero(&s) || d == one {
        return Err("singular bubble projection (s=0 or d=1)".into());
    }
    let ds = f.div(
        &f.neg(&f.add(&f.sub(&b, &i02), &f.mul(&s, &r1))),
        &f.mul(&two, &s),
    );
    // l·(l+p)=(D0+D1-s)/2 and (l·p)(l·p+s)=((D1-D0)^2-s²)/4.
    let l_lp = f.div(&f.sub(&f.add(&i01, &i10), &f.mul(&s, &b)), &two);
    let lp_lp = f.div(
        &f.sub(
            &f.sub(&f.add(&im11, &i1m1), &f.mul(&two, &i00)),
            &f.mul(&f.mul(&s, &s), &b),
        ),
        &four,
    );
    let trace = f.sub(
        &f.mul(&f.sub(&three, &d), &l_lp),
        &f.div(&f.mul(&two, &lp_lp), &s),
    );
    let polarization = f.div(&f.mul(&f.neg(&four), &trace), &f.mul(&s, &f.sub(&d, &one)));
    Ok([r0, r1, ds, polarization]
        .iter()
        .map(|v| f.from_element(v))
        .collect())
}

pub struct BubbleProbe(pub Laporta<2>);
impl BubbleProbe {
    pub fn new() -> Result<Self, String> {
        Ok(Self(Laporta::new(
            "I(name(bubble),loops(k),externals(p),parameters(d,s),dimension(d),prop(D0,k^2,1),prop(D1,(k+p)^2,1),gram(p,p,s))",
            &BUBBLE_VARS,
            &BUBBLE_TARGETS,
        )?))
    }
    pub fn sample(&self, prime: u64, point: &[u64]) -> Result<Vec<u64>, String> {
        bubble_outputs(prime, point, &self.0.top(prime, point)?)
    }
}

fn ratio(h: (i64, i64)) -> Result<String, String> {
    if h.1 == 0 {
        return Err("mass ratio denominator is zero".into());
    }
    Ok(format!("({}/{})", h.0, h.1))
}

pub(crate) fn triangle_source(h: (i64, i64)) -> Result<String, String> {
    triangle_source_masses(h, false)
}
pub(crate) fn triangle_source_masses(h: (i64, i64), heavy_origin: bool) -> Result<String, String> {
    let h = ratio(h)?;
    let mass = if heavy_origin { "-1" } else { "" };
    // u=pt-p1, v=p2-ptbar. The omitted top chords are adjacent to the gluon line.
    Ok(format!(
        "I(name(triangle),loops(k),externals(u,v),parameters(d,a,b),dimension(d),prop(D0,k^2{mass},1),prop(D1,(k+u)^2-1,1),prop(D2,(k+v)^2-1,1),gram(u,u,a),gram(v,v,b),gram(u,v,(a+b-{h})/2))"
    ))
}

pub struct TriangleProbe(pub Laporta<3>);
impl TriangleProbe {
    pub fn new() -> Result<Self, String> {
        Self::with_ratio(MASS_RATIO)
    }
    pub fn with_ratio(h: (i64, i64)) -> Result<Self, String> {
        let source = triangle_source(h)?;
        Ok(Self(Laporta::new(
            &source,
            &TRIANGLE_VARS,
            &TRIANGLE_TARGETS,
        )?))
    }
    pub fn sample(&self, prime: u64, point: &[u64]) -> Result<Vec<u64>, String> {
        self.0.top(prime, point)
    }
}

pub struct BoxProbe(pub Laporta<4>);
impl BoxProbe {
    pub fn new() -> Result<Self, String> {
        Self::with_ratio(MASS_RATIO)
    }
    pub fn with_ratio(h: (i64, i64)) -> Result<Self, String> {
        let h = ratio(h)?;
        // The exchanged gluon is pinched. q=pH, a=2 p1.q, b=2 p2.q.
        let source = format!(
            "I(name(heavy_box),loops(k),externals(p1,p2,q),parameters(d,s,a,b),dimension(d),prop(D0,k^2-1,1),prop(D1,(k-p1)^2-1,1),prop(D2,(k-p1+q)^2-1,1),prop(D3,(k-p1+q-p2)^2-1,1),gram(p1,p1,0),gram(p2,p2,0),gram(p1,p2,s/2),gram(p1,q,a/2),gram(p2,q,b/2),gram(q,q,{h}))"
        );
        Ok(Self(Laporta::new(&source, &BOX_VARS, &BOX_TARGETS)?))
    }
    pub fn sample(&self, prime: u64, point: &[u64]) -> Result<Vec<u64>, String> {
        self.0.top(prime, point)
    }
}

pub struct PentagonProbe(pub Laporta<5>);
impl PentagonProbe {
    pub fn new() -> Result<Self, String> {
        Self::with_ratio(MASS_RATIO)
    }
    pub fn with_ratio(h: (i64, i64)) -> Result<Self, String> {
        let h = ratio(h)?;
        // Physical signed external cycle (+pt,-p1,+pH,-p2,+ptbar).
        let source = format!(
            "I(name(gg_pentagon),loops(k),externals(p1,p2,t,tb),parameters(d,s,x13,x14,x23,x24),dimension(d),prop(D0,k^2,1),prop(D1,(k+t)^2-1,1),prop(D2,(k+t-p1)^2-1,1),prop(D3,(k+p2-tb)^2-1,1),prop(D4,(k-tb)^2-1,1),gram(p1,p1,0),gram(p2,p2,0),gram(t,t,1),gram(tb,tb,1),gram(p1,p2,s/2),gram(p1,t,x13/2),gram(p1,tb,x14/2),gram(p2,t,x23/2),gram(p2,tb,x24/2),gram(t,tb,({h}-s-2+x13+x14+x23+x24)/2))"
        );
        Ok(Self(Laporta::new(
            &source,
            &PENTAGON_VARS,
            &PENTAGON_TARGETS,
        )?))
    }
    pub fn sample(&self, prime: u64, point: &[u64]) -> Result<Vec<u64>, String> {
        self.0.top(prime, point)
    }
}

impl<const N: usize> Laporta<N> {
    pub(crate) fn index_rules(
        &self,
        chords: [[i16; N]; N],
    ) -> Result<crate::parametric::ParametricProbe<N>, String> {
        crate::parametric::ParametricProbe::new(
            self.session.borrow().family(),
            self.coordinates,
            chords,
        )
    }
}
impl BubbleProbe {
    pub fn index_rules(&self) -> Result<crate::parametric::ParametricProbe<2>, String> {
        self.0.index_rules([[1, 0], [1, 1]])
    }
    pub fn sample_parametric(
        &self,
        rules: &crate::parametric::ParametricProbe<2>,
        prime: u64,
        point: &[u64],
    ) -> Result<(Vec<u64>, crate::parametric::RuleStats), String> {
        let (tab, stats) = rules.table(
            prime,
            point,
            &BUBBLE_TARGETS,
            &[[1, 1]],
            crate::parametric::Projection::Full,
        )?;
        let column: Vec<_> = tab.iter().map(|r| r[0]).collect();
        Ok((bubble_outputs(prime, point, &column)?, stats))
    }
}
impl TriangleProbe {
    pub fn index_rules(&self) -> Result<crate::parametric::ParametricProbe<3>, String> {
        self.0.index_rules([[1, 0, 0], [1, 1, 0], [1, 0, 1]])
    }
}
impl BoxProbe {
    pub fn index_rules(&self) -> Result<crate::parametric::ParametricProbe<4>, String> {
        self.0
            .index_rules([[1, 0, 0, 0], [1, -1, 0, 0], [1, -1, 0, 1], [1, -1, -1, 1]])
            .map(|p| p.boundary_sectors(&[(0, 1), (2, 3)], None))
    }
}
impl PentagonProbe {
    pub fn index_rules(&self) -> Result<crate::parametric::ParametricProbe<5>, String> {
        self.0
            .index_rules([
                [1, 0, 0, 0, 0],
                [1, 0, 0, 1, 0],
                [1, -1, 0, 1, 0],
                [1, 0, 1, 0, -1],
                [1, 0, 0, 0, -1],
            ])
            .map(|p| p.boundary_sectors(&[(1, 2), (3, 4)], Some((0, 0b1_0011))))
    }
}

pub const GLUON_TRIANGLE_OUTPUTS: [&str; 3] = ["gluon_triangle", "first_moment", "second_moment"];
pub const GLUON_TRIANGLE_TARGETS: [[i16; 3]; 5] =
    [[1, 0, 1], [1, -1, 1], [1, -2, 1], [1, 1, 0], [0, 1, 1]];

/// Massless fermion triangle between two real gluons and a conserved off-shell current.
pub struct GluonTriangleProbe(pub Laporta<3>);
impl GluonTriangleProbe {
    pub fn new() -> Result<Self, String> {
        let source = "I(name(gluon_triangle),loops(k),externals(p1,p2),parameters(d,s),dimension(d),prop(D0,k^2,1),prop(D1,(k+p1)^2,1),prop(D2,(k+p1+p2)^2,1),gram(p1,p1,0),gram(p2,p2,0),gram(p1,p2,s/2))";
        Ok(Self(Laporta::new(
            source,
            &BUBBLE_VARS,
            &GLUON_TRIANGLE_TARGETS,
        )?))
    }
    pub fn sample(&self, prime: u64, point: &[u64]) -> Result<Vec<u64>, String> {
        self.sample_lane(prime, point, false)
    }
    pub fn sample_reference(&self, prime: u64, point: &[u64]) -> Result<Vec<u64>, String> {
        self.sample_lane(prime, point, true)
    }
    fn sample_lane(&self, prime: u64, point: &[u64], reference: bool) -> Result<Vec<u64>, String> {
        let tab = self.0.residue_table(prime, point, reference)?;
        if tab.masters != [[1, 0, 1]] || tab.values[3][0] != 0 || tab.values[4][0] != 0 {
            return Err("unexpected tensor bubble basis or on-shell pinches".into());
        }
        let f = Zp64::new(prime);
        let (d, s) = (f.to_element(point[0]), f.to_element(point[1]));
        let one = f.one();
        let two = f.to_element(2);
        let four = f.to_element(4);
        let sixteen = f.to_element(16);
        let (b, z, z2) = (
            f.to_element(tab.values[0][0]),
            f.to_element(tab.values[1][0]),
            f.to_element(tab.values[2][0]),
        );
        let dm = f.sub(&d, &two);
        if f.is_zero(&dm) || f.is_zero(&s) || d == one {
            return Err("singular transverse gluon-triangle projector".into());
        }
        let first = f.div(&f.mul(&four, &f.add(&z, &f.mul(&s, &b))), &s);
        let s2 = f.mul(&s, &s);
        let quadratic = f.add(
            &z2,
            &f.div(
                &f.add(&f.mul(&f.to_element(3), &f.mul(&s, &z)), &f.mul(&s2, &b)),
                &two,
            ),
        );
        let second = f.div(&f.mul(&sixteen, &quadratic), &f.mul(&dm, &s2));
        Ok([f.sub(&first, &second), z, z2]
            .iter()
            .map(|x| f.from_element(x))
            .collect())
    }
}
