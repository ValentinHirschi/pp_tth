//! One event line in, the values of the four groups out. Graphs with the same list of lines and the same
//! dressed line share their scalar integrals: six systems serve all 26 graphs.
use crate::dressed::amf::*;
use crate::dressed::engine::*;
use crate::dressed::fpx::*;
use crate::dressed::freeze::members;
use crate::dressed::numer::*;
use numerica::domains::rational::Rational;

pub const ROLES: [&str; 4] = ["topside6", "topline8", "crossline8", "penta4"];
pub const FAMILIES: [&[&str]; 6] = [
    &["D110", "H3a", "H4a", "TSboxG", "TSp3G", "TSp4G"],
    &["D107", "H3b", "H4b", "TSboxQ", "TSp3Q", "TSp4Q"],
    &["D108", "X3a", "X4a"],
    &["D109", "X3b", "X4b"],
    &["F3box", "F3hv", "F3gv", "F3se"],
    &["F4box", "F4hv", "F4gv", "F4se"],
];
pub struct Setting {
    pub log2h: u32,
    pub nodes: usize,
    pub floor: f64,
    pub digits: usize,
}
/// Laurent coefficients eps^-4..eps^0 (units m_t = 1, no colour) and errors of all graphs of one family.
/// Error: ten times the change of one node on another path, carried through the interpolation, plus the interpolation error
/// from the growth of the coefficients, plus a relative floor.
pub fn family<const N: usize>(ctx: &Ctx<N>, kin: &Kin, names: &[&str], st: &Setting) -> Vec<(String, Rational, Vec<C<N>>, Vec<(f64, f64)>)> {
    pair_family(ctx,kin,names,st,false)
}
pub fn pair_family<const N:usize>(ctx:&Ctx<N>,kin:&Kin,names:&[&str],st:&Setting,paired:bool)->Vec<(String,Rational,Vec<C<N>>,Vec<(f64,f64)>)> {
    let ps: Vec<Prepared> = names.iter().map(|g| prepare_with(kin, g, false)).collect();
    let tops: Vec<u8> = ps.iter().map(|p| p.s0).collect();
    let (f0, first) = (&ps[0].fam, &ps[0]);
    for p in &ps {
        assert!(p.fam.y == f0.y && p.fam.rb == f0.rb && p.fam.pin == f0.pin, "graphs of one family must have the same lines");
    }
    let sys = System::new(&first.fam, &tops);
    let es = EpsSet { h: Rational::from((1i64, 1i64 << st.log2h)), n: st.nodes };
    let e = es.nodes();
    let run = |eps: &Rational, o: &PathOpt| -> Vec<C<N>> {
        let d = &q(4) - &(&q(2) * eps);
        let v = Flow::new(ctx, &sys, &d, &(&q(1) + eps)).run(o);
        ps.iter()
            .map(|p| {
                let mut r = contract_values(&sys, &p.fam.reduce(&at_d(&p.metric, &d), &d, p.s0), &v);
                for ((s, m), x) in &p.fam.reduce(&at_d(&p.ward, &d), &d, p.s_long) {
                    let i = sys.index[*s as usize];
                    let w = if *m == 0 { v.up[i] } else { v.lev[(-m - 1) as usize][i][0] };
                    r += w.scale(&Fp::from_rat(x));
                }
                r.scale(&prefactor(ctx, &p.s, eps, p.sign))
            })
            .collect()
    };
    let v: Vec<Vec<C<N>>> = e.iter().map(|x| run(x, &PathOpt::default())).collect();
    if paired {
        // Change both the transport path and the epsilon grid. Interpolate
        // all nodes on each path, then compare Laurent coefficients before
        // summation. In particular the residue at -4 is still tested.
        let b=EpsSet{ h:&es.h * &Rational::from((5,4)), n:es.n }.nodes();
        let path=PathOpt {start:2.7,ratio:0.55,phi:0.3,end:0.42,detour:None};
        let w:Vec<_>=b.iter().map(|x|run(x,&path)).collect();
        return ps.iter().enumerate().map(|(g,p)|{
            let a=laurent(&e,&v.iter().map(|x|x[g]).collect::<Vec<_>>(),5);
            let c=laurent(&b,&w.iter().map(|x|x[g]).collect::<Vec<_>>(),5);
            let big=a.iter().map(|z|z.norm2().sqrt().to_f64()).fold(0.,f64::max);
            let err=a.iter().zip(c).enumerate().map(|(j,(x,y))|{
                let d=*x-y;
                let u=big*2f64.powi(12+(j as i32+1)*st.log2h as i32-64*N as i32);
                let delta=30.*d.re.to_f64().abs().max(d.im.to_f64().abs())+u;
                (delta,delta)
            }).collect();
            (p.name.clone(),p.colour.clone(),a,err)
        }).collect();
    }
    let other = run(&e[0], &PathOpt { start: 2.7, ratio: 0.55, phi: 0.3, end: 0.42, detour: None });
    let h = (-(st.log2h as f64)).exp2();
    ps.iter()
        .enumerate()
        .map(|(g, p)| {
            let c = laurent(&e, &v.iter().map(|x| x[g]).collect::<Vec<_>>(), 6);
            let df = v[0][g] - other[g];
            let n = |i: usize| c[i].norm2().sqrt().to_f64();
            // next unseen coefficient from the growth of the last two
            let gr = (n(5) / n(4)).max(1.0);
            let k = st.nodes as i32;
            let cut = 100.0 * h.powi(k - 4) * n(5) * gr.powi(k - 5);
            let big = (0..5).map(n).fold(0.0, f64::max);
            let er = (0..5)
                .map(|j| {
                    let up = h.powi(4 - j as i32);
                    let t = cut * up + st.floor * big;
                    // the largest size of the sum of the interpolation weights is a few times h^(-j) eps^4
                    (30.0 * df.re.to_f64().abs() * up + t, 30.0 * df.im.to_f64().abs() * up + t)
                })
                .collect();
            (p.name.clone(), p.colour.clone(), c[..5].to_vec(), er)
        })
        .collect()
}
/// group values from the graphs of the families
pub fn role_rows<const N: usize>(ctx: &Ctx<N>, all: &[(String, Rational, Vec<C<N>>, Vec<(f64, f64)>)], st: &Setting) -> Vec<Vec<[String; 4]>> {
    let g2 = 2.0 * ctx.euler.to_f64();
    ROLES
        .iter()
        .map(|r| {
            let mem = members(r);
            let mut a = vec![C::<N>::ZERO; 5];
            let mut er = vec![(0f64, 0f64); 5];
            let mut n = 0;
            for (_, col, c, e) in all.iter().filter(|x| mem.contains(&x.0.as_str())) {
                n += 1;
                for i in 0..5 {
                    a[i] += c[i].scale(&Fp::from_rat(col));
                    er[i].0 += e[i].0 * col.to_f64().abs();
                    er[i].1 += e[i].1 * col.to_f64().abs();
                }
            }
            assert!(n == mem.len());
            let a = contract_chart(&ctx, &a);
            (0..5)
                .map(|i| {
                    // the chart mixes every lower order in with (2 gamma_E)^j / j!
                    let (mut x, mut y, mut w) = (0.0, 0.0, mt2().inv().to_f64());
                    for j in 0..=i {
                        x += w * er[i - j].0;
                        y += w * er[i - j].1;
                        w *= g2 / (j + 1) as f64;
                    }
                    if st.floor==0. {
                        return [a[i].re.to_sci(st.digits),a[i].im.to_sci(st.digits),format!("{x:.10e}"),format!("{y:.10e}")];
                    }
                    [a[i].re.to_sci(st.digits), a[i].im.to_sci(st.digits), format!("{:.1e}", x), format!("{:.1e}", y)]
                })
                .collect()
        })
        .collect()
}
