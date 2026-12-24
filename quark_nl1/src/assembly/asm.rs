//! First route of the assembly: subtraction at the level of the amplitudes.
use crate::assembly::consts::*;
use crate::assembly::input::*;
use crate::assembly::lau::*;
use crate::assembly::num::*;
pub fn loop_a() -> Q { dy(&(&q(1, 16) / &(pi() * pi()))) }
#[derive(Clone, Default)]
pub struct Fault { pub name: String, pub shift: Option<(String, i32, Q)> }
impl Fault { pub fn is(&self, s: &str) -> bool { self.name == s } }
#[derive(Clone)]
pub struct Out {
    pub bare_l: Lau, pub bare_h: Lau, pub uv_l: Lau, pub uv_h: Lau, pub ren_l: Lau, pub ren_h: Lau, pub h2_l: Lau, pub h2_h: Lau,
    pub t_l: Lau, pub t_h: Lau, pub sq_bare: Lau, pub sq_ren: Lau, pub r1: Lau, pub h1_g: Lau, pub h1_h: Lau, pub rho: Lau,
    pub cross_l: V, pub cross_h: V, pub hard_l: V, pub hard_h: V, pub hard: V, pub ratio: V, pub cross_lau: Lau, pub k: K, pub z1: Lau, pub z2: Lau,
}
/// group sums at ln(mu^2/m^2) = l through the bare chart
pub fn bare(s: &Supply, l: &Q, f: &Fault) -> (Lau, Lau, Lau, Lau) {
    let sum = |heavy: bool| { let mut r = Lau::exact(0, vec![]);
        for (n, x) in s.groups.iter().filter(|g| (g.0 == "mixed8") == heavy) {
            let mut x = x.clone();
            if f.is(&format!("drop {n}")) { x = x.sc(&zero()); } if f.is(&format!("conj {n}")) { x = x.conj(); }
            if f.is(&format!("1% {n}")) { x = x.sc(&q(101, 100)); }
            if f.is(&format!("1% e^0 {n}")) { let i = x.c.len() - 1; x.c[i] = x.c[i].sc(&q(101, 100)); }
            r = r.add(&x); } r };
    let e = |m: i64| Lau::exp(&C::r(l * &qi(m)), 6);
    let (mut ml, mut mh) = (sum(false).mul(&e(2)), sum(true).mul(&e(2)));
    let (mut g, mut h) = (s.g.clone(), s.h.clone());
    // e^{ge} replaced by 1/Gamma(1-e) per loop: relative factor exp(-zeta2 e^2/2 - zeta3 e^3/3 ...)
    if f.is("1% G e^0") { g.c[2] = g.c[2].sc(&q(101, 100)); } if f.is("1% G e^1") { g.c[3] = g.c[3].sc(&q(101, 100)); } if f.is("1% H e^1") { h.c[3] = h.c[3].sc(&q(101, 100)); }
    let w = |n: i64| gprod(&[], &(0..n).map(|_| (1, -1)).collect::<Vec<_>>(), n);
    g = g.mul(&e(1)); h = h.mul(&e(1));
    let all = f.is("chart all bare") || f.is("chart everywhere");
    if f.is("chart 2-loop") || all { ml = ml.mul(&w(2)); mh = mh.mul(&w(2)); }
    if f.is("chart 1-loop") || all { g = g.mul(&w(1)); h = h.mul(&w(1)); }
    if f.is("mu^2e once") { let b = Lau::exp(&C::r(l.neg()), 6); ml = ml.mul(&b); mh = mh.mul(&b); }
    (ml, mh, g, h)
}
pub fn assemble(s: &Supply, l: &Q, f: &Fault) -> Result<Out, String> {
    let (ml, mh, g, hh) = bare(s, l, f); let mut k = constants(&s.kin.s, l); let mut ga = gammas(&s.kin, l);
    let a = if f.is("loop factor binary64") {
        let b = crate::assembly::num::f(&loop_a()).to_bits();
        let m = (b & ((1<<52)-1)) | (1<<52);
        let den = numerica::domains::integer::Integer::from(2i64).pow(1023+52-(b>>52));
        &qi(m as i64)/&Q::from(den)
    } else {loop_a()}; let a2 = &a * &a; let (n, np) = (Lau::cst(s.n.clone()), Lau::cst(s.np.sc(&if f.is("1% N'") { q(101, 100) } else { qi(1) })));
    if f.is("chart everywhere") { // the same other chart in all bare inputs and in all constants
        let w = gprod(&[], &[(1, -1)], 1); let (b, c) = (k.b2.sub(&k.a1l.mul(&k.b1)), k.c2.sub(&k.a1l.mul(&k.c1)));
        k.pi = k.pi.mul(&w); k.h = k.h.mul(&w); k.b1 = k.b1.mul(&w); k.c1 = k.c1.mul(&w); let w2 = w.mul(&w); k.b2 = b.mul(&w2).add(&k.a1l.mul(&k.b1)); k.c2 = c.mul(&w2).add(&k.a1l.mul(&k.c1)); }
    if f.is("no decoupling") { k.h = k.h.sc(&zero()); }
    if let Some((c, o, d)) = &f.shift {
        let x = match c.as_str() { "A1_l" => Some(&mut k.a1l), "A1_g" => Some(&mut k.a1g), "h" => Some(&mut k.h), "B1" => Some(&mut k.b1), "C1" => Some(&mut k.c1), "A2_l" => Some(&mut k.a2l),
            "B2" => Some(&mut k.b2), "C2" => Some(&mut k.c2), "Pi" => Some(&mut k.pi), _ => None };
        match (x, c.as_str()) { (Some(x), _) => x.shift(*o, d), (None, "G0") => ga.g0 = ga.g0.add(&C::r(d.clone())), (None, "G0p") => ga.g0p = &ga.g0p + d,
            (None, "G1_l") => ga.g1 = ga.g1.add(&C::r(d.clone())), (None, "G1p_l") => ga.g1p = &ga.g1p + d, _ => return Err(format!("no constant {c}")) }
        if *o == 1 || *o == 0 || *o == -1 { // a shift of a one-loop constant also enters the coupling conversion of the two-loop one
            if c == "B1" { k.b2 = k.b2.add(&k.a1l.mul(&mono(*o, d.clone()))); } if c == "C1" { k.c2 = k.c2.add(&k.a1l.mul(&mono(*o, d.clone()))); } }
    }
    let (mut z1, mut z2) = zfac(&ga);
    if f.is("infrared sign") { z1 = z1.sc(&qi(-1)); z2 = z2.sc(&qi(-1)); } if f.is("infrared sign Z2_l") { z2 = z2.sc(&qi(-1)); } if f.is("no Z1 rho") { z1 = z1.sc(&zero()); }
    let fac = |nm: &str| if f.is(&format!("drop {nm}")) { 0 } else if f.is(&format!("double {nm}")) { 2 } else { 1 };
    let t = |nm: &str, x: Lau| x.sc(&qi(fac(nm)));
    let rho = k.a1l.add(&k.pi); let v = k.b1.add(&k.c1);
    let mut uv_l = t("2A1_l G", k.a1l.mul(&g).sc(&(&qi(2) * &a)));
    for (nm, x) in [("2A1_g Pi", k.a1g.mul(&k.pi).sc(&qi(2)).mul(&n)), ("V rho", v.mul(&rho).mul(&n)), ("A2_l", k.a2l.mul(&n)), ("B2", k.b2.mul(&n)), ("C2 N", k.c2.mul(&n)),
        ("C1 rho N'", k.c1.mul(&rho).mul(&np)), ("C2 N'", k.c2.mul(&np))] { uv_l = uv_l.add(&t(nm, x).sc(&a2)); }
    let mut uv_h = t("2A1_l H", k.a1l.mul(&hh).sc(&(&qi(2) * &a)));
    uv_h = uv_h.add(&t("2h Pi", k.h.mul(&k.pi).mul(&n)).sc(&(&qi(2) * &a2))).add(&t("A2_lh", k.h.mul(&k.a1l).mul(&n)).sc(&(&qi(2) * &a2)));
    if f.is("double UV_l") { uv_l = uv_l.sc(&qi(2)); }
    let ir = z1.mul(&rho).add(&z2).mul(&n).sc(&a2);
    let (ren_l, ren_h) = (ml.add(&uv_l), mh.add(&uv_h)); let (h2_l, h2_h) = (ren_l.sub(&ir), ren_h.clone());
    let r1_g = g.add(&k.a1g.add(&v).mul(&n).add(&k.c1.mul(&np)).sc(&a)); let r1_h = hh.add(&k.h.mul(&n).sc(&a));
    let h1_g = r1_g.sub(&z1.mul(&n).sc(&a)); let h1_h = r1_h.clone(); let r1 = r1_g.add(&r1_h);
    let rc = rho.conj().sc(&a); let cs = fac("cross");
    let r0 = rho.at(0)?.conj().sc(&a);
    let cr = |x: &Lau| -> Result<V, String> { Ok(r0.mul(&x.at(0)?).re.sc(&qi(cs))) };
    let (cross_l, cross_h) = (cr(&h1_g)?, cr(&h1_h)?);
    let hard_l = h2_l.at(0)?.re.add(&cross_l); let hard_h = h2_h.at(0)?.re.add(&cross_h); let hard = hard_l.add(&hard_h);
    // ratio to <B|B> = N/2 in units of a^2
    let ratio = hard.mul(&s.n.re.inv()).sc(&(&qi(2) / &a2));
    Ok(Out { sq_bare: k.pi.conj().sc(&a).mul(&g.add(&hh)).re(), sq_ren: rc.mul(&r1).re(), cross_lau: rc.mul(&h1_g.add(&h1_h)).re().sc(&qi(cs)),
        t_l: ir.sub(&uv_l), t_h: uv_h.sc(&qi(-1)), bare_l: ml, bare_h: mh, uv_l, uv_h, ren_l, ren_h, h2_l, h2_h, r1, h1_g, h1_h, rho, cross_l, cross_h, hard_l, hard_h, hard, ratio, k, z1, z2 })
}
/// linear error: (sum of available contributions, names of unavailable ones, sorted contributions)
pub fn error(v: &V, s: &Supply) -> (Q, Vec<String>, Vec<(String, Q)>) {
    let (mut e, mut miss, mut c) = (zero(), vec![], vec![]);
    for (i, g) in &v.g { if g.is_zero() { continue; } let x = &s.vars[*i as usize];
        match &x.err { Some(d) => { let t = &g.abs() * d; e = &e + &t; c.push((x.name.clone(), t)); } None => miss.push(format!("{} ({})", x.name, x.note)) } }
    c.sort_by(|a, b| b.1.partial_cmp(&a.1).unwrap()); (e, miss, c)
}
