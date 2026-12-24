//! Second route of the assembly: subtraction of the squared amplitude from products of the bare Laurent series, without the renormalised amplitudes. Must agree with the first.
use crate::assembly::asm::*;
use crate::assembly::consts::*;
use crate::assembly::input::Supply;
use crate::assembly::lau::*;
use crate::assembly::num::*;
pub fn hard(s: &Supply, l: &Q) -> Result<Lau, String> {
    let (ml, mh, g, hh) = bare(s, l, &Fault::default()); let k = constants(&s.kin.s, l); let (z1, z2) = zfac(&gammas(&s.kin, l));
    let a = loop_a(); let a2 = &a * &a; let re = |x: &Lau| x.re(); let n = Lau::cst(s.n.clone()).re();
    let s0 = n.sc(&q(1, 2)); let s0p = Lau::cst(s.np.clone()).re();
    let x = g.add(&hh); let pin = re(&k.pi).mul(&n);
    let bare2 = re(&ml.add(&mh)).add(&re(&k.pi.conj().mul(&x)).sc(&a));
    let a10 = k.a1g.add(&k.h); let v = k.b1.add(&k.c1); let a2t = k.a2l.add(&k.h.mul(&k.a1l).sc(&qi(2)));
    let mut r = bare2.add(&k.a1l.mul(&re(&x)).add(&a10.mul(&pin).sc(&a)).sc(&(&qi(3) * &a)));
    r = r.add(&a2t.add(&k.a1l.mul(&a10)).mul(&s0).sc(&(&qi(2) * &a2)));
    r = r.add(&v.mul(&k.a1l.mul(&s0).sc(&qi(2)).add(&pin)).sc(&(&qi(2) * &a2)));
    r = r.add(&k.b2.add(&k.c2).mul(&s0).sc(&(&qi(2) * &a2)));
    r = r.add(&s0p.mul(&k.c2.add(&k.c1.mul(&k.a1l.add(&re(&k.pi))).sc(&qi(2)))).sc(&a2));
    let rho = re(&k.a1l.add(&k.pi));
    Ok(r.sub(&rho.mul(&re(&z1)).mul(&n).sc(&(&qi(2) * &a2))).sub(&re(&z2).mul(&n).sc(&a2)))
}
