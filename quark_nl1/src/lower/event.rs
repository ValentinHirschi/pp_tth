//! Event line -> exact momenta in the orthogonal basis e0 = p1+p2, e1 = p1-p2, e2 = transverse part of p3, e3 = rest of p4.
use crate::lower::exact::*;
use crate::lower::red::{vdot, vlin, V};

#[derive(Clone, Debug)]
pub struct Ev { pub line: String, pub s: Q, pub t13: Q, pub t14: Q, pub t23: Q, pub t24: Q, pub orient: i64, pub h: Q, pub sq: V, pub p: [V; 5], pub s34: Q, pub s35: Q, pub s45: Q }
impl Ev {
    pub fn parse(l: &str) -> Ev {
        let f: Vec<&str> = l.split_whitespace().collect(); assert!(f.len() == 7 && f[0] == "NL1v1", "event line");
        let x: Vec<Q> = f[1..6].iter().map(|s| parse_q(s)).collect();
        let mut e = Ev::new(x[0].clone(), x[1].clone(), x[2].clone(), x[3].clone(), x[4].clone(), f[6].parse().unwrap()); e.line = f.join(" "); e
    }
    pub fn new(s: Q, t13: Q, t14: Q, t23: Q, t24: Q, orient: i64) -> Ev {
        let one = qi(1); let half = q(1, 2); let mh = crate::masses::h(); let mh = q(mh.0, mh.1); let h = &mh * &mh;
        let d = |t: &Q| &(&one - t) * &half; let (p13, p14, p23, p24) = (d(&t13), d(&t14), d(&t23), d(&t24));
        let (q3, q4) = (&p13 + &p23, &p14 + &p24); // q.p3, q.p4
        let p34 = &(&(&(&h - &s) - &qi(2)) + &(&(&q3 + &q4) * &qi(2))) * &half;
        let ms = &s * &qi(-1);
        let comp = |a: &Q, b: &Q| -> (Q, Q) { (&(a + b) / &s, &(a - b) / &ms) }; // components on e0, e1
        let (a0, a1) = comp(&p13, &p23); let (b0, b1) = comp(&p14, &p24);
        let sq2 = &(&one - &(&(&a0 * &a0) * &s)) - &(&(&a1 * &a1) * &ms);
        let c = &(&p34 - &(&(&a0 * &b0) * &s)) - &(&(&a1 * &b1) * &ms); let b2 = &c / &sq2;
        let sq3 = &(&(&one - &(&(&b0 * &b0) * &s)) - &(&(&b1 * &b1) * &ms)) - &(&(&b2 * &b2) * &sq2);
        assert!(sq2.is_negative() && sq3.is_negative(), "event not physical");
        let z = Q::zero(); let sq: V = [s.clone(), ms, sq2, sq3];
        let p1: V = [half.clone(), half.clone(), z.clone(), z.clone()]; let p2: V = [half.clone(), &half * &qi(-1), z.clone(), z.clone()];
        let p3: V = [a0, a1, one.clone(), z.clone()]; let p4: V = [b0, b1, b2, one.clone()];
        let qq = vlin(&p1, 1, &p2, 1); let p5 = vlin(&vlin(&qq, 1, &p3, -1), 1, &p4, -1);
        let ms2 = |a: &V, b: &V| { let c = vlin(a, 1, b, 1); vdot(&sq, &c, &c) };
        let (s34, s35, s45) = (ms2(&p3, &p4), ms2(&p3, &p5), ms2(&p4, &p5));
        // exact checks of all input invariants
        let inv = |a: &V, b: &V| { let c = vlin(a, 1, b, -1); vdot(&sq, &c, &c) };
        assert!(inv(&p1, &p3) == t13 && inv(&p1, &p4) == t14 && inv(&p2, &p3) == t23 && inv(&p2, &p4) == t24 && vdot(&sq, &p5, &p5) == h && vdot(&sq, &p3, &p3) == one && vdot(&sq, &p4, &p4) == one && vdot(&sq, &p1, &p1).is_zero() && vdot(&sq, &p2, &p2).is_zero());
        assert!((&s34 - &qi(4)).is_negative() == false && a0_pos(&p3[0]) && a0_pos(&p4[0]) && a0_pos(&p5[0]), "energies");
        Ev { line: String::new(), s, t13, t14, t23, t24, orient, h, sq, p: [p1, p2, p3, p4, p5], s34, s35, s45 }
    }
}
fn a0_pos(x: &Q) -> bool { !x.is_negative() && !x.is_zero() }
