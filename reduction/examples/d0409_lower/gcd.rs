//! Monic polynomial GCD over Q with finite-field reconstruction and exact division certificates.
use super::*;
fn trim(a: &mut Vec<u64>) {
    while a.last() == Some(&0) {
        a.pop();
    }
}
fn residue_gcd(a: &[Q], b: &[Q], p: u64) -> Result<Vec<u64>, String> {
    let convert = |v: &[Q]| v.iter().map(|x| modq(x, p)).collect::<Result<Vec<_>, _>>();
    let (mut a, mut b) = (convert(a)?, convert(b)?);
    if a.last() == Some(&0) || b.last() == Some(&0) {
        return Err("bad prime for leading coefficient".into());
    }
    while !b.is_empty() {
        let lead = inv(*b.last().unwrap(), p);
        while a.len() >= b.len() {
            let d = a.len() - b.len();
            let c = *a.last().unwrap() * lead % p;
            for (i, x) in b.iter().enumerate() {
                a[d + i] = (a[d + i] + (p - c) * x) % p;
            }
            trim(&mut a);
        }
        std::mem::swap(&mut a, &mut b);
    }
    let u = inv(*a.last().unwrap(), p);
    for c in &mut a {
        *c = *c * u % p;
    }
    Ok(a)
}
fn rr(x: &Integer, m: &Integer) -> Option<Q> {
    if x == &0 {
        return Some(Q::new());
    }
    let bound = Integer::from(m / 2u32).sqrt();
    let (mut a, mut b, mut s, mut t) = (m.clone(), x.clone(), Integer::new(), Integer::from(1));
    while b > bound {
        let h = Integer::from(&a / &b);
        let r = a - &h * &b;
        let y = s - h * &t;
        a = b;
        b = r;
        s = t;
        t = y;
    }
    (t != 0 && t.clone().abs() <= bound && b.clone().gcd(&t) == 1).then(|| Q::from((b, t)))
}
fn next(mut p: u64) -> u64 {
    loop {
        if (3..)
            .step_by(2)
            .take_while(|q| q * q <= p)
            .all(|q| p % q != 0)
        {
            return p;
        }
        p += 2;
    }
}
pub(super) fn gcd(a: &Vec<Q>, b: &Vec<Q>) -> Vec<Q> {
    if b.len() == 1 || a.len() == 1 {
        return poly::one();
    }
    if a == b {
        let v = a.last().unwrap();
        return a.iter().map(|q| q.clone() / v).collect();
    }
    let (mut p, mut m, mut residues) = (1000000007, Integer::from(1), Vec::new());
    for _ in 0..64 {
        p = next(p);
        let maybe = residue_gcd(a, b, p);
        let prime = p;
        p += 2;
        let Ok(u) = maybe else {
            continue;
        };
        if u.len() == 1 {
            return poly::one();
        }
        if residues.is_empty() || residues.len() > u.len() {
            residues = vec![Integer::new(); u.len()];
            m = Integer::from(1);
        }
        if residues.len() != u.len() {
            continue;
        }
        let p = prime;
        let scale = inv(u64::from(m.mod_u(p as u32)), p);
        for (v, c) in residues.iter_mut().zip(u) {
            let delta = (p + c - u64::from(v.mod_u(p as u32))) * scale % p;
            *v += Integer::from(&m * delta);
        }
        m *= p;
        if let Some(q) = residues
            .iter()
            .map(|c| rr(c, &m))
            .collect::<Option<Vec<_>>>()
        {
            if poly::divide(b, &q).1.is_empty() && poly::divide(a, &q).1.is_empty() {
                return q;
            }
        }
    }
    poly::gcd(a, b)
}
