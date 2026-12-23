//! Polynomials in the loop momentum: contravariant components k0..k3 and the length mu of the part outside four dimensions.
use std::sync::OnceLock;

pub const MAX_DEGREE: usize = 5;
/// Number of monomials in five variables up to a degree.
pub const COUNT5: [usize; 6] = [1, 6, 21, 56, 126, 252];
/// The same in four variables.
pub const COUNT4: [usize; 6] = [1, 5, 15, 35, 70, 126];

pub struct Tables {
    /// Index of monomial times variable.
    pub up5: Vec<[u16; 5]>,
    /// mul5[i][j] for degrees that add up to at most MAX_DEGREE.
    pub mul5: Vec<Vec<u16>>,
    /// (half the power of mu, index of the rest in four variables); None for odd powers of mu.
    pub split: Vec<Option<(u8, u16)>>,
    /// Power of mu is odd.
    pub odd: Vec<bool>,
    pub exp4: Vec<[u8; 4]>,
    /// Index of a four-variable monomial with one power of a variable removed.
    pub down4: Vec<[u16; 4]>,
    pub degree5: Vec<u8>,
}

fn monomials(vars: usize) -> Vec<Vec<u8>> {
    fn fill(vars: usize, d: u8, cur: &mut Vec<u8>, out: &mut Vec<Vec<u8>>) {
        if cur.len() == vars - 1 { cur.push(d); out.push(cur.clone()); cur.pop(); return; }
        for e in (0..=d).rev() { cur.push(e); fill(vars, d - e, cur, out); cur.pop(); }
    }
    let mut out = vec![];
    for d in 0..=MAX_DEGREE as u8 { fill(vars, d, &mut vec![], &mut out); }
    out
}

pub fn tables() -> &'static Tables {
    static T: OnceLock<Tables> = OnceLock::new();
    T.get_or_init(|| {
        let (m5, m4) = (monomials(5), monomials(4));
        let find = |m: &[Vec<u8>], e: &[u8]| m.iter().position(|x| x == e).map(|i| i as u16).unwrap_or(u16::MAX);
        let up5 = m5.iter().map(|e| std::array::from_fn(|v| { let mut e = e.clone(); e[v] += 1; find(&m5, &e) })).collect();
        let deg = |e: &[u8]| e.iter().sum::<u8>() as usize;
        let mul5 = m5.iter().map(|a| m5.iter().take_while(|b| deg(a) + deg(b) <= MAX_DEGREE).map(|b| find(&m5, &a.iter().zip(b).map(|(x, y)| x + y).collect::<Vec<_>>())).collect()).collect();
        let split = m5.iter().map(|e| if e[4] % 2 == 1 { None } else { Some((e[4] / 2, find(&m4, &e[..4]))) }).collect();
        let down4 = m4.iter().map(|e| std::array::from_fn(|v| if e[v] == 0 { u16::MAX } else { let mut e = e.clone(); e[v] -= 1; find(&m4, &e) })).collect();
        Tables { up5, mul5, split, odd: m5.iter().map(|e| e[4] % 2 == 1).collect(), exp4: m4.iter().map(|e| [e[0], e[1], e[2], e[3]]).collect(), down4, degree5: m5.iter().map(|e| deg(e) as u8).collect() }
    })
}
