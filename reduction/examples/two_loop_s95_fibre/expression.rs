//! Exact arithmetic circuit in D and the five free invariants. Each coefficient
//! is a root of the same acyclic graph. Reciprocals include dimension factors and kinematic pivots.
use rug::Rational as Q;
use serde_json::{Value, json};
use std::collections::{BTreeMap, BTreeSet};
pub type Expr = usize;
#[derive(Clone, Ord, PartialOrd, Eq, PartialEq)]
enum Node {
    Constant(Q),
    Variable(usize),
    Sum(Expr, Expr),
    Product(Expr, Expr),
    Negative(Expr),
    Inverse(Expr),
}
pub struct Arena {
    nodes: Vec<Node>,
    lookup: BTreeMap<Node, Expr>,
}
impl Arena {
    pub fn new() -> Self {
        let mut a = Self {
            nodes: vec![],
            lookup: BTreeMap::new(),
        };
        assert_eq!(a.constant(Q::new()), 0);
        assert_eq!(a.constant(Q::from(1)), 1);
        a
    }
    fn save(&mut self, n: Node) -> Expr {
        if let Some(&i) = self.lookup.get(&n) {
            return i;
        }
        let i = self.nodes.len();
        self.nodes.push(n.clone());
        self.lookup.insert(n, i);
        i
    }
    pub fn constant(&mut self, q: Q) -> Expr {
        self.save(Node::Constant(q))
    }
    pub fn int(&mut self, n: i32) -> Expr {
        self.constant(Q::from(n))
    }
    pub fn var(&mut self, i: usize) -> Expr {
        self.save(Node::Variable(i))
    }
    pub fn neg(&mut self, x: Expr) -> Expr {
        match self.nodes[x].clone() {
            Node::Constant(q) => self.constant(-q),
            Node::Negative(i) => i,
            _ => self.save(Node::Negative(x)),
        }
    }
    pub fn sum(&mut self, x: Expr, y: Expr) -> Expr {
        if x == 0 {
            return y;
        }
        if y == 0 {
            return x;
        }
        if self.nodes[x] == Node::Negative(y) || self.nodes[y] == Node::Negative(x) {
            return 0;
        }
        if let (Node::Constant(a), Node::Constant(b)) = (&self.nodes[x], &self.nodes[y]) {
            return self.constant(Q::from(a + b));
        }
        self.save(Node::Sum(x.min(y), x.max(y)))
    }
    pub fn sub(&mut self, x: Expr, y: Expr) -> Expr {
        let b = self.neg(y);
        self.sum(x, b)
    }
    pub fn product(&mut self, x: Expr, y: Expr) -> Expr {
        if x == 0 || y == 0 {
            return 0;
        }
        if x == 1 {
            return y;
        }
        if y == 1 {
            return x;
        }
        if let (Node::Constant(a), Node::Constant(b)) = (&self.nodes[x], &self.nodes[y]) {
            return self.constant(Q::from(a * b));
        }
        if self.nodes[x] == Node::Inverse(y) || self.nodes[y] == Node::Inverse(x) {
            return 1;
        }
        self.save(Node::Product(x.min(y), x.max(y)))
    }
    pub fn inv(&mut self, x: Expr) -> Expr {
        match self.nodes[x].clone() {
            Node::Constant(q) => {
                assert!(q != 0);
                self.constant(q.recip())
            }
            Node::Inverse(i) => i,
            _ => self.save(Node::Inverse(x)),
        }
    }
    pub fn ratio(&mut self, x: Expr, y: Expr) -> Expr {
        let b = self.inv(y);
        self.product(x, b)
    }
    pub fn plus_int(&mut self, x: Expr, k: i32) -> Expr {
        let y = self.int(k);
        self.sum(x, y)
    }
    pub fn q_values(&self, coords: &[Q; 6]) -> Result<Vec<Q>, String> {
        let mut vals: Vec<Q> = Vec::with_capacity(self.nodes.len());
        for n in &self.nodes {
            let v = match n {
                Node::Constant(q) => q.clone(),
                Node::Variable(i) => coords[*i].clone(),
                Node::Sum(i, j) => Q::from(&vals[*i] + &vals[*j]),
                Node::Product(i, j) => Q::from(&vals[*i] * &vals[*j]),
                Node::Negative(i) => -vals[*i].clone(),
                Node::Inverse(i) => {
                    if vals[*i] == 0 {
                        return Err("exceptional regulator".into());
                    }
                    vals[*i].clone().recip()
                }
            };
            vals.push(v);
        }
        Ok(vals)
    }
    pub fn portable(
        &self,
        finals: impl Iterator<Item = Expr>,
    ) -> (Vec<Value>, BTreeMap<Expr, usize>) {
        let mut keep = BTreeSet::new();
        let mut todo = finals.collect::<Vec<_>>();
        while let Some(i) = todo.pop() {
            if !keep.insert(i) {
                continue;
            }
            match self.nodes[i] {
                Node::Sum(x, y) | Node::Product(x, y) => {
                    todo.push(x);
                    todo.push(y);
                }
                Node::Negative(x) | Node::Inverse(x) => todo.push(x),
                _ => {}
            }
        }
        let ix: BTreeMap<_, _> = keep.iter().enumerate().map(|(i, &n)| (n, i)).collect();
        let rows = keep
            .into_iter()
            .map(|n| match &self.nodes[n] {
                Node::Constant(c) => json!(["Q", c.to_string()]),
                Node::Variable(i) => json!(["var", i]),
                Node::Sum(a, b) => json!(["+", ix[a], ix[b]]),
                Node::Product(a, b) => json!(["*", ix[a], ix[b]]),
                Node::Negative(x) => json!(["neg", ix[x]]),
                Node::Inverse(x) => json!(["inv", ix[x]]),
            })
            .collect();
        (rows, ix)
    }
}

/// Modular arithmetic for the same scalar circuit, independent of RustRed row evaluation.
pub fn mul_mod(x: u64, y: u64, p: u64) -> u64 {
    (u128::from(x) * u128::from(y) % u128::from(p)) as u64
}
pub fn inv_mod(mut x: u64, p: u64) -> Result<u64, String> {
    if x == 0 {
        return Err("singular modular factor".into());
    }
    let mut n = p - 2;
    let mut out = 1;
    while n > 0 {
        if n & 1 == 1 {
            out = mul_mod(out, x, p);
        }
        x = mul_mod(x, x, p);
        n >>= 1;
    }
    Ok(out)
}
pub fn residue(x: &Q, p: u64) -> Result<u64, String> {
    let q = u32::try_from(p).map_err(|_| "standalone sparse replay supports 32-bit primes")?;
    let n = u64::from(x.numer().mod_u(q));
    let d = u64::from(x.denom().mod_u(q));
    if d == 1 {
        Ok(n)
    } else {
        Ok(mul_mod(n, inv_mod(d, p)?, p))
    }
}
impl Arena {
    pub fn modular_values(&self, coords: &[Q; 6], p: u64) -> Result<Vec<u64>, String> {
        let xs: Vec<_> = coords
            .iter()
            .map(|q| residue(q, p))
            .collect::<Result<_, _>>()?;
        let mut values = Vec::<u64>::with_capacity(self.nodes.len());
        for n in &self.nodes {
            let v = match n {
                Node::Constant(q) => residue(q, p)?,
                Node::Variable(i) => xs[*i],
                Node::Sum(i, j) => (values[*i] + values[*j]) % p,
                Node::Product(i, j) => mul_mod(values[*i], values[*j], p),
                Node::Negative(i) => (p - values[*i]) % p,
                Node::Inverse(i) => inv_mod(values[*i], p)?,
            };
            values.push(v);
        }
        Ok(values)
    }
}
