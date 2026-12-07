//! Sparse, leftmost-pivot elimination over one of two fixed prime fields.
use std::cmp::Reverse;
use std::collections::BinaryHeap;
pub type Row = Vec<(usize, u64)>;
struct Step {
    source: usize,
    scale: u64,
    previous: Row,
}
pub fn inverse(c: u64, p: u64) -> u64 {
    assert_ne!(c, 0);
    let (mut b, mut e, mut z) = (c, p - 2, 1);
    while e != 0 {
        if e % 2 == 1 {
            z = z * b % p;
        }
        b = b * b % p;
        e /= 2;
    }
    z
}
pub struct Echelon {
    prime: u64,
    pub rows: Vec<Option<Row>>,
    dense: Vec<u64>,
    touched: Vec<usize>,
    queued: Vec<bool>,
    queue: BinaryHeap<Reverse<usize>>,
    proof: Vec<Option<Step>>,
    order: Vec<usize>,
    pub nnz: usize,
    pub rank: usize,
}
impl Echelon {
    pub fn new(n: usize, prime: u64) -> Self {
        Self {
            prime,
            rows: vec![None; n],
            dense: vec![0; n],
            touched: vec![],
            queued: vec![false; n],
            queue: BinaryHeap::new(),
            proof: (0..n).map(|_| None).collect(),
            order: vec![],
            nnz: 0,
            rank: 0,
        }
    }
    fn run(&mut self, input: &Row, stop: bool, trace: &mut Row) -> Row {
        for &(j, c) in input {
            if !self.queued[j] {
                self.queued[j] = true;
                self.touched.push(j);
                self.queue.push(Reverse(j));
            }
            self.dense[j] = (self.dense[j] + c) % self.prime;
        }
        while let Some(Reverse(j)) = self.queue.pop() {
            let c = self.dense[j];
            if c == 0 {
                continue;
            }
            let Some(pivot) = &self.rows[j] else {
                if stop {
                    break;
                } else {
                    continue;
                }
            };
            trace.push((j, c));
            self.dense[j] = 0;
            let scale = self.prime - c;
            for &(k, v) in &pivot[1..] {
                if !self.queued[k] {
                    self.queued[k] = true;
                    self.touched.push(k);
                    self.queue.push(Reverse(k));
                }
                self.dense[k] = (self.dense[k] + scale * v) % self.prime;
            }
        }
        let mut out = vec![];
        for j in self.touched.drain(..) {
            let c = std::mem::take(&mut self.dense[j]);
            if c != 0 {
                out.push((j, c));
            }
            self.queued[j] = false;
        }
        self.queue.clear();
        out.sort_unstable_by_key(|x| x.0);
        out
    }
    pub fn insert(&mut self, source: usize, input: &Row) {
        let mut previous = vec![];
        let mut row = self.run(input, true, &mut previous);
        if let Some(&(j, c)) = row.first() {
            let s = inverse(c, self.prime);
            for (_, v) in &mut row {
                *v = *v * s % self.prime;
            }
            self.nnz += row.len();
            self.rank += 1;
            self.rows[j] = Some(row);
            self.proof[j] = Some(Step {
                source,
                scale: s,
                previous,
            });
            self.order.push(j);
        }
    }
    pub fn normal(&mut self, input: &Row) -> Row {
        self.run(input, false, &mut vec![])
    }
    pub fn normal_trace(&mut self, input: &Row) -> (Row, Row) {
        let mut trace = vec![];
        let out = self.run(input, false, &mut trace);
        (out, trace)
    }
    /// If t = NF + sum(c_i * normalized pivots), express t-NF in the original equations.
    pub fn certificate(&self, trace: &Row) -> Row {
        let mut beta = vec![0; self.rows.len()];
        for &(j, c) in trace {
            beta[j] = (beta[j] + c) % self.prime;
        }
        let mut raw = vec![];
        for &j in self.order.iter().rev() {
            if beta[j] == 0 {
                continue;
            }
            let p = self.proof[j].as_ref().unwrap();
            let alpha = beta[j] * p.scale % self.prime;
            raw.push((p.source, alpha));
            for &(i, c) in &p.previous {
                beta[i] = (beta[i] + (self.prime - alpha) * c) % self.prime;
            }
        }
        raw.sort_unstable_by_key(|x| x.0);
        raw
    }
    /// Replay the transitive pivot dependencies, including ones cancelling in a weighted sum.
    pub fn source_closure(&self, wanted: &std::collections::BTreeSet<usize>) -> Vec<usize> {
        let mut used = vec![false; self.rows.len()];
        for &j in wanted {
            used[j] = true;
        }
        let mut src = vec![];
        for &j in self.order.iter().rev() {
            if !used[j] {
                continue;
            }
            let p = self.proof[j].as_ref().unwrap();
            src.push(p.source);
            for &(i, _) in &p.previous {
                used[i] = true;
            }
        }
        src.sort_unstable();
        src
    }
}
