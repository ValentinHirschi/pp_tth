//! An order of the elimination that fills in little. Every step takes the pivot that makes the
//! fewest products (Markowitz); a prime decides what is zero.
use std::cmp::Ordering;

pub(crate) const PRIME: u64 = 1125899906842597;
/// Columns that are looked at in every step, and as many rows.
const TRIES: usize = 8;

fn product(a: u64, b: u64) -> u64 {
    (a as u128 * b as u128 % PRIME as u128) as u64
}

fn inverse(a: u64) -> u64 {
    let (mut out, mut square, mut n) = (1, a, PRIME - 2);
    while n > 0 {
        if n & 1 == 1 {
            out = product(out, square);
        }
        square = product(square, square);
        n >>= 1;
    }
    out
}

type Row = Vec<(u32, u64)>;

struct Work<'a> {
    rows: Vec<Row>,
    /// Only these columns can be pivots.
    allowed: &'a [bool],
    groups: &'a [u32],
    /// The columns of this group have their turn.
    group: u32,
    /// Is the row still there, and has the column had its pivot?
    done: Vec<bool>,
    taken: Vec<bool>,
    /// Rows of a column, with some that are out of date, and their true number.
    lists: Vec<Vec<u32>>,
    counts: Vec<u32>,
    /// Allowed entries of a row.
    lengths: Vec<u32>,
    /// Columns by count and rows by length, with some that are out of date.
    thin: Vec<Vec<u32>>,
    short: Vec<Vec<u32>>,
    thinnest: usize,
    shortest: usize,
}

/// Row and column of every pivot, in their order; `None` if a row finds no allowed column. The
/// columns of a higher group all come before those of a lower one. Entries in columns that are
/// not allowed make work too and count in the price of a pivot.
pub(crate) fn order(rows: Vec<Row>, allowed: &[bool], groups: &[u32]) -> Option<Vec<(u32, u32)>> {
    let (n, all) = (allowed.len(), rows.len());
    let mut work = Work {
        allowed,
        groups,
        group: groups.iter().copied().max()?,
        done: vec![false; all],
        taken: vec![false; n],
        lists: vec![vec![]; n],
        counts: vec![0; n],
        lengths: vec![0; all],
        thin: vec![vec![]; all + 1],
        short: vec![],
        thinnest: 1,
        shortest: 1,
        rows,
    };
    for r in 0..all {
        work.rows[r].sort_unstable_by_key(|x| x.0);
        for x in &work.rows[r] {
            if allowed[x.0 as usize] {
                work.lists[x.0 as usize].push(r as u32);
                work.counts[x.0 as usize] += 1;
            }
        }
        work.measure(r as u32);
    }
    work.begin_group();
    let mut out = Vec::with_capacity(all);
    while out.len() < all {
        match work.cheapest() {
            Some((r, c)) => {
                work.eliminate(r, c);
                out.push((r, c));
            }
            None if work.group == 0 => return None,
            None => {
                work.group -= 1;
                work.begin_group();
            }
        }
    }
    Some(out)
}

impl Work<'_> {
    fn begin_group(&mut self) {
        self.thin.iter_mut().for_each(|t| t.clear());
        for c in 0..self.allowed.len() {
            if self.allowed[c] && !self.taken[c] && self.groups[c] == self.group {
                self.thin[self.counts[c] as usize].push(c as u32);
            }
        }
        self.thinnest = 1;
    }

    fn measure(&mut self, r: u32) {
        let n = self.rows[r as usize].iter().filter(|x| self.allowed[x.0 as usize]).count();
        self.lengths[r as usize] = n as u32;
        if n >= self.short.len() {
            self.short.resize(n + 1, vec![]);
        }
        self.short[n].push(r);
        self.shortest = self.shortest.min(n.max(1));
    }

    fn has(&self, r: u32, c: u32) -> bool {
        !self.done[r as usize] && self.rows[r as usize].binary_search_by_key(&c, |x| x.0).is_ok()
    }

    fn price(&self, r: u32, c: u32) -> u64 {
        (self.counts[c as usize] as u64 - 1) * (self.rows[r as usize].len() as u64 - 1)
    }

    fn cheapest(&mut self) -> Option<(u32, u32)> {
        let mut best: Option<(u64, u32, u32)> = None;
        let better = |best: &mut Option<(u64, u32, u32)>, new: (u64, u32, u32)| {
            if best.is_none_or(|b| (new.0, new.1) < (b.0, b.1)) {
                *best = Some(new);
            }
        };
        let (mut seen, mut first) = (0, None);
        let mut n = self.thinnest;
        while n < self.thin.len() && seen < TRIES && best.is_none_or(|b| b.0 > 0) {
            let mut i = self.thin[n].len();
            while i > 0 && seen < TRIES && best.is_none_or(|b| b.0 > 0) {
                i -= 1;
                let c = self.thin[n][i];
                if self.taken[c as usize] || self.counts[c as usize] as usize != n {
                    self.thin[n].swap_remove(i);
                    continue;
                }
                first.get_or_insert(n);
                seen += 1;
                let mut list = std::mem::take(&mut self.lists[c as usize]);
                list.sort_unstable();
                list.dedup();
                list.retain(|&r| self.has(r, c));
                list.iter().for_each(|&r| better(&mut best, (self.price(r, c), r, c)));
                self.lists[c as usize] = list;
            }
            n += 1;
        }
        self.thinnest = first.unwrap_or(1);
        // A row with one allowed entry leaves no new allowed entries behind.
        let (mut seen, mut first) = (0, None);
        let mut n = if self.groups.iter().all(|g| *g == 0) { self.shortest } else { self.short.len() };
        while n < self.short.len() && seen < TRIES && best.is_none_or(|b| b.0 > 0) {
            let mut i = self.short[n].len();
            while i > 0 && seen < TRIES {
                i -= 1;
                let r = self.short[n][i];
                if self.done[r as usize] || self.lengths[r as usize] as usize != n {
                    self.short[n].swap_remove(i);
                    continue;
                }
                first.get_or_insert(n);
                seen += 1;
                let inner = self.rows[r as usize].iter().filter(|x| self.allowed[x.0 as usize]);
                if let Some(x) = inner.min_by_key(|x| self.counts[x.0 as usize]) {
                    better(&mut best, (self.price(r, x.0), r, x.0));
                }
            }
            n += 1;
        }
        self.shortest = first.unwrap_or(1);
        best.map(|b| (b.1, b.2))
    }

    fn eliminate(&mut self, r: u32, c: u32) {
        let pivot = std::mem::take(&mut self.rows[r as usize]);
        self.done[r as usize] = true;
        self.taken[c as usize] = true;
        for x in &pivot {
            if self.allowed[x.0 as usize] {
                self.counts[x.0 as usize] -= 1;
            }
        }
        let own = pivot.binary_search_by_key(&c, |x| x.0).expect("the pivot is in its row");
        let back = inverse(pivot[own].1);
        let mut list = std::mem::take(&mut self.lists[c as usize]);
        list.sort_unstable();
        list.dedup();
        for i in list {
            if !self.has(i, c) {
                continue;
            }
            let row = std::mem::take(&mut self.rows[i as usize]);
            let at = row.binary_search_by_key(&c, |x| x.0).expect("just seen");
            let factor = PRIME - product(row[at].1, back);
            let mut new = Vec::with_capacity(row.len() + pivot.len());
            let (mut a, mut b) = (row.iter().peekable(), pivot.iter().peekable());
            loop {
                let side = match (a.peek(), b.peek()) {
                    (None, None) => break,
                    (Some(_), None) => Ordering::Less,
                    (None, Some(_)) => Ordering::Greater,
                    (Some(x), Some(y)) => x.0.cmp(&y.0),
                };
                match side {
                    Ordering::Less => new.extend(a.next()),
                    Ordering::Greater => {
                        let (k, x) = *b.next().expect("seen");
                        new.push((k, product(x, factor)));
                        if self.allowed[k as usize] {
                            self.lists[k as usize].push(i);
                            self.counts[k as usize] += 1;
                        }
                    }
                    Ordering::Equal => {
                        let ((k, x), y) = (*a.next().expect("seen"), b.next().expect("seen").1);
                        let sum = (x + product(y, factor)) % PRIME;
                        if k != c && sum != 0 {
                            new.push((k, sum));
                        } else if k != c && self.allowed[k as usize] {
                            self.counts[k as usize] -= 1;
                        }
                    }
                }
            }
            self.rows[i as usize] = new;
            self.measure(i);
        }
        for x in &pivot {
            let k = x.0 as usize;
            if self.allowed[k] && !self.taken[k] && self.groups[k] == self.group {
                let n = self.counts[k] as usize;
                self.thin[n].push(k as u32);
                self.thinnest = self.thinnest.min(n.max(1));
            }
        }
    }
}
