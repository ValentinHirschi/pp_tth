//! The elimination in numbers of any length, for the few charts that need more than five doubles:
//! about ten times slower, and as many bits as are asked for.
use crate::replay::{Layout, Operator, Request, Sheet, factors};
use rug::{Assign, Float, Rational};

/// Eight lanes at most, one after the other in every list: place `k` has `lanes` numbers from
/// `k * lanes` on.
pub(crate) struct Long {
    lanes: usize,
    zero: Float,
    table: Vec<Float>,
    words: Vec<Vec<Float>>,
    /// Finished rows, empty once they are released.
    done: Vec<Vec<Float>>,
    row: Vec<Float>,
    /// Numbers of `row` in use; those behind are kept for the next row.
    used: usize,
    pub out: Vec<Vec<(u32, Vec<Float>)>>,
}

impl Long {
    pub fn new(bits: u32, ops: &[Operator], layout: &Layout, words: &[Vec<&Request>], eps: &[Rational]) -> Self {
        let number = |x: Rational| Float::with_val(bits, x);
        let value = |[a, b, c]: &[Rational; 3], e: &Rational| number((Rational::from(c * e) + b) * e + a);
        let mut table: Vec<Float> = eps.iter().map(|e| number(4 - Rational::from(e * 2))).collect();
        factors(ops, layout, |x| {
            let x = number(x);
            table.extend(eps.iter().map(|_| x.clone()));
        });
        let words = words.iter().map(|w| w.iter().flat_map(|x| eps.iter().map(|e| value(&x.1, e))).collect()).collect();
        Self::of(bits, eps.len(), table, words)
    }
    /// The factors, and the numbers of every word in the order of its columns.
    pub fn of(bits: u32, lanes: usize, table: Vec<Float>, words: Vec<Vec<Float>>) -> Self {
        Self { lanes, zero: Float::new(bits), table, words, done: vec![], row: vec![], used: 0, out: vec![] }
    }
    fn place(&self, slot: u32) -> std::ops::Range<usize> {
        let first = slot as usize * self.lanes;
        first..first + self.lanes
    }
    fn grow(&mut self, locals: usize) {
        let need = locals * self.lanes;
        if need > self.used {
            let old = self.row.len().min(need);
            self.row[self.used..old].iter_mut().for_each(|x| x.assign(0));
            self.row.resize(self.row.len().max(need), self.zero.clone());
            self.used = need;
        }
    }
}

/// How often a row with nothing beside its pivot was subtracted, in lanes after the first.
#[cfg(test)]
pub(crate) static ALONE: std::sync::atomic::AtomicUsize = std::sync::atomic::AtomicUsize::new(0);

fn subtract(row: &mut [Float], done: &[Float], slot: u32, slots: &[u32], lanes: usize) {
    for lane in 0..lanes {
        let c = row[slot as usize * lanes + lane].clone();
        if c.is_zero() {
            continue;
        }
        // A row can have nothing beside its pivot.
        #[cfg(test)]
        if slots.is_empty() && lane > 0 {
            ALONE.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
        }
        for (k, s) in slots.iter().enumerate() {
            row[*s as usize * lanes + lane] -= &c * &done[k * lanes + lane];
        }
    }
}

impl Sheet for Long {
    fn begin(&mut self) {
        self.used = 0;
    }
    fn terms(&mut self, slots: &[u32], terms: &[(u32, u16)], locals: usize) {
        self.grow(locals);
        for (s, t) in slots.iter().zip(terms) {
            for lane in 0..self.lanes {
                self.row[*s as usize * self.lanes + lane] += &self.table[t.1 as usize * self.lanes + lane];
            }
        }
    }
    fn subtract(&mut self, slot: u32, row: usize, slots: &[u32], locals: usize) {
        self.grow(locals);
        subtract(&mut self.row, &self.done[row], slot, slots, self.lanes);
    }
    fn is_zero(&self, slot: u32) -> bool {
        self.row[self.place(slot)].iter().all(Float::is_zero)
    }
    fn may_be_zero(&self, _: u32) -> bool {
        true
    }
    fn may_be_pivot(&self, slot: u32) -> bool {
        self.row[self.place(slot)].iter().all(|x| x.is_finite() && !x.is_zero())
    }
    fn finish(&mut self, pivot: u32, slots: &[u32]) {
        let f: Vec<Float> = self.row[self.place(pivot)].iter().map(|x| x.clone().recip()).collect();
        let values = slots.iter().flat_map(|s| self.row[self.place(*s)].iter().zip(&f).map(|(x, f)| Float::with_val(x.prec(), x * f)));
        let values = values.collect();
        self.done.push(values);
    }
    fn finish_nothing(&mut self) {
        self.done.push(vec![]);
    }
    fn release(&mut self, row: usize) {
        self.done[row] = vec![];
    }
    fn word(&mut self, word: usize, slots: &[u32], locals: usize) {
        let mut row = vec![self.zero.clone(); locals * self.lanes];
        for (x, s) in self.words[word].chunks(self.lanes).zip(slots) {
            row[self.place(*s)].clone_from_slice(x);
        }
        self.words[word] = row;
    }
    fn empty(&mut self, word: usize, slot: u32) {
        let place = self.place(slot);
        if let Some(x) = self.words[word].get_mut(place) {
            x.iter_mut().for_each(|x| x.assign(0));
        }
    }
    fn subtract_from_word(&mut self, word: usize, slot: u32, row: usize, slots: &[u32], locals: usize) {
        let need = locals * self.lanes;
        let word = &mut self.words[word];
        if word.len() < need {
            word.resize(need, self.zero.clone());
        }
        subtract(word, &self.done[row], slot, slots, self.lanes);
    }
    fn results(&mut self, word: usize, columns: &[u32], slots: &[u32]) {
        let all = columns.iter().zip(slots).map(|(c, s)| (*c, self.words[word][self.place(*s)].to_vec())).collect();
        self.out.push(all);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// At a symmetrical event all numbers of a row beside its pivot can cancel exactly.
    #[test]
    fn a_row_with_nothing_beside_its_pivot_can_be_subtracted() {
        let number = |x: f64| Float::with_val(200, x);
        let mut sheet = Long::of(200, 2, [3.0, 5.0, 2.0, 7.0].map(number).into(), vec![[1.0, 2.0, 4.0, 8.0].map(number).into()]);
        // Two rows with one column each: 3 x = 0 in the first lane and 5 x = 0 in the second, then 2 x + 3 y and 7 x + 5 y.
        sheet.begin();
        sheet.terms(&[0], &[(0, 0)], 1);
        sheet.finish(0, &[]);
        sheet.begin();
        sheet.terms(&[0, 1], &[(0, 1), (1, 0)], 2);
        sheet.subtract(0, 0, &[], 2);
        sheet.finish(1, &[0]);
        assert_eq!(sheet.done[1], [2.0, 7.0].map(number).iter().zip([3.0, 5.0]).map(|(x, y)| Float::with_val(200, x * number(y).recip())).collect::<Vec<_>>());
        sheet.word(0, &[0, 1], 2);
        sheet.subtract_from_word(0, 0, 0, &[], 2);
        sheet.results(0, &[7, 9], &[0, 1]);
        assert_eq!(sheet.out, [vec![(7, [1.0, 2.0].map(number).into()), (9, [4.0, 8.0].map(number).into())]]);
    }
}
