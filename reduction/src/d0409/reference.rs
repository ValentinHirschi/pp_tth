//! Directly differentiate the signed quadratic forms and change polynomial coordinates.
//! This implementation uses ordinary integer residues and no RustRed or Symbolica operations.
use super::{Edge, N, Powers};
use std::collections::BTreeMap;

pub(super) type Row = BTreeMap<Powers, u64>;
type Affine = [u64; N + 1];

#[derive(Clone, Copy)]
pub(super) struct Mod(pub u64);
impl Mod {
    fn signed(self, n: i64) -> u64 {
        n.rem_euclid(self.0 as i64) as u64
    }
    fn add(self, a: u64, b: u64) -> u64 {
        (a + b) % self.0
    }
    fn sub(self, a: u64, b: u64) -> u64 {
        (a + self.0 - b) % self.0
    }
    fn mul(self, a: u64, b: u64) -> u64 {
        // Both fixed verification primes are below 2^31.
        (a * b) % self.0
    }
    fn inv(self, a: u64) -> u64 {
        assert_ne!(a, 0);
        let (mut base, mut pow, mut product) = (a, self.0 - 2, 1);
        while pow != 0 {
            if pow & 1 != 0 {
                product = self.mul(product, base);
            }
            base = self.mul(base, base);
            pow >>= 1;
        }
        product
    }
    pub(super) fn rational(self, raw: &str) -> Result<u64, String> {
        let (a, b) = raw.split_once('/').unwrap_or((raw, "1"));
        let parse = |v: &str| {
            v.parse::<i64>()
                .map(|x| self.signed(x))
                .map_err(|e| e.to_string())
        };
        let (a, b) = (parse(a)?, parse(b)?);
        if b == 0 {
            return Err(format!("bad prime {} for {raw}", self.0));
        }
        Ok(self.mul(a, self.inv(b)))
    }
}

// S = (k²,l²,2k·l,2k·p1,...,2k·tb,2l·p1,...,2l·tb).
pub(super) fn linear_map(edges: &[Edge]) -> [[i64; N]; N] {
    let mut a = [[0; N]; N];
    for (row, edge) in a.iter_mut().zip(edges) {
        let [k, l] = edge.loops;
        row[..3].copy_from_slice(&[k * k, l * l, k * l]);
        for (i, &r) in edge.shift.iter().enumerate() {
            row[3 + i] = k * r;
            row[7 + i] = l * r;
        }
    }
    for j in 8..N {
        a[j][j] = 1;
    }
    a
}

// Fraction-free integer elimination, with row interchanges when necessary.
pub(super) fn determinant(mut a: [[i64; N]; N]) -> i64 {
    let (mut previous, mut sign) = (1, 1);
    for i in 0..N - 1 {
        let Some(j) = (i..N).find(|&j| a[j][i] != 0) else {
            return 0;
        };
        if i != j {
            a.swap(i, j);
            sign = -sign;
        }
        let pivot = a[i][i];
        for j in i + 1..N {
            for k in i + 1..N {
                a[j][k] = (pivot * a[j][k] - a[j][i] * a[i][k]) / previous;
            }
        }
        previous = pivot;
    }
    sign * a[N - 1][N - 1]
}

fn inverse(f: Mod, coefficients: [[i64; N]; N]) -> Result<[[u64; N]; N], String> {
    let mut left = coefficients.map(|row| row.map(|v| f.signed(v)));
    let mut right = std::array::from_fn(|i| std::array::from_fn(|j| u64::from(i == j)));
    for i in 0..N {
        let j = (i..N)
            .find(|&j| left[j][i] != 0)
            .ok_or("singular signed-coordinate map")?;
        left.swap(i, j);
        right.swap(i, j);
        let scale = f.inv(left[i][i]);
        for k in 0..N {
            left[i][k] = f.mul(left[i][k], scale);
            right[i][k] = f.mul(right[i][k], scale);
        }
        for j in 0..N {
            if i == j {
                continue;
            }
            let c = left[j][i];
            for k in 0..N {
                left[j][k] = f.sub(left[j][k], f.mul(c, left[i][k]));
                right[j][k] = f.sub(right[j][k], f.mul(c, right[i][k]));
            }
        }
    }
    Ok(right)
}

fn gram(f: Mod, point: [u64; 7]) -> [[u64; 4]; 4] {
    let [_, h, s, t13, t14, t23, t24] = point;
    let twice_tt = [s, t13, t14, t23, t24]
        .into_iter()
        .fold(f.add(h, 2), |x, y| f.sub(x, y));
    let two_inv = f.inv(2);
    let half = |x| f.mul(x, two_inv);
    let m = |x| half(f.sub(1, x));
    [
        [0, half(s), m(t13), m(t14)],
        [half(s), 0, m(t23), m(t24)],
        [m(t13), m(t23), 1, half(twice_tt)],
        [m(t14), m(t24), half(twice_tt), 1],
    ]
}

fn twice_dot(f: Mod, g: &[[u64; 4]; 4], loops: [i64; 2], shift: [i64; 4], v: usize) -> Affine {
    let mut result = [0; N + 1];
    if v < 2 {
        result[v] = f.signed(2 * loops[v]);
        result[2] = f.signed(loops[1 - v]);
        for i in 0..4 {
            result[3 + 4 * v + i] = f.signed(shift[i]);
        }
    } else {
        let j = v - 2;
        result[3 + j] = f.signed(loops[0]);
        result[7 + j] = f.signed(loops[1]);
        for i in 0..4 {
            result[N] = f.add(result[N], f.mul(f.signed(2 * shift[i]), g[i][j]));
        }
    }
    result
}

pub(super) struct Reference {
    f: Mod,
    dimension: u64,
    contractions: [[[u64; N + 1]; N]; 12],
}
impl Reference {
    pub(super) fn new(f: Mod, point: [u64; 7], edges: &[Edge]) -> Result<Self, String> {
        let g = gram(f, point);
        let inv = inverse(f, linear_map(edges))?;
        let mut constants = [0; N];
        for (line, e) in edges.iter().enumerate() {
            let mut norm = f.signed(-i64::from(!e.massless));
            for i in 0..4 {
                for j in 0..4 {
                    norm = f.add(norm, f.mul(f.signed(e.shift[i] * e.shift[j]), g[i][j]));
                }
            }
            constants[line] = norm;
        }
        let mut contractions = [[[0; N + 1]; N]; 12];
        for (ordinal, rows) in contractions.iter_mut().enumerate() {
            let (v, derivative) = (ordinal / 2, ordinal % 2);
            for (line, out) in rows.iter_mut().enumerate() {
                let (loops, shift, multiplier) = if let Some(e) = edges.get(line) {
                    (e.loops, e.shift, e.loops[derivative])
                } else {
                    let mut unit = [0; 4];
                    unit[line - 7] = 1;
                    ([0, 0], unit, i64::from(derivative == 1))
                };
                let d = twice_dot(f, &g, loops, shift, v);
                for j in 0..N {
                    for i in 0..N {
                        out[j] = f.add(out[j], f.mul(d[i], inv[i][j]));
                    }
                }
                out[N] = d[N];
                for j in 0..N {
                    out[N] = f.sub(out[N], f.mul(out[j], constants[j]));
                }
                for x in out {
                    *x = f.mul(*x, f.signed(multiplier));
                }
            }
        }
        Ok(Self {
            f,
            dimension: point[0],
            contractions,
        })
    }
    pub(super) fn row(&self, seed: Powers, ordinal: usize) -> Row {
        let f = self.f;
        let mut row = Row::new();
        if ordinal / 2 == ordinal % 2 {
            row.insert(seed, self.dimension);
        }
        for (j, d) in self.contractions[ordinal].iter().enumerate() {
            if seed[j] == 0 {
                continue;
            }
            let mut raised = seed;
            raised[j] += 1;
            let weight = f.signed(-i64::from(seed[j]));
            for (i, &value) in d.iter().enumerate().filter(|(_, x)| **x != 0) {
                let mut target = raised;
                if i < N {
                    target[i] -= 1;
                }
                let c = row.entry(target).or_default();
                *c = f.add(*c, f.mul(value, weight));
            }
        }
        row.retain(|_, v| *v != 0);
        row
    }
}
