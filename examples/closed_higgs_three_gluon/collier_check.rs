//! Contract independent COLLIER tensor coefficients with an explicit chiral
//! Dirac trace. The extra gamma matrix is i gamma5.
use super::{
    coefficients::{ZERO, norm},
    light_triangle::Vector,
};
use pp_tth::amplitude::C64;
use std::{array, collections::BTreeMap, f64::consts::PI};
type Vector5 = [C64; 5];
type Series = [C64; 3];
fn five(v: Vector) -> Vector5 {
    [v[0], v[1], v[2], v[3], ZERO]
}
fn slash(k: &Vector5, v: [C64; 4]) -> [C64; 4] {
    let i = C64::new(0., 1.);
    let [e, x, y, z, w] = *k;
    let [a, b, c, d] = v;
    [
        (e - z) * c + (-x + i * y) * d + i * w * a,
        (-x - i * y) * c + (e + z) * d + i * w * b,
        (e + z) * a + (x - i * y) * b - i * w * c,
        (x + i * y) * a + (e - z) * b - i * w * d,
    ]
}
fn trace(ext: &[Vector5; 3], k: &[Vector5; 3]) -> C64 {
    let mut result = ZERO;
    for j in 0..4 {
        let mut column = [ZERO; 4];
        column[j] = C64::new(1., 0.);
        for a in (0..3).rev() {
            column = slash(&ext[a], slash(&k[a], column));
        }
        result += column[j];
    }
    result
}
pub(super) struct Collier {
    rows: BTreeMap<(usize, usize, usize), Series>,
}
impl Collier {
    pub(super) fn new(point: &str, bridge: usize, t: f64, s: f64) -> Result<Self, String> {
        let mut rows = BTreeMap::new();
        for line in include_str!("../../benchmarks/closed-higgs-three-gluon-collier.csv")
            .lines()
            .skip(1)
        {
            let mut parts = line.split(',');
            if parts.next() != Some(point) {
                continue;
            }
            let fields: Vec<_> = parts.collect();
            if fields.len() != 12 {
                return Err("invalid COLLIER tensor coefficient row".into());
            }
            let idx = |i: usize| fields[i].parse::<usize>().map_err(|e| e.to_string());
            let val = |i: usize| fields[i].parse::<f64>().map_err(|e| e.to_string());
            if idx(0)? != bridge {
                continue;
            }
            if (val(4)? - t).abs() > 1e-11 * t.abs().max(1.)
                || (val(5)? - s).abs() > 1e-11 * s.abs().max(1.)
            {
                return Err("COLLIER tensor belongs to different external virtualities".into());
            }
            let key = (idx(1)?, idx(2)?, idx(3)?);
            let mut data = [ZERO; 3];
            for n in 0..3 {
                data[n] = C64::new(val(6 + 2 * n)?, val(7 + 2 * n)?);
            }
            if rows.insert(key, data).is_some() {
                return Err("repeated COLLIER tensor coefficient".into());
            }
        }
        if rows.len() != 13 {
            return Err("incomplete rank-three triangle tensor".into());
        }
        Ok(Self { rows })
    }
    pub(super) fn check(
        &self,
        ext: &[Vector; 3],
        p: Vector,
        q: Vector,
        result: Series,
    ) -> Result<f64, String> {
        let reference = self.integrated(ext, p, q);
        let residual = reference
            .iter()
            .zip(result)
            .map(|(&v, w)| norm(v - w) / (1. + norm(w)))
            .fold(0., f64::max);
        if residual > 2e-10 {
            return Err(format!(
                "independent COLLIER tensor residual {residual:e}, calculated {result:?}, reference {reference:?}"
            ));
        }
        Ok(residual)
    }

    pub(super) fn integrated(&self, ext: &[Vector; 3], p: Vector, q: Vector) -> Series {
        let ext = ext.map(five);
        let vectors = [five(p), five(q)];
        let shift = [[ZERO; 5], vectors[0], vectors[1]];
        let mut output = [ZERO; 3];
        // Expand trace[A (l+r0) B (l+r1) C (l+r2)]. Terms without l in
        // the first position vanish since r0=0.
        for mask in [1usize, 3, 5, 7] {
            let active: Vec<_> = (0..3).filter(|j| mask & (1 << j) != 0).collect();
            let rank = active.len();
            for picks in 0..(1usize << rank) {
                let mut momenta = shift;
                let mut count = 0;
                for (j, &slot) in active.iter().enumerate() {
                    let bit = (picks >> j) & 1;
                    momenta[slot] = vectors[bit];
                    count += bit;
                }
                let numerator = trace(&ext, &momenta);
                let c = &self.rows[&(0, rank - count, count)];
                for n in 0..3 {
                    output[n] += numerator * c[n];
                }
            }
            for i in 0..rank {
                for j in i + 1..rank {
                    let rest = active
                        .iter()
                        .copied()
                        .find(|s| *s != active[i] && *s != active[j]);
                    for b in 0..if rest.is_some() { 2 } else { 1 } {
                        let mut momenta = shift;
                        if let Some(k) = rest {
                            momenta[k] = vectors[b];
                        }
                        let c = &self.rows[&(1, usize::from(rest.is_some()) - b, b)];
                        let mut physical = ZERO;
                        let mut extra = ZERO;
                        for axis in 0..5 {
                            let unit: Vector5 =
                                array::from_fn(|k| C64::new(f64::from(k == axis), 0.));
                            momenta[active[i]] = unit;
                            momenta[active[j]] = unit;
                            let z = trace(&ext, &momenta);
                            match axis {
                                0 => physical += z,
                                4 => extra = z,
                                _ => physical -= z,
                            }
                        }
                        for n in 0..3 {
                            output[n] += physical * c[n];
                            if n > 0 {
                                output[n] += extra * c[n - 1] * 2.;
                            }
                        }
                    }
                }
            }
        }
        let factor = 0.5 / (16. * PI * PI);
        output.map(|z| z * factor)
    }
}

/// Fully independent complex currents exercise the tensor components removed
/// by transverse physical polarizations. The recurrence fixes the test stream.
pub(super) fn arbitrary_currents() -> Result<serde_json::Value, String> {
    use super::light_triangle::LightTriangle;
    let mut charts = BTreeMap::new();
    for line in include_str!("../../benchmarks/closed-higgs-three-gluon-collier.csv")
        .lines()
        .skip(1)
    {
        let f: Vec<_> = line.split(',').collect();
        let b = f[1].parse::<usize>().map_err(|e| e.to_string())?;
        let t = f[5].parse::<f64>().map_err(|e| e.to_string())?;
        let s = f[6].parse::<f64>().map_err(|e| e.to_string())?;
        charts.insert((f[0], b), (t, s));
    }
    let mut seed = 204_u64;
    let mut draw = || {
        seed = seed
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        ((seed >> 11) as f64) / (1_u64 << 53) as f64
    };
    let mut results = Vec::new();
    let mut largest = 0_f64;
    for ((name, b), (t, s)) in charts {
        let g = (t - s) / 2.;
        let plus = (t + 0.25) / g;
        let p = [1., 0., 0., 1.].map(|x| C64::new(x, 0.));
        let q = [(g + plus) / 2., 0.5, 0., (plus - g) / 2.].map(|x| C64::new(x, 0.));
        let tensor = LightTriangle::new(p, q, t, s)?;
        let reference = Collier::new(name, b, t, s)?;
        let mut local = 0_f64;
        for _ in 0..5 {
            let ext = array::from_fn(|_| array::from_fn(|_| C64::new(draw(), draw())));
            local = local.max(reference.check(&ext, p, q, tensor.integrated(&ext))?);
        }
        largest = largest.max(local);
        results.push(serde_json::json!({"point":name,"bridge":b,"maximum":local}));
    }
    Ok(
        serde_json::json!({"complex_currents":results.len()*5,"tensor_coefficients":results.len()*13,"maximum":largest,"vertices":results}),
    )
}
