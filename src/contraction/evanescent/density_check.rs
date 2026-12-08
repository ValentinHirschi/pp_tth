//! Compare every open Lorentz, Dirac and colour component with the eight
//! full-dimensional tree matrices. This independent construction uses linear
//! transverse gluons and spin completeness on both ends of the heavy line.
use super::*;
use serde_json::Value;

#[derive(Clone)]
struct Matrix(Vec<Vec<C64>>);

impl Matrix {
    fn new(n: usize, f: impl Fn(usize, usize) -> C64) -> Self {
        Self((0..n).map(|i| (0..n).map(|j| f(i, j)).collect()).collect())
    }
    fn add(&self, b: &Self) -> Self {
        Self::new(self.0.len(), |i, j| self.0[i][j] + b.0[i][j])
    }
    fn scale(&self, v: f64) -> Self {
        Self::new(self.0.len(), |i, j| self.0[i][j] * v)
    }
    fn product(&self, b: &Self) -> Self {
        Self::new(self.0.len(), |i, j| {
            self.0[i]
                .iter()
                .enumerate()
                .fold(C64::default(), |s, (k, a)| s + *a * b.0[k][j])
        })
    }
    fn adjoint(&self) -> Self {
        Self::new(self.0.len(), |i, j| self.0[j][i].conj())
    }
}

fn dot(a: &[f64; 4], b: &[f64; 4]) -> f64 {
    a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - a[3] * b[3]
}

#[test]
fn full_tree_completeness_matches_every_open_loop_component_at_two_tev() {
    let input: Value = serde_json::from_str(include_str!(
        "../../../benchmarks/oracle/two_loop_gg/boosted_born.json"
    ))
    .unwrap();
    let row = &input["events"][0];
    assert_eq!(row["point"], "boost1");
    let raw: [[f64; 4]; 5] = serde_json::from_value(row["momenta_E_px_py_pz_GeV"].clone()).unwrap();
    let m = row["mt_GeV"].as_f64().unwrap();
    let point = PhaseSpacePoint::new(
        raw.map(|p| p.map(|v| v / m)),
        1.,
        row["mH_GeV"].as_f64().unwrap() / m,
    )
    .unwrap();
    let [p1, p2, top, anti, higgs] = *point.momenta();
    let incoming = [p1, p2, higgs.map(|v| -v)];
    for d in 5..=8 {
        let c = Clifford::new(d).unwrap();
        let n = c.spin;
        let ident = Matrix::new(n, |i, j| C64::new(f64::from(i == j), 0.));
        let zero = ident.scale(0.);
        let gamma: Vec<_> = (0..d)
            .map(|mu| Matrix::new(n, |i, j| c.element(mu, i, j)))
            .collect();
        let slash = |p: [f64; 4]| {
            (0..4).fold(zero.clone(), |m, i| {
                m.add(&gamma[i].scale(if i == 0 { p[i] } else { -p[i] }))
            })
        };
        let prop = |q: [f64; 4]| slash(q).add(&ident).scale(1. / (dot(&q, &q) - 1.));
        let top_sum = slash(top).add(&ident);
        let anti_sum = slash(anti).add(&ident.scale(-1.));
        let density = EvanescentDensity::new(&point, d, EvanescentColour::All).unwrap();
        let pivots = [[0, 3, 1, 2], [3, 0, 1, 2], [0, 0, 2, 2]];
        let mut max_error = 0_f64;
        let mut scale = 0_f64;
        for mu in 0..d {
            for nu in 0..d {
                let mut ordered = [zero.clone(), zero.clone()];
                // The beams lie along ±z. Linear x,y and extra polarizations
                // give the axial-reference projector of the helicity sum.
                if (mu == 1 || mu == 2 || mu >= 4)
                    && (nu == 1 || nu == 2 || nu >= 4)
                    && (mu >= 4 || nu >= 4)
                {
                    let vertices = [gamma[mu].scale(-1.), gamma[nu].scale(-1.), ident.clone()];
                    let pair = -f64::from(mu == nu);
                    let q = slash(array::from_fn(|j| {
                        pair * (p1[j] - p2[j]) / (2. * dot(&p1, &p2))
                    }));
                    let current = prop(array::from_fn(|j| top[j] + higgs[j]))
                        .product(&q)
                        .add(&q.product(&prop(array::from_fn(|j| -anti[j] - higgs[j]))));
                    ordered = [current.clone(), current.scale(-1.)];
                    for (colour, [first, second]) in [[0, 1], [1, 0]].into_iter().enumerate() {
                        for [i, j, k] in
                            [[2, first, second], [first, 2, second], [first, second, 2]]
                        {
                            let before = prop(array::from_fn(|x| top[x] - incoming[i][x]));
                            let after =
                                prop(array::from_fn(|x| top[x] - incoming[i][x] - incoming[j][x]));
                            let line = vertices[i]
                                .product(&before)
                                .product(&vertices[j])
                                .product(&after)
                                .product(&vertices[k]);
                            ordered[colour] = ordered[colour].add(&line);
                        }
                    }
                }
                let traced = ordered.map(|tree| {
                    anti_sum
                        .product(&gamma[0])
                        .product(&tree.adjoint())
                        .product(&gamma[0])
                        .product(&top_sum)
                });
                for (colour, pivot) in pivots.into_iter().enumerate() {
                    for alpha in 0..n {
                        for beta in 0..n {
                            let expected = (traced[0].0[beta][alpha] * GG_COLOUR_GRAM[0][colour]
                                + traced[1].0[beta][alpha] * GG_COLOUR_GRAM[1][colour])
                                * (2. / c.copies as f64);
                            let actual = density.element(&[mu, nu, alpha, beta], pivot);
                            max_error = max_error.max((actual - expected).norm_squared().sqrt());
                            scale = scale.max(expected.norm_squared().sqrt());
                        }
                    }
                }
            }
        }
        eprintln!(
            "D={d}, {} open components, largest absolute difference {max_error:e}, relative {:.3e}",
            3*d*d*n*n, max_error/scale
        );
        assert!(
            max_error < 8e-13 * scale,
            "D={d}, open density error {max_error:e}, scale {scale:e}"
        );
    }
}
