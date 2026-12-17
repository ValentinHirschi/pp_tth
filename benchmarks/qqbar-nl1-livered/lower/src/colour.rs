//! q qbar -> t tbar colour operators T_i.T_j on the ordered basis [T^a_ji T^a_kl, delta_ji delta_kl],
//! built from explicit SU(3) tensors (native port of nl1dv.colour_ops; Numerica Complex<F64> only).
use crate::{C, F, cx, f};
use symbolica::domains::float::Real;

pub struct ColourOps {
    /// k[(i-1)*4+(j-1)][n][m]: T_i.T_j C_m = sum_n k[n][m] C_n
    pub k: Vec<[[C; 2]; 2]>,
    pub conservation_max: F,
    pub closure_max: F,
    pub casimir_max_dev: F,
    pub gram_max_dev: F,
    pub leg_choice: [bool; 4],
}

type T4 = Vec<C>; // 81 entries, index i*27+j*9+k*3+l

fn gell_mann() -> Vec<[[C; 3]; 3]> {
    let z = cx(0., 0.);
    let one = cx(1., 0.);
    let mut l = vec![[[z; 3]; 3]; 8];
    l[0][0][1] = one;
    l[0][1][0] = one;
    l[1][0][1] = cx(0., -1.);
    l[1][1][0] = cx(0., 1.);
    l[2][0][0] = one;
    l[2][1][1] = cx(-1., 0.);
    l[3][0][2] = one;
    l[3][2][0] = one;
    l[4][0][2] = cx(0., -1.);
    l[4][2][0] = cx(0., 1.);
    l[5][1][2] = one;
    l[5][2][1] = one;
    l[6][1][2] = cx(0., -1.);
    l[6][2][1] = cx(0., 1.);
    let r3 = f(3.).sqrt();
    l[7][0][0] = C::new(f(1.) / r3, f(0.));
    l[7][1][1] = C::new(f(1.) / r3, f(0.));
    l[7][2][2] = C::new(f(-2.) / r3, f(0.));
    for m in l.iter_mut() {
        for row in m.iter_mut() {
            for x in row.iter_mut() {
                *x = *x * C::new(f(0.5), f(0.));
            }
        }
    }
    l
}

fn idx(v: [usize; 4]) -> usize {
    v[0] * 27 + v[1] * 9 + v[2] * 3 + v[3]
}

fn act(t: &[[C; 3]; 3], leg: usize, x: &T4, fundamental: bool) -> T4 {
    let mut y = vec![cx(0., 0.); 81];
    for a in 0..81 {
        let v = [a / 27, (a / 9) % 3, (a / 3) % 3, a % 3];
        for n in 0..3 {
            let m = v[leg];
            let coeff = if fundamental { t[m][n] } else { -t[n][m] };
            let mut w = v;
            w[leg] = n;
            y[a] += coeff * x[idx(w)];
        }
    }
    y
}

fn vdot(a: &T4, b: &T4) -> C {
    a.iter().zip(b).fold(cx(0., 0.), |s, (x, y)| s + x.conj() * *y)
}

fn absc(z: &C) -> F {
    (z.re * z.re + z.im * z.im).sqrt()
}

pub fn qqbar() -> ColourOps {
    let t = gell_mann();
    let mut c1 = vec![cx(0., 0.); 81];
    let mut c2 = vec![cx(0., 0.); 81];
    for a in 0..81 {
        let [i, j, k, l] = [a / 27, (a / 9) % 3, (a / 3) % 3, a % 3];
        for g in &t {
            c1[a] += g[j][i] * g[k][l];
        }
        if i == j && k == l {
            c2[a] = cx(1., 0.);
        }
    }
    let basis = [c1, c2];
    let g = [[vdot(&basis[0], &basis[0]), vdot(&basis[0], &basis[1])], [vdot(&basis[1], &basis[0]), vdot(&basis[1], &basis[1])]];
    let expect = [[cx(2., 0.), cx(0., 0.)], [cx(0., 0.), cx(9., 0.)]];
    let mut gram_max_dev = f(0.);
    for m in 0..2 {
        for n in 0..2 {
            let d = absc(&(g[m][n] - expect[m][n]));
            if d > gram_max_dev {
                gram_max_dev = d;
            }
        }
    }
    let mut best: Option<(F, [bool; 4])> = None;
    for code in 0..16u32 {
        let choice = [code & 1 == 0, code & 2 == 0, code & 4 == 0, code & 8 == 0];
        let mut worst = f(0.);
        for x in &basis {
            for ga in &t {
                let mut s = vec![cx(0., 0.); 81];
                for leg in 0..4 {
                    let y = act(ga, leg, x, choice[leg]);
                    for q in 0..81 {
                        s[q] += y[q];
                    }
                }
                for z in &s {
                    let d = absc(z);
                    if d > worst {
                        worst = d;
                    }
                }
            }
        }
        if best.as_ref().map_or(true, |(w, _)| worst < *w) {
            best = Some((worst, choice));
        }
    }
    let (conservation_max, choice) = best.expect("16 candidates");
    let det = g[0][0] * g[1][1] - g[0][1] * g[1][0];
    let ginv = [[g[1][1] / det, -g[0][1] / det], [-g[1][0] / det, g[0][0] / det]];
    let mut k = Vec::new();
    let mut closure_max = f(0.);
    for i in 0..4 {
        for j in 0..4 {
            let mut km = [[cx(0., 0.); 2]; 2];
            for (m, x) in basis.iter().enumerate() {
                let mut y = vec![cx(0., 0.); 81];
                for ga in &t {
                    let inner = act(ga, j, x, choice[j]);
                    let outer = act(ga, i, &inner, choice[i]);
                    for q in 0..81 {
                        y[q] += outer[q];
                    }
                }
                let ov = [vdot(&basis[0], &y), vdot(&basis[1], &y)];
                let proj = [ginv[0][0] * ov[0] + ginv[0][1] * ov[1], ginv[1][0] * ov[0] + ginv[1][1] * ov[1]];
                for q in 0..81 {
                    let r = y[q] - proj[0] * basis[0][q] - proj[1] * basis[1][q];
                    let d = absc(&r);
                    if d > closure_max {
                        closure_max = d;
                    }
                }
                km[0][m] = proj[0];
                km[1][m] = proj[1];
            }
            k.push(km);
        }
    }
    let cf = f(4.) / f(3.);
    let mut casimir_max_dev = f(0.);
    for i in 0..4 {
        let km = &k[i * 4 + i];
        for n in 0..2 {
            for m in 0..2 {
                let e = if n == m { cf } else { f(0.) };
                let d = absc(&(km[n][m] - C::new(e, f(0.))));
                if d > casimir_max_dev {
                    casimir_max_dev = d;
                }
            }
        }
    }
    ColourOps { k, conservation_max, closure_max, casimir_max_dev, gram_max_dev, leg_choice: choice }
}
