//! Independent momentum-space derivatives for the four-massive-line box.
//! All signed differentiated integrals are reduced by the actual Laporta solver.
use super::sampling::random_points;
use crate::ibp::{BoxProbe, Laporta, MASS_RATIO};
use rustred::algebra::reconstruct::{rational_image, reconstruction_primes};
use serde::{Deserialize, Serialize};
use std::{
    collections::{BTreeMap, BTreeSet},
    io::{BufRead, BufReader, Write},
    path::Path,
    process::{Command, Stdio},
    time::Instant,
};
use symbolica::domains::RingOps;
use symbolica::domains::finite_field::{FiniteFieldCore, Zp64};
use symbolica::prelude::{Rational, Ring};
use symbolica::tensors::matrix::Matrix;

pub const BASIS: [[i16; 4]; 9] = [
    [1, 0, 0, 0],
    [0, 1, 1, 0],
    [1, 0, 1, 0],
    [0, 1, 0, 1],
    [1, 0, 0, 1],
    [0, 1, 1, 1],
    [1, 0, 1, 1],
    [1, 1, 0, 1],
    [1, 1, 1, 1],
];
pub const AXES: [&str; 3] = ["s", "a", "b"];

pub fn names() -> Vec<String> {
    BASIS
        .iter()
        .map(|m| m.iter().map(i16::to_string).collect::<Vec<_>>().join(""))
        .collect()
}
pub fn labels() -> Vec<String> {
    let basis = names();
    let mut out = Vec::new();
    for axis in AXES {
        for row in &basis {
            for col in &basis {
                out.push(format!("d{row}_d{axis}_from_{col}"));
            }
        }
    }
    out
}

pub struct BoxConnection {
    pub laporta: Laporta<4>,
    ratio: (i64, i64),
}
impl BoxConnection {
    pub fn new(ratio: (i64, i64)) -> Result<Self, String> {
        let mut targets = BTreeSet::new();
        targets.extend(BASIS);
        for m in BASIS {
            for j in 1..4 {
                if m[j] > 0 {
                    let mut dot = m;
                    dot[j] += 1;
                    targets.insert(dot);
                    for k in 0..4 {
                        let mut t = dot;
                        t[k] -= 1;
                        targets.insert(t);
                    }
                }
            }
        }
        let laporta = BoxProbe::with_ratio(ratio)?
            .0
            .for_targets(&targets.into_iter().collect::<Vec<_>>())?;
        Ok(Self { laporta, ratio })
    }
    pub fn sample(&self, p: u64, x: &[u64]) -> Result<Vec<u64>, String> {
        let f = Zp64::new(p);
        let tab = self.laporta.table(p, x)?;
        let h = rational_image(&Rational::from(self.ratio), &f).ok_or("bad mass ratio prime")?;
        let [s, a, b] = [x[1], x[2], x[3]].map(|v| f.to_element(v));
        let inv_a = f.try_inv(&a).ok_or("zero basis normalization")?;
        let half = f.try_inv(&f.to_element(2)).ok_or("bad prime")?;
        let signed = |k: i16| {
            if k >= 0 {
                f.to_element(k as u64)
            } else {
                f.neg(&f.to_element((-k) as u64))
            }
        };
        // Coefficients of squared distances (r_i-r_j)^2 in [h,s,a,b].
        let mut distance = [[[0i16; 4]; 4]; 4];
        for (i, j, v) in [
            (0, 2, [1, 0, -1, 0]),
            (0, 3, [1, 1, -1, -1]),
            (1, 2, [1, 0, 0, 0]),
            (1, 3, [1, 0, 0, -1]),
        ] {
            distance[i][j] = v;
            distance[j][i] = v;
        }
        let mut slopes = [[[f.zero(); 3]; 3]; 4];
        let mut g = [[f.zero(); 3]; 3];
        for i in 0..3 {
            for j in 0..3 {
                for (u, var) in [h, s, a, b].iter().enumerate() {
                    slopes[u][i][j] = f.mul(
                        &half,
                        &signed(
                            distance[0][i + 1][u] + distance[0][j + 1][u]
                                - distance[i + 1][j + 1][u],
                        ),
                    );
                    f.add_mul_assign(&mut g[i][j], var, &slopes[u][i][j]);
                }
            }
        }
        let mut aug = Matrix::new(3, 6, f.clone());
        for i in 0..3 {
            for j in 0..3 {
                aug[(i, j)] = g[i as usize][j as usize];
            }
            aug[(i, i + 3)] = f.one();
        }
        if aug.row_reduce(3) != 3 {
            return Err("singular external Gram matrix".into());
        }
        let mut reduced = BTreeMap::new();
        for (target, values) in tab.targets.iter().zip(&tab.values) {
            let mut dest = [f.zero(); 9];
            for (m, &c) in tab.masters.iter().zip(values) {
                if c == 0 {
                    continue;
                }
                let c = f.to_element(c);
                if m.iter().sum::<i16>() == 1 && m.iter().all(|v| *v >= 0) {
                    f.add_assign(&mut dest[0], &c);
                } else if m == &[1, 1, 1, 0] {
                    // Equal-mass triangle with a null chord is a divided difference.
                    // The four edges on the cycle of squared-momentum arguments
                    // h, h-a, h+s-a-b, h-b telescope to express the omitted corner.
                    for (i, w) in [(5, b), (6, f.sub(&s, &b)), (7, f.sub(&a, &s))] {
                        f.add_mul_assign(&mut dest[i], &c, &f.mul(&w, &inv_a));
                    }
                } else {
                    let i = BASIS
                        .iter()
                        .position(|v| v == m)
                        .ok_or_else(|| format!("unknown physical box master {m:?}"))?;
                    f.add_assign(&mut dest[i], &c);
                }
            }
            reduced.insert(*target, dest);
        }
        let mut out = Vec::with_capacity(243);
        for dg in &slopes[1..] {
            for m in BASIS {
                let mut dest = [f.zero(); 9];
                for j in 1..4 {
                    if m[j] == 0 {
                        continue;
                    }
                    let mut dot = m;
                    dot[j] += 1;
                    for l in 1..4 {
                        // dR_j = (G^-1 dG)_{lj} R_l/2 and
                        // 2 k.R_l = D_l - D_0 - G_ll for equal line masses.
                        let mut c = f.zero();
                        for k in 0..3 {
                            f.add_mul_assign(
                                &mut c,
                                &aug[((l - 1) as u32, (k + 3) as u32)],
                                &dg[k][j - 1],
                            );
                        }
                        let c = f.mul(&c, &half);
                        let mut tl = dot;
                        tl[l] -= 1;
                        let mut t0 = dot;
                        t0[0] -= 1;
                        let constant =
                            f.sub(&g[l - 1][l - 1], &f.add(&g[j - 1][l - 1], &g[j - 1][l - 1]));
                        for i in 0..9 {
                            let diff = f.sub(&reduced[&t0][i], &reduced[&tl][i]);
                            f.add_mul_assign(
                                &mut dest[i],
                                &c,
                                &f.add(&diff, &f.mul(&constant, &reduced[&dot][i])),
                            );
                        }
                    }
                }
                out.extend(dest.iter().map(|v| f.from_element(v)));
            }
        }
        Ok(out)
    }
}

#[derive(Serialize)]
pub struct VerificationStats {
    pub executable: String,
    pub invocation: String,
    pub executable_sha256: Option<String>,
    pub requested: usize,
    pub wall_seconds: f64,
}
#[derive(Deserialize)]
struct Answer {
    basis: Vec<Vec<i16>>,
    variables: Vec<String>,
    values: Vec<u64>,
}

pub struct BoxVerifier {
    samples: BTreeMap<(u64, Vec<u64>), Result<Vec<u64>, String>>,
    pub stats: VerificationStats,
}

impl BoxVerifier {
    /// Capture the independent kinematic-bank results before initializing the
    /// Laporta solver. The two compatible Rust programs embed different
    /// Symbolica versions. All raw attempts are subsequently replayed verbatim.
    pub fn capture(path: &Path, ratio: (i64, i64)) -> Result<Self, String> {
        if ratio != MASS_RATIO {
            return Err("external box verifier uses h=12/23".into());
        }
        let start = Instant::now();
        let mut child = Command::new(path)
            .arg("box-oracle")
            .stdin(Stdio::piped())
            .stdout(Stdio::piped())
            .spawn()
            .map_err(|e| format!("{}: {e}", path.display()))?;
        // Keep the actual process image open. Concurrent Cargo relinking can
        // replace the pathname while the independent solver is running.
        let image = std::fs::File::open(format!("/proc/{}/exe", child.id()))
            .or_else(|_| std::fs::File::open(path))
            .ok();
        let mut inp = child.stdin.take().ok_or("no oracle stdin")?;
        let mut lines = BufReader::new(child.stdout.take().ok_or("no oracle stdout")?).lines();
        let mut samples = BTreeMap::new();
        let result = (|| {
            for (i, &p) in reconstruction_primes(14)[12..].iter().enumerate() {
                let mut ok = 0;
                for point in
                    random_points(4, 24, p, super::VERIFICATION_SEED.wrapping_add(i as u64))
                {
                    writeln!(inp, "{}", serde_json::json!({"prime":p,"point":point}))
                        .and_then(|_| inp.flush())
                        .map_err(|e| e.to_string())?;
                    let raw = loop {
                        let v = lines
                            .next()
                            .ok_or("unexpected EOF in box oracle")?
                            .map_err(|e| e.to_string())?;
                        if v.starts_with('{') {
                            break serde_json::from_str::<serde_json::Value>(&v)
                                .map_err(|e| e.to_string())?;
                        }
                    };
                    let value = if let Some(e) = raw.get("error") {
                        Err(e.to_string())
                    } else {
                        let msg: Answer = serde_json::from_value(raw).map_err(|e| e.to_string())?;
                        if msg
                            .basis
                            .iter()
                            .map(Vec::as_slice)
                            .ne(BASIS.iter().map(|v| v.as_slice()))
                            || msg.variables != AXES
                            || msg.values.len() != 243
                            || msg.values.iter().any(|v| *v >= p)
                        {
                            return Err("unknown native box order or malformed residues".into());
                        }
                        ok += 1;
                        Ok(msg.values)
                    };
                    samples.insert((p, point), value);
                    if ok == 8 {
                        break;
                    }
                }
                if ok != 8 {
                    return Err("insufficient independent box oracle points".into());
                }
            }
            Ok::<(), String>(())
        })();
        drop(inp);
        if result.is_err() {
            let _ = child.kill();
        }
        let status = child.wait().map_err(|e| e.to_string())?;
        result?;
        if !status.success() {
            return Err(format!("box oracle exited {status}"));
        }
        let wall_seconds = start.elapsed().as_secs_f64();
        let digest = image
            .and_then(|file| {
                Command::new("sha256sum")
                    .stdin(Stdio::from(file))
                    .output()
                    .ok()
            })
            .and_then(|o| {
                let text = std::str::from_utf8(&o.stdout).ok()?;
                let hex = text.split_whitespace().next()?;
                (o.status.success()
                    && hex.len() == 64
                    && hex.bytes().all(|b| b.is_ascii_hexdigit()))
                .then(|| hex.to_owned())
            });
        let stats = VerificationStats {
            executable: path
                .file_name()
                .unwrap_or_default()
                .to_string_lossy()
                .into_owned(),
            invocation:
                "cargo run --release --locked --example master_bank -- box-oracle (from pp_tth)"
                    .into(),
            executable_sha256: digest,
            requested: samples.len(),
            wall_seconds,
        };
        Ok(Self { samples, stats })
    }
    pub fn sample(&self, p: u64, x: &[u64]) -> Result<Vec<u64>, String> {
        self.samples
            .get(&(p, x.to_vec()))
            .ok_or("point absent from independent external validation")?
            .clone()
    }
}
