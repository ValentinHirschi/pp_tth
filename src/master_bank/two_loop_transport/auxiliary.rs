//! Pull back the published auxiliary penta-box equations. Their two exceptional
//! basis vectors are rotated numerically only at the two endpoints.
use super::*;
use crate::master_bank::published::input::uncomment;
use std::collections::HashMap;
use symbolica_amflow::algebraic::{AlgebraicKernel, AlgebraicKinematicSystem};

type Pair = [[ComplexFloat; 2]; 2];

pub(super) struct Auxiliary {
    pub kernel: AlgebraicKernel,
    pub waypoints: Vec<BTreeMap<Symbol, Atom>>,
    start_inverse: Pair,
    end_forward: Pair,
    precision: Precision,
}

struct Reader {
    vars: BTreeMap<&'static str, String>,
    t: Symbol,
    // The text cache handles repeated radicals as printed. The Atom cache
    // merges distinct printed expressions with the same rational polynomial.
    root_text: HashMap<String, usize>,
    root_polynomials: HashMap<Atom, usize>,
    roots: Vec<SquareRoot>,
    logs: HashMap<String, usize>,
    log_formulas: HashMap<Atom, usize>,
    derivatives: HashMap<Symbol, Atom>,
}

impl Reader {
    fn new(t: Symbol, start: &Coordinates, delta: &Coordinates) -> Self {
        let vars = VARIABLES
            .into_iter()
            .enumerate()
            .map(|(i, k)| (k, format!("(({})+({})*t)", start[i], delta[i])))
            .collect();
        Self {
            vars,
            t,
            root_text: HashMap::new(),
            root_polynomials: HashMap::new(),
            roots: Vec::new(),
            logs: HashMap::new(),
            log_formulas: HashMap::new(),
            derivatives: HashMap::new(),
        }
    }

    /// Identify both split and compressed square roots by their exact
    /// radicands on this line. The published auxiliary equations use the split
    /// pairs; the canonical representation uses their compressed products.
    fn physical_germ(&mut self, start: &Coordinates) -> Result<(RootGerm, Vec<String>)> {
        let mut labels = (0..self.roots.len())
            .map(|i| format!("auxRoot{i}"))
            .collect::<Vec<_>>();
        let mut sheets = self
            .roots
            .iter()
            .map(|r| (r.symbol, RootSheet::Principal))
            .collect::<BTreeMap<_, _>>();
        let (ca, cb) = cayley_factors(start);
        let h = &start[6] - &(&start[5] * &Rational::from(4));
        for (left, right, name, compressed) in [
            ("qsq", "qsq-4*mTsq", "C1", product_root_sheet(&start[6], &h)),
            (
                "(qsq+v12)*(qsq+v23)-qsq*v45",
                "(qsq+v12)*(qsq+v23)-(qsq-4*mTsq)*v45",
                "C2",
                product_root_sheet(&ca, &cb),
            ),
        ] {
            let a = self.expression(left)?;
            let b = self.expression(right)?;
            let normalized = |x: &Atom| {
                x.to_rational_polynomial::<_, _, u16>(&Q, &Z, None)
                    .to_expression()
            };
            for (x, tag, sheet) in [
                (&a, "first factor", RootSheet::Principal),
                (&b, "second factor", RootSheet::Principal),
                (&(&a * &b), "product", compressed),
            ] {
                if let Some(&i) = self.root_polynomials.get(&normalized(x)) {
                    labels[i].push_str(&format!(" sqrt({name} {tag})"));
                    sheets.insert(self.roots[i].symbol, sheet);
                }
            }
        }
        Ok((RootGerm { sheets }, labels))
    }

    fn label_ordinary_roots(
        &mut self,
        definitions: &BTreeMap<String, String>,
        labels: &mut [String],
    ) -> Result<()> {
        for name in [
            "sqrtD5", "sqrtG1", "sqrtG2", "sqrtG3", "sqrtG4", "sqrtG5", "sqrtR1", "sqrtR2",
            "sqrtR3",
        ] {
            let formula = definitions
                .get(name)
                .ok_or_else(|| bad(format!("missing published radical {name}")))?;
            let argument = self
                .expression(formula)?
                .to_rational_polynomial::<_, _, u16>(&Q, &Z, None)
                .to_expression();
            if let Some(&i) = self.root_polynomials.get(&argument) {
                labels[i].push_str(&format!(" {name}"));
            }
        }
        if let Some((i, _)) = labels
            .iter()
            .enumerate()
            .find(|(i, label)| **label == format!("auxRoot{i}"))
        {
            return Err(bad(format!(
                "the published basis gives no physical sheet assignment for auxiliary radical {i}"
            )));
        }
        Ok(())
    }

    fn expression(&mut self, src: &str) -> Result<Atom> {
        let mut s = String::new();
        let mut i = 0;
        let mut ended = false;
        let b = src.as_bytes();
        while i < b.len() {
            let c = b[i];
            if c.is_ascii_whitespace() {
                i += 1;
                continue;
            }
            if c.is_ascii_alphanumeric() {
                if ended {
                    s.push('*')
                }
                let start = i;
                i += 1;
                while i < b.len()
                    && if c.is_ascii_alphabetic() {
                        b[i].is_ascii_alphanumeric()
                    } else {
                        b[i].is_ascii_digit()
                    }
                {
                    i += 1
                }
                let word = &src[start..i];
                if matches!(word, "Sqrt" | "Log") {
                    if b.get(i) != Some(&b'[') {
                        return Err(bad("invalid auxiliary function"));
                    }
                    let begin = i + 1;
                    let mut depth = 1;
                    i = begin;
                    while i < b.len() && depth > 0 {
                        if b[i] == b'[' {
                            depth += 1
                        } else if b[i] == b']' {
                            depth -= 1
                        }
                        i += 1;
                    }
                    if depth != 0 {
                        return Err(bad("unclosed auxiliary function"));
                    }
                    let inner = &src[begin..i - 1];
                    if word == "Sqrt" {
                        let id = self.root(inner)?;
                        s.push_str(&format!("auxRoot{id}"))
                    } else {
                        let id = self.log(inner)?;
                        s.push_str(&format!("auxLog{id}"))
                    }
                } else if let Some(v) = self.vars.get(word) {
                    s.push_str(v)
                } else if c.is_ascii_digit() {
                    s.push_str(word)
                } else {
                    return Err(bad(format!("unknown symbol {word} in auxiliary equation")));
                }
                ended = true;
            } else {
                if c == b'(' && ended {
                    s.push('*')
                } else if !b"+-*/^()".contains(&c) {
                    return Err(bad(format!("invalid auxiliary token {}", char::from(c))));
                }
                s.push(char::from(c));
                ended = c == b')';
                i += 1;
            }
        }
        Atom::parse(s, NAMESPACE, Default::default()).map_err(bad)
    }

    fn root(&mut self, expr: &str) -> Result<usize> {
        let text = expr.split_whitespace().collect::<String>();
        if let Some(&id) = self.root_text.get(&text) {
            return Ok(id);
        }
        let a = self.expression(expr)?;
        if self.roots.iter().any(|r| a.contains_symbol(r.symbol)) {
            return Err(Error::Unsupported(
                "nested radical inside the auxiliary differential equations".into(),
            ));
        }
        let a = a
            .to_rational_polynomial::<_, _, u16>(&Q, &Z, None)
            .to_expression();
        let id = if let Some(&id) = self.root_polynomials.get(&a) {
            id
        } else {
            let id = self.roots.len();
            let symbol = variable(&format!("auxRoot{id}"))?;
            self.root_polynomials.insert(a.clone(), id);
            self.roots.push(SquareRoot {
                symbol,
                radicand: a,
            });
            id
        };
        self.root_text.insert(text, id);
        Ok(id)
    }

    fn log(&mut self, expr: &str) -> Result<usize> {
        let text = expr.split_whitespace().collect::<String>();
        if let Some(&id) = self.logs.get(&text) {
            return Ok(id);
        }
        let a = self.expression(expr)?;
        if let Some(&id) = self.log_formulas.get(&a) {
            self.logs.insert(text, id);
            return Ok(id);
        }
        let mut derivative = a.derivative(self.t);
        for r in &self.roots {
            if a.contains_symbol(r.symbol) {
                derivative += a.derivative(r.symbol) * r.radicand.derivative(self.t)
                    / (Atom::var(r.symbol) * 2);
            }
        }
        let id = self.log_formulas.len();
        self.logs.insert(text, id);
        self.log_formulas.insert(a.clone(), id);
        self.derivatives
            .insert(variable(&format!("auxLog{id}"))?, derivative / a);
        Ok(id)
    }

    fn matrix(&mut self, path: &Path, weight: &Atom, m: &mut [Vec<Atom>]) -> Result<()> {
        if weight.is_zero() {
            return Ok(());
        }
        // The auxiliary files also print two powers of the Higgs square
        // root as q^(3/2) and q^(5/2). Register the same principal radical
        // as their explicit Sqrt[q] occurrences before taking derivatives.
        let source = uncomment(&std::fs::read_to_string(path)?)?
            .replace("qsq^(3/2)", "(qsq*Sqrt[qsq])")
            .replace("qsq^(5/2)", "(qsq^2*Sqrt[qsq])");
        let rows = input::list(&source)?;
        if rows.len() != m.len() {
            return Err(bad("incorrect auxiliary equation row count"));
        }
        for (row, text) in m.iter_mut().zip(rows) {
            let cells = input::list(text)?;
            if cells.len() != row.len() {
                return Err(bad("incorrect auxiliary equation column count"));
            }
            for (cell, entry) in row.iter_mut().zip(cells) {
                if entry == "0" {
                    continue;
                }
                let expression = self.expression(entry)?;
                let derivative = expression.replace_map(|view, _, out| {
                    if let AtomView::Var(v) = view
                        && let Some(d) = self.derivatives.get(&v.get_symbol())
                    {
                        **out = d.clone()
                    }
                });
                *cell += weight * derivative;
            }
        }
        Ok(())
    }
}

pub(super) fn numerator_root(raw: &str, x: &Coordinates) -> Result<Rational> {
    let vars = VARIABLES
        .into_iter()
        .zip(x.iter().map(|v| format!("({v})")))
        .collect();
    let a = on_line(raw, &vars, &mut BTreeSet::new())?;
    let rational = a
        .to_rational_polynomial::<_, _, u16>(&Q, &Z, None)
        .to_expression()
        .to_string();
    input::rational(&rational)
}

fn rotation(x: &Coordinates, roots: &BTreeMap<String, String>, p: Precision) -> Result<Pair> {
    let [a, b, _, s, _, _, q] = x;
    if q == &Rational::from(0) {
        return Err(bad("singular auxiliary penta-box rotation at q²=0"));
    }
    let n1 = roots
        .get("sqrtN1")
        .ok_or_else(|| bad("missing nested basis rotation"))?;
    let without = n1.replace("sqrtR4", "0");
    let real = numerator_root(&without, x)?;
    let r4 = numerator_root(
        roots
            .get("sqrtR4")
            .ok_or_else(|| bad("missing quartic radical"))?,
        x,
    )?;
    let c1 = numerator_root(
        roots
            .get("sqrtC1")
            .ok_or_else(|| bad("missing Higgs radical"))?,
        x,
    )?;
    let half = p.scale(&p.i(1), 1, 2);
    let root = |z: &ComplexFloat| p.pow(z, &half);
    // N1² = real + q sqrt(R4). Test exact cancellation before rounding
    // irrational pieces separately; N2 is defined by division by N1.
    if r4 >= Rational::from(0) && &real * q <= Rational::from(0) && &real * &real == q * q * &r4 {
        return Err(bad("singular auxiliary penta-box rotation at sqrtN1=0"));
    }
    let n = root(&p.add(
        &p.rational(&real),
        &p.mul(&p.rational(q), &root(&p.rational(&r4))),
    ));
    if p.norm(&n).is_zero() {
        return Err(bad("singular auxiliary penta-box rotation at sqrtN1=0"));
    }
    let c = root(&p.rational(&c1));
    let pq = p.rational(q);
    let h = p.rational(&(q.clone() * (a - b) * (q + q + a + b - s - s)));
    let n2 = p.div(&p.mul(&c, &h), &n);
    let denominator = p.scale(&p.powi(&pq, 2), 2, 1);
    let cq = p.div(&c, &pq);
    Ok([
        [
            p.div(&n, &denominator),
            p.div(&p.mul(&cq, &n2), &denominator),
        ],
        [
            p.div(&n2, &denominator),
            p.div(&p.mul(&cq, &n), &denominator),
        ],
    ])
}

fn inverse(a: Pair, p: Precision) -> Result<Pair> {
    let d = p.sub(&p.mul(&a[0][0], &a[1][1]), &p.mul(&a[0][1], &a[1][0]));
    if p.norm(&d).is_zero() {
        return Err(bad("singular auxiliary penta-box rotation"));
    }
    Ok([
        [p.div(&a[1][1], &d), p.neg(&p.div(&a[0][1], &d))],
        [p.neg(&p.div(&a[1][0], &d)), p.div(&a[0][0], &d)],
    ])
}

pub(super) fn prepare(
    dir: &Path,
    start: &Coordinates,
    end: &Coordinates,
    height: &Rational,
) -> Result<CanonicalMasterRay> {
    let timer = Instant::now();
    let t = variable("t")?;
    let epsilon = variable("epsilon")?;
    let delta = std::array::from_fn::<_, 7, _>(|i| &end[i] - &start[i]);
    let waypoints = if height == &Rational::from(0) {
        Vec::new()
    } else {
        let change = &delta[6] - &(&delta[5] * &Rational::from(4));
        if change == Rational::from(0) {
            return Err(bad(
                "the affine T1 contour cannot lift a constant Higgs threshold variable",
            ));
        }
        let im = height / &(change * Rational::from(4));
        let middle = Atom::num(Rational::from((1, 2))) + Atom::i() * Atom::num(im);
        vec![BTreeMap::from([(t, middle)])]
    };
    let mut reader = Reader::new(t, start, &delta);
    let path = dir.join("T1/deq");
    let mut matrix = vec![vec![Atom::zero(); 111]; 111];
    reader.matrix(&path.join("d_1.m"), &Atom::var(epsilon), &mut matrix)?;
    for (name, v) in VARIABLES.iter().zip(delta) {
        if v == Rational::from(0) {
            continue;
        }
        let k = Atom::num(v);
        reader.matrix(&path.join(format!("d{name}_0.m")), &k, &mut matrix)?;
        reader.matrix(
            &path.join(format!("d{name}_1.m")),
            &(k * Atom::var(epsilon)),
            &mut matrix,
        )?;
    }
    let logarithms = reader.log_formulas.len();
    let root_data = input::roots(&std::fs::read_to_string(dir.join("roots.m"))?)?;
    let (germ, mut labels) = reader.physical_germ(start)?;
    let (physical_destination_germ, _) = reader.physical_germ(end)?;
    reader.label_ordinary_roots(&root_data, &mut labels)?;
    let system = AlgebraicKinematicSystem {
        epsilon,
        derivatives: BTreeMap::from([(t, matrix)]),
        roots: reader.roots,
    };
    let p = Precision::decimal(110)?;
    let start_inverse = inverse(rotation(start, &root_data, p)?, p)?;
    let end_forward = rotation(end, &root_data, p)?;
    let kernel = AlgebraicKernel::new(&system, 5, 1, &RunContext::default())?;
    Ok(CanonicalMasterRay {
        kernel: RayKernel::Auxiliary(Box::new(Auxiliary {
            kernel,
            waypoints,
            start_inverse,
            end_forward,
            precision: p,
        })),
        parameter: t,
        germ,
        physical_destination_germ,
        nonzero_letters: logarithms,
        square_roots: labels,
        preparation: timer.elapsed(),
        master_rows: (1..=111).collect(),
        highest_sector_rows: vec![109, 110, 111],
        family: "T1",
    })
}

fn rotate(a: &Pair, values: &mut [Vec<ComplexFloat>], errors: &mut [Vec<Float>], p: Precision) {
    let rounding = p.powi(&p.i(2), 8 - i64::from(p.bits)).re;
    for (vr, er) in values.iter_mut().zip(errors) {
        let v = [vr[63].clone(), vr[64].clone()];
        let e = [er[63].clone(), er[64].clone()];
        for i in 0..2 {
            let lhs = p.mul(&a[i][0], &v[0]);
            let rhs = p.mul(&a[i][1], &v[1]);
            vr[63 + i] = p.add(&lhs, &rhs);
            er[63 + i] = p.norm(&a[i][0]) * &e[0]
                + p.norm(&a[i][1]) * &e[1]
                + (p.norm(&lhs) + p.norm(&rhs) + p.real(1)) * &rounding;
        }
    }
}

impl Auxiliary {
    pub(super) fn prepare_source(&self, v: &mut [Vec<ComplexFloat>], e: &mut [Vec<Float>]) {
        rotate(&self.start_inverse, v, e, self.precision);
    }
    pub(super) fn canonical_end(&self, v: &mut KernelSolution) {
        let mut values = v.coefficients.clone();
        rotate(
            &self.end_forward,
            &mut values,
            &mut v.transport_errors,
            self.precision,
        );
        rotate(
            &self.end_forward,
            &mut v.coefficients,
            &mut v.errors,
            self.precision,
        );
        for (row, err) in v.coefficients.iter().zip(&v.errors) {
            for (&i, z) in [63usize, 64].iter().zip(&row[63..65]) {
                let ratio = err[i].to_f64() / self.precision.norm(z).to_f64().max(1.);
                v.verified_digits = v
                    .verified_digits
                    .min((-ratio.log10()).floor().clamp(0., 100.) as u32);
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn zero_nested_root_is_rejected_before_rotation_division() {
        let mut x = [1, 2, 3, 10, 5, 1, 1].map(Rational::from);
        let roots = BTreeMap::from([
            ("sqrtN1".into(), "(-2+sqrtR4)".into()),
            ("sqrtR4".into(), "4".into()),
            ("sqrtC1".into(), "1".into()),
        ]);
        let p = Precision::decimal(50).unwrap();
        assert!(
            rotation(&x, &roots, p)
                .unwrap_err()
                .to_string()
                .contains("sqrtN1=0")
        );
        x[6] = Rational::from(0);
        assert!(
            rotation(&x, &roots, p)
                .unwrap_err()
                .to_string()
                .contains("q²=0")
        );
    }

    #[test]
    fn split_and_compressed_cayley_roots_agree_in_the_two_negative_chamber() {
        let start = [-4, -5, -2, 10, -3, 1, 5].map(Rational::from);
        let delta = [1, 2, 3, 4, 5, 1, 1].map(Rational::from);
        let mut reader = Reader::new(variable("t").unwrap(), &start, &delta);
        let first = "(qsq+v12)*(qsq+v23)-qsq*v45";
        let second = "(qsq+v12)*(qsq+v23)-(qsq-4*mTsq)*v45";
        let ia = reader.root(first).unwrap();
        let ib = reader.root(second).unwrap();
        let iab = reader.root(&format!("({first})*({second})")).unwrap();
        let (germ, _) = reader.physical_germ(&start).unwrap();
        for i in [ia, ib] {
            assert_eq!(germ.sheets[&reader.roots[i].symbol], RootSheet::Principal);
        }
        assert_eq!(germ.sheets[&reader.roots[iab].symbol], RootSheet::Opposite);
        let (a, b) = cayley_factors(&start);
        assert_eq!(
            (a.clone(), b.clone()),
            (Rational::from(-50), Rational::from(-10))
        );
        let p = Precision::decimal(90).unwrap();
        let power = p.scale(&p.i(1), 1, 2);
        let root = |x: &Rational| p.pow(&p.rational(x), &power);
        let split = p.mul(&root(&a), &root(&b));
        let compressed = p.neg(&root(&(a * b)));
        assert!(split.re.to_f64() < -22.);
        assert!(p.norm(&p.sub(&split, &compressed)).to_f64() < 1e-80);
    }
}
