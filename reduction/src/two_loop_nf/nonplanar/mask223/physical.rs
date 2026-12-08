//! Rebuild the physically weighted seven-line source exactly from the upper-sector ordinary
//! rows and the full native graph. This avoids starting from rounded Laurent output.
use super::*;
use serde::Deserialize;
#[derive(Deserialize)]
struct NativeRow {
    powers: Integral,
    epsilon_coefficients: Vec<[f64; 2]>,
    epsilon_coefficients_low: Vec<[f64; 2]>,
}
type UpperRow = (Integral, Vec<(Integral, Affine)>);
pub(super) struct Source {
    pub chart: [Q; 6],
    pub(super) upper_common_denominator: Vec<Q>,
    input: BTreeMap<Integral, Vec<Complex>>,
    upper: Vec<UpperRow>,
    expected: BTreeMap<Integral, [f64; 2]>,
    regulator_support: BTreeSet<Integral>,
}
fn exact(x: f64) -> Result<Q, String> {
    Q::from_f64(x).ok_or("nonfinite native coefficient".into())
}
fn parse(s: &str) -> Result<Q, String> {
    s.parse().map_err(|_| "invalid exact rational".into())
}
fn complex_zero() -> Complex {
    [Q::new(), Q::new()]
}
fn accrue(total: &mut BTreeMap<Integral, Complex>, k: Integral, w: &Complex, c: &Q) {
    let v = total.entry(k).or_insert_with(complex_zero);
    for j in 0..2 {
        v[j] += w[j].clone() * c;
    }
}
impl Source {
    pub fn new(upper: &Value, full: &Value) -> Result<Self, String> {
        if upper["source_graph"] != full["native_id"]
            || upper["helicity"] != full["helicity_index"]
            || upper["colour"] != full["ordered_colour_index"]
            || upper["chart"] != full["input_chart"]["chart_coordinates"]
            || upper["native_edge_order"] != full["physical_edge_order"]
        {
            return Err(
                "upper table and native source differ in graph, chart, powers or external state"
                    .into(),
            );
        }
        let texts: [String; 6] =
            serde_json::from_value(upper["chart"].clone()).map_err(|e| e.to_string())?;
        let coords: Vec<_> = texts.iter().map(|x| parse(x)).collect::<Result<_, _>>()?;
        let chart = coords
            .try_into()
            .map_err(|_| "expected six kinematic coordinates")?;
        let src: Vec<NativeRow> =
            serde_json::from_value(full["rows"].clone()).map_err(|e| e.to_string())?;
        let mut input = BTreeMap::new();
        for r in src {
            if r.epsilon_coefficients.len() != r.epsilon_coefficients_low.len() {
                return Err("native high and low orders differ".into());
            }
            let w: Vec<Complex> = r
                .epsilon_coefficients
                .iter()
                .zip(&r.epsilon_coefficients_low)
                .map(|(h, l)| Ok([exact(h[0])? + exact(l[0])?, exact(h[1])? + exact(l[1])?]))
                .collect::<Result<_, String>>()?;
            if input.insert(r.powers, w).is_some() {
                return Err("duplicate full native numerator power".into());
            }
        }
        let mut rules = vec![];
        for a in upper["exact_uncut"]["raw_uncut_ordinary_equations"]
            .as_array()
            .ok_or("missing full upper IBP equations")?
        {
            let seed = serde_json::from_value(a["target"].clone()).map_err(|e| e.to_string())?;
            let terms: Vec<(Integral, [String; 2])> =
                serde_json::from_value(a["terms"].clone()).map_err(|e| e.to_string())?;
            rules.push((
                seed,
                terms
                    .into_iter()
                    .map(|(k, c)| Ok((k, [parse(&c[0])?, parse(&c[1])?])))
                    .collect::<Result<_, String>>()?,
            ));
        }
        let first = upper["exact_uncut"]["weighted_uncut_samples"]
            .as_array()
            .ok_or("missing independent upper sample")?
            .iter()
            .find(|v| v["cohort"] == "full_source" && v["epsilon"] == "3/20")
            .ok_or("no independent physical D=37/10 sample")?;
        let v: Vec<(Integral, [f64; 2])> =
            serde_json::from_value(first["proper_weights_binary64"].clone())
                .map_err(|e| e.to_string())?;
        let den:Vec<String>=serde_json::from_value(upper["exact_uncut"]["uncut_physical_laurent"]["common_denominator_epsilon_low_to_high"].clone()).map_err(|e|e.to_string())?;
        let upper_common_denominator = den.iter().map(|x| parse(x)).collect::<Result<_, _>>()?;
        let mut regulator_support = BTreeSet::new();
        for r in upper["exact_uncut"]["uncut_physical_laurent"]["top_and_proper_laurent_weights_binary64"].as_array().ok_or("missing full regulator support")?{
            let key:Integral=serde_json::from_value(r[0].clone()).map_err(|e|e.to_string())?;
            if mask(&key)==SECTOR&&!regulator_support.insert(key){return Err("duplicate complete regulator support".into());}
        }
        Ok(Self {
            chart,
            regulator_support,
            upper_common_denominator,
            input,
            upper: rules,
            expected: v.into_iter().filter(|(k, _)| mask(k) == SECTOR).collect(),
        })
    }
    pub(super) fn upper_at(&self, e: &Q) -> Result<BTreeMap<Integral, Complex>, String> {
        let d: Q = Q::from(4) - e.clone() * 2;
        let mut weights: BTreeMap<_, _> = self
            .input
            .iter()
            .map(|(&p, w)| {
                (
                    p,
                    std::array::from_fn(|j| w.iter().rev().fold(Q::new(), |a, c| a * e + &c[j])),
                )
            })
            .collect();
        for (seed, row) in &self.upper {
            let Some(w) = weights.remove(seed) else {
                continue;
            };
            let eval = |c: &Affine| c[0].clone() + d.clone() * &c[1];
            let p = eval(
                &row.iter()
                    .find(|(k, _)| k == seed)
                    .ok_or("missing upper pivot")?
                    .1,
            );
            if p == 0 {
                return Err("vanishing original eight-line pivot".into());
            }
            for (k, c) in row {
                if k != seed {
                    accrue(&mut weights, *k, &w, &(-eval(c) / &p));
                }
            }
        }
        weights.retain(|_, w| w[0] != 0 || w[1] != 0);
        Ok(weights)
    }
    pub(super) fn numerator_degree(&self) -> usize {
        self.input
            .values()
            .map(|w| w.iter().rposition(|v| v[0] != 0 || v[1] != 0).unwrap_or(0))
            .max()
            .unwrap_or(0)
    }
    /// Direct weighted substitution independently of the per-target reduced row matrix.
    pub(super) fn transferred_at(
        &self,
        e: &Q,
        system: &System,
    ) -> Result<(BTreeMap<Integral, Complex>, BTreeMap<Integral, Complex>), String> {
        let before = self.upper_at(e)?;
        let mut sector: BTreeMap<_, _> = before
            .iter()
            .filter(|(n, _)| mask(n) == SECTOR)
            .map(|(&k, w)| (k, w.clone()))
            .collect();
        let d: Q = Q::from(4) - e.clone() * 2;
        for (seed, row) in &system.equations {
            let Some(w) = sector.remove(seed) else {
                continue;
            };
            let c = |a: &Affine| a[0].clone() + d.clone() * &a[1];
            let pivot = c(&row[seed]);
            if pivot == 0 {
                return Err("exceptional dimension in weighted seven-line substitution".into());
            }
            for (n, a) in row {
                if n != seed {
                    accrue(&mut sector, *n, &w, &(-c(a) / &pivot));
                }
            }
        }
        sector.retain(|_, w| w[0] != 0 || w[1] != 0);
        if sector.keys().any(|n| mask(n).count_ones() != 6) {
            return Err("weighted mask223 substitution did not close on six lines".into());
        }
        let recombined = sector
            .iter()
            .map(|(&k, w)| {
                let v = before.get(&k).cloned().unwrap_or_else(complex_zero);
                (k, std::array::from_fn(|j| v[j].clone() + &w[j]))
            })
            .collect();
        Ok((sector, recombined))
    }
    pub fn targets(&self) -> Result<Vec<Integral>, String> {
        let weights = self.upper_at(&Q::from((3, 20)))?;
        let got: BTreeMap<_, _> = weights
            .iter()
            .filter(|(n, _)| mask(n) == SECTOR)
            .map(|(&n, w)| (n, w.each_ref().map(Q::to_f64)))
            .collect();
        if got != self.expected {
            return Err(
                "replaying true complete upper numerator changed the mask223 physical source"
                    .into(),
            );
        }
        if !got.contains_key(&UNIT) {
            return Err("actual demand lacks the scalar corner".into());
        }
        if got.keys().any(|n| !self.regulator_support.contains(n)) {
            return Err(
                "independent physical sample outside the complete regulator support".into(),
            );
        }
        Ok(self.regulator_support.iter().copied().collect())
    }
    pub fn apply(
        &self,
        e: &Q,
        system: &System,
        reduced: &BTreeMap<Integral, RationalRow>,
    ) -> Result<Value, String> {
        let before = self.upper_at(e)?;
        let upper: BTreeMap<_, _> = before
            .iter()
            .filter(|(n, _)| mask(n) == SECTOR)
            .map(|(&n, w)| (n, w.clone()))
            .collect();
        let mut tails = BTreeMap::<Integral, Complex>::new();
        for (n, w) in &upper {
            let row = reduced
                .get(n)
                .ok_or("physical demand not covered by the seven-line system")?;
            for (k, c) in row {
                accrue(&mut tails, *k, w, c);
            }
        }
        tails.retain(|_, w| w[0] != 0 || w[1] != 0);
        if self.transferred_at(e, system)?.0 != tails {
            return Err("forward physical substitution differs from 312 independently reduced signed target rows".into());
        }
        let mut all = before.clone();
        all.retain(|n, _| mask(n) != SECTOR);
        let mut matched = 0;
        let mut cancellations = 0;
        for (k, w) in &tails {
            if all.contains_key(k) {
                matched += 1;
            }
            accrue(&mut all, *k, w, &Q::from(1));
            if all[k].iter().all(|v| v == &0) {
                cancellations += 1;
            }
        }
        all.retain(|_, w| w[0] != 0 || w[1] != 0);
        let masks = tails
            .keys()
            .fold(BTreeMap::<u16, usize>::new(), |mut a, k| {
                *a.entry(mask(k)).or_default() += 1;
                a
            });
        let scalar = upper.get(&UNIT).ok_or("missing physical scalar corner")?;
        if !tails.keys().all(|n| system.terminal.contains(n)) {
            return Err("unexpected proper terminal".into());
        }
        Ok(
            json!({
                "nonzero_physical_mask223_inputs": upper.len(),
                "scalar_corner_physical_coefficient": scalar.each_ref().map(Q::to_f64),
                "upper_full_signed_integrals_before": before.len(),
                "remaining_full_signed_integrals_after": all.len(),
                "six_line_signed_contributions": tails.iter().map(|(n,w)|json!([n,w.each_ref().map(Q::to_f64)])).collect::<Vec<_>>(),
                "six_line_contribution_count": tails.len(),
                "by_native_mask": masks,
                "already_present_lower_labels": matched,
                "exact_cancellations_into_existing": cancellations
            }),
        )
    }
}
