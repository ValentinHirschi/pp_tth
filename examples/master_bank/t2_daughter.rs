//! The six ordinary T2 propagators in the top-exchanged D0409 e8/e9 pinch.
use super::{check_analytic, daughter_roots, de, simple_roots};
use pp_tth::{
    families::{Mass, ScalarSector, square},
    two_loop::{
        published_families::{MappedEdge, PaperFamily, PublishedMatch},
        routing::Coeff,
    },
};
use rug::{Complex, Float, Rational, float::Constant};
use serde_json::{Value, json};
use sha2::{Digest, Sha256};
use std::{collections::BTreeMap, path::Path};
use symbolica_amflow::Precision;

pub(super) fn verify_routing(graph: &Value, witness: &Value) -> Result<(), String> {
    let transform = serde_json::from_value(witness["native_loops_in_paper"].clone())
        .map_err(|e| e.to_string())?;
    let matched = PublishedMatch {
        family: PaperFamily::PentaBubble,
        native_loops_in_paper: transform,
        powers: [0; 11],
        edges: serde_json::from_value::<Vec<MappedEdge>>(witness["edges"].clone())
            .map_err(|e| e.to_string())?,
    };
    let slots: Vec<(usize, i32, Coeff)> =
        serde_json::from_value(graph["edges_in_native_slot_order"].clone())
            .map_err(|e| e.to_string())?;
    if witness["parent"] != "T2" || slots.len() != 8 || matched.edges.len() != 6 {
        return Err("six signed native propagators and the T2 family are required".into());
    }
    let paper = PaperFamily::PentaBubble.propagators();
    let mut covered = [false; 6];
    let mut removed = Vec::new();
    for (index, (edge, pdg, mut coeff)) in slots.into_iter().enumerate() {
        let binding = matched.edges.iter().find(|b| b.edge == edge);
        if 235 & (1 << index) == 0 {
            if binding.is_some() {
                return Err(format!("pinched native edge {edge} was mapped"));
            }
            removed.push(edge);
            continue;
        }
        let b = binding.ok_or_else(|| format!("missing retained native edge {edge}"))?;
        if !(1..=6).contains(&b.rho) || covered[b.rho - 1] || b.sign.abs() != 1 {
            return Err("invalid signed T2 denominator order".into());
        }
        covered[b.rho - 1] = true;
        coeff.swap(4, 5);
        let p = &paper[b.rho - 1];
        let mass = match pdg.abs() {
            6 => Mass::Top,
            1..=5 | 21 => Mass::Zero,
            _ => return Err(format!("unexpected particle on edge {edge}")),
        };
        if p.mass != mass
            || matched.to_paper_momentum(coeff) != p.coeff.map(|v| i32::from(v * b.sign))
        {
            return Err(format!(
                "edge {edge} disagrees with signed massive T2 rho{}",
                b.rho
            ));
        }
    }
    if removed != [8, 9] || covered != [true; 6] {
        return Err("wrong native e8/e9 pinch".into());
    }
    Ok(())
}

const BITS: u32 = 320;

fn number(value: &Value) -> Result<Float, String> {
    Float::parse(value.as_str().ok_or("a decimal string is required")?)
        .map(|v| Float::with_val(BITS, v))
        .map_err(|e| e.to_string())
}

/// Integrating rho5² rho6 at fixed K gives -1/(epsilon*(K-p4)²)
/// at leading order in the two raw Minkowski measures. The published mu11
/// supplies +epsilon times the outer integral in two extra dimensions.
/// With l=K+p5 its five lines are precisely T0 slots (5,1,2,3,4).
fn independent_transverse(
    end: &de::Coordinates,
    gram: &Complex,
) -> Result<(Complex, Complex, Value), String> {
    let t0 = crate::physical_t0::t0_family(false, false);
    let t2 = PaperFamily::PentaBubble.propagators();
    let mut outer = t2[..5].to_vec();
    outer[4].coeff = std::array::from_fn(|i| t2[4].coeff[i] - t2[5].coeff[i]);
    let slots = [5, 1, 2, 3, 4];
    for (p, slot) in outer.iter().zip(slots) {
        let [k, l, beam1, beam2, top, antitop] = p.coeff;
        let reference = &t0.propagators[slot - 1];
        if k != 1
            || l != 0
            || reference.mass != p.mass
            || reference.shift != [beam1, beam2 - 1, top, antitop]
        {
            return Err(format!(
                "the subintegrated propagator at T0 slot {slot} has changed"
            ));
        }
    }
    let (v, grids) = crate::physical_t0::direct_pentagon(end)?;
    let raw = Complex::with_val(BITS, (-v[0], -v[1]));
    let canonical = raw.clone() * gram;
    let mut intervals = Vec::new();
    for (i, p) in t0.propagators.iter().enumerate() {
        for q in &t0.propagators[i + 1..] {
            intervals.push(square(std::array::from_fn(|j| p.shift[j] - q.shift[j])));
        }
    }
    let key = ScalarSector {
        masses: t0.propagators.iter().map(|p| p.mass).collect(),
        intervals,
    };
    let point = de::to_bank_point(end).map_err(|e| e.to_string())?;
    let mass = end[5].to_f64();
    let mut first_grid = Vec::new();
    let mut first = Vec::new();
    for (order, strength, endpoint) in [(32, 1.6, 2), (64, 2.2, 2), (96, 2.2, 3), (128, 1.8, 3)] {
        let time = std::time::Instant::now();
        let normalized = crate::projective_pentagon::dotted_bubble_first(
            &key, &point, 3, order, strength, endpoint,
        )?;
        // The raw two-loop moment has homogeneity (mt²)^(-2-2epsilon).
        let z = Complex::with_val(BITS, (normalized.re, normalized.im)) / (mass * mass)
            - raw.clone() * (2. * mass.ln());
        first_grid.push(json!({"order":order,"contour_strength":strength,"endpoint_power":endpoint,"raw_re":z.real().to_f64(),"raw_im":z.imag().to_f64(),"seconds":time.elapsed().as_secs_f64()}));
        first.push(z);
    }
    let last = first.last().unwrap();
    let fourth = last.clone() * gram;
    let refinement = (last.clone() - &first[first.len() - 2])
        .abs()
        .real()
        .to_f64();
    let control = json!({"outer_loop_shift":"l=K+p5","T2_rho1_rho2_rho3_rho4_and_extra_K_minus_p4_to_T0_slots":slots,"all_five_masses_and_signed_shifts_checked":true,
        "D6_pentagon":grids,"raw_finite_re":raw.real().to_f64(),"raw_finite_im":raw.imag().to_f64(),
        "weight_3_re":canonical.real().to_f64(),"weight_3_im":canonical.imag().to_f64(),
        "raw_epsilon1_re":last.real().to_f64(),"raw_epsilon1_im":last.imag().to_f64(),"weight_4_re":fourth.real().to_f64(),"weight_4_im":fourth.imag().to_f64(),
        "epsilon1_projective_formula":"Gamma(2+2epsilon) Gamma(1-epsilon)^2/Gamma(1-2epsilon) x4^epsilon U^(-1+3epsilon) F^(-2-2epsilon), x4 the Cheng-Wu parameter of T0 line 4. The extra logarithmic moment is log(x4/U).",
        "epsilon1_grids":first_grid,"raw_epsilon1_last_grid_difference":refinement,
        "relation":"T2[19]^(3) = -sqrtD5 I5(D=6); T2[19]^(0..2) = 0"});
    Ok((canonical, fourth, control))
}

pub(super) fn from_crossed_event(table: &Value) -> Result<Value, String> {
    if table["graph"] != "D0409"
        || table["mass_shell_and_chart_checked"] != true
        || table["native_routing_witness"]["beam_exchange"] != false
        || table["native_routing_witness"]["top_exchange"] != true
    {
        return Err("a verified top-exchanged D0409 event is required".into());
    }
    let end = table["top_crossed_paper_chart"]
        .as_array()
        .ok_or("missing paper chart")?
        .iter()
        .map(|x| super::q(x.as_str().ok_or("invalid coordinate")?))
        .collect::<Result<Vec<_>, _>>()?
        .try_into()
        .map_err(|_| "seven paper coordinates are required")?;
    let native = table["native_event"]["coordinates"]
        .as_array()
        .ok_or("missing native chart")?
        .iter()
        .map(|x| {
            x.as_str()
                .ok_or("invalid native coordinate".to_owned())?
                .parse::<Rational>()
                .map_err(|e| e.to_string())
        })
        .collect::<Result<Vec<_>, _>>()?
        .try_into()
        .map_err(|_| "six native coordinates are required")?;
    let [_, d5, ..] = daughter_roots::radicands(&native);
    if d5 >= 0 {
        return Err("expected negative real pentagon Gram".into());
    }
    let gram = Complex::with_val(BITS, (0, Float::with_val(BITS, -d5).sqrt()));
    Ok(independent_transverse(&end, &gram)?.2)
}

pub(super) fn finish(
    dir: &Path,
    end: &de::Coordinates,
    rows: &[usize],
    mut table: Value,
) -> Result<Value, String> {
    if rows.iter().copied().ne(1..=19) {
        return Err("the full raw T2 canonical ordering changed".into());
    }
    let mut files = BTreeMap::new();
    for file in [
        "points.m",
        "roots.m",
        "oneForms.m",
        "T2/basis.m",
        "T2/M_alpha.m",
        "T2/boundaries.m",
        "T2/benchmarks/s4.m",
    ] {
        let contents = std::fs::read(dir.join(file)).map_err(|e| e.to_string())?;
        files.insert(file, format!("{:x}", Sha256::digest(contents)));
    }
    if files["T2/basis.m"] != "a281dee5a4b825bd43064f5fbaead77e140678298c3a3fd0cc575e3ee000f903" {
        return Err(
            "the T2 raw denominator normalizations require the original published basis.m".into(),
        );
    }
    table["source_sha256"] = json!(files);
    table["independent_exact_subtopologies"] = check_analytic(&table)?;
    let p = Precision::decimal(105).map_err(|e| e.to_string())?;
    let native: Vec<Rational> = table["native_event"]["coordinates"]
        .as_array()
        .unwrap()
        .iter()
        .map(|x| {
            x.as_str()
                .ok_or("invalid native coordinate".to_owned())?
                .parse::<Rational>()
                .map_err(|e| e.to_string())
        })
        .collect::<Result<_, _>>()?;
    let [c2, d5, ..] = daughter_roots::radicands(
        &native
            .try_into()
            .map_err(|_| "six native coordinates required")?,
    );
    let mut roots = simple_roots(&table)?["roots"].as_array().unwrap().clone();
    let mut gram = None;
    for (name, rational, sheet) in [
        (
            "sqrtC2",
            c2,
            "product of the principal roots of the two separate Cayley factors",
        ),
        ("sqrtD5", d5, "principal"),
    ] {
        for source in table["sources"].as_array().unwrap() {
            if !source["root_labels"]
                .as_array()
                .unwrap()
                .iter()
                .any(|s| s == name)
            {
                return Err(format!("unchecked destination germ for {name}"));
            }
        }
        let z = de::ordinary_root(dir, name, end, p).map_err(|e| e.to_string())?;
        let root = Complex::with_val(
            BITS,
            (
                number(&json!(z.re.to_string()))?,
                number(&json!(z.im.to_string()))?,
            ),
        );
        if (root.clone().square() - Complex::with_val(BITS, &rational))
            .abs()
            .real()
            .to_f64()
            > 1e-85
        {
            return Err(format!("native radicand mismatch for {name}"));
        }
        roots.push(json!({"root":name,"radicand":rational.to_string(),"re":z.re.to_string(),"im":z.im.to_string(),"physical_sheet":sheet}));
        if name == "sqrtD5" {
            gram = Some(root);
        }
    }
    table["physical_roots"] = json!(roots);
    let x: Vec<Rational> = end
        .iter()
        .map(|q| q.to_string().parse::<Rational>().map_err(|e| e.to_string()))
        .collect::<Result<_, _>>()?;
    let [v12, _, v34, s, v15, m, h]: [Rational; 7] = x
        .try_into()
        .map_err(|_| "seven paper coordinates required")?;
    let delta = v12 + h;
    let rational = &delta * &v15;
    let rational = Rational::from(rational);
    let corner = Complex::with_val(BITS, &rational);
    let gram = gram.ok_or("missing physical T2 parity root")?;
    let (predicted, fourth, mut transverse) = independent_transverse(end, &gram)?;
    let transverse_row = table["canonical"][18]["coefficients"].as_array().unwrap();
    for cell in &transverse_row[..3] {
        let z = Complex::with_val(BITS, (number(&cell["re"])?, number(&cell["im"])?));
        if z.abs().real() > &number(&cell["absolute_error"])? {
            return Err("the finite dimension-shifted T2[19] has an unexpected pole".into());
        }
    }
    let c = &transverse_row[3];
    let z = Complex::with_val(BITS, (number(&c["re"])?, number(&c["im"])?));
    let diff = (z - &predicted).abs().real().to_f64();
    let grid = transverse["D6_pentagon"]["absolute_difference_of_two_order256_grids"]
        .as_f64()
        .unwrap();
    let allowance = (1e-12 * predicted.clone().abs().real().to_f64())
        .max(10. * grid * gram.clone().abs().real().to_f64());
    if diff > allowance {
        return Err(format!(
            "independent finite T2[19] differs at weight three by {diff} (allowance {allowance})"
        ));
    }
    transverse["absolute_difference"] = json!(diff);
    transverse["relative_difference"] = json!(diff / predicted.abs().real().to_f64());
    transverse["empirical_allowance"] = json!(allowance);
    let c = &transverse_row[4];
    let z = Complex::with_val(BITS, (number(&c["re"])?, number(&c["im"])?));
    let diff = (z - &fourth).abs().real().to_f64();
    let magnitude = fourth.abs().real().to_f64();
    let refinement = transverse["raw_epsilon1_last_grid_difference"]
        .as_f64()
        .unwrap()
        * gram.clone().abs().real().to_f64();
    let allowance = (10. * refinement).max(1e-12 * magnitude);
    if diff > allowance {
        return Err(format!(
            "dotted-bubble weight four differs by {diff} (allowance {allowance})"
        ));
    }
    transverse["weight4_absolute_difference"] = json!(diff);
    transverse["weight4_relative_difference"] = json!(diff / magnitude);
    transverse["weight4_empirical_allowance"] = json!(allowance);
    table["T2_19_independent_dimension_shift"] = transverse;
    let mut raw_rows = Vec::new();
    for (row, factor, geom, what) in [
        (18, &corner, 2, "all six propagators unit"),
        (19, &gram, 0, "mu11 numerator, rho5 squared"),
    ] {
        let cells = table["canonical"][row - 1]["coefficients"]
            .as_array()
            .unwrap();
        let magnitude = factor.clone().abs().real().clone();
        if magnitude == 0 {
            return Err("singular raw T2 prefactor".into());
        }
        let mut z = Complex::with_val(BITS, 0);
        let mut error = Float::with_val(BITS, 0);
        let mut series = Vec::new();
        for (w, cell) in cells.iter().enumerate() {
            z = z * geom + Complex::with_val(BITS, (number(&cell["re"])?, number(&cell["im"])?));
            error = error * geom + number(&cell["absolute_error"])?;
            let y = z.clone() / factor;
            let e = error.clone() / &magnitude
                + (y.clone().abs().real().clone() + 1i32) * Float::with_val(BITS, 1e-85);
            series.push(json!({"epsilon":w as i32-3,"re":y.real().to_string(),"im":y.imag().to_string(),"absolute_error":e.to_string()}));
        }
        raw_rows.push(json!({"master":row,"paper_sector_mask":63,"integral":what,"canonical_epsilon_power":3,"factor_one_minus_two_epsilon":geom==2,"physical_prefactor":if geom==2{"(qsq+v12)*v15"}else{"sqrtD5"},"prefactor_re":factor.real().to_string(),"prefactor_im":factor.imag().to_string(),"raw_integral_laurent":series}));
    }
    table["six_line_targets"] = json!(raw_rows);
    if v34 >= 0 || v15 >= 0 || delta <= 0 || m <= 0 || s <= 0 {
        return Err("T2 soft formula requires the real production chamber".into());
    }
    let log = |q: &Rational| Float::with_val(BITS, q).ln();
    let c1 = log(&-v34) + log(&m) / 2i32
        - log(&-v15)
        - log(&delta)
        - log(&s) / 2i32
        - Float::with_val(BITS, Constant::Euler);
    let analytic = [
        Complex::with_val(BITS, 0.5),
        Complex::with_val(
            BITS,
            (c1, Float::with_val(BITS, Constant::Pi) * 3i32 / 2i32),
        ),
    ];
    let mut soft = Vec::new();
    for (w, want) in analytic.into_iter().enumerate() {
        let cell = &table["canonical"][17]["coefficients"][w];
        let value = Complex::with_val(BITS, (number(&cell["re"])?, number(&cell["im"])?));
        let diff = (value - &want).abs().real().clone();
        if diff > number(&cell["absolute_error"])? {
            return Err(format!("T2[18] soft weight {w} failed by {diff}"));
        }
        soft.push(json!({"weight":w,"analytic_re":want.real().to_string(),"analytic_im":want.imag().to_string(),"absolute_difference":diff.to_string()}));
    }
    table["T2_18_independent_soft_subtraction"] = json!({"weight_0":"1/2","weight_1":"log[(-v34) sqrt(mt²)/((-v15)(mH²+v12) sqrt(s))] - EulerGamma + 3 i pi/2","measure":"two raw loop measures","checked":soft});
    Ok(table)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn physical_dotted_bubble_reproduces_both_nonzero_published_s2_weights() {
        let end = [
            (124, 3),
            (34, 3),
            (-100, 13),
            (518, 5),
            (-36, 5),
            (176, 255),
            (37, 9),
        ]
        .map(symbolica::prelude::Rational::from);
        let gram = Complex::with_val(BITS, (0., 571.0921982125374));
        let (w3, w4, grids) = independent_transverse(&end, &gram).unwrap();
        let reference = |weight| {
            let source = include_str!("../../benchmarks/oracle/two_loop/planar_master_samples.csv");
            let line = source
                .lines()
                .find(|r| r.starts_with(&format!("s2,T2,19,{weight},")))
                .unwrap();
            let numbers = line.split(',').collect::<Vec<_>>();
            Complex::with_val(
                BITS,
                (
                    number(&json!(numbers[5])).unwrap(),
                    number(&json!(numbers[6])).unwrap(),
                ),
            )
        };
        let e3 = (w3 - reference(3)).abs().real().to_f64();
        let e4 = (w4 - reference(4)).abs().real().to_f64();
        let allowance = 10.
            * grids["raw_epsilon1_last_grid_difference"].as_f64().unwrap()
            * gram.abs().real().to_f64();
        println!(
            "{}",
            json!({"point":"s2","master":19,"weight3_absolute_difference":e3,"weight4_absolute_difference":e4,"weight4_grid_allowance":allowance})
        );
        assert!(
            e3 < 1e-9 && e4 < allowance,
            "T2 s2 residuals {e3}, {e4} (last-grid allowance {allowance})"
        );
    }

    #[test]
    fn crossed_d0409_t2_requires_all_six_signed_edges_and_correct_masses() {
        let classification: Value = serde_json::from_str(include_str!(
            "../../benchmarks/two-loop-eight-line-classification.json"
        ))
        .unwrap();
        let graph = classification["eight_line_fixed_label_families"]
            .as_array()
            .unwrap()
            .iter()
            .flat_map(|f| f["graphs"].as_array().unwrap())
            .find(|g| g["name"] == "D0409")
            .unwrap();
        let witness = &graph["signed_witness"];
        verify_routing(graph, witness).unwrap();
        let mut wrong = witness.clone();
        wrong["edges"][0]["sign"] = json!(1);
        assert!(verify_routing(graph, &wrong).is_err());
        let mut wrong = graph.clone();
        wrong["edges_in_native_slot_order"][6][1] = json!(21);
        assert!(verify_routing(&wrong, witness).is_err());
    }
}
