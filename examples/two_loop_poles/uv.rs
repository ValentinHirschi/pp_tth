use super::*;
use pp_tth::{
    amplitude::QqBorn,
    two_loop_ir::{LightUvCounterterms, LightUvInsertions},
};
use std::array;

const ONE: &str = include_str!("../../benchmarks/oracle/two_loop/agarwal_one_loop_components.csv");
const TWO: &str = include_str!("../../benchmarks/oracle/two_loop/agarwal_components.csv");
const EULER: f64 = 0.577_215_664_901_532_9;

fn spectrum<const N: usize>(
    csv: &str,
    point: &str,
    scheme: &str,
    low: i32,
    colours: &[(&str, f64)],
) -> Check<([f64; N], [f64; N])> {
    let mut values = [0.; N];
    let mut errors = [0.; N];
    let mut ns = [0; N];
    for line in csv.lines().skip(1) {
        let r: Vec<_> = line.split(',').collect();
        if r[0] != point || r[2] != scheme {
            continue;
        }
        let Some((_, w)) = colours.iter().find(|(name, _)| *name == r[3]) else {
            continue;
        };
        let Ok(i) = usize::try_from(r[4].parse::<i32>()? - low) else {
            continue;
        };
        if i >= N {
            continue;
        }
        values[i] += w * r[5].parse::<f64>()?;
        errors[i] += w.abs() * r[6].parse::<f64>()?;
        ns[i] += 1;
    }
    if ns.iter().any(|n| *n != colours.len()) {
        return Err(format!("incomplete {scheme} table at {point}: {ns:?}").into());
    }
    Ok((values, errors))
}

fn scale<const N: usize>(raw: [f64; N], l: f64) -> [f64; N] {
    let mut exponential = [1.; N];
    for i in 1..N {
        exponential[i] = exponential[i - 1] * l / i as f64;
    }
    array::from_fn(|i| (0..=i).map(|j| raw[i - j] * exponential[j]).sum())
}

pub fn check(points: &Value) -> Check<Value> {
    let mut output = Vec::new();
    let mut worst = 0_f64;
    for n in 1..=3 {
        let name = format!("paper{n}");
        let k = &points["points"][&name];
        let chart = k["native_chart"]
            .as_array()
            .ok_or("missing chart")?
            .iter()
            .map(ratio)
            .collect::<Check<Vec<_>>>()?
            .try_into()
            .map_err(|_| "need 5 invariants")?;
        let point = PhaseSpacePoint::from_invariants(
            chart,
            1.,
            ratio(&k["higgs_mass_squared_over_mt_squared"])?.sqrt(),
            Orientation::Negative,
        )?;
        let mu = ratio(&k["mu_squared_over_mt_squared"])?;
        let born = QqBorn::from_point(&point)?;
        // Table 2 bare values have μ and Sε removed. Each loop contributes
        // exp[ε(log(μ²/mt²)−log(4π)+γ_E)]. Multiply the one-loop paper
        // weights by eight, the two-loop ones by sixteen, to convert to the
        // native a expansion and the unaveraged signed interference's real part.
        let l = mu.ln() - (4. * PI).ln() + EULER;
        let (bare1, one_err) = spectrum::<4>(
            ONE,
            &name,
            "bare",
            -2,
            &[
                ("C_F", 8. * 4. / 3.),
                ("C_A", 8. * 3.),
                ("d_{33}", 8. * 5. / 12.),
            ],
        )?;
        let bare1 = scale(bare1, l).map(|v| C64::new(v, 0.));
        let one_err = scale(one_err, l.abs());
        let colour = [
            ("lC_F", 16. * 2. / 3.),
            ("lC_A", 16. * 1.5),
            ("ld_{33}", 16. * 5. / 24.),
        ];
        let (bare2, bare_err) = spectrum::<5>(TWO, &name, "bare", -4, &colour)?;
        let (finite, finite_err) = spectrum::<1>(TWO, &name, "five_flavour_uv_ren", 0, &colour)?;
        let uv = LightUvCounterterms::new(1., mu)?;
        let input = LightUvInsertions::qqbar_cdr(&born, mu, bare1)?;
        let ct = uv.addition(&input);
        let bare = scale(bare2, 2. * l);
        let actual: [f64; 5] = array::from_fn(|i| bare[i] + ct[i].re);
        let g = light_poles(Channel::Qqbar, &point, mu, None)?.cdr_spin_sum;
        let expected = [
            g.higher_poles[0].re,
            g.higher_poles[1].re,
            g.higher_poles[2].re,
            g.single.ok_or("qq single")?.re,
            finite[0],
        ];
        let delta: [f64; 5] = array::from_fn(|i| actual[i] - expected[i]);
        let bare_err = scale(bare_err, 2. * l.abs());
        let uncertainty: [f64; 5] = array::from_fn(|i| {
            bare_err[i]
                + if i == 0 {
                    0.
                } else {
                    one_err[i - 1] * uv.nonfermion_pole.abs()
                }
                + if i == 4 { finite_err[0] } else { 0. }
        });
        for i in 0..5 {
            worst = worst.max(delta[i].abs() / uncertainty[i].max(5e-11));
        }
        output.push(json!({"point":name,"born":born.spin_colour_sum,
            "uv_addition":ct.map(|z|z.re),"raw_published_bare":bare2,
            "uv_renormalized":actual,"native_ir_then_published_finite":expected,
            "difference":delta,"combined_print_uncertainty":uncertainty}));
    }
    if worst > 3. {
        return Err(format!(
            "Agarwal UV closure outside three quoted uncertainties: {worst}. {output:?}"
        )
        .into());
    }
    Ok(
        json!({"scheme":"pure n_l, stripped a²; CDR 2Re, no n_l n_h or n_l²; input bare two-loop values from Table 2, finite target from Table 1",
        "epsilon_powers":[-4,-3,-2,-1,0],"maximum_difference_over_combined_print_uncertainty":worst,"points":output}),
    )
}
