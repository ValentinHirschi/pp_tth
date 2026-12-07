use super::*;
use pp_tth::{
    amplitude::QqBorn,
    two_loop_ir::{
        LightUvCounterterms, LightUvInsertions, MixedUvCounterterms, qqbar_finite_subtraction,
    },
};
use std::array;

const ONE: &str = include_str!("../../benchmarks/oracle/two_loop/agarwal_one_loop_components.csv");
const TWO: &str = include_str!("../../benchmarks/oracle/two_loop/agarwal_components.csv");
const EULER: f64 = 0.577_215_664_901_532_9;
const INDEPENDENT_SUBTRACTION: &str =
    include_str!("../../benchmarks/oracle/two_loop/qq_cdr_remainder.csv");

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
    let mut worst_mixed = 0_f64;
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
        let subtraction = qqbar_finite_subtraction(&point, mu, 1)?;
        let independent = INDEPENDENT_SUBTRACTION
            .lines()
            .skip(1)
            .map(|l| l.split(',').collect::<Vec<_>>())
            .find(|r| r[0] == name && r[1] == "0")
            .ok_or("missing independent CDR finite subtraction")?;
        let independent_per_light = independent[4].parse::<f64>()? / 5.;
        if (independent_per_light - subtraction.cdr_spin_sum.re).abs() > 1e-8 * born.spin_colour_sum
        {
            return Err(format!(
                "finite qq IR subtraction {} versus {}",
                subtraction.cdr_spin_sum.re, independent_per_light
            )
            .into());
        }
        let (heavy1, heavy1_error) = spectrum::<4>(ONE, &name, "bare", -2, &[("h", 8. * 0.5)])?;
        let mixed_weights = [("lh", 16. * 0.25)];
        let (mixed2, mixed2_error) = spectrum::<5>(TWO, &name, "bare", -4, &mixed_weights)?;
        let (mixed_finite, mixed_finite_error) =
            spectrum::<1>(TWO, &name, "five_flavour_uv_ren", 0, &mixed_weights)?;
        let mixed_uv = MixedUvCounterterms::new(Channel::Qqbar, 1., mu)?;
        let mixed_ct = mixed_uv.addition(
            &input.born,
            &input.light_bare,
            &scale(heavy1, l).map(|v| C64::new(v, 0.)),
        );
        let mixed_bare = scale(mixed2, 2. * l);
        let mixed2_error = scale(mixed2_error, 2. * l.abs());
        let heavy1_error = scale(heavy1_error, l.abs());
        let mixed_ren: [f64; 5] = array::from_fn(|i| mixed_bare[i] + mixed_ct[i].re);
        for i in 0..5 {
            let error = mixed2_error[i]
                + if i > 0 {
                    heavy1_error[i - 1] * mixed_uv.heavy_pole.abs()
                } else {
                    0.
                };
            let (value, error) = if i == 4 {
                (mixed_finite[0], error + mixed_finite_error[0])
            } else {
                (0., error)
            };
            worst_mixed = worst_mixed.max((value - mixed_ren[i]).abs() / error.max(5e-11));
        }
        output.push(json!({"point":name,"born":born.spin_colour_sum,
            "mixed_n_l_n_h":{"uv_addition":mixed_ct.map(|z|z.re),"uv_renormalized":mixed_ren,"published_uv_finite":mixed_finite[0]},
            "physical_five_light_one_top_hard_from_published_uv_finite":5.*(finite[0]+mixed_finite[0]-subtraction.cdr_spin_sum.re),
            "cdr_finite_ir_subtraction_per_light":subtraction.cdr_spin_sum,
            "cdr_hard_pure_light_from_published_uv_finite":finite[0]-subtraction.cdr_spin_sum.re,
            "uv_addition":ct.map(|z|z.re),"raw_published_bare":bare2,
            "uv_renormalized":actual,"native_ir_then_published_finite":expected,
            "difference":delta,"combined_print_uncertainty":uncertainty}));
    }
    if worst.max(worst_mixed) > 3. {
        return Err(format!(
            "Agarwal UV closure outside three quoted uncertainties: light {worst}, mixed {worst_mixed}. {output:?}"
        )
        .into());
    }
    Ok(
        json!({"scheme":"pure n_l and separate n_l n_h, stripped a²; CDR 2Re; input bare two-loop values from Table 2, finite target from Table 1",
        "epsilon_powers":[-4,-3,-2,-1,0],"maximum_difference_over_combined_print_uncertainty":worst,
        "maximum_mixed_difference_over_combined_print_uncertainty":worst_mixed,"points":output}),
    )
}
