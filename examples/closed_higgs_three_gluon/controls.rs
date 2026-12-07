//! The pole-subtracted hard coefficient requires only finite massive parents
//! at any nonsingular physical event. These five use independent scalar inputs.
use super::{
    coefficients::{ZERO, bubbles, interference, octet, series},
    full_comparison,
    graphs::Parents,
    madloop,
    sewing::{Sewing, virtualities},
};
use pp_tth::{amplitude::GgBorn, families::ScalarSector};
use serde_json::{Value, json};
use std::{path::Path, time::Instant};

pub(super) fn physical(parents: &Parents, keys: &[ScalarSector]) -> Result<Value, String> {
    let bank = super::ordered_scalar_bank::OrderedBank::load(Path::new("benchmarks/oracle"))?;
    let mut output = Vec::new();
    for (name, point) in full_comparison::physical_events()? {
        let start = Instant::now();
        let born = GgBorn::from_point(&point)?;
        let sew = Sewing::new(&born, None, Some(&name))?;
        let light = bubbles(virtualities(&born))?;
        let native = bank.series(&name, "gg", keys)?;
        let mut heavy = [[ZERO; 3]; 16];
        let mut hard = heavy;
        let mut holdouts = Vec::new();
        let mut box_vector = Value::Null;
        let mut box_comparison = Value::Null;
        let mut box_spin = [ZERO; 17];
        for class in parents.groups().keys() {
            let matrix = parents.project(*class, &point, keys, 2, None)?;
            let raw = series(&matrix, &native, point.top_mass(), 0)?;
            let leading = raw.coefficients.get(3).ok_or("missing one-loop finite")?;
            if *class == super::graphs::Class::Box {
                box_spin = interference(&born, leading);
                box_vector = super::box_current::transverse(&born, leading)?;
                box_comparison =
                    super::box_current::compare(&name, &born, &raw.coefficients[1..4])?;
            }
            let finite = sew.hard_parent(*class, leading, &light)?;
            for (s, v) in hard.iter_mut().flatten().zip(finite.iter().flatten()) {
                *s += *v;
            }
            for (s, v) in heavy.iter_mut().flatten().zip(leading.iter().flatten()) {
                *s += *v;
            }
            let holdout = matrix.numerator_accuracy(1e-8)?;
            if !holdout.meets_requested_tolerance {
                return Err(format!(
                    "native numerator holdout at {name}/{class:?}: {holdout:?}"
                ));
            }
            holdouts.push(holdout);
        }
        let comparison = madloop(&name, &born, &heavy, None)?;
        let spin = interference(&born, &hard);
        let one_loop = interference(&born, &heavy);
        let rows: Vec<_> = born
            .helicities
            .iter()
            .enumerate()
            .map(|(h, x)| {
                json!({"helicity":x.helicities,
                    "born":x.colour_sum,"one_loop_finite_interference":one_loop[h],"proper_box_finite_interference":box_spin[h],"hard_finite_amplitude":octet(hard[h]),"hard_finite_interference":spin[h]})
            })
            .collect();
        output.push(json!({"point":name,"mu_gev":point.top_mass(),"born":born.spin_colour_sum,
            "hard_finite_signed_interference":spin[16],"one_loop_finite_interference":one_loop[16],"proper_box_finite_interference":box_spin[16],"helicities":rows,"madloop_one_loop":comparison,"proper_Hggg_transverse_vector":box_vector,"six_box_madloop":box_comparison,
            "numerator_holdouts":holdouts,"seconds":start.elapsed().as_secs_f64()}));
    }
    Ok(json!(output))
}
