use feynkit_graph::FeynmanDiagram;
use pp_tth::{
    contraction::{HelicityTargets, WeightContraction},
    families::Channel,
    kinematics::PhaseSpacePoint,
    numerator::WeightedTargets,
};
use serde_json::{Value, json};
use std::collections::BTreeMap;

/// Compare complete helicity/colour arrays at individual signed powers.
/// One route angular-reduces the covariant UFO network before fixing external
/// states. The other contracts the native graph at integer-dimensional loop
/// momenta first, then recovers its polynomial by interpolation.
pub fn pentagon(
    graph: &FeynmanDiagram,
    weights: &WeightedTargets,
    all: bool,
) -> Result<Value, String> {
    let p = PhaseSpacePoint::new(
        [
            [2.5, 0., 0., 2.5],
            [2., 0., 0., -2.],
            [5. / 3., 4. / 3., 0., 0.],
            [1.25, 0., 0.6, 0.45],
            [19. / 12., -4. / 3., -0.6, 0.05],
        ],
        1.,
        (11.0_f64 / 30.).sqrt(),
    )
    .map_err(|e| e.to_string())?;
    let interpolated = HelicityTargets::from_diagram(graph, Channel::Gg, &p)?;
    let examples = [vec![-3, 1, 1, 1, 1], vec![-2, 1, 1, 1, 1], vec![1; 5]];
    let sample = if all {
        weights.terms.keys().cloned().collect::<Vec<_>>()
    } else {
        examples.to_vec()
    };
    let selected = WeightedTargets {
        family: weights.family.clone(),
        coordinates: weights.coordinates,
        common_factor: weights.common_factor.clone(),
        terms: sample
            .iter()
            .map(|key| {
                weights
                    .terms
                    .get(key)
                    .cloned()
                    .map(|w| (key.clone(), w))
                    .ok_or_else(|| format!("missing covariant target {key:?}"))
            })
            .collect::<Result<BTreeMap<_, _>, _>>()?,
    };
    let mut rows = Vec::new();
    let mut max_scaled: f64 = 0.;
    let mut max_absolute: f64 = 0.;
    for d in [5, 6] {
        let covariant = WeightContraction::new(&selected, Channel::Gg, d, false)?.evaluate(&p)?;
        for key in &sample {
            let reconstructed = interpolated.terms.get(key);
            let mut largest: f64 = 0.;
            let mut absolute: f64 = 0.;
            let mut size: f64 = 0.;
            let mut worst = String::new();
            for (heli, spins) in covariant[key].iter().enumerate() {
                for (colour, actual) in spins.iter().enumerate() {
                    let predicted = reconstructed
                        .map(|c| {
                            c.at_four[heli][colour]
                                + c.epsilon[heli][colour] * ((4. - d as f64) / 2.)
                        })
                        .unwrap_or_default();
                    let diff = (actual.re - predicted.re).hypot(actual.im - predicted.im);
                    let norm = actual
                        .re
                        .hypot(actual.im)
                        .max(predicted.re.hypot(predicted.im));
                    if !diff.is_finite() || !norm.is_finite() {
                        return Err(format!(
                            "nonfinite D099 coefficient {key:?} for dimension {d}, helicity {heli}, colour {colour}"
                        ));
                    }
                    if diff / (1. + norm) > largest {
                        worst = format!(
                            "helicity {heli}, colour {colour}: covariant {}+{}i interpolated {}+{}i",
                            actual.re, actual.im, predicted.re, predicted.im
                        );
                    }
                    largest = largest.max(diff / (1. + norm));
                    absolute = absolute.max(diff);
                    size = size.max(norm);
                }
            }
            max_scaled = max_scaled.max(largest);
            max_absolute = max_absolute.max(absolute);
            if examples.contains(key) {
                rows.push(json!({"spin_dimension":d,"powers":key,"checked_components":48,
                "largest_scaled_error":largest,"largest_absolute_error":absolute,"largest_weight":size}));
            }
            if !largest.is_finite() || largest > 2.0e-7 {
                return Err(format!(
                    "D099 signed power {key:?}, D={d} helicity/colour error {largest:.6e}, absolute {absolute:.6e}, weight {size:.6e}, {worst}"
                ));
            }
        }
    }
    Ok(
        json!({"targets_checked":sample.len(),"complex_components_checked":sample.len()*2*48,"largest_scaled_error":max_scaled,"largest_absolute_error":max_absolute,"representative_targets":rows,"interpolation_fresh_point_error":interpolated.check.largest_scaled_error}),
    )
}
