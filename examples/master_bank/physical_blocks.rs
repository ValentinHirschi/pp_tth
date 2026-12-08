//! Prepare the maximal closed submatrices separately and compare their
//! complete ordered union at the ordinary five-coordinate mixed events.
use pp_tth::{
    contraction::MasterValues,
    master_bank::{BankPoint, PhysicalConnection, PublishedBoundary, SectorCatalog},
    transport::{CausalDomain, MasterSolution},
};
use serde_json::{Value, json};
use std::time::{Duration, Instant};
use symbolica::prelude::{Float, Rational, RealLike, SingleFloat};
use symbolica_amflow::{ComplexFloat, FlowOptions, Precision, RunContext};

struct Values {
    z: Vec<Vec<ComplexFloat>>,
    error: Vec<Vec<Float>>,
    transport_error: Vec<Vec<Float>>,
    seen: Vec<bool>,
    steps: usize,
    digits: u32,
    minimum_bits: u32,
    maximum_bits: u32,
    elapsed: Duration,
}
impl MasterValues for Values {
    fn coefficients(&self) -> &[Vec<ComplexFloat>] {
        &self.z
    }
    fn errors(&self) -> &[Vec<Float>] {
        &self.error
    }
    fn accepted_charts(&self) -> usize {
        self.steps
    }
    fn verified_digits(&self) -> u32 {
        self.digits
    }
}

#[derive(Default)]
struct Overlaps {
    count: usize,
    total_ratio: f64,
    transport_ratio: f64,
}

impl Values {
    fn add(
        &mut self,
        indices: &[usize],
        result: &MasterSolution,
        p: Precision,
        overlaps: &mut Overlaps,
    ) -> Result<(), String> {
        self.steps += result.diagnostics.steps;
        self.digits = self.digits.min(result.verified_digits);
        self.minimum_bits = self.minimum_bits.min(result.working_bits);
        self.maximum_bits = self.maximum_bits.max(result.working_bits);
        for (local, &j) in indices.iter().enumerate() {
            for w in 0..5 {
                let z = &result.coefficients[w][local];
                let e = &result.errors[w][local];
                let transport = &result.transport_errors[w][local];
                if self.seen[j] {
                    overlaps.count += 1;
                    let difference = p.norm(&p.sub(&self.z[w][j], z));
                    let total = self.error[w][j].clone() + e;
                    let numerical = self.transport_error[w][j].clone() + transport;
                    if difference > total || difference > numerical {
                        return Err(format!(
                            "conflicting transports from a shared measured source at column {j} epsilon^{}: difference {difference}, total allowance {total}, transport-only allowance {numerical}",
                            w as i32 - 2
                        ));
                    }
                    if !total.is_zero() {
                        overlaps.total_ratio = overlaps
                            .total_ratio
                            .max(difference.to_f64() / total.to_f64());
                    }
                    if !numerical.is_zero() {
                        overlaps.transport_ratio = overlaps
                            .transport_ratio
                            .max(difference.to_f64() / numerical.to_f64());
                    }
                    let union = difference + e;
                    if union > self.error[w][j] {
                        self.error[w][j] = union;
                    }
                } else {
                    self.z[w][j] = z.clone();
                    self.error[w][j] = e.clone();
                    self.transport_error[w][j] = transport.clone();
                }
            }
            self.seen[j] = true;
        }
        Ok(())
    }
}

pub fn run(
    mut report: Value,
    channel: &str,
    catalog: &SectorCatalog,
    connection: PhysicalConnection,
    published: PublishedBoundary,
    oracle: Option<&(String, String)>,
    elementary: Option<&str>,
    share_crossed_kernels: bool,
) -> Result<Value, String> {
    let p = Precision::decimal(90).map_err(|e| e.to_string())?;
    let options = FlowOptions {
        digits: 4,
        guard_digits: 8,
        workers: 1,
        ..Default::default()
    };
    let context = RunContext::default();
    let domain = CausalDomain::new(catalog).map_err(|e| e.to_string())?;
    let mut endpoints = Vec::new();
    let n = connection.masters.len();
    for i in 1..=3 {
        let delta = Rational::from((i, 1000));
        let direction = [1, 3, -4, 5, -6].map(|v| &delta / &Rational::from(v));
        let target = connection
            .anchor
            .displaced(&connection.directions, &direction)
            .map_err(|e| e.to_string())?;
        let cert = domain
            .certify_real(&connection.anchor, &target)
            .map_err(|e| e.to_string())?;
        let source = Values {
            z: vec![vec![p.i(0); n]; 5],
            error: vec![vec![p.real(0); n]; 5],
            transport_error: vec![vec![p.real(0); n]; 5],
            seen: vec![false; n],
            steps: 0,
            digits: u32::MAX,
            minimum_bits: u32::MAX,
            maximum_bits: 0,
            elapsed: Duration::ZERO,
        };
        endpoints.push((format!("authors_mix{i}"), target, cert, source));
    }
    let timer = Instant::now();
    let selected = std::env::var("PP_TTH_BENCH_BLOCK_COLUMN")
        .ok()
        .map(|s| s.parse::<usize>().map_err(|e| e.to_string()))
        .transpose()?;
    let blocks = connection
        .select_closed_subsystems(catalog, selected)
        .map_err(|e| e.to_string())?;
    let covered = blocks
        .iter()
        .flat_map(|(positions, _)| positions.iter().copied())
        .collect::<std::collections::BTreeSet<_>>();
    let extraction = timer.elapsed();
    let mut kernel_wall = Duration::ZERO;
    let mut assembly_wall = Duration::ZERO;
    let mut records = Vec::new();
    let mut overlaps = Overlaps::default();
    eprintln!(
        "{} exact derivative closures cover {} of {n} ordered {channel} masters",
        blocks.len(),
        covered.len()
    );
    let mut blocks = std::collections::VecDeque::from(blocks);
    while let Some((indices, block)) = blocks.pop_front() {
        let reference = indices
            .iter()
            .map(|&j| published.masters[j].clone())
            .collect::<Vec<_>>();
        let values = indices
            .iter()
            .map(|&j| published.ordered[j].clone())
            .collect();
        if reference != block.masters {
            return Err("closed-subsystem master order disagrees with global keys".into());
        }
        let mut images = vec![(indices, false, false)];
        if share_crossed_kernels {
            for (beams, top_pair) in [(true, false), (false, true), (true, true)] {
                let Some(mapped) =
                    catalog.exchanged_columns(&reference, &published.masters, beams, top_pair)
                else {
                    continue;
                };
                let mut sorted = mapped.clone();
                sorted.sort_unstable();
                if let Some(other) = blocks.iter().position(|(indices, _)| indices == &sorted) {
                    blocks.remove(other);
                    images.push((mapped, beams, top_pair));
                }
            }
        }
        let start = Instant::now();
        let mut bank = block
            .prepare_supplied(&published.point, &reference, values, 2, &options, &context)
            .map_err(|e| e.to_string())?;
        let prepared_in = start.elapsed();
        kernel_wall += bank.preparation().physical_connection;
        for (indices, beams, top_pair) in images {
            let crossed = beams || top_pair;
            let bind = if crossed {
                let t = Instant::now();
                let mapped = bank
                    .rebind_exchanged_supplied(
                        catalog,
                        &published.point,
                        &published.masters,
                        &published.ordered,
                        beams,
                        top_pair,
                    )
                    .map_err(|e| e.to_string())?;
                if mapped != indices {
                    return Err("crossed source selection differs from exact block mapping".into());
                }
                t.elapsed()
            } else {
                prepared_in
            };
            assembly_wall += bind;
            let mut times = Vec::new();
            let mut independent = Vec::new();
            for (event, target, _, global) in &mut endpoints {
                let target = target.exchanged(beams, top_pair);
                if crossed {
                    domain
                        .certify_real(&bank.connection.anchor, &target)
                        .map_err(|e| e.to_string())?;
                }
                let start = Instant::now();
                let result = bank
                    .evaluate_at(&target, &options, &context)
                    .map_err(|e| e.to_string())?;
                let transport = start.elapsed();
                times.push(transport.as_secs_f64());
                global.elapsed += transport;
                global.add(&indices, &result, p, &mut overlaps)?;
                if let Some((values, errors)) = oracle {
                    independent.push(super::published::compare_selected(
                        values,
                        errors,
                        event,
                        channel,
                        &connection.masters,
                        global,
                        p,
                        Some(&global.seen),
                    )?);
                }
            }
            records.push(json!({"global_indices":indices,"independent_coordinates":bank.connection.directions.len(),
            "masters":reference.len(),"bind_seconds":bind.as_secs_f64(),"kernel_seconds":if crossed {0.0}else{bank.preparation().physical_connection.as_secs_f64()},
            "portable_kernel_hit":!crossed && bank.preparation().kernel_cache_hit,"kernel_key":bank.preparation().kernel_cache_key,
            "in_memory_crossed_kernel":crossed,"exchange_beams":beams,"exchange_top_pair":top_pair,
            "evaluated_anchor":bank.connection.anchor.coordinates.clone().map(|x|x.to_string()),
            "three_transport_seconds":times,"cumulative_independent_comparisons":independent}));
            eprintln!(
                "closed {channel} block {} ({} masters) in {:.3}s, kernel {}; all three physical destinations covered {}/{} distinct columns, warm seconds {times:?}",
                records.len(),
                reference.len(),
                bind.as_secs_f64(),
                if crossed {
                    "reused at crossed coordinates"
                } else if bank.preparation().kernel_cache_hit {
                    "restored"
                } else {
                    "compiled"
                },
                endpoints[0].3.seen.iter().filter(|s| **s).count(),
                n,
            );
            if !independent.is_empty() {
                eprintln!(
                    "independent comparisons after block {}: {}",
                    records.len(),
                    serde_json::to_string(&independent).map_err(|e| e.to_string())?
                );
            }
        }
    }
    let mut results = Vec::new();
    for (event, target, cert, mut global) in endpoints {
        if global
            .seen
            .iter()
            .enumerate()
            .any(|(i, s)| *s != covered.contains(&i))
            || (selected.is_none() && covered.len() != n)
        {
            return Err("closed submatrices left missing global scalar values".into());
        }
        let unit = p.real(1);
        for (value, error) in global.z.iter().flatten().zip(global.error.iter().flatten()) {
            let norm = p.norm(value);
            let scale = if norm > unit { &norm } else { &unit };
            while global.digits > 0 && error > &(p.tolerance(global.digits) * scale) {
                global.digits -= 1;
            }
        }
        if global.digits < options.digits {
            return Err(format!(
                "merged source and transport uncertainties at {event} support only {} digits, requested {}",
                global.digits, options.digits
            ));
        }
        let BankPoint { coordinates, .. } = target;
        let mut item = json!({"event":event,"coordinates":coordinates.map(|v|v.to_string()),"charts_summed_over_blocks":global.steps,
            "verified_digits":global.digits,"working_bits_across_blocks":[global.minimum_bits,global.maximum_bits],"transport_seconds":global.elapsed.as_secs_f64(),"certified_surfaces":cert.checked_surfaces,
            "certified_subdivisions":cert.subdivisions});
        if let Some((r, e)) = oracle {
            item["independent_scalar_check"] = super::published::compare_selected(
                r,
                e,
                &event,
                channel,
                &connection.masters,
                &global,
                p,
                Some(&global.seen),
            )?;
        }
        if covered.len() == n
            && let Some(table) = elementary
        {
            item["independent_elementary_positive_check"] = super::published::compare_elementary(
                table,
                &event,
                channel,
                &connection.masters,
                &global,
                p,
            )?;
        }
        results.push(item);
    }
    report["closed_subsystems"] = json!({"masters":n,"covered_global_columns":covered,"selected_global_column":selected,"independent_coordinates":connection.directions.len(),
        "requested_digits":options.digits,"guard_digits":options.guard_digits,"workers":options.workers,"raw_laurent_range":[-2,2],
        "extraction_seconds":extraction.as_secs_f64(),"kernel_seconds":kernel_wall.as_secs_f64(),"source_and_kernel_seconds":assembly_wall.as_secs_f64(),
        "overlapping_complex_coefficients_checked":overlaps.count,"maximum_overlap_difference_over_combined_allowance":overlaps.total_ratio,
        "maximum_overlap_difference_over_transport_only_allowance":overlaps.transport_ratio,"blocks":records});
    report["transport"] = json!(results);
    report["anchor_provenance"] =
        json!({"kind":"supplied_measurements","one_shared_ordered_source":true});
    Ok(report)
}
