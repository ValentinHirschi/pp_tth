//! Merge overlapping components of independently transported closed systems.
use crate::transport::MasterSolution;
use symbolica::{domains::float::RoundingDirection, prelude::Float};
use symbolica_amflow::{Error, Precision, Result, algebraic::KernelDiagnostics};

pub(super) struct Merged {
    solution: MasterSolution,
    first_transport_errors: Vec<Vec<Float>>,
    seen: Vec<bool>,
    precision: Precision,
}

impl Merged {
    pub fn new(size: usize, last: i32, precision: Precision) -> Result<Self> {
        let count = usize::try_from(i64::from(last) + 3)
            .map_err(|_| Error::Limit("invalid global Laurent window".into()))?;
        if count == 0 || size == 0 || precision.bits < 2 {
            return Err(Error::InvalidInput(
                "empty closed scalar result or invalid comparison precision".into(),
            ));
        }
        let zeros = vec![vec![precision.real(0); size]; count];
        let mut diagnostics = KernelDiagnostics::default();
        diagnostics.working_bits = u32::MAX;
        diagnostics.budget_digits = u32::MAX;
        let solution = MasterSolution {
            coefficients: vec![vec![precision.zero(); size]; count],
            errors: zeros.clone(),
            transport_errors: zeros.clone(),
            germ: None,
            verified_digits: u32::MAX,
            working_bits: u32::MAX,
            diagnostics,
        };
        Ok(Self {
            solution,
            first_transport_errors: zeros,
            seen: vec![false; size],
            precision,
        })
    }

    pub fn add(&mut self, positions: &[usize], part: &MasterSolution) -> Result<()> {
        let out = &mut self.solution;
        if [
            part.coefficients.len(),
            part.errors.len(),
            part.transport_errors.len(),
        ]
        .into_iter()
        .any(|s| s != out.coefficients.len())
            || part.coefficients.iter().any(|r| r.len() != positions.len())
            || part
                .errors
                .iter()
                .chain(&part.transport_errors)
                .any(|r| r.len() != positions.len())
        {
            return Err(Error::IncompleteReduction(
                "a transported scalar block returned inconsistent dimensions".into(),
            ));
        }
        out.verified_digits = out.verified_digits.min(part.verified_digits);
        out.working_bits = out.working_bits.min(part.working_bits);
        let p = Precision {
            bits: self.precision.bits.max(part.working_bits),
        };
        for (local, &column) in positions.iter().enumerate() {
            if column >= self.seen.len() {
                return Err(Error::IncompleteReduction(
                    "a transported scalar block contains an unknown global column".into(),
                ));
            }
            for w in 0..out.coefficients.len() {
                let z = &part.coefficients[w][local];
                let error = &part.errors[w][local];
                let numerical = &part.transport_errors[w][local];
                if !self.seen[column] {
                    out.coefficients[w][column] = z.clone();
                    out.errors[w][column] = error.clone();
                    out.transport_errors[w][column] = numerical.clone();
                    self.first_transport_errors[w][column] = numerical.clone();
                    continue;
                }
                let diff = p.norm(&p.sub(&out.coefficients[w][column], z));
                let combined =
                    out.errors[w][column].add_round(error, p.bits, RoundingDirection::Up);
                let independent = self.first_transport_errors[w][column].add_round(
                    numerical,
                    p.bits,
                    RoundingDirection::Up,
                );
                if diff > combined || diff > independent {
                    return Err(Error::Accuracy(format!(
                        "closed scalar transports disagree at column {column} and epsilon^{}: {diff}, combined errors {combined}, transport-only errors {independent}",
                        w as i64 - 2
                    )));
                }
                let enlarged = diff.add_round(error, p.bits, RoundingDirection::Up);
                if enlarged > out.errors[w][column] {
                    out.errors[w][column] = enlarged;
                }
                let enlarged = diff.add_round(numerical, p.bits, RoundingDirection::Up);
                if enlarged > out.transport_errors[w][column] {
                    out.transport_errors[w][column] = enlarged;
                }
            }
            self.seen[column] = true;
        }
        let a = &mut out.diagnostics;
        let b = &part.diagnostics;
        a.steps += b.steps;
        a.rejected_steps += b.rejected_steps;
        a.precision_escalations += b.precision_escalations;
        a.budget_relaxations += b.budget_relaxations;
        a.working_bits = a.working_bits.min(b.working_bits);
        a.budget_digits = a.budget_digits.min(b.budget_digits);
        a.series_order = a.series_order.max(b.series_order);
        a.largest_step_ratio = a.largest_step_ratio.max(b.largest_step_ratio);
        a.integrated_norm = a.integrated_norm.max(b.integrated_norm);
        a.amplification = a.amplification.max(b.amplification);
        a.inherited_error = a.inherited_error.max(b.inherited_error);
        a.truncation_error = a.truncation_error.max(b.truncation_error);
        a.rounding_error = a.rounding_error.max(b.rounding_error);
        Ok(())
    }

    pub fn finish(mut self, requested: u32) -> Result<MasterSolution> {
        if !self.seen.iter().all(|s| *s) {
            return Err(Error::IncompleteReduction(
                "the closed scalar transports left a global master unevaluated".into(),
            ));
        }
        let p = self.precision;
        let unit = p.real(1);
        let mut maximum = p.real(0);
        for (z, error) in self
            .solution
            .coefficients
            .iter()
            .flatten()
            .zip(self.solution.errors.iter().flatten())
        {
            let norm = p.norm(z);
            let scale = if norm > unit { &norm } else { &unit };
            let value = error.div_round(scale, p.bits, RoundingDirection::Up);
            if value > maximum {
                maximum = value;
            }
        }
        let digits = &mut self.solution.verified_digits;
        while *digits > 0 && maximum > p.tolerance(*digits) {
            *digits -= 1;
        }
        if *digits < requested {
            return Err(Error::Accuracy(format!(
                "the complete scalar vector supports {digits} verified digits; requested {requested}"
            )));
        }
        Ok(self.solution)
    }
}
