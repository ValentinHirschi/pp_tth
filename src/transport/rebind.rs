use super::{
    ComplexFloat, Duration, Error, Float, LaurentExpansion, Preparation, Result, SharedMasters,
};
use symbolica_amflow::Precision;

pub(super) struct BoundaryRows {
    pub(super) values: Vec<Vec<ComplexFloat>>,
    pub(super) errors: Vec<Vec<Float>>,
    pub(super) digits: u32,
    pub(super) bits: u32,
    pub(super) samples: usize,
    pub(super) validation: usize,
    pub(super) refinements: usize,
}
impl BoundaryRows {
    pub(super) fn new(series: &[LaurentExpansion], first: i32, last: i32) -> Result<Self> {
        if series.is_empty() || last < first {
            return Err(Error::InvalidInput(
                "empty physical boundary or Laurent window".into(),
            ));
        }
        let mut out = Self {
            values: Vec::new(),
            errors: Vec::new(),
            digits: u32::MAX,
            bits: u32::MAX,
            samples: 0,
            validation: 0,
            refinements: 0,
        };
        for s in series {
            out.digits = out.digits.min(
                s.verified_digits
                    .ok_or_else(|| Error::Accuracy("unverified AMF source".into()))?,
            );
            out.bits = out.bits.min(s.working_bits);
            out.samples = out.samples.max(s.samples);
            out.validation = out.validation.max(s.validation_samples);
            out.refinements = out.refinements.max(s.refinements);
        }
        if out.bits < 2 {
            return Err(Error::InvalidInput(
                "a physical boundary requires at least two working bits".into(),
            ));
        }
        if out.digits == 0 {
            return Err(Error::Accuracy(
                "a physical boundary has no verified decimal digits".into(),
            ));
        }
        let prec = Precision { bits: out.bits };
        let zero = prec.real(0);
        for power in first..=last {
            let mut values = Vec::with_capacity(series.len());
            let mut errors = Vec::with_capacity(series.len());
            for s in series {
                let v = s.coefficients.get(&power).ok_or_else(|| {
                    Error::IncompleteReduction(format!("missing AMF coefficient ε^{power}"))
                })?;
                let e = s.comparison_errors.get(&power).ok_or_else(|| {
                    Error::IncompleteReduction(format!("missing AMF uncertainty ε^{power}"))
                })?;
                if !prec.finite(v) || !e.is_finite() || e < &zero {
                    return Err(Error::Accuracy(format!(
                        "invalid AMF coefficient or uncertainty at ε^{power}"
                    )));
                }
                values.push(v.clone());
                errors.push(e.clone());
            }
            out.values.push(values);
            out.errors.push(errors);
        }
        Ok(out)
    }
    pub(super) fn preparation(
        &self,
        amf: Duration,
        physical_connection: Duration,
        kernel_cache_hit: bool,
        kernel_cache_key: Option<String>,
    ) -> Preparation {
        Preparation {
            amf,
            physical_connection,
            kernel_cache_hit,
            kernel_cache_key,
            source_verified_digits: self.digits,
            source_bits: self.bits,
            fit_samples: self.samples,
            validation_samples: self.validation,
            refinements: self.refinements,
        }
    }
}
impl SharedMasters {
    pub(crate) fn replace_boundary(&mut self, series: &[LaurentExpansion]) -> Result<()> {
        if self
            .values
            .first()
            .is_none_or(|row| row.len() != series.len())
        {
            return Err(Error::IncompleteReduction(
                "replacement source dimensions disagree".into(),
            ));
        }
        let rows = BoundaryRows::new(series, self.window.0, self.window.1)?;
        self.prep = rows.preparation(
            Duration::ZERO,
            self.prep.physical_connection,
            self.prep.kernel_cache_hit,
            self.prep.kernel_cache_key.clone(),
        );
        self.values = rows.values;
        self.errors = rows.errors;
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::super::*;
    #[test]
    fn replacement_validates_every_row_before_mutating_the_source() -> Result<()> {
        let x = symbol!("pp_tth::rebind_check_x");
        let system = AlgebraicKinematicSystem {
            epsilon: symbol!("pp_tth::rebind_check_epsilon"),
            derivatives: BTreeMap::from([(x, vec![vec![Atom::new()]])]),
            roots: vec![],
        };
        let source = BTreeMap::from([(x, Atom::num(1))]);
        let p = Precision::decimal(40)?;
        let mut row = LaurentExpansion {
            coefficients: BTreeMap::from([(0, p.complex(2, -3))]),
            comparison_errors: BTreeMap::from([(0, p.tolerance(25))]),
            verified_digits: Some(22),
            working_bits: p.bits,
            samples: 8,
            validation_samples: 1,
            refinements: 1,
        };
        let o = FlowOptions {
            digits: 7,
            workers: 1,
            ..Default::default()
        };
        let ctx = RunContext::default();
        let mut bank = SharedMasters::from_boundary_window(
            source.clone(),
            &system,
            std::slice::from_ref(&row),
            Duration::ZERO,
            &o,
            &ctx,
            0,
            0,
        )?;
        let original = bank.evaluate(&source, &[], &o, &ctx)?;
        let mut invalid_bits = row.clone();
        invalid_bits.working_bits = 0;
        assert!(matches!(
            bank.replace_boundary(&[invalid_bits]),
            Err(Error::InvalidInput(_))
        ));
        let mut unverified = row.clone();
        unverified.verified_digits = Some(0);
        assert!(matches!(
            bank.replace_boundary(&[unverified]),
            Err(Error::Accuracy(_))
        ));
        let mut invalid = row.clone();
        invalid.comparison_errors.clear();
        assert!(bank.replace_boundary(&[invalid]).is_err());
        assert_eq!(
            bank.evaluate(&source, &[], &o, &ctx)?.coefficients,
            original.coefficients
        );
        row.coefficients.insert(0, p.complex(-5, 7));
        row.comparison_errors.insert(0, p.tolerance(20));
        row.samples = 7;
        bank.replace_boundary(std::slice::from_ref(&row))?;
        let alternate = bank.evaluate(&source, &[], &o, &ctx)?;
        assert_eq!(alternate.coefficients[0][0], row.coefficients[&0]);
        assert_eq!(alternate.errors[0][0], row.comparison_errors[&0]);
        assert_eq!(bank.preparation().fit_samples, 7);
        Ok(())
    }
}
