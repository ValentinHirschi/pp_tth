//! A relabelling of physical external legs transforms both the equations and
//! their anchor. The measured scalar rows remain labelled at the original
//! point and the exact Feynman polynomials determine their permutation.
use super::super::super::*;
use crate::families::Family;

impl BankPoint {
    pub(crate) fn exchanged_axes(beams: bool, top_pair: bool) -> [usize; 5] {
        let mut axes = [0, 1, 2, 3, 4];
        if beams {
            axes.swap(1, 3);
            axes.swap(2, 4);
        }
        if top_pair {
            axes.swap(1, 2);
            axes.swap(3, 4);
        }
        axes
    }

    /// Exchange the two incoming momenta and/or the outgoing top pair in
    /// the absolute coordinate order (s, t13, t14, t23, t24).
    pub fn exchanged(&self, beams: bool, top_pair: bool) -> Self {
        Self {
            higgs_mass_squared: self.higgs_mass_squared.clone(),
            coordinates: Self::exchanged_axes(beams, top_pair).map(|i| self.coordinates[i].clone()),
        }
    }
}

impl PhysicalConnection {
    pub(crate) fn has_absolute_five_coordinates(&self) -> bool {
        self.parameters.len() == 5
            && self.parameter_origins == self.anchor.coordinates
            && self.higgs_mass_directions.len() == 5
            && self
                .higgs_mass_directions
                .iter()
                .all(|v| v == &Rational::from(0))
            && self.directions.len() == 5
            && self.directions.iter().enumerate().all(|(i, row)| {
                row.iter()
                    .enumerate()
                    .all(|(j, v)| *v == Rational::from(i64::from(i == j)))
            })
    }
}

impl SectorCatalog {
    /// Locate each external-leg-exchanged corner in an explicitly ordered
    /// basis. A missing corner can require a linear basis transformation.
    pub fn exchanged_columns(
        &self,
        source: &[ScalarSector],
        target: &[ScalarSector],
        beams: bool,
        top_pair: bool,
    ) -> Option<Vec<usize>> {
        let lookup: BTreeMap<_, _> = target.iter().enumerate().map(|(i, k)| (k, i)).collect();
        if lookup.len() != target.len() {
            return None;
        }
        source
            .iter()
            .map(|key| {
                let id = *self.index.get(key)?;
                let mut propagators = self.sectors[id].propagators.clone();
                for line in &mut propagators {
                    if beams {
                        line.shift.swap(0, 1);
                    }
                    if top_pair {
                        line.shift.swap(2, 3);
                    }
                }
                lookup
                    .get(&ScalarSector::from_family(&Family { propagators }))
                    .copied()
            })
            .collect()
    }
}

impl PreparedBank {
    /// Reuse the compiled equations of an absolute five-Mandelstam chart at
    /// a crossed anchor. For representative corner c at P*x the numerical
    /// source is exactly the measured P*c at x. The return maps the result
    /// columns into the caller's original, fixed-label scalar basis.
    pub fn rebind_exchanged_supplied(
        &mut self,
        catalog: &SectorCatalog,
        measured_at: &BankPoint,
        measured_order: &[ScalarSector],
        measured: &[LaurentExpansion],
        beams: bool,
        top_pair: bool,
    ) -> Result<Vec<usize>> {
        let c = &self.connection;
        let same_measured_event = [(false, false), (true, false), (false, true), (true, true)]
            .into_iter()
            .any(|(b, t)| measured_at.exchanged(b, t) == c.anchor);
        if measured_order.len() != measured.len()
            || !same_measured_event
            || measured_at.higgs_mass_squared != c.anchor.higgs_mass_squared
            || !c.has_absolute_five_coordinates()
        {
            return Err(Error::InvalidInput("external relabelling requires the same measured external-label orbit in the fixed-mass absolute five-coordinate chart".into()));
        }
        let positions = catalog
            .exchanged_columns(&c.masters, measured_order, beams, top_pair)
            .ok_or_else(|| {
                Error::InvalidInput(
                    "external exchange does not permute this complete ordered scalar subbasis"
                        .into(),
                )
            })?;
        let anchor = measured_at.exchanged(beams, top_pair);
        let rows = positions.iter().map(|&j| measured[j].clone()).collect();
        self.set_validated_block_image(&anchor, rows)?;
        Ok(positions)
    }

    /// For image maps already validated from every labelled scalar polynomial
    /// during construction of the closed-block runtime.
    pub(crate) fn set_validated_block_image(
        &mut self,
        anchor: &BankPoint,
        rows: Vec<LaurentExpansion>,
    ) -> Result<()> {
        let c = &self.connection;
        if rows.len() != c.masters.len() {
            return Err(Error::IncompleteReduction(
                "wrong closed-block source width".into(),
            ));
        }
        let source = c
            .parameters
            .iter()
            .zip(&anchor.coordinates)
            .map(|(&s, v)| (s, Atom::num(v.clone())))
            .collect();
        let sheared = c.shear_series(rows, c.source_last_power(self.last)?)?;
        self.runtime.replace_boundary_at(source, &sheared)?;
        self.connection.parameter_origins = anchor.coordinates.to_vec();
        self.connection.anchor = anchor.clone();
        self.groups.clear();
        self.source = BankSource::SuppliedMeasurements;
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::families::{Mass, Propagator};
    #[test]
    fn exchange_tracks_scalar_labels_and_physical_coordinates() {
        let base = Family {
            propagators: vec![
                Propagator {
                    mass: Mass::Zero,
                    shift: [0; 4],
                },
                Propagator {
                    mass: Mass::Top,
                    shift: [-1, 0, 1, 0],
                },
            ],
        };
        let crossed = Family {
            propagators: vec![
                base.propagators[0],
                Propagator {
                    mass: Mass::Top,
                    shift: [0, -1, 0, 1],
                },
            ],
        };
        let keys = [
            ScalarSector::from_family(&base),
            ScalarSector::from_family(&crossed),
        ];
        let catalog = SectorCatalog::from_families([base, crossed]);
        assert_eq!(
            catalog.exchanged_columns(&keys, &keys, true, true),
            Some(vec![1, 0])
        );
        assert!(
            catalog
                .exchanged_columns(&keys, &keys, true, false)
                .is_none()
        );
        let p = BankPoint {
            higgs_mass_squared: Rational::from((1, 2)),
            coordinates: [10, 11, 12, 13, 14].map(Rational::from),
        };
        assert_eq!(
            p.exchanged(true, true).coordinates,
            [10, 14, 13, 12, 11].map(Rational::from)
        );
        assert_eq!(p.exchanged(true, false).exchanged(true, false), p);
    }

    #[test]
    fn crossed_absolute_kernel_transports_the_other_label_from_its_own_value() -> Result<()> {
        let make = |shift| Family {
            propagators: vec![
                Propagator {
                    mass: Mass::Zero,
                    shift: [0; 4],
                },
                Propagator {
                    mass: Mass::Zero,
                    shift,
                },
            ],
        };
        let f13 = make([-1, 0, 1, 0]);
        let f14 = make([-1, 0, 0, 1]);
        let keys = [
            ScalarSector::from_family(&f13),
            ScalarSector::from_family(&f14),
        ];
        let one = SectorCatalog::from_families([f13.clone()]);
        let both = SectorCatalog::from_families([f13, f14]);
        let at = crate::master_bank::PublishedBoundary::point();
        let precision = Precision::decimal(50)?;
        let gamma = precision.parse(
            &rug::Float::with_val(precision.bits, rug::float::Constant::Euler)
                .to_string_radix(10, None),
            "0",
        )?;
        let finite = |q: &Rational| {
            precision.sub(
                &precision.sub(&precision.i(2), &gamma),
                &precision.log(&precision.rational(&-q.clone())),
            )
        };
        let sample = |q: &Rational| LaurentExpansion {
            coefficients: BTreeMap::from([
                (-2, precision.i(0)),
                (-1, precision.i(1)),
                (0, finite(q)),
            ]),
            comparison_errors: (-2..=0).map(|w| (w, precision.tolerance(40))).collect(),
            verified_digits: Some(35),
            working_bits: precision.bits,
            samples: 0,
            validation_samples: 0,
            refinements: 0,
        };
        let series = [sample(&at.coordinates[1]), sample(&at.coordinates[2])];
        let options = FlowOptions {
            digits: 12,
            workers: 1,
            ..Default::default()
        };
        let ctx = RunContext::default();
        let mut bank = PhysicalConnection::standard(&one, at.clone())?.prepare_supplied(
            &at,
            &keys[..1],
            vec![series[0].clone()],
            0,
            &options,
            &ctx,
        )?;
        assert_eq!(
            bank.rebind_exchanged_supplied(&both, &at, &keys, &series, false, true)?,
            [1]
        );
        let now = at.exchanged(false, true);
        assert_eq!(
            bank.evaluate_at(&now, &options, &ctx)?.coefficients[2][0],
            series[1].coefficients[&0]
        );
        let mut target = at.clone();
        target.coordinates[2] += &Rational::from((1, 1000));
        assert!(
            bank.rebind_exchanged_supplied(&both, &target, &keys, &series, false, true)
                .is_err()
        );
        let result = bank.evaluate_at(&target.exchanged(false, true), &options, &ctx)?;
        let actual = precision
            .norm(&precision.sub(&result.coefficients[2][0], &finite(&target.coordinates[2])));
        assert!(
            actual <= result.errors[2][0],
            "{actual} exceeds {}",
            result.errors[2][0]
        );
        Ok(())
    }
}
