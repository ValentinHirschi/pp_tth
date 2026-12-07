use pp_tth::kinematics::{KinematicsError, Orientation, PhaseSpacePoint};
use serde::Deserialize;
use std::array;

#[derive(Deserialize)]
struct ProbeFile {
    #[serde(rename = "ttH_MadLoop")]
    madloop: MadLoop,
}

#[derive(Deserialize)]
struct MadLoop {
    runs: Vec<Probe>,
}

#[derive(Deserialize)]
struct Probe {
    id: String,
    #[serde(rename = "momenta_E_px_py_pz_GeV")]
    momenta: [[String; 4]; 5],
}

fn probes() -> Vec<(String, [[f64; 4]; 5])> {
    let fixture: ProbeFile =
        serde_json::from_str(include_str!("../benchmarks/one-loop-probes.json")).unwrap();
    fixture
        .madloop
        .runs
        .into_iter()
        .map(|p| (p.id, p.momenta.map(|row| row.map(|x| x.parse().unwrap()))))
        .collect()
}

fn close(a: f64, b: f64) -> bool {
    (a - b).abs() <= 3e-13 * a.abs().max(b.abs()).max(1.0)
}

#[test]
fn reconstructs_gram_and_preserves_orientation_at_madloop_points() {
    for (id, p) in probes() {
        let inv = PhaseSpacePoint::new(p, 173.3, 125.0).unwrap().invariants();
        for (i, row) in inv.gram().iter().enumerate() {
            for (j, value) in row.iter().enumerate() {
                let dot = (p[i][0] * p[j][0] - (1..4).map(|k| p[i][k] * p[j][k]).sum::<f64>())
                    / 173.3_f64.powi(2);
                assert!(close(*value, dot), "{id} G({i},{j}): {value} versus {dot}");
            }
        }
        // The fixture has collinear beams along ±z. This minor independently
        // fixes the magnitude and sign of det(p1,p2,pt,ptbar).
        let volume = (p[0][0] * p[1][3] - p[1][0] * p[0][3])
            * (p[2][1] * p[3][2] - p[2][2] * p[3][1])
            / 173.3_f64.powi(4);
        assert!(
            volume.abs() > 1e-9 && close(inv.signed_volume, volume),
            "{id}"
        );
        let reflected = p.map(|[e, x, y, z]| [e, x, -y, z]);
        let mirror = PhaseSpacePoint::new(reflected, 173.3, 125.0)
            .unwrap()
            .invariants();
        assert_eq!(inv.coordinates(), mirror.coordinates(), "{id}");
        assert_eq!(inv.signed_volume, -mirror.signed_volume, "{id}");
        // A transverse boost makes the beams non-collinear in three-space.
        // The remaining terms of the four-volume determinant now contribute.
        let boosted = p.map(|[e, x, y, z]| [1.25 * e + 0.75 * x, 0.75 * e + 1.25 * x, y, z]);
        let moving = PhaseSpacePoint::new(boosted, 173.3, 125.0)
            .unwrap()
            .invariants();
        assert!(
            inv.coordinates()
                .into_iter()
                .zip(moving.coordinates())
                .all(|(a, b)| close(a, b))
        );
        assert!(close(inv.signed_volume, moving.signed_volume));
        for (sheet, sign) in [(Orientation::Positive, 1.0), (Orientation::Negative, -1.0)] {
            let rebuilt = PhaseSpacePoint::from_invariants(inv.coordinates(), 173.3, 125.0, sheet)
                .unwrap_or_else(|e| panic!("{id}: {e}"))
                .invariants();
            assert!(
                inv.coordinates()
                    .into_iter()
                    .zip(rebuilt.coordinates())
                    .all(|(a, b)| close(a, b))
            );
            assert!(
                close(rebuilt.signed_volume, sign * volume.abs()),
                "{id} {sheet:?}"
            );
        }
        let rescaled = p.map(|v| v.map(|x| x / 1000.0));
        let tev = PhaseSpacePoint::new(rescaled, 0.1733, 0.125)
            .unwrap()
            .invariants();
        assert!(
            inv.coordinates()
                .into_iter()
                .zip(tev.coordinates())
                .all(|(a, b)| close(a, b))
        );
        assert!(close(inv.signed_volume, tev.signed_volume));
    }
}

#[test]
fn inverse_accepts_threshold_and_rejects_nonphysical_grams() {
    // All final-state particles at rest, mt=1, mH=1. Both orientation choices coincide.
    let threshold =
        PhaseSpacePoint::from_invariants([9., -2., -2., -2., -2.], 1., 1., Orientation::Positive)
            .unwrap();
    assert_eq!(threshold.momenta()[4], [1., 0., 0., 0.]);
    assert_eq!(threshold.invariants().signed_volume, 0.);
    for coords in [[4., -2., -2., -2., -2.], [10., 0., -2., 0., -2.]] {
        assert!(matches!(
            PhaseSpacePoint::from_invariants(coords, 1., 1., Orientation::Negative),
            Err(KinematicsError::OutsidePhysicalRegion(_))
        ));
    }
}

#[test]
fn reports_invalid_shells_conservation_and_nonfinite_inputs() {
    let p = probes().remove(0).1;
    let mut off_shell = p;
    off_shell[2][0] += 0.001;
    assert!(matches!(
        PhaseSpacePoint::new(off_shell, 173.3, 125.0),
        Err(KinematicsError::MassShell { leg: 3, .. })
    ));
    let mut unbalanced = p;
    unbalanced[0] = array::from_fn(|i| 1.01 * p[0][i]); // Still massless.
    assert!(matches!(
        PhaseSpacePoint::new(unbalanced, 173.3, 125.0),
        Err(KinematicsError::Conservation { .. })
    ));
    let mut invalid = p;
    invalid[4][1] = f64::NAN;
    assert!(matches!(
        PhaseSpacePoint::new(invalid, 173.3, 125.0),
        Err(KinematicsError::Momentum { leg: 5 })
    ));
    assert!(matches!(
        PhaseSpacePoint::new(p, -173.3, 125.0),
        Err(KinematicsError::Masses)
    ));
}
