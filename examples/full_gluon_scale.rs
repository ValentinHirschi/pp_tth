//! Native signed two-loop poles and the isolated three-parton contribution
//! at μ/mt = 1/2, 1 and 2. Optionally include the complete native authors
//! one-loop amplitude through ε¹ from its physical scalar measurements.
use pp_tth::{
    amplitude::{C64, GgBorn},
    calculator::published_anchor,
    families::Channel,
    kinematics::{Orientation, PhaseSpacePoint},
    master_bank::PublishedBoundary,
    renormalization::PoleOperator,
    two_loop_ir::full_gluon::{
        FullGluonPoles, ProjectedGluonHard, full_gluon_poles, full_gluon_poles_from_amplitude,
    },
    virtual_amplitude::VirtualProcess,
};
use serde_json::Value;
use std::{collections::BTreeMap, error::Error, f64::consts::PI, path::PathBuf};
type Check<T> = Result<T, Box<dyn Error>>;
const SCALES: [f64; 3] = [0.5, 1., 2.];
const ZERO: C64 = C64::new(0., 0.);

fn output(label: &str, r: f64, p: &FullGluonPoles, inclusive: bool) {
    if inclusive {
        let row = &p.cdr_spin_sum;
        print!("{label},{r},{:.17e}", row.born);
        for z in [row.fourth, row.third, row.double.unwrap()] {
            print!(",{:.17e},{:.17e}", z.re, z.im);
        }
        println!();
        return;
    }
    let write = |spin: &str, born: f64, u: C64, t: C64, v: [C64; 3], single: Option<C64>| {
        print!(
            "{label},{spin},{r},{born:.17e},{:.17e},{:.17e},{:.17e},{:.17e}",
            u.re, u.im, t.re, t.im
        );
        for z in v {
            print!(",{:.17e},{:.17e}", z.re, z.im);
        }
        if let Some(z) = single {
            println!(",{:.17e},{:.17e}", z.re, z.im);
        } else {
            println!(",,");
        }
    };
    let mut three = ZERO;
    for h in &p.helicities {
        let spin: String = h
            .helicities
            .iter()
            .map(|s| if *s < 0 { '-' } else { '+' })
            .collect();
        let v = &h.interference;
        three += h.three_parton_single_interference;
        write(
            &spin,
            v.born,
            v.single_without_one_loop,
            h.three_parton_single_interference,
            [v.fourth, v.third, v.double.unwrap()],
            v.single,
        );
    }
    let s = &p.hv_spin_sum;
    write(
        "sum",
        s.born,
        s.single_without_one_loop,
        three,
        [s.fourth, s.third, s.double.unwrap()],
        s.single,
    );
}

fn from_lower(label: &str, p: &PhaseSpacePoint, table: &str, inclusive: bool) -> Check<()> {
    let mut csv = table.lines();
    let cols: Vec<_> = csv
        .next()
        .ok_or("missing finite hard columns")?
        .split(',')
        .collect();
    let mut finite = BTreeMap::new();
    for line in csv {
        let row: Vec<_> = line.split(',').collect();
        if row[0] != label || row[1] == "sum" {
            continue;
        }
        let value = |part: &str| -> Check<f64> {
            let get = |suffix: &str| -> Check<f64> {
                let key = format!("five_light_one_top_{part}_{suffix}");
                Ok(row[cols
                    .iter()
                    .position(|k| *k == key)
                    .ok_or("missing signed measured colour sum")?]
                .parse()?)
            };
            Ok(16. * PI * PI * (get("0")? - PI * PI / 12. * get("m2")?))
        };
        finite.insert(row[1], C64::new(value("re")?, value("im")?));
    }
    let born = GgBorn::from_point(p)?;
    let mt2 = p.top_mass().powi(2);
    let pole = PoleOperator::new(p, mt2, 5)?;
    for r in SCALES {
        let l = (r * r).ln();
        let mut h0 = [ZERO; 16];
        for (i, h) in born.helicities.iter().enumerate() {
            let spin: String = h
                .helicities
                .iter()
                .map(|s| if *s < 0 { '-' } else { '+' })
                .collect();
            let uvren = pole.gg(h.amplitudes);
            // M1(mu)=exp(ε L) M1(mt) + β0 (exp(εL)−1) B/ε. All
            // on-shell counterterms scale with exp(εL) at a fixed mass.
            h0[i] = *finite.get(spin.as_str()).ok_or("missing finite helicity")?
                + (uvren.single_interference * l + uvren.double_interference * (l * l / 2.))
                    * (16. * PI * PI)
                + C64::new(2. * (23. / 3.) * l * h.colour_sum, 0.);
        }
        let mu2 = mt2 * r * r;
        let hard = ProjectedGluonHard::new(p, mu2, h0)?;
        output(label, r, &full_gluon_poles(p, mu2, Some(&hard))?, inclusive);
    }
    Ok(())
}

fn main() -> Check<()> {
    let mut args = std::env::args_os().skip(1).peekable();
    let inclusive = args.peek().is_some_and(|arg| arg == "--cdr");
    if inclusive {
        args.next();
        println!(
            "point,mu_over_mt,born,cdr_re_m4,cdr_im_m4,cdr_re_m3,cdr_im_m3,cdr_re_m2,cdr_im_m2"
        );
    } else {
        println!(
            "point,helicity,mu_over_mt,born,universal_re,universal_im,triparton_re,triparton_im,hv_re_m4,hv_im_m4,hv_re_m3,hv_im_m3,hv_re_m2,hv_im_m2,hv_re_m1,hv_im_m1"
        );
    }
    let events: Value = serde_json::from_str(include_str!(
        "../benchmarks/oracle/two_loop/amplitude_points.json"
    ))?;
    let q = |s: &Value| -> Check<f64> {
        Ok(s.as_str()
            .ok_or("invalid rational")?
            .parse::<rug::Rational>()?
            .to_f64())
    };
    for i in 1..=4 {
        let label = format!("chen{i}");
        let v = &events["points"][&label];
        let x = v["native_chart"]
            .as_array()
            .ok_or("missing Chen chart")?
            .iter()
            .map(q)
            .collect::<Check<Vec<_>>>()?
            .try_into()
            .unwrap();
        let p = PhaseSpacePoint::from_invariants(
            x,
            1.,
            q(&v["higgs_mass_squared_over_mt_squared"])?.sqrt(),
            Orientation::Negative,
        )?;
        from_lower(
            &label,
            &p,
            include_str!("../benchmarks/oracle/two_loop/chen_gg_one_loop.csv"),
            inclusive,
        )?;
    }
    let boosts: Value = serde_json::from_str(include_str!(
        "../benchmarks/oracle/two_loop_gg/boosted_born.json"
    ))?;
    for v in boosts["events"].as_array().ok_or("missing Wang events")? {
        let raw: [[f64; 4]; 5] = serde_json::from_value(v["momenta_E_px_py_pz_GeV"].clone())?;
        let mt = v["mt_GeV"].as_f64().ok_or("missing top mass")?;
        let mh = v["mH_GeV"].as_f64().ok_or("missing Higgs mass")?;
        let p = PhaseSpacePoint::new(raw.map(|v| v.map(|e| e / mt)), 1., mh / mt)?;
        from_lower(
            v["point"].as_str().ok_or("missing Wang label")?,
            &p,
            include_str!("../benchmarks/oracle/two_loop_gg/boosted_gg_one_loop.csv"),
            inclusive,
        )?;
    }
    if let Some(path) = args.next().map(PathBuf::from) {
        let p = published_anchor()?;
        let process = VirtualProcess::new(Channel::Gg)?;
        let w = process.project_at(&p, 1)?;
        let source =
            PublishedBoundary::load(&path, w.master_order(), w.highest_master_power_needed())?;
        for r in SCALES {
            let full = w.assemble_supplied(
                &source.point,
                &source.masters,
                &source.ordered,
                "Buccioni ancillary 82 raw masters",
                p.top_mass().powi(2) * r * r,
            )?;
            output(
                "authors",
                r,
                &full_gluon_poles_from_amplitude(&p, &full, None)?,
                inclusive,
            );
        }
    }
    Ok(())
}
