//! Complete n_l n_h mixed gluon-fusion hard function from the open- and
//! closed-top-line Higgs attachments in a common helicity and colour basis.
#[path = "support/closed_higgs_compton.rs"]
mod compton_scalars;
#[path = "support/amplitude_points.rs"]
mod controls;
#[path = "support/closed_top_integrals.rs"]
mod integrals;
#[path = "support/massless_bubble.rs"]
mod massless_bubble;
use controls::{Result, Row, events, read_csv};
use pp_tth::amplitude::{C64, GG_COLOUR_GRAM, GgBorn, colour_inner_product};
use pp_tth::two_loop::double_polarization::MixedFermionProjection;
use serde::Deserialize;
use serde_json::{Value, json};
use std::{collections::BTreeSet, f64::consts::PI, fs::File};

const ZERO: C64 = C64 { re: 0., im: 0. };
const LOOP: f64 = 1. / (16. * PI * PI);
const C_LIGHT: f64 = (2. / 3.) * LOOP;

#[derive(Deserialize)]
struct ClosedCommutatorRow {
    helicity: [i8; 4],
    born: f64,
    hard_finite_amplitude: C64,
    hard_finite_interference: C64,
    one_loop_finite_interference: C64,
}
#[derive(Deserialize)]
struct ClosedCommutatorEvent {
    point: String,
    born: f64,
    mu_gev: f64,
    hard_finite_signed_interference: C64,
    one_loop_finite_interference: C64,
    helicities: Vec<ClosedCommutatorRow>,
}
fn assert_close(actual: C64, expected: C64, scale: f64, label: &str) -> Result<f64> {
    let error = (actual - expected).norm_squared().sqrt();
    if !error.is_finite() || error > 3e-10 * scale + 1e-23 {
        return Err(format!(
            "{label} calculated {actual:?}, reference {expected:?}, scale {scale}"
        )
        .into());
    }
    Ok(error)
}
fn reference(rows: &[Row], name: &str, spin: &str, prefix: &str) -> Result<C64> {
    let r = rows
        .iter()
        .find(|r| r["point"] == name && r["helicity"] == spin)
        .ok_or("missing MadLoop mixed-colour helicity")?;
    Ok(C64::new(
        r[&format!("{prefix}_re")].parse()?,
        r[&format!("{prefix}_im")].parse()?,
    ))
}
fn verify_parents() -> Result<Value> {
    let table: Value =
        serde_json::from_str(include_str!("../benchmarks/two-loop-gg-mixed-parents.json"))?;
    let mut ids = BTreeSet::new();
    let mut open = BTreeSet::new();
    let mut closed = BTreeSet::new();
    let mut compton = BTreeSet::new();
    let mut classes = std::collections::BTreeMap::new();
    for row in table["parents"]
        .as_array()
        .ok_or("no mixed native parents")?
    {
        let id = row["id"].as_str().ok_or("no native hash")?;
        if !ids.insert(id) {
            return Err("duplicate native mixed parent".into());
        }
        if row["higgs_fermion_line"] == "open_top" {
            open.insert(id);
            *classes
                .entry(
                    row["class"]
                        .as_str()
                        .ok_or("missing open-H class")?
                        .to_owned(),
                )
                .or_insert(0_usize) += 1;
        } else if row["higgs_fermion_line"] == "closed_top" {
            closed.insert(id);
            let current = &row["massive_current"];
            let class = format!(
                "{}:{}",
                current["parent"]
                    .as_str()
                    .ok_or("missing closed-H parent")?,
                current["light_insertion"]
                    .as_str()
                    .ok_or("missing light insertion")?
            );
            *classes.entry(class).or_insert(0) += 1;
        } else {
            return Err("unknown physical Higgs attachment".into());
        }
        if row["class"]
            .as_str()
            .unwrap_or("")
            .to_lowercase()
            .contains("compton")
        {
            compton.insert(id);
        }
    }
    if (ids.len(), open.len(), closed.len(), compton.len()) != (50, 12, 38, 8)
        || !open.is_disjoint(&closed)
        || !compton.is_subset(&closed)
    {
        return Err(format!(
            "wrong mixed partition: {} {} {} {}",
            ids.len(),
            open.len(),
            closed.len(),
            compton.len()
        )
        .into());
    }
    for (class, n) in [
        ("open_H_double_bubble", 4),
        ("open_H_light_triangle_heavy_bubble", 4),
        ("open_H_heavy_triangle_light_bubble", 4),
        ("Compton:vacuum", 8),
        ("Box:vacuum", 6),
        ("Triangle:vacuum", 12),
        ("Triangle:proper_triangle", 12),
    ] {
        if classes.get(class) != Some(&n) {
            return Err(format!("incorrect native mixed multiplicity for {class}").into());
        }
    }
    let one = C64::new(1., 0.);
    if colour_inner_product(&[one, one, ZERO], &GG_COLOUR_GRAM, &[one, -one, ZERO]) != ZERO {
        return Err("symmetric and antisymmetric SU(3) colours overlap".into());
    }
    Ok(
        json!({"native_manifest":"benchmarks/two-loop-gg-mixed-parents.json","unique_graphs":50,"open_H":12,"closed_H":38,"closed_H_with_both_colour_components":8,"native_class_multiplicities":classes,
        "colour":"Open-H and all closed-H parents contribute to [Ta,Tb]. Eight of those closed-H parents also contribute to {Ta,Tb}. The two projectors are orthogonal under the SU(3) colour Gram matrix."}),
    )
}

#[path = "two_loop_mixed_gg/chen.rs"]
mod chen;
#[allow(dead_code)]
#[path = "support/full_comparison.rs"]
mod full_comparison;
#[path = "two_loop_mixed_gg/native.rs"]
mod native;
#[allow(dead_code)]
#[path = "support/ordered_scalar_bank.rs"]
mod ordered_scalar_bank;

fn cdr_projection(
    name: &str,
    mt: f64,
    mixed: &pp_tth::two_loop::double_polarization::complete_gg::GgMixedFermions,
) -> Result<Option<Value>> {
    let source = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("benchmarks/renormalization/closed-higgs-commutator-cdr.json");
    if !source.is_file() {
        return Ok(None);
    }
    let table: Value = serde_json::from_reader(File::open(source)?)?;
    let events = table["events"]
        .as_array()
        .ok_or("missing external spin measurement rows")?;
    let Some(r) = events.iter().find(|v| v["event"] == name) else {
        return Ok(None);
    };
    let source_mt = r["top_mass"]
        .as_f64()
        .ok_or("missing external spin top mass")?;
    if (mt - source_mt).abs() > 5e-10 * mt {
        return Err("different mass in the external spin source".into());
    }
    let comm: C64 = serde_json::from_value(r["cdr_minus_hv_one_loop_epsilon_one_unit_gs"].clone())?;
    let cdr = mixed.cdr_spin_sum(comm)?;
    if cdr.hard_finite != mixed.spin_colour_sum.hard_finite {
        return Err("nonfinite minimal hard spin subtraction".into());
    }
    let full_heavy =
        comm + mixed.evanescent.open_higgs_heavy + mixed.evanescent.symmetric_closed_higgs_heavy;
    let error = r["cdr_minus_hv_one_loop_epsilon_one_unit_gs_scalar_error"]
        .as_f64()
        .map(|v| mixed.cdr_scalar_error(v))
        .transpose()?;
    Ok(Some(
        json!({"source":"benchmarks/renormalization/closed-higgs-commutator-cdr.json",
        "closed_H_commutator_extra_spin":comm,"total_one_loop_heavy_extra_spin":full_heavy,"spin_sum":cdr,"scalar_absolute_errors":error}),
    ))
}

fn published_pole() -> Result<Value> {
    let chen_poles = read_csv("oracle/two_loop_gg/chen_poles.csv")?;
    let chen = chen_poles
        .iter()
        .find(|r| r["point"] == "chen1" && r["epsilon_power"] == "-1")
        .ok_or("missing published gg mixed single")?;
    let h1 = read_csv("oracle/two_loop_gg/chen_closed_top_one_loop.csv")?;
    let h1 = h1
        .iter()
        .find(|r| r["point"] == "chen1" && r["helicity"] == "sum")
        .ok_or("missing Chen closed-heavy control")?;
    let prediction = h1["ren_re_0"].parse::<f64>()? * C_LIGHT / LOOP.powi(2);
    let published = chen["nl_nh"].parse::<f64>()?;
    let rounding = chen["rounding_nl_nh"].parse::<f64>()?;
    if (prediction - published).abs() > rounding {
        return Err("Chen mixed simple pole normalization".into());
    }
    Ok(
        json!({"point":"Chen1","source":"benchmarks/oracle/two_loop_gg/chen_poles.csv",
            "comparison":"Chen et al. tabulate the real spin- and colour-summed UV single in the six-flavour coupling. At μ=m_t the mixed n_l n_h single equals the decoupled five-flavour single; both equal the light infrared residue times the one-loop closed-top finite amplitude.",
            "alpha_s_over_4pi_stripped_MadLoop_times_IR_residue":prediction,"published":published,"published_rounding":rounding}),
    )
}
fn main() -> Result<()> {
    if std::env::args_os().nth(1).is_some_and(|s| s == "--chen1") {
        let p = MixedFermionProjection::prepare()?;
        let parents = pp_tth::two_loop::closed_higgs_three_gluon::ClosedHiggsParents::native()?;
        let manifest: Value =
            serde_json::from_str(include_str!("../benchmarks/master-bank-keys.json"))?;
        let keys: Vec<pp_tth::families::ScalarSector> =
            serde_json::from_value(manifest["gg"].clone())?;
        println!(
            "{}",
            serde_json::to_string_pretty(&chen::run(&p, &parents, &keys)?)?
        );
        return Ok(());
    }
    if std::env::args_os().nth(1).is_none_or(|s| s == "--native") {
        return native::run();
    }
    let filename = std::env::args_os()
        .nth(1)
        .ok_or("supply the verified five-event closed-H commutator JSON")?;
    let closed: Vec<ClosedCommutatorEvent> = serde_json::from_reader(File::open(filename)?)?;
    let parents = verify_parents()?;
    let madloop = read_csv("oracle/two_loop_gg/closed_higgs_colours.csv")?;
    let projection = MixedFermionProjection::prepare()?;
    let mut out = Vec::new();
    for e in events()?.into_iter().filter(|e| e.paper.is_none()) {
        let born = GgBorn::from_point(&e.point)?;
        let s = born.s_hat / born.top_mass.powi(2);
        let mu2 = born.top_mass.powi(2);
        let h = (e.point.higgs_mass() / born.top_mass).powi(2);
        let comm = closed
            .iter()
            .find(|r| r.point == e.name)
            .ok_or("missing closed-H commutator event")?;
        if comm.mu_gev != born.top_mass || comm.helicities.len() != 16 {
            return Err("closed-H scale or spin count mismatch".into());
        }
        assert_close(
            C64::new(comm.born, 0.),
            C64::new(born.spin_colour_sum, 0.),
            born.spin_colour_sum,
            "Born event",
        )?;
        let light = massless_bubble::light_bubble(s);
        let massive = integrals::massive_gg(s)?;
        let (triangles, _) =
            compton_scalars::scalar_input(born.closed_higgs_gluon_virtualities(), h)?;
        let open = projection.gg_open_line(&born, &light, &massive, mu2, 1)?;
        let sym = projection.gg_closed_higgs_symmetric(&born, &light, &triangles, mu2, 1)?;
        let currents = born.closed_higgs_compton_currents()?;
        let mut rows = Vec::new();
        let mut hard_sum = ZERO;
        let mut pole_sum = ZERO;
        let mut heavy_sum = ZERO;
        let mut cm_hard_sum = ZERO;
        let mut cm_heavy_sum = ZERO;
        let mut max = 0.0_f64;
        for (i, tree) in born.helicities.iter().enumerate() {
            let r = &comm.helicities[i];
            if r.helicity != tree.helicities {
                return Err("closed-H helicity order mismatch".into());
            }
            let spin: String = r
                .helicity
                .iter()
                .map(|h| if *h == 1 { '+' } else { '-' })
                .collect();
            let tree_colour = [tree.amplitudes[0], tree.amplitudes[1], ZERO];
            let overlap =
                |v: [C64; 3]| colour_inner_product(&tree_colour, &GG_COLOUR_GRAM, &v) * 2.;
            assert_close(
                C64::new(r.born, 0.),
                C64::new(tree.colour_sum, 0.),
                born.spin_colour_sum,
                "fixed Born",
            )?;
            let oa = open.hard_ms.helicity_amplitudes[i][4];
            let sa = sym.hard_ms.helicity_amplitudes[i][4];
            let ca = r.hard_finite_amplitude;
            let ordered = [sa + oa + ca, sa - oa - ca, ZERO];
            let hard = overlap(ordered);
            let rs = [sa, sa, ZERO];
            let ro = [oa, -oa, ZERO];
            let rc = [ca, -ca, ZERO];
            assert_close(
                overlap(rc),
                r.hard_finite_interference,
                born.spin_colour_sum,
                "closed-H hard colour/phase",
            )?;
            assert_close(
                hard,
                overlap(rs) + overlap(ro) + overlap(rc),
                born.spin_colour_sum,
                "full ordered decomposition",
            )?;
            let oh = open.one_loop_heavy_open_weight[1] * tree.light_quark_current;
            let sh = sym.one_loop_heavy_weights_per_beam[1][0] * currents[i][0]
                + sym.one_loop_heavy_weights_per_beam[1][1] * currents[i][1];
            let heavy = overlap([sh + oh, sh - oh, ZERO]) + r.one_loop_finite_interference;
            let physical_reference = reference(&madloop, &e.name, &spin, "finite_all_closed_top")?;
            max = max.max(assert_close(
                heavy,
                physical_reference,
                born.spin_colour_sum,
                "complete H1 MadLoop",
            )?);
            let single = open.uv_renormalized.helicity_interferences[i][3]
                + sym.uv_renormalized.helicity_interferences[i][3]
                + r.one_loop_finite_interference * C_LIGHT;
            for n in 0..4 {
                assert_close(
                    open.hard_ms.helicity_interferences[i][n]
                        + sym.hard_ms.helicity_interferences[i][n],
                    ZERO,
                    born.spin_colour_sum,
                    "hard cancellation",
                )?;
                if n < 3 {
                    assert_close(
                        open.uv_renormalized.helicity_interferences[i][n]
                            + sym.uv_renormalized.helicity_interferences[i][n],
                        ZERO,
                        born.spin_colour_sum,
                        "higher mixed poles",
                    )?;
                }
            }
            max = max.max(assert_close(
                single,
                physical_reference * C_LIGHT,
                born.spin_colour_sum,
                "full mixed single pole",
            )?);
            rows.push(json!({"helicity":tree.helicities,"born":tree.colour_sum,"hard_finite_ordered":ordered,"hard_signed_interference":hard,
                "open_H_hard":overlap(ro),"closed_H_symmetric_hard":overlap(rs),"closed_H_commutator_hard":overlap(rc),
                "uv_ren_single_signed_interference":single,"one_loop_heavy_signed_interference":heavy}));
            hard_sum += hard;
            pole_sum += single;
            heavy_sum += heavy;
            cm_hard_sum += r.hard_finite_interference;
            cm_heavy_sum += r.one_loop_finite_interference;
        }
        assert_close(
            cm_hard_sum,
            comm.hard_finite_signed_interference,
            born.spin_colour_sum,
            "closed-H hard sum",
        )?;
        assert_close(
            cm_heavy_sum,
            comm.one_loop_finite_interference,
            born.spin_colour_sum,
            "closed-H H1 sum",
        )?;
        assert_close(
            pole_sum,
            reference(&madloop, &e.name, "sum", "finite_all_closed_top")? * C_LIGHT,
            born.spin_colour_sum,
            "summed MadLoop pole",
        )?;
        out.push(json!({"point":e.name,"kinematics":e.point.momenta(),"mu_squared_GeV2":mu2,"s_GeV2":born.s_hat,"born":born.spin_colour_sum,
            "hard_finite":hard_sum,"hard_finite_physical_five":hard_sum*5.,"uv_ren_single":pole_sum,"uv_ren_single_physical_five":pole_sum*5.,
            "full_one_loop_heavy":heavy_sum,"maximum_MadLoop_absolute_error":max,"helicities":rows}));
    }
    println!(
        "{}",
        serde_json::to_string_pretty(&json!({
            "scope":"complete two-loop n_l n_h minimal hard gg coefficient through finite and five-flavour UV simple pole including both signs of the complex interference",
            "normalization":"unit gs and Htt, n_l=n_h=1 unless labelled physical five, no spin/colour averaging, 2<Born|M>. The first two amplitudes multiply TaTb and TbTa, with third independent singlet zero.",
            "spin":"Four-dimensional physical helicities. The finite minimal hard coefficient is the same after CDR spin summation because the subtracted amplitude is finite for each polarization.",
            "subtraction":"top-decoupled five-flavour coupling, on-shell top, minimal amplitude-level IR subtraction. Full mixed infrared residue c_l H_h^(1) with c_l=4T_F/(3·16π²).",
            "parents":parents,
            "published_single_pole":published_pole()?,
            "points":out
        }))?
    );
    Ok(())
}
