//! Assemble the hard coefficient from independently masked MadLoop heavy
//! currents and direct COLLIER light tensor coefficients.
use super::{
    coefficients::{ZERO, norm},
    collier_check::Collier,
    full_comparison, public,
};
use pp_tth::{
    amplitude::{C64, GG_COLOUR_GRAM, GgBorn, colour_inner_product},
    two_loop::closed_higgs_three_gluon::{
        axial_polarizations,
        massless_triangle::{MasslessTriangle, Vector, add, diff, dot, scale},
        virtualities,
    },
};
use serde_json::{Value, json};
use std::{array, collections::BTreeMap, f64::consts::PI, path::Path};
type Rows = BTreeMap<(String, String, String), C64>;
fn input(path: &Path) -> Result<Rows, String> {
    let csv = std::fs::read_to_string(path).map_err(|e| e.to_string())?;
    let mut lines = csv.lines();
    let header: Vec<_> = lines
        .next()
        .ok_or("empty massive-current control")?
        .split(',')
        .collect();
    let get = |alts: &[&str]| {
        header
            .iter()
            .position(|n| alts.contains(n))
            .ok_or_else(|| format!("missing {} in massive-current mask", alts[0]))
    };
    let [p, h, c, r, i] = [
        get(&["point"])?,
        get(&["helicity"])?,
        get(&["class"])?,
        get(&["antisymmetric_re"])?,
        get(&["antisymmetric_im"])?,
    ];
    let mut out = Rows::new();
    for line in lines {
        let v: Vec<_> = line.split(',').collect();
        if v.len() != header.len() {
            return Err("invalid mask width".into());
        }
        let parse = |k: usize| v[k].parse::<f64>().map_err(|e| e.to_string());
        if out
            .insert(
                (v[p].into(), v[c].into(), v[h].into()),
                C64::new(parse(r)?, parse(i)?),
            )
            .is_some()
        {
            return Err("duplicate mask row".into());
        }
    }
    Ok(out)
}
fn transfer(
    born: &GgBorn,
    a: usize,
    angles: [f64; 4],
    p: &[Vector; 5],
    waves: &[[Vector; 2]; 2],
    name: &str,
    measured: &[C64; 16],
) -> Result<([C64; 16], f64), String> {
    let b = 1 - a;
    let r = diff(&p[4], &p[a]);
    let tensor = Collier::new(name, 2 + a, angles[2 + a], angles[0])?;
    let tree = MasslessTriangle::new(p[b], r, angles[2 + a], angles[0])?;
    let current = born
        .top_vector_currents()?
        .map(|j| j.map(|v| v / born.top_mass));
    let mut born_tree = [ZERO; 16];
    let mut born_vertex = [ZERO; 16];
    for (h, state) in born.helicities.iter().enumerate() {
        let e = [waves[0][h >> 3], waves[1][(h >> 2) & 1]];
        let heavy = diff(&scale(&p[a], dot(&e[a], &r)), &scale(&e[a], dot(&p[a], &r)));
        let ext = [heavy, e[b], current[h]];
        let [left, right] = state.amplitudes;
        let one = C64::new(1., 0.);
        let k =
            colour_inner_product(&[left, right, ZERO], &GG_COLOUR_GRAM, &[one, -one, ZERO]) * 2.;
        born_tree[h] = k * tree.tree(&ext);
        born_vertex[h] = k * tensor.integrated(&ext, p[b], r)[2];
    }
    let norm2 = born_tree.iter().map(|v| v.norm_squared()).sum::<f64>();
    if norm2 < 1e-25 {
        return Err("no finite heavy transfer reference".into());
    }
    let f = (0..16).fold(ZERO, |v, i| v + born_tree[i].conj() * measured[i]) / norm2;
    let max = measured.iter().map(|&z| norm(z)).fold(0., f64::max);
    let residual = (0..16)
        .map(|i| norm(f * born_tree[i] - measured[i]) / max)
        .fold(0., f64::max);
    if residual > 2e-7 {
        return Err(format!(
            "masked transfer form factor {name}/R{} disagrees across helicities by {residual:e}",
            a + 1
        ));
    }
    Ok((born_vertex.map(|z| f * z), residual))
}
fn schannel(name: &str, s: f64, p: &[Vector; 5], waves: &[[Vector; 2]; 2]) -> Result<C64, String> {
    let q = add(&p[0], &p[1]);
    let a = diff(&p[0], &p[1]);
    let tensor = Collier::new(name, 1, s, 0.)?;
    let tree = MasslessTriangle::new(p[0], q, s, 0.)?;
    let mut norm2 = 0.;
    let mut numerator = ZERO;
    for b in &waves[0] {
        for c in &waves[1] {
            let ext = [a, *b, *c];
            let m = tree.tree(&ext);
            numerator += m.conj() * tensor.integrated(&ext, p[0], q)[2];
            norm2 += m.norm_squared();
        }
    }
    if norm2 == 0. {
        return Err("two-gluon tree contraction vanishes".into());
    }
    Ok(numerator / norm2)
}
pub(super) fn verify(path: &Path) -> Result<Value, String> {
    let masks = input(path)?;
    let native = public::reference()?;
    let mut events = full_comparison::physical_events()?;
    events.push(("authors".into(), full_comparison::published_event()?.1));
    let mut output = Vec::new();
    for (name, point) in events {
        let started = std::time::Instant::now();
        let born = GgBorn::from_point(&point)?;
        let p = point
            .momenta()
            .map(|v| v.map(|x| C64::new(x / born.top_mass, 0.)));
        let waves = axial_polarizations(&point)?;
        let angles = virtualities(&born);
        let vacuum = angles.map(|x| {
            C64::new(5. / 3. - x.abs().ln(), if x > 0. { PI } else { 0. })
                * (-0.5 / (12. * PI * PI))
        });
        let class = [
            "Box",
            "TriangleS",
            "TriangleR1",
            "TriangleR2",
            "ComptonR1",
            "ComptonR2",
        ];
        let labels: [String; 16] = array::from_fn(|h| {
            born.helicities[h]
                .helicities
                .map(|v| if v < 0 { '-' } else { '+' })
                .into_iter()
                .collect()
        });
        let mut measured = [[ZERO; 16]; 6];
        for (i, group) in class.iter().enumerate() {
            for h in 0..16 {
                let key = (name.clone(), (*group).into(), labels[h].clone());
                measured[i][h] = *masks
                    .get(&key)
                    .ok_or_else(|| format!("missing masked current {key:?}"))?;
            }
        }
        let s = schannel(&name, angles[1], &p, &waves)?;
        let (r1, fit1) = transfer(&born, 0, angles, &p, &waves, &name, &measured[2])?;
        let (r2, fit2) = transfer(&born, 1, angles, &p, &waves, &name, &measured[3])?;
        let [k, v, t, u] = vacuum;
        let weights = [k, k + v + s, k + t, k + u, t, u];
        let mut rows = Vec::new();
        let mut ext_sum = ZERO;
        let mut heavy_sum = ZERO;
        let mut box_sum = ZERO;
        let mut heavy_reference_error = 0_f64;
        let (mut abs, mut relative, mut over_born) = (0_f64, 0_f64, 0_f64);
        for h in 0..=16 {
            let label = if h < 16 { &labels[h] } else { "sum" };
            let reference = native[&(name.clone(), label.to_owned())]["hard_finite"];
            let independent = if h < 16 {
                let v = (0..6).fold(r1[h] + r2[h], |acc, c| acc + weights[c] * measured[c][h]);
                ext_sum += v;
                v
            } else {
                ext_sum
            };
            let born_scale = if h < 16 {
                born.helicities[h].colour_sum
            } else {
                born.spin_colour_sum
            };
            let (heavy, boxes) = if h < 16 {
                let m = measured.iter().map(|g| g[h]).fold(ZERO, |v, w| v + w);
                heavy_sum += m;
                box_sum += measured[0][h];
                (m, measured[0][h])
            } else {
                (heavy_sum, box_sum)
            };
            for (key, v) in [("one_loop_finite", heavy), ("box_finite", boxes)] {
                let source = native[&(name.clone(), label.to_owned())][key];
                let err = norm(v - source);
                if err > 2e-7 * norm(source).max(1e-12 * born_scale) {
                    return Err(format!(
                        "closed-top mask on {name}/{label}/{key} disagrees by {err:e}"
                    ));
                }
                heavy_reference_error = heavy_reference_error.max(err);
            }
            let err = norm(independent - reference);
            let scale = norm(reference).max(1e-12 * born_scale);
            if err > 2e-7 * scale {
                return Err(format!(
                    "independent mixed hard mismatch {name}/{label}: native {reference:?}, MadLoop x COLLIER {independent:?}"
                ));
            }
            abs = abs.max(err);
            relative = relative.max(err / scale);
            over_born = over_born.max(err / born_scale);
            rows.push(json!({"helicity":label,"external_hard_finite":independent,"native_hard_finite":reference,
                "difference":independent-reference,"absolute_error":err}));
        }
        output.push(json!({"point":name,"maximum_absolute":abs,"maximum_relative_above_floor":relative,
            "reference_floor_times_row_born":1e-12,"maximum_over_row_born":over_born,"transfer_form_factor_relative_residuals":[fit1,fit2],
            "maximum_massive_box_or_full_reference_absolute_difference":heavy_reference_error,
            "seconds":started.elapsed().as_secs_f64(),"signed_external_spin_sum":ext_sum,"rows":rows}));
    }
    Ok(json!(output))
}
