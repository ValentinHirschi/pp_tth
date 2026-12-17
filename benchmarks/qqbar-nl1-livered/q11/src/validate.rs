// separately callable validation / diagnostic route (never used for the contract output).
//
//  * fit cross-check: odd D set {4,5,6,7}+8 (production) vs even D set {4,6,8,10}+12 (circle route), all three rows
//  * route cross-check per word: fast Taylor route vs circle route (K=64, radii .15/.30) and derivative
//    route on the same Gauss grid (projected S4 row, plus Ward and E rows); non-vacuous zero orders from the circle
//  * Ward sign gates (Abelian + on-shell mass insertion; C_A part alone) from the Taylor Ward row, with single-member
//    drop mutants per order (an order is non-vacuous only if every single-member drop fails the gate)
//  * E = extra-index continuation as an isolated diagnostic; forced S4+E projection mutant (never used for output)
//  * explicit external-spin reference (Dirac-representation spinors, 16 helicities) for the light tensor and Born norm;
//    P(gamma_extra) = 0 for the even representations
//  * wrong-index (D045<->D048 label swap) and wrong-sheet (lam -> -lam, D148) mutants

fn spin_reference(e: &Event) -> Value {
    let (g4, _) = dirac4();
    let g: Vec<M4> = g4.iter().map(m4_of).collect();
    let met = [1.0, -1.0, -1.0, -1.0];
    let (p1, p2, pt, pb) = (e.mom[0], e.mom[1], e.mom[2], e.mom[3]);
    let kn = kin(e);
    // Pauli sigma.p
    let sigp = |p: &[f64; 4]| -> [[C; 2]; 2] { [[cx(p[3], 0.0), cx(p[1], -p[2])], [cx(p[1], p[2]), cx(-p[3], 0.0)]] };
    let chi = [[ONE, Z], [Z, ONE]];
    let u_sp = |p: &[f64; 4], m: f64, s: usize| -> [C; 4] {
        let a = (p[0] + m).sqrt();
        let sp = sigp(p);
        let c = chi[s];
        let lo = [sp[0][0] * c[0] + sp[0][1] * c[1], sp[1][0] * c[0] + sp[1][1] * c[1]];
        [c[0] * a, c[1] * a, lo[0] / a, lo[1] / a]
    };
    let v_sp = |p: &[f64; 4], m: f64, s: usize| -> [C; 4] {
        let a = (p[0] + m).sqrt();
        let sp = sigp(p);
        let c = chi[s];
        let up = [sp[0][0] * c[0] + sp[0][1] * c[1], sp[1][0] * c[0] + sp[1][1] * c[1]];
        [up[0] / a, up[1] / a, c[0] * a, c[1] * a]
    };
    let bar = |x: &[C; 4]| -> [C; 4] { [x[0].conj(), x[1].conj(), -x[2].conj(), -x[3].conj()] }; // x^dagger gamma0
    let mv = |m: &M4, x: &[C; 4]| -> [C; 4] {
        let mut r = [Z; 4];
        for i in 0..4 {
            for j in 0..4 {
                r[i] += m[i][j] * x[j];
            }
        }
        r
    };
    let dotc = |a: &[C; 4], b: &[C; 4]| -> C { (0..4).fold(Z, |s, i| s + a[i] * b[i]) };
    // spin sums vs slash
    let slash = |p: &[f64; 4]| m4slash(&g, p);
    let mut ss = 0.0f64;
    for (p, m, isu) in [(&p1, 0.0, true), (&p2, 0.0, false), (&pt, 1.0, true), (&pb, 1.0, false)] {
        let mut acc = [[Z; 4]; 4];
        for s in 0..2 {
            let x = if isu { u_sp(p, m, s) } else { v_sp(p, m, s) };
            let xb = bar(&x);
            for i in 0..4 {
                for j in 0..4 {
                    acc[i][j] += x[i] * xb[j];
                }
            }
        }
        let mut refm = slash(p);
        for i in 0..4 {
            refm[i][i] += cx(if isu { m } else { -m }, 0.0);
        }
        for i in 0..4 {
            for j in 0..4 {
                ss = ss.max(cabs(acc[i][j] - refm[i][j]));
            }
        }
    }
    // light tensor
    let p12 = mdot(&p1, &p2);
    let mut lmax = 0.0f64;
    let mut ldiff = 0.0f64;
    let mut jcur = vec![[Z; 4]; 4]; // [s1*2+s2][a] upper index
    for s1 in 0..2 {
        for s2 in 0..2 {
            let u1 = u_sp(&p1, 0.0, s1);
            let v2b = bar(&v_sp(&p2, 0.0, s2));
            for a in 0..4 {
                jcur[s1 * 2 + s2][a] = dotc(&v2b, &mv(&g[a], &u1));
            }
        }
    }
    for a in 0..4 {
        for b in 0..4 {
            let l: C = (0..4).fold(Z, |s, h| s + jcur[h][a] * jcur[h][b].conj());
            let refl = 4.0 * (p2[a] * p1[b] + p1[a] * p2[b] - if a == b { p12 * met[a] } else { 0.0 });
            lmax = lmax.max(refl.abs());
            ldiff = ldiff.max(cabs(l - cx(refl, 0.0)));
        }
    }
    // Born: Gamma_B^nu (same vertex rule as kin), helicity sum of |j_mu T^mu|^2
    let id = m4id();
    let prop4 = |p: &[f64; 4]| m4scale(&m4add(&m4slash(&g, p), &id), I);
    let mut gb = vec![];
    for nu in 0..4 {
        let t1 = m4scale(&m4mul(&prop4(&kn.b), &g[nu]), cx(kn.ib2, 0.0) * (-I) * I);
        let t2 = m4scale(&m4mul(&g[nu], &prop4(&kn.d)), cx(kn.id2, 0.0) * I * (-I));
        gb.push(m4add(&t1, &t2));
    }
    let mut hsum = 0.0f64;
    for h in 0..4 {
        for s3 in 0..2 {
            for s4 in 0..2 {
                let ub = bar(&u_sp(&pt, 1.0, s3));
                let v4 = v_sp(&pb, 1.0, s4);
                let mut amp = Z;
                for mu in 0..4 {
                    let t = dotc(&ub, &mv(&gb[mu], &v4));
                    amp += jcur[h][mu] * met[mu] * t;
                }
                hsum += amp.norm_squared();
            }
        }
    }
    // P(gamma_extra) = tr_extra/d_extra for even representations; P(gamma_a gamma_a) for contrast
    let mut pg = vec![];
    for d in [6usize, 8, 10, 12] {
        let cl = cliff(d);
        let mut worst = 0.0f64;
        let mut pair = 0.0f64;
        for mu in 4..d {
            for a in 0..4 {
                for b in 0..4 {
                    let mut s = Z;
                    let mut s2 = Z;
                    for ee in 0..cl.de {
                        let mut v = vec![Z; cl.n];
                        v[b * cl.de + ee] = ONE;
                        let w = cl.gam(mu, &v);
                        s += w[a * cl.de + ee];
                        let w2 = cl.gam(mu, &w);
                        s2 += w2[a * cl.de + ee];
                    }
                    worst = worst.max(cabs(s) / cl.de as f64);
                    pair = pair.max(cabs(s2) / cl.de as f64);
                }
            }
        }
        pg.push(json!({"D": d, "max_abs_P_gamma_extra": worst, "max_abs_P_gamma_extra_squared": pair}));
    }
    let born_rel = (hsum - kn.born_norm).abs() / kn.born_norm.abs();
    let pass = ss < 1e-12 * 64.0 && ldiff <= 1e-12 * lmax && born_rel < 1e-12 && pg.iter().all(|x| x["max_abs_P_gamma_extra"].as_f64().unwrap() == 0.0);
    json!({"pass": pass, "spin_sum_vs_slash_max_abs": ss, "light_tensor_max_abs_diff": ldiff, "light_tensor_scale": lmax,
        "born_helicity_sum_16": hsum, "born_trace_norm": kn.born_norm, "born_rel_diff": born_rel, "P_gamma_extra": pg,
        "note": "explicit Dirac-representation spinors, 4 light x 4 top helicities; light current 4-dim; odd D representations are not used for P (d_extra = 1), only for the D-polynomial interpolation (cross-checked against even D)"})
}

fn max_rel_fit(a: &Fit, b: &Fit, rows: usize) -> f64 {
    let mut worst = 0.0f64;
    for r in 0..rows {
        let mut sc = 1e-300f64;
        for p in 0..a.a0[r].len() {
            for x in &a.a0[r][p] {
                sc = sc.max(cabs(*x));
            }
        }
        for p in 0..a.a0[r].len() {
            for (x, y) in a.a0[r][p].iter().zip(&b.a0[r][p]) {
                worst = worst.max(cabs(*x - *y) / sc);
            }
            for (x, y) in a.a2[r][p].iter().zip(&b.a2[r][p]) {
                worst = worst.max(cabs(*x - *y) / sc);
            }
        }
    }
    worst
}

/// separately callable validation route on one event (diagnostic grid nq, circle-route lam)
pub fn validate(input: &str, nq: usize) -> Result<Value, String> {
    if !(8..=200).contains(&nq) {
        return Err("nq out of range".into());
    }
    bound_input(input)?;
    let input = input.to_string();
    isolated(move || validate_inner(&input, nq))
}
fn validate_inner(input: &str, nq: usize) -> Result<Value, String> {
    let t_all = Instant::now();
    let ev = parse_event(input)?;
    let (e, _) = build_event(&ev)?;
    let kn = kin(&e);
    let wds = words();
    let lam = 2.5;
    let pw = 3;
    let rads = [0.15, 0.30];
    let kk = 64;
    let eps = circle(&rads, kk);
    let yac = sh_dot_exact(&e, &SA, &SC);
    let y_ac = ((ri(1) + ri(1) - (ri(1) + ri(1) - yac * ri(2))) * qr("1/2")).to_f64();
    let c0_circ = c0ir(y_ac, 4 * nq, lam, &eps, 7);
    let c0_t = c0ir(y_ac, 4 * nq, lam, &[], NT).1;
    let mut per = vec![];
    let mut ser: std::collections::BTreeMap<&str, Vec<[C; NR]>> = Default::default();
    let mut colour: std::collections::BTreeMap<&str, C> = Default::default();
    let mut worst_route = 0.0f64;
    let mut worst_fit = 0.0f64;
    let mut worst_zero = 0.0f64;
    for wd in &wds {
        let t0 = Instant::now();
        let sub = wd.sub.is_some();
        let fe = fit_word_e(&e, &kn, wd, wd.kind, &[4, 6, 8, 10], 12, sub, true);
        let t_even = t0.elapsed().as_secs_f64();
        let t1 = Instant::now();
        let fo = fit_word_e(&e, &kn, wd, wd.kind, &[4, 5, 6, 7], 8, sub, true);
        let t_odd = t1.elapsed().as_secs_f64();
        let fit_rel = max_rel_fit(&fe, &fo, NR);
        worst_fit = worst_fit.max(fit_rel);
        let secs = sectors_for(&yexact(&e, &wd.props));
        let n = fe.n;
        let nqe = nq_eff(n, nq);
        // fast Taylor route, all rows, even fit
        let ff = fast_fit(&fe, NR, true);
        let gl = gl_nodes(nqe, pw);
        let ti = integrate_tay(&ff, &secs, &gl, lam);
        let lt = laurent_tay(&fe, &ti, NR, if sub { Some(&c0_t[..]) } else { None });
        // fast route with the production odd fit (row 0)
        let ffo = fast_fit(&fo, 1, true);
        let tio = integrate_tay(&ffo, &secs, &gl, lam);
        let lto = laurent_tay(&fo, &tio, 1, if sub { Some(&c0_t[..]) } else { None });
        // circle + derivative routes on the same grid
        let t2 = Instant::now();
        let cfg = Cfg { nq: nqe, lam, eps: eps.clone(), ntay: 7, secondary: true, softw: true };
        let pi = integrate_sd2(&fe, &secs, &cfg, pw);
        let la = support_laurent(&fe, &pi, &cfg, 2, kk, if sub { Some(&c0_circ) } else { None });
        let t_circ = t2.elapsed().as_secs_f64();
        let mut rows_rep = serde_json::Map::new();
        for (r, nm) in [(0usize, "S4"), (1, "ward"), (2, "E")] {
            let a = row(&lt, r);
            let c0r = row(&la.circ[0], r);
            let c1r = row(&la.circ[1], r);
            let dr = row(&la.deriv, r);
            let scale = (-1..=1).map(|o| cabs(a[oi(o)])).fold(1e-300, f64::max);
            let mut d_c0 = 0.0f64;
            let mut d_c1 = 0.0f64;
            let mut d_dr = 0.0f64;
            for o in -1..=2 {
                let i = oi(o);
                d_c0 = d_c0.max(cabs(a[i] - c0r[i]) / scale);
                d_c1 = d_c1.max(cabs(a[i] - c1r[i]) / scale);
                d_dr = d_dr.max(cabs(a[i] - dr[i]) / scale);
            }
            let zmax_o = if r == 2 { -1 } else { -2 };
            let z = (LO..=zmax_o).map(|o| cabs(c0r[oi(o)])).fold(0.0, f64::max) / scale;
            if r == 0 {
                worst_route = worst_route.max(d_c0.max(d_dr));
                worst_zero = worst_zero.max(z);
            }
            rows_rep.insert(nm.into(), json!({"taylor": sj(&a), "circle_r015": sj(&c0r), "max_rel_taylor_vs_circle_r015_orders_m1_2": d_c0,
                "max_rel_taylor_vs_circle_r030": d_c1, "max_rel_taylor_vs_derivative": d_dr, "circle_zero_orders_rel": z, "zero_orders": format!("{}..{}", LO, zmax_o)}));
        }
        let s_odd = row(&lto, 0);
        let s_even = row(&lt, 0);
        let scale = (-1..=1).map(|o| cabs(s_even[oi(o)])).fold(1e-300, f64::max);
        let d_oe = (-1..=2).map(|o| cabs(s_odd[oi(o)] - s_even[oi(o)]) / scale).fold(0.0, f64::max);
        worst_fit = worst_fit.max(d_oe);
        per.push(json!({"id": wd.id, "fit_even_seconds": t_even, "fit_odd_seconds": t_odd, "fit_coeff_max_rel_odd_vs_even": fit_rel,
            "S4_odd_vs_even_fit_max_rel": d_oe, "fit_even": fe.info, "fit_odd": fo.info, "taylor_points": ti.points, "taylor_seconds": ti.seconds,
            "circle_seconds": t_circ, "circle_points": pi.points, "rows": rows_rep}));
        ser.insert(wd.id, lt);
        colour.insert(wd.id, wd.colour);
    }
    // Ward gates (Taylor Ward row)
    let mm = analytic_laurent(&|x: C| gamma_int_eps(0, x) * (ONE * 3.0 - x * 2.0) / (ONE - x * 2.0), 0.15, -1, 3);
    let wct: Vec<C> = (LO..=HI).map(|o| if o >= -1 { mm[(o + 1) as usize] * kn.wct_unit } else { Z }).collect();
    let w = |id: &str| -> Vec<C> { row(&ser[id], 1) };
    let ab = ["D126", "D125", "D143", "D155", "D129", "D158", "D127", "D148"];
    let mut wa = vec![];
    let mut wa_pass = true;
    for o in -1..=1 {
        let i = oi(o);
        let mut sum = Z;
        let mut mx = cabs(wct[i]);
        for id in ab {
            sum += w(id)[i];
            mx = mx.max(cabs(w(id)[i]));
        }
        let r = cabs(sum + wct[i]) / (1e-5 * mx);
        wa_pass &= r <= 1.0;
        let drops: Vec<Value> = ab.iter().map(|id| json!({"drop": id, "ratio_to_bound": cabs(sum - w(id)[i] + wct[i]) / (1e-5 * mx)})).collect();
        let min_drop = drops.iter().map(|d| d["ratio_to_bound"].as_f64().unwrap()).fold(f64::INFINITY, f64::min);
        wa.push(json!({"order": o, "ratio_to_bound": r, "bare_rel_without_insertion": cabs(sum) / mx, "opposite_insertion_rel": cabs(sum - wct[i]) / mx,
            "member_drops": drops, "min_drop_ratio": min_drop, "non_vacuous": min_drop > 1.0 && cabs(wct[i]) > 0.0}));
    }
    let mut wn = vec![];
    let mut wn_pass = true;
    for o in -1..=1 {
        let i = oi(o);
        let a = (w("D042")[i] + w("D045")[i] + w("D048")[i]) * cx(0.0, 0.5);
        let b = (w("D126")[i] + w("D125")[i] + w("D143")[i] + w("D155")[i]) * 0.5;
        let mx = ["D042", "D045", "D048", "D126", "D125", "D143", "D155"].iter().map(|id| cabs(w(id)[i]) * 0.5).fold(0.0, f64::max);
        let r = cabs(a - b) / (1e-5 * mx);
        wn_pass &= r <= 1.0;
        let mut drops = vec![];
        for id in ["D042", "D045", "D048"] {
            drops.push(json!({"drop": id, "ratio_to_bound": cabs(a - w(id)[i] * cx(0.0, 0.5) - b) / (1e-5 * mx), "member_rel": cabs(w(id)[i]) * 0.5 / mx}));
        }
        for id in ["D126", "D125", "D143", "D155"] {
            drops.push(json!({"drop": id, "ratio_to_bound": cabs(a - (b - w(id)[i] * 0.5)) / (1e-5 * mx), "member_rel": cabs(w(id)[i]) * 0.5 / mx}));
        }
        let min_drop = drops.iter().map(|d| d["ratio_to_bound"].as_f64().unwrap()).fold(f64::INFINITY, f64::min);
        wn.push(json!({"order": o, "ratio_to_bound": r, "opposite_sign_control_rel": cabs(a + b) / mx, "side_rel": [cabs(a) / mx, cabs(b) / mx],
            "member_drops": drops, "min_drop_ratio": min_drop, "non_vacuous": min_drop > 1.0 && cabs(a + b) / mx > 1e-5}));
    }
    // group S4 and E (Taylor, even fit), forced S4+E mutant
    let no = (HI - LO + 1) as usize;
    let mut s4 = vec![Z; no];
    let mut se = vec![Z; no];
    for (id, v) in &ser {
        for o in 0..no {
            s4[o] += v[o][0] * colour[id];
            se[o] += v[o][2] * colour[id];
        }
    }
    let s_mt = e.gram[0][1].to_f64() * 2.0;
    let it = itil_series(s_mt);
    let zu = vec![0.0; no];
    let v4 = make_v(&it, s_mt, &s4, &zu);
    let vev = make_v(&it, s_mt, &se, &zu);
    let shv: Vec<C> = (0..no).map(|o| s4[o] + se[o]).collect();
    let vhv = make_v(&it, s_mt, &shv, &zu);
    // wrong-index: D045 <-> D048 label swap (per-ID packets differ, group sum unchanged)
    let d45 = row(&ser["D045"], 0);
    let d48 = row(&ser["D048"], 0);
    let swap: Vec<f64> = (0..no).map(|o| cabs((d45[o] - d48[o]) * colour["D045"])).collect();
    // wrong sheet (D148, fast route with -lam)
    let wd148 = wds.iter().find(|w| w.id == "D148").unwrap();
    let f148 = fit_word_e(&e, &kn, wd148, wd148.kind, &[4, 5, 6, 7], 8, false, false);
    let s148 = sectors_for(&yexact(&e, &wd148.props));
    let ff148 = fast_fit(&f148, 1, true);
    let gl148 = gl_nodes(nq_eff(f148.n, nq), pw);
    let good = row(&laurent_tay(&f148, &integrate_tay(&ff148, &s148, &gl148, lam), 1, None), 0);
    let bad = row(&laurent_tay(&f148, &integrate_tay(&ff148, &s148, &gl148, -lam), 1, None), 0);
    let sheet = (-1..=1).map(|o| cabs(good[oi(o)] - bad[oi(o)]) / cabs(good[oi(o)])).fold(0.0, f64::max);
    let spin = spin_reference(&e);
    Ok(json!({"event_sha256": ev.sha256, "nq": nq, "lam": lam, "radii": rads, "K": kk,
        "words": per, "worst_rel_taylor_vs_circle_or_derivative_S4": worst_route, "worst_rel_odd_vs_even_fit": worst_fit,
        "worst_circle_zero_orders_rel_S4": worst_zero,
        "ward": {"pass": wa_pass && wn_pass, "WA_abelian_plus_mass_insertion": wa, "WN_nonabelian_CA": wn},
        "S_orders": (LO..=HI).collect::<Vec<_>>(), "S4_group": sj(&s4), "E_group_diagnostic": sj(&se),
        "V_orders": (VLO..=VHI).collect::<Vec<_>>(), "V_S4": sj(&v4.v), "V_E_diagnostic": sj(&vev.v), "V_S4_plus_E_forced_mutant": sj(&vhv.v),
        "wrong_index_D045_D048_swap_abs_change_per_ID": swap, "wrong_sheet_D148_max_rel_change": sheet,
        "spin_reference": spin, "seconds_total": t_all.elapsed().as_secs_f64()}))
}

/// single-word route check (tests and quick diagnostics): fast Taylor route vs circle (r = 0.15, 0.30) and
/// derivative routes on the same grid, physical row; returns the max relative difference over orders -1..+2
pub fn route_check_word(input: &str, id: &str, nq: usize) -> Result<Value, String> {
    if !(8..=200).contains(&nq) {
        return Err("nq out of range".into());
    }
    bound_input(input)?;
    let (input, id) = (input.to_string(), id.to_string());
    isolated(move || route_check_inner(&input, &id, nq))
}
fn route_check_inner(input: &str, id: &str, nq: usize) -> Result<Value, String> {
    let ev = parse_event(input)?;
    let (e, _) = build_event(&ev)?;
    let kn = kin(&e);
    let wd = words().into_iter().find(|w| w.id == id).ok_or_else(|| "unknown id".to_string())?;
    let sub = wd.sub.is_some();
    let lam = 2.5;
    let eps = circle(&[0.15, 0.30], 64);
    let yac = sh_dot_exact(&e, &SA, &SC);
    let y_ac = ((ri(1) + ri(1) - (ri(1) + ri(1) - yac * ri(2))) * qr("1/2")).to_f64();
    let c0_circ = c0ir(y_ac, 4 * nq, lam, &eps, 7);
    let c0_t = c0ir(y_ac, 4 * nq, lam, &[], NT).1;
    let fit = fit_word_e(&e, &kn, &wd, wd.kind, &[4, 5, 6, 7], 8, sub, false);
    let secs = sectors_for(&yexact(&e, &wd.props));
    let nqe = nq_eff(fit.n, nq);
    let ff = fast_fit(&fit, 1, true);
    let ti = integrate_tay(&ff, &secs, &gl_nodes(nqe, 3), lam);
    let a = row(&laurent_tay(&fit, &ti, 1, if sub { Some(&c0_t[..]) } else { None }), 0);
    let cfg = Cfg { nq: nqe, lam, eps: eps.clone(), ntay: 7, secondary: true, softw: true };
    let pi = integrate_sd2(&fit, &secs, &cfg, 3);
    let la = support_laurent(&fit, &pi, &cfg, 2, 64, if sub { Some(&c0_circ) } else { None });
    let scale = (-1..=1).map(|o| cabs(a[oi(o)])).fold(1e-300, f64::max);
    let mut d = [0.0f64; 3];
    for o in -1..=2 {
        let i = oi(o);
        d[0] = d[0].max(cabs(a[i] - la.circ[0][i][0]) / scale);
        d[1] = d[1].max(cabs(a[i] - la.circ[1][i][0]) / scale);
        d[2] = d[2].max(cabs(a[i] - la.deriv[i][0]) / scale);
    }
    let z = (LO..=-2).map(|o| cabs(la.circ[0][oi(o)][0])).fold(0.0, f64::max) / scale;
    Ok(json!({"id": wd.id, "nq": nq, "taylor": sj(&a), "rel_vs_circle_r015": d[0], "rel_vs_circle_r030": d[1], "rel_vs_derivative": d[2],
        "circle_zero_orders_rel": z, "taylor_points": ti.points, "circle_points": pi.points}))
}
