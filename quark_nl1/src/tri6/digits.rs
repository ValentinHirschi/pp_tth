//! Two independent node families per precision. The binary64 numbers used to
//! choose a subdivision are boundaries of adjacent intervals, never weights.
use super::*;

fn options(ev: &Event, n: usize, other: bool) -> Opt {
    let mut o = opt(if other { NODES_256.1 } else { NODES_256.0 });
    let d = n + if other { 0 } else { 2 };
    o.ngl = (d * 6 / 10 + 4).max(9);
    o.ngy = d + 4;
    o.ny = 6 + d / 3;
    o.n2 = (2 * o.ngy + 4).max(3 * o.ny + 3);
    o.nt = ((d + 7) as f64 / -o.frac.log10()).ceil() as usize;
    o.ninf = ((d + 10) as f64 / (o.far - 1.).log10()).ceil() as usize;
    // Near a slow top, split at its energy fraction in the Q rest
    // frame, where the shifted spatial momentum is small. Line B
    // is measured from the opposite end. Subdivide broad panels for
    // the highest requests.
    let s = Hp::from_rat(&ev.s).to_f64();
    for i in 2..=3 {
        let e = (Hp::from_rat(&ev.gram[i][0]) + Hp::from_rat(&ev.gram[i][1])).to_f64();
        if e * e < 1.15 * s {
            o.mid.push(if i == 2 { e / s } else { 1. - e / s });
        }
    }
    if n >= 32 {
        o.mid
            .extend(if other { [0.10, 0.85] } else { [0.08, 0.83] });
    }
    o.mid.retain(|x| *x > o.y0 && *x < 1. - o.y0);
    o.mid.sort_by(f64::total_cmp);
    o.mid.dedup();
    o
}

fn pair<R: Real, T: Real, const W: usize>(ev: &Event, n: usize, goal: usize, level: u8) -> Out {
    let start = Instant::now();
    let (kin, _) = use_event(ev);
    let tp = tops(&kin);
    let nums: Vec<_> = tp
        .iter()
        .map(|t| numerators(ev, &kin, t, &Light::E4))
        .collect();
    let geo = geometry::<8>(ev);
    let pt = parts(ev, &nums, &tp);
    let nn = norm(ev, Ctx::<6>::get()).mul_u64(3);
    let nodes = if n <= 21 {
        6
    } else if n <= 54 {
        8
    } else {
        10
    };
    let logh = (n + 14).div_ceil(nodes - 2);
    let ih = 10i64.pow(logh as u32);
    let terms = ((n + 2 * logh + 19) as f64 / 0.43).ceil() as usize;
    let calc = |other: bool| {
        let k = if other {
            fitted::<W>(
                &geo,
                0.38,
                terms + 3,
                0.33,
                ih * 17 / 10,
                nodes as i64,
                Some(goal),
            )
        } else {
            fitted::<W>(&geo, 0.08, terms, 0.35, ih, nodes as i64, Some(goal))
        };
        // Roundoff in closed terms includes two divided differences
        // and the precision of the fixed 384-bit accumulator.
        let round = 2f64.powi(12 - 64 * W.min(6) as i32) * (ih as f64 * 2.).powi(2);
        evaluate_node_set::<R>(&geo, &nums, &pt, &k, &options(ev, n, other), round)
    };
    let a = calc(false);
    let b = calc(true);
    let tol = 10f64.powi(-(goal as i32));
    let (mut v, hp, mut rel, mut pole, mut tail, mut notes) =
        assess(&a, &b, &nn, nn.to_f64(), tol, 2f64.powi(12 - 384), tol);
    let mut same = same_run(&a, &b);
    let mut runs = names(&a, &b);
    let mut count = a.nodes + b.nodes;
    // A pair that failed gives no result. Otherwise check the
    // printed run against a third grid with longer arithmetic.
    if notes.is_empty() && same.is_none() {
        let mut o = options(ev, n + 3, false);
        o.tilt = 0.0;
        o.frac = 0.34;
        o.far = 5.;
        o.y0 = 0.011;
        o.mid.extend([0.035, 0.955]);
        o.mid.sort_by(f64::total_cmp);
        o.mid.dedup();
        let k = fitted::<8>(
            &geo,
            0.22,
            terms + 12,
            0.32,
            ih * 2,
            nodes as i64,
            Some(goal),
        );
        let c = evaluate_node_set::<T>(
            &geo,
            &nums,
            &pt,
            &k,
            &o,
            2f64.powi(12 - 384) * (ih as f64 * 2.).powi(2),
        );
        count += c.nodes;
        same = same_run(&a, &c).or_else(|| same_run(&b, &c));
        let (w, _, r, p, t, m) = assess(&a, &c, &nn, nn.to_f64(), tol, 2f64.powi(12 - 384), tol);
        for f in 0..4 {
            for q in 0..3 {
                for i in 2..4 {
                    v[f][q][i] = v[f][q][i].max(w[f][q][i]);
                }
            }
        }
        runs[1] += &format!(
            " | c = {} bit {} (a-b {:.3e} a-c {:.3e})",
            [106, 192, 256, 384, 448][level as usize],
            c.name.join(" ; "),
            rel,
            r
        );
        rel = rel.max(r);
        pole = pole.max(p);
        tail = tail.max(t);
        notes.extend(m);
    }
    notes.extend(same.clone());
    Out {
        v,
        hp,
        level,
        good: notes.is_empty(),
        notes,
        rel,
        pole,
        tail,
        first: None,
        times: vec![("triangle6 requested", start.elapsed().as_secs_f64())],
        nodes: count,
        runs,
        same,
    }
}

pub const BITS: [usize; 5] = [53, 106, 192, 256, 384];

/// One refinement. The caller controls the absolute budget of the sum.
/// Skip precisions without enough guard digits. Increase the quadrature
/// order even when the number type changes.
pub fn stage(ev: &Event, goal: usize, level: usize, extra: usize) -> Out {
    assert!(goal <= 73 && extra <= 24);
    let n = goal + extra;
    match level {
        0 => pair::<f64, Dd, 4>(ev, n, goal, 0),
        1 => pair::<Dd, Fp<3>, 5>(ev, n, goal, 1),
        2 => pair::<Fp<3>, Fp<4>, 6>(ev, n, goal, 2),
        3 => pair::<Fp<4>, Fp<6>, 6>(ev, n, goal, 3),
        4 => pair::<Fp<6>, Fp<7>, 8>(ev, n, goal, 4),
        _ => unreachable!(),
    }
}

/// Try the least expensive viable type first. The outside caller may
/// request the next stage after measuring cancellation in the full sum.
/// Keep the last estimate for diagnosis on exhaustion.
pub fn refine(
    ev: &Event,
    goal: usize,
    mut index: usize,
    untested: bool,
) -> Result<(Out, usize, Vec<String>), String> {
    if goal > 73 {
        return Err("triangle6 384-bit input and ordinary fit guard".into());
    }
    let min = match goal {
        0..=8 if !untested => 0,
        0..=19 if !untested => 1,
        0..=39 => 2,
        40..=56 => 3,
        _ => 4,
    };
    index = index.max(min);
    let mut log = vec![];
    let mut best: Option<Out> = None;
    while index < 6 {
        let level = index.min(4);
        // The endpoint/log rule loses a few decimal places relative
        // to its nominal order as n grows. Budget them before the first
        // attempt instead of repeating an under-resolved pair.
        let guard = if goal <= 17 {
            0
        } else {
            (goal - 13).div_ceil(3)
        };
        let extra = (guard + if index == 5 { 16 } else { 5 * (index - min) }).min(24);
        index += 1;
        let result = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
            stage(ev, goal, level, extra)
        }));
        let x = match result {
            Ok(x) => x,
            Err(err) if oneloop_live::stop::is_stop(&*err) => std::panic::resume_unwind(err),
            Err(err) => {
                let reason = err
                    .downcast_ref::<String>()
                    .map(String::as_str)
                    .or_else(|| err.downcast_ref::<&str>().copied())
                    .unwrap_or("arithmetic failure");
                log.push(format!("triangle6 {} bit failed {reason}", BITS[level]));
                continue;
            }
        };
        if let Some(m) = &x.same {
            return Err(m.clone());
        }
        log.push(format!("triangle6 {} bit goal {goal} extra {extra} nodes {} relative {:.5e} pole {:.5e} tail {:.5e}",
                          BITS[level],x.nodes,x.rel,x.pole,x.tail));
        if x.good {
            return Ok((x, index, log));
        }
        if x.rel.is_finite()
            && x.pole.is_finite()
            && x.tail.is_finite()
            && best
                .as_ref()
                .map_or(true, |y| x.rel.max(x.tail) < y.rel.max(y.tail))
        {
            best = Some(x);
        }
    }
    best.map(|x| (x, index, log.clone()))
        .ok_or_else(|| format!("triangle6 exhausted {}", log.join(" / ")))
}
