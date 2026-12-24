//! The path with a requested number of digits: longer numbers until all results reach it. Decisions, including
//! those at a power-of-ten boundary, are made on the printed decimal rationals.
use crate::{eval::*, gate, groups::*, zeros};
use crate::assembly::{asm, input::Supply, lau::V, num::*};
mod constants;
type R<T> = Result<T, String>;
pub const MAX: usize = 64;
const U: [usize; 5] = [2, 3, 4, 6, 8];
// words, -log2(h), number of symmetric nodes
const D: [(usize, u32, usize); 6] = [
    (2, 12, 10),
    (3, 17, 10),
    (4, 21, 12),
    (5, 25, 12),
    (6, 28, 14),
    (8, 32, 16),
];

fn upper(u: &Q) -> String {
    if u.is_zero() {
        return "0".into();
    }
    sci(&(u * &q(1000001, 1000000)), 8)
}
fn rounding(v: &str) -> R<Q> {
    if dec(v)?.is_zero() {
        Ok(zero())
    } else {
        half_unit(v)
    }
}

// Compare every reported component against the longer calculation.
// Account for conversion to text on both sides of the comparison.
fn checked(mut rows: Rows, long: Rows) -> R<Rows> {
    for (name, values) in &mut rows {
        let other = long.get(name).ok_or("long check missing row")?;
        if other.len() != values.len() {
            return Err("long check missing order".into());
        }
        for (a, b) in values.iter_mut().zip(other) {
            for c in 0..2 {
                if a[c] == "-" {
                    continue;
                }
                let delta = (&dec(&a[c])? - &dec(&b[c])?).abs();
                let d = &(&delta + &rounding(&b[c])?) * &qi(10);
                let e = dec(&a[c + 2])?;
                if d > e {
                    a[c + 2] = upper(&d);
                }
            }
        }
    }
    Ok(rows)
}

fn install(e: &mut Eval, rows: Rows) -> R<()> {
    for (name, mut v) in rows {
        for row in &mut v {
            present(row)?;
        }
        if let Some(role) = name.strip_prefix("rest ") {
            e.rests.insert(role.into(), v);
            continue;
        }
        for a in &mut v {
            for c in 0..2 {
                let u = dec(&a[c + 2])?;
                if u.is_negative() {
                    return Err("negative error".into());
                }
                a[c + 2] = upper(&(&u + &rounding(&a[c])?));
            }
        }
        // Keep the fitted residue as a diagnostic for every dressed group.
        if crate::dressed::api::ROLES.contains(&name.as_str()) {
            let mut rest = vec![no_rest(); 5];
            rest[0] = std::mem::replace(&mut v[0], std::array::from_fn(|_| "0".into()));
            e.rests.insert(name.clone(), rest);
        }
        e.rows.insert(name, v);
    }
    Ok(())
}

fn part(
    e: &mut Eval,
    h: Half,
    i: &mut usize,
    goal: usize,
    n: usize,
    failed_rel: &mut Option<Q>,
) -> R<()> {
    let line = &e.line;
    let tm = &mut e.times;
    let dg = (goal + 9).max(n + 8);
    let rows = match h {
        Half::Undressed => {
            let (w, t) = (U[*i], U[*i + 1]);
            *i += 1;
            let d = dg.min(18 * w);
            e.notes.push(format!(
                "undressed {} bit shared paths, check {} bit",
                64 * w,
                64 * t
            ));
            crate::exred::exact::jitter(0);
            crate::lower::exact::jitter(0);
            checked(
                crate::fast::requested_undressed(line, tm, w, d),
                crate::fast::requested_undressed(line, tm, t, d + 4),
            )?
        }
        Half::Dressed => {
            let (w, h, k) = D[*i];
            *i += 1;
            let t = D[*i].0;
            let d = dg.min(18 * w);
            e.notes.push(format!(
                "dressed {} bit {k} nodes h=2^-{h} and 5h/4, check {} bit {} nodes h/2",
                64 * w,
                64 * t,
                k + 2
            ));
            checked(
                requested_dressed(line, tm, w, h, k, d)?,
                dressed_check(line, tm, t, h, k, d + 4)?,
            )?
        }
        Half::Triangle => {
            let mut stamp = tm.now();
            let ev = crate::tri6::graphs::parse_event(line);
            let (x, next, log) =
                crate::tri6::event::digits::refine(&ev, goal, *i, gate::tri_untested(line)?.is_some())?;
            *i = next;
            tm.lap("triangle6 requested", &mut stamp);
            e.notes.extend(log);
            e.notes.push(format!(
                "triangle6 runs a = {} | b = {}",
                x.runs[0], x.runs[1]
            ));
            if !x.good {
                if x.rel.is_finite() {
                    *failed_rel = Some(dec(&format!("{:.17e}", x.rel))?);
                }
                return Err(format!("triangle6 {}", x.notes.join(" / ")));
            }
            let mut v: Vec<Row> = vec![std::array::from_fn(|_| "0".into()); 2];
            for q in 0..3 {
                let a = &x.hp[3][q];
                let err = x.v[3][q][2];
                if !err.is_finite() || err <= 0. {
                    return Err("triangle error unavailable".into());
                }
                v.push([
                    a.re.to_sci(dg),
                    a.im.to_sci(dg),
                    format!("{err:.12e}"),
                    format!("{err:.12e}"),
                ]);
            }
            [("triangle6".into(), v)].into()
        }
    };
    install(e, rows)
}

#[derive(Default)]
pub struct Grade {
    pub reached: usize,
    pub limit: String,
    pub values: Vec<(String, String, String)>,
    worst: Q,
    part_only: bool,
    shares: [Q; 3],
    relations: Q,
}
fn which(h: Half) -> usize {
    HALVES.iter().position(|x| *x == h).unwrap()
}
fn one(h: Half, u: &Q) -> [Q; 3] {
    let mut out = std::array::from_fn(|_| zero());
    out[which(h)] = u.clone();
    out
}
pub fn count(r: &Q) -> usize {
    if r.is_zero() {
        return 115;
    }
    if r >= &qi(1) {
        return 0;
    }
    let mut k = 0;
    let mut u = r.clone();
    while u <= q(1, 10) {
        u = &u * &qi(10);
        k += 1;
    }
    k
}
impl Grade {
    /// Whether a refusal knows a relative error, of the whole result or only of the part that failed.
    pub fn has_estimate(&self) -> bool {
        self.part_only || !self.worst.is_zero()
    }
    pub fn relative_error(&self) -> String {
        upper(&self.worst)
    }
    pub fn relations(&self) -> String {
        upper(&self.relations)
    }
    fn test(&mut self, name: &str, value: &Q, error: &Q, share: [Q; 3]) {
        if error.is_zero() {
            return;
        }
        let ratio = if value.is_zero() {
            qi(1)
        } else {
            error / &value.abs()
        };
        if ratio > self.worst {
            self.worst = ratio;
            self.limit = name.into();
            self.shares = share;
        }
    }
    fn relation(&mut self, name: &str, scale: &Q, d: &Q, share: [Q; 3]) {
        let r = if scale.is_zero() {
            if d.is_zero() {
                zero()
            } else {
                qi(1)
            }
        } else {
            d / scale
        };
        if r > self.relations {
            self.relations = r;
        }
        self.test(name, scale, d, share)
    }
    fn total(&mut self, s: &Supply, name: &str, v: &V, n: usize) -> R<()> {
        let (u, miss, terms) = asm::error(v, s);
        if !miss.is_empty() {
            return Err(format!("missing error {name}"));
        }
        let mut share = std::array::from_fn(|_| zero());
        for (key, err) in terms {
            let j = which(Half::of(key.split_whitespace().next().unwrap()));
            share[j] = &share[j] + &err;
        }
        let st = sci(&v.v, n + 3);
        let er = upper(&(&u + &rounding(&st)?));
        self.test(name, &dec(&st)?, &dec(&er)?, share);
        self.values.push((name.into(), st, er));
        Ok(())
    }
}

fn exact_zero(name: &str, k: i32, c: usize) -> bool {
    zeros::LIST
        .iter()
        .any(|z| z.role == name && z.k == k && (z.part == 2 || z.part == c))
}
fn grade(e: &Eval, n: usize) -> R<Grade> {
    let (s, o, x) = finish(e)?;
    let mut g = Grade::default();
    for (name, v) in &e.rows {
        let h = Half::of(name);
        let big = zeros::largest(e, name).ok_or("missing group")?;
        for (i, a) in v.iter().enumerate() {
            let k = lowest(name) + i as i32;
            let mut mag = zero();
            let mut err = zero();
            let place = format!("{name} e^{k}");
            for c in 0..2 {
                if exact_zero(name, k, c) {
                    let r = e
                        .rests
                        .get(name)
                        .and_then(|l| l.get(i))
                        .filter(|r| r[c] != "-")
                        .unwrap_or(a);
                    let d = dec(&r[c])?.abs();
                    g.relation(&format!("zero {place}"), &big, &d, one(h, &d));
                } else {
                    let u = dec(&a[c])?.abs();
                    if u > mag {
                        mag = u
                    }
                    err = &err + &dec(&a[c + 2])?;
                }
            }
            // Sum of component errors over the largest component majorises
            // the relative error in the complex modulus.
            g.test(&place, &mag, &err, one(h, &err));
        }
    }
    for k in -4..0 {
        let b = o.bare_l.at(k)?;
        let size = crate::assembly::judge::maxabs(&[&b.re, &b.im]);
        for t in [&o.h2_l, &o.h2_h] {
            let a = t.at(k)?;
            for v in [&a.re, &a.im] {
                let mut shares = std::array::from_fn(|_| zero());
                for (key, u) in asm::error(v, &s).2 {
                    let i = which(Half::of(key.split_whitespace().next().unwrap()));
                    shares[i] = &shares[i] + &u;
                }
                g.relation(&format!("poles e^{k}"), &size, &v.v.abs(), shares);
            }
        }
    }
    for (a, b) in e.rows["triangle6"].iter().zip(&e.rows["TRI6"]) {
        for c in 0..2 {
            let u = dec(&a[c + 2])?;
            let v = dec(&b[c + 2])?;
            let size = dec(&b[0])?.abs().max(dec(&b[1])?.abs());
            let delta = (&dec(&a[c])? - &dec(&b[c])?).abs();
            g.relation("TRI6", &size, &delta, [v, zero(), u]);
        }
    }
    g.relation(
        "second route",
        &x.value.abs(),
        &x.route,
        std::array::from_fn(|_| zero()),
    );
    let l = o.h2_l.at(0)?.re;
    let h = o.h2_h.at(0)?.re;
    for (name, v) in [
        ("F", &o.hard),
        ("ratio", &o.ratio),
        ("I n_l", &l),
        ("I n_l n_h", &h),
        ("Q n_l", &o.cross_l),
        ("Q n_l n_h", &o.cross_h),
        ("I", &l.add(&h)),
        ("Q", &o.cross_l.add(&o.cross_h)),
    ] {
        g.total(&s, name, v, n)?;
    }
    g.reached = count(&g.worst);
    Ok(g)
}

pub fn evaluate(line: &str, n: usize) -> R<(Eval, Grade)> {
    guard(|| gate::check_wide(line))?;
    let mut e = Eval {
        line: line.into(),
        setting: format!("digits={n}"),
        ..Default::default()
    };
    if n > MAX {
        return Ok((
            e,
            Grade {
                limit:
                    "384-bit triangle6 inputs and 512-bit log-moment system (guarded range 1..64)"
                        .into(),
                ..Default::default()
            },
        ));
    }
    if !guard(|| constants::agree(n)).unwrap_or(false) {
        return Ok((
            e,
            Grade {
                limit: "constants of the assembly".into(),
                ..Default::default()
            },
        ));
    }
    let mut pos = [
        match n {
            0..=25 => 0,
            26..=42 => 1,
            _ => 2,
        },
        match n {
            0..=10 => 0,
            11..=21 => 1,
            22..=31 => 2,
            32..=43 => 3,
            _ => 4,
        },
        0,
    ];
    let ends = [U.len() - 1, D.len() - 1, 6];
    let mut goals = [n + 1; 3];
    let mut todo = [true; 3];
    loop {
        for (j, h) in HALVES.into_iter().enumerate() {
            if !todo[j] {
                continue;
            }
            loop {
                let old = pos[j];
                let mut failed_rel = None;
                match guard(|| part(&mut e, h, &mut pos[j], goals[j], n, &mut failed_rel)) {
                    Ok(()) => break,
                    Err(m) => {
                        pos[j] = pos[j].max(old + 1);
                        e.notes.push(format!("{h:?} failed {m}"));
                        if pos[j] >= ends[j] || m.contains("not independent") {
                            return Ok((
                                e,
                                Grade {
                                    limit: format!("{h:?} {m}"),
                                    part_only: failed_rel.is_some(),
                                    worst: failed_rel.unwrap_or_default(),
                                    ..Default::default()
                                },
                            ));
                        }
                    }
                }
            }
        }
        let mut g = match grade(&e, n) {
            Ok(g) => g,
            Err(m) => {
                return Ok((
                    e,
                    Grade {
                        limit: format!("relation or assembly {m}"),
                        ..Default::default()
                    },
                ))
            }
        };
        if g.reached >= n {
            return Ok((e, g));
        }
        // Re-evaluate only a part that contributes to the largest
        // normalised error. The shares are from the measured values and
        // derivatives of that specific result, including cancellations.
        let j = (0..3)
            .filter(|&j| pos[j] < ends[j] && !g.shares[j].is_zero())
            .max_by(|&i, &j| g.shares[i].partial_cmp(&g.shares[j]).unwrap());
        let Some(j) = j else {
            let i = (0..3)
                .max_by(|&i, &j| g.shares[i].partial_cmp(&g.shares[j]).unwrap())
                .unwrap();
            if !g.shares[i].is_zero() {
                g.limit = format!("{:?} in {}", HALVES[i], g.limit);
            }
            return Ok((e, g));
        };
        todo = [false; 3];
        todo[j] = true;
        goals[j] = (goals[j] + n - g.reached + 1).min(MAX + 8);
        e.notes.push(format!(
            "retry {:?} for {} at {} digits, target {}",
            HALVES[j], g.limit, g.reached, goals[j]
        ));
    }
}

fn number(x: &str) -> R<Q> {
    if let Some((a, b)) = x.split_once('/') {
        if ![a.trim_start_matches('-'), b]
            .iter()
            .all(|t| !t.is_empty() && t.bytes().all(|c| c.is_ascii_digit()))
        {
            return Err("invalid fraction".into());
        }
        let d = event_decimal(b)?;
        if d.is_zero() {
            return Err("zero denominator".into());
        }
        Ok(&event_decimal(a)? / &d)
    } else {
        event_decimal(x)
    }
}
pub fn canonical(line: &str) -> R<String> {
    let mut w: Vec<_> = line.split(' ').map(String::from).collect();
    if w.len() != 7 || w[0] != "NL1v1" || !matches!(w[6].as_str(), "1" | "-1") {
        return Err("invalid NL1v1 event".into());
    }
    for t in &mut w[1..6] {
        let q = number(t)?;
        *t = format!("{}/{}", q.numerator_ref(), q.denominator_ref());
    }
    Ok(w.join(" "))
}
/// Round only after comparing all paths. Suppress excess figures of
/// individual small components, including diagnostic residues.
fn present(row: &mut Row) -> R<()> {
    for c in 0..2 {
        if row[c] == "-" {
            continue;
        }
        let x = dec(&row[c])?;
        let u = dec(&row[c + 2])?;
        if x.is_zero() || u.is_zero() {
            continue;
        }
        let figures = count(&(&u / &x.abs())) + 3;
        let d = row[c]
            .split(['e', 'E'])
            .next()
            .unwrap()
            .bytes()
            .filter(u8::is_ascii_digit)
            .count();
        if figures < d {
            row[c] = sci(&x, figures);
            row[c + 2] = upper(&(&u + &rounding(&row[c])?));
        }
    }
    Ok(())
}
