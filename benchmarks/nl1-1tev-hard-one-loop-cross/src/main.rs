//! Minimal Becher-Neubert one-loop hard cross C = sum_h 2 Re <A_h|G|L_h> at eps^0 (coefficient of n_l^1)
//! from the stored pp_tth one-loop colour/helicity vectors.
//!
//! A = M_ren - 5 L_ren (all n_l-independent graphs, one closed top: contains the n_l n_h cross once),
//! L = L_ren (one light flavour). GeV^-2, g_s = 1, y_t/sqrt2 = 1, (16 pi^2)^-2 included, 16 HV helicities and
//! colours summed, no average, no n_l = 5 factor, channels never added.
//!
//! Arithmetic: only Symbolica/Numerica types. binary64 inputs enter as exact 256-bit RealBall values; all
//! arithmetic is RealBall / Complex<RealBall> (directed-rounding enclosures for + - * / sqrt; log, exp, acosh,
//! tanh by monotone endpoint evaluation; pi as a rounded-value ball). Colour: explicit SU(3) generator tensors in
//! complex balls, rational reconstruction with Symbolica Rational, exact identities in Rational.
//!
//! Modes (run from the repository root):
//!   results --inputs <pkg>/inputs.json --event <name> --out <new file>   (refuses to overwrite)
//!   verify  --inputs <pkg>/inputs.json --targets <pkg>/targets.json --tables <pkg>/results
//! Exit status 0 only if every gate holds (verify: and every negative test is rejected).

use serde_json::{Value, json};
use symbolica::domains::float::{Complex, Float, FloatLike, Real, RealBall, SingleFloat};
use symbolica::domains::integer::Integer;
use symbolica::domains::rational::Rational;

const PREC: u32 = 256;
type B = RealBall;
type C = Complex<RealBall>;
type Res<T> = Result<T, String>;
type V = Vec<C>;
type Series = Vec<V>; // index k + 2, k = -2..=2
type ESeries = Vec<Vec<B>>;

// ------------------------------------------------------------------ ball helpers
fn bq(n: i64, d: i64) -> B {
    RealBall::from_rational_ball(&Rational::new(n, d), &Rational::zero(), PREC)
}
fn bi(n: i64) -> B {
    bq(n, 1)
}
fn b0() -> B {
    RealBall::exact(Float::new(PREC))
}
fn brat(r: &Rational) -> B {
    RealBall::from_rational_ball(r, &Rational::zero(), PREC)
}
fn bf(x: f64) -> Res<B> {
    if !x.is_finite() {
        return Err("nonfinite input".into());
    }
    Ok(RealBall::exact(Float::with_val(PREC, x)))
}
fn ad(a: &B, b: &B) -> B {
    a.clone() + b
}
fn sb(a: &B, b: &B) -> B {
    a.clone() - b
}
fn ml(a: &B, b: &B) -> B {
    a.clone() * b
}
fn c0() -> C {
    C::new(b0(), b0())
}
fn cr(b: B) -> C {
    C::new(b, b0())
}
fn cad(a: &C, b: &C) -> C {
    a.clone() + b
}
fn csb(a: &C, b: &C) -> C {
    a.clone() - b
}
fn cml(a: &C, b: &C) -> C {
    a.clone() * b
}
fn csc(a: &C, s: &B) -> C {
    a.clone() * s
}
fn cabs(z: &C) -> B {
    nonneg_sqrt(z.re.clone() * &z.re + z.im.clone() * &z.im)
}
/// sqrt of a ball known to be >= 0 mathematically (a sum of squares): clamp a negative lower bound to 0
fn nonneg_sqrt(s: B) -> B {
    let zero = Float::new(PREC);
    if s.lower_bound() < zero { RealBall::from_bounds(zero, s.upper_bound()).sqrt() } else { s.sqrt() }
}
fn babs(b: &B) -> B {
    b.norm()
}
fn exact_zero(z: &C) -> bool {
    z.re.is_zero() && z.im.is_zero()
}
/// certified a <= b
fn le(a: &B, b: &B) -> bool {
    a.upper_bound() <= b.lower_bound()
}
/// certified a > b
fn gt(a: &B, b: &B) -> bool {
    a.lower_bound() > b.upper_bound()
}
fn pow10(n: i64) -> Rational {
    let t = Rational::new(10, 1).pow(n.unsigned_abs());
    if n < 0 { t.inv() } else { t }
}
fn tenp(n: i64) -> B {
    brat(&pow10(n))
}
fn absmax_c(z: &C) -> B {
    let a = babs(&z.re);
    let b = babs(&z.im);
    if a.upper_bound() >= b.upper_bound() { a } else { b }
}
fn bmax(a: B, b: &B) -> B {
    if b.upper_bound() > a.upper_bound() { b.clone() } else { a }
}
fn fnum(x: &Float) -> f64 {
    use symbolica::domains::float::RealLike;
    x.to_f64()
}
/// value summary: center (binary64 of the ball center), certified ball radius
fn jb(b: &B) -> Value {
    json!({"center": fnum(&b.center), "ball_radius": fnum(&b.radius)})
}
/// Decimal string with 3 significant digits rounded UP (exact rational arithmetic), for error quotes.
fn quote_up(x: &Float) -> String {
    let r = x.to_rational();
    if r.is_zero() || r.is_negative() {
        return "0".into();
    }
    let mut e: i64 = 0;
    while r >= pow10(e + 1) {
        e += 1;
    }
    while r < pow10(e) {
        e -= 1;
    }
    let mut q = (&r * &pow10(2 - e)).ceil();
    if q >= Integer::from(1000i64) {
        q = Integer::from(100);
        e += 1;
    }
    let s = q.to_string();
    format!("{}.{}e{}", &s[0..1], &s[1..], e)
}
/// Upper bound of |value| + envelope, as Float
fn total_err(env: &B, val: &B) -> Float {
    (env.clone() + &RealBall::exact(val.radius.clone())).upper_bound()
}

// ------------------------------------------------------------------ JSON (fail closed)
fn at<'a>(v: &'a Value, k: &str) -> Res<&'a Value> {
    v.get(k).ok_or_else(|| format!("missing key '{k}'"))
}
fn arr<'a>(v: &'a Value, what: &str) -> Res<&'a Vec<Value>> {
    v.as_array().ok_or_else(|| format!("{what}: not an array"))
}
fn num(v: &Value, what: &str) -> Res<f64> {
    let x = v.as_f64().ok_or_else(|| format!("{what}: not a number (null/absent)"))?;
    if !x.is_finite() {
        return Err(format!("{what}: nonfinite"));
    }
    Ok(x)
}
fn nonneg(v: &Value, what: &str) -> Res<B> {
    let x = num(v, what)?;
    if x.is_sign_negative() && x != 0.0 {
        return Err(format!("{what}: negative error"));
    }
    bf(x)
}
fn cnum(v: &Value, what: &str) -> Res<C> {
    let a = arr(v, what)?;
    if a.len() != 2 {
        return Err(format!("{what}: complex needs [re, im]"));
    }
    Ok(C::new(bf(num(&a[0], what)?)?, bf(num(&a[1], what)?)?))
}
fn cvec(v: &Value, n: usize, what: &str) -> Res<V> {
    let a = arr(v, what)?;
    if a.len() != n {
        return Err(format!("{what}: expected {n} colour components"));
    }
    a.iter().map(|z| cnum(z, what)).collect()
}
fn cseries(v: &Value, n: usize, what: &str) -> Res<Series> {
    let a = arr(v, what)?;
    if a.len() != 5 {
        return Err(format!("{what}: expected 5 eps orders"));
    }
    a.iter().map(|o| cvec(o, n, what)).collect()
}
fn eseries(v: &Value, n: usize, what: &str) -> Res<ESeries> {
    let a = arr(v, what)?;
    if a.len() != 5 {
        return Err(format!("{what}: expected 5 eps orders"));
    }
    a.iter()
        .map(|o| {
            let x = arr(o, what)?;
            if x.len() != n {
                return Err(format!("{what}: expected {n} components"));
            }
            x.iter().map(|e| nonneg(e, what)).collect()
        })
        .collect()
}
fn ints(v: &Value, what: &str) -> Res<Vec<i64>> {
    arr(v, what)?.iter().map(|x| x.as_i64().ok_or_else(|| format!("{what}: not integer"))).collect()
}
fn same_f64(a: &Value, b: &Value) -> bool {
    match (a.as_f64(), b.as_f64()) {
        (Some(x), Some(y)) => x.to_bits() == y.to_bits(),
        _ => false,
    }
}

// ------------------------------------------------------------------ fixture
struct Row {
    hel: String,
    born: V,
    m: Series,
    l: Series,
    lb: Series,
    em: ESeries, // scalar + projection + numerator
    el: ESeries, // reported x |scale| x mask + 16 binary64 ulp x |L|
}
struct Channel {
    rows: Vec<Row>,
    ncol: usize,
    structural_null_orders: Vec<i64>,
}

const QQ_BASIS: [&str; 2] = ["T^a_ji T^a_kl", "delta_ji delta_kl"];
const GG_BASIS: [&str; 3] = ["(T^a T^b)_kl", "(T^b T^a)_kl", "delta^ab delta_kl"];

fn load_channel(doc: &Value, ch: &str) -> Res<Channel> {
    let c = at(at(doc, "channels")?, ch)?;
    let want: Vec<&str> = if ch == "qqbar" { QQ_BASIS.to_vec() } else { GG_BASIS.to_vec() };
    let basis: Vec<String> = arr(at(c, "colour_basis")?, "colour_basis")?
        .iter()
        .map(|x| x.as_str().unwrap_or("").to_string())
        .collect();
    if basis != want {
        return Err(format!("{ch}: colour basis binding"));
    }
    let ncol = want.len();
    if ints(at(c, "epsilon_powers")?, "epsilon_powers")? != vec![-2, -1, 0, 1, 2] {
        return Err(format!("{ch}: epsilon_powers binding"));
    }
    if at(c, "complete_through_epsilon_power")?.as_i64().ok_or("complete_through_epsilon_power")? < 2 {
        return Err(format!("{ch}: amplitudes incomplete through eps^2"));
    }
    if at(c, "n_light_in_full_amplitude")?.as_i64() != Some(5) {
        return Err(format!("{ch}: n_light_in_full_amplitude must be 5"));
    }
    let light = at(c, "light")?;
    if ints(at(light, "epsilon_powers")?, "light.epsilon_powers")? != vec![-2, -1, 0, 1, 2] {
        return Err(format!("{ch}: light epsilon_powers binding"));
    }
    if at(light, "n_light")?.as_i64() != Some(1) {
        return Err(format!("{ch}: light n_light must be 1"));
    }
    let kind = at(light, "reported_abs_error_kind")?.as_str().unwrap_or("");
    let want_kind = if ch == "qqbar" { "q qbar: ratio L/B per order" } else { "gg: scalar weight per order, multiplies light_error_scale" };
    if kind != want_kind {
        return Err(format!("{ch}: light error semantics binding"));
    }
    let lerr_raw = arr(at(light, "reported_abs_error")?, "light.reported_abs_error")?;
    if lerr_raw.len() != 5 {
        return Err(format!("{ch}: light error orders"));
    }
    let mask: Vec<B> = if ch == "qqbar" { vec![bi(1), bi(0)] } else { vec![bi(1), bi(1), bi(0)] };
    let ulp = bq(1, 1i64 << 48); // 16 * 2^-52
    let hels = arr(at(c, "helicities")?, "helicities")?;
    if hels.len() != 16 {
        return Err(format!("{ch}: expected 16 helicities"));
    }
    let mut raw = vec![];
    for (idx, h) in hels.iter().enumerate() {
        let hv = ints(at(h, "helicities")?, "helicity labels")?;
        if hv.len() != 4 || hv.iter().any(|x| *x != 1 && *x != -1) {
            return Err(format!("{ch}: helicity label"));
        }
        let hel: String = hv.iter().map(|x| if *x > 0 { '+' } else { '-' }).collect();
        let canon: String = (0..4).map(|j| if idx & (1 << (3 - j)) != 0 { '+' } else { '-' }).collect();
        if hel != canon {
            return Err(format!("{ch}: helicity order binding at row {idx}"));
        }
        let born = cvec(at(h, "born")?, ncol, "born")?;
        let m = cseries(at(h, "renormalized")?, ncol, "renormalized")?;
        let l = cseries(at(h, "light_renormalized")?, ncol, "light_renormalized")?;
        let lb = cseries(at(h, "light_bare")?, ncol, "light_bare")?;
        let es = eseries(at(h, "colour_master_abs_error")?, ncol, "colour_master_abs_error")?;
        let er = eseries(at(h, "colour_projection_roundoff_estimate")?, ncol, "colour_projection_roundoff_estimate")?;
        let en = eseries(at(h, "colour_numerator_roundoff_sensitivity")?, ncol, "colour_numerator_roundoff_sensitivity")?;
        let scale = cabs(&cnum(at(h, "light_error_scale")?, "light_error_scale")?);
        let em: ESeries = (0..5).map(|k| (0..ncol).map(|n| ad(&ad(&es[k][n], &er[k][n]), &en[k][n])).collect()).collect();
        raw.push((hel, born, m, l, lb, em, scale));
    }
    // null policy: a null light error is accepted only where the light amplitude is structurally zero
    let mut lerr = vec![];
    let mut structural = vec![];
    for (k, e) in lerr_raw.iter().enumerate() {
        if e.is_null() {
            let zero = raw.iter().all(|r| r.3[k].iter().all(exact_zero) && r.4[k].iter().all(exact_zero));
            if !(ch == "gg" && k == 0 && zero) {
                return Err(format!("{ch}: null light error at eps^{} is not structural", k as i64 - 2));
            }
            structural.push(k as i64 - 2);
            lerr.push(b0());
        } else {
            lerr.push(nonneg(e, "light.reported_abs_error")?);
        }
    }
    let rows = raw
        .into_iter()
        .map(|(hel, born, m, l, lb, em, scale)| {
            let el: ESeries = (0..5)
                .map(|k| (0..ncol).map(|n| ad(&ml(&ml(&mask[n], &scale), &lerr[k]), &ml(&ulp, &cabs(&l[k][n])))).collect())
                .collect();
            Row { hel, born, m, l, lb, em, el }
        })
        .collect();
    Ok(Channel { rows, ncol, structural_null_orders: structural })
}

// ------------------------------------------------------------------ colour (complex balls -> exact rationals)
#[derive(Clone)]
struct Tensor {
    dims: [usize; 4],
    d: Vec<C>,
}
impl Tensor {
    fn zeros(dims: [usize; 4]) -> Tensor {
        Tensor { dims, d: vec![c0(); dims.iter().product()] }
    }
    fn stride(&self, leg: usize) -> usize {
        self.dims[leg + 1..].iter().product()
    }
    /// Y[..i..] = sum_k M[i][k] X[..k..] on `leg`
    fn act(&self, leg: usize, m: &[C]) -> Tensor {
        let n = self.dims[leg];
        let st = self.stride(leg);
        let mut y = Tensor::zeros(self.dims);
        for p in 0..self.d.len() {
            let i = (p / st) % n;
            let base = p - i * st;
            let mut s = c0();
            for k in 0..n {
                let mk = &m[n * i + k];
                if exact_zero(mk) {
                    continue;
                }
                let x = &self.d[base + k * st];
                if exact_zero(x) {
                    continue;
                }
                s = cad(&s, &cml(mk, x));
            }
            y.d[p] = s;
        }
        y
    }
    fn add(&mut self, o: &Tensor) {
        for (a, b) in self.d.iter_mut().zip(&o.d) {
            *a = cad(a, b);
        }
    }
    fn vdot(&self, o: &Tensor) -> C {
        let mut s = c0();
        for (a, b) in self.d.iter().zip(&o.d) {
            if exact_zero(a) || exact_zero(b) {
                continue;
            }
            s = cad(&s, &cml(&a.conj(), b));
        }
        s
    }
    fn maxabs(&self) -> B {
        self.d.iter().fold(b0(), |m, z| bmax(m, &absmax_c(z)))
    }
}

fn mm3(a: &[C], b: &[C]) -> Vec<C> {
    let mut c = vec![c0(); 9];
    for i in 0..3 {
        for j in 0..3 {
            let mut s = c0();
            for k in 0..3 {
                s = cad(&s, &cml(&a[3 * i + k], &b[3 * k + j]));
            }
            c[3 * i + j] = s;
        }
    }
    c
}

fn gell_mann_half() -> Vec<Vec<C>> {
    let h = bq(1, 2);
    let mh = bq(-1, 2);
    let inv = bi(1) / &(bi(12).sqrt()); // 1/(2 sqrt 3)
    let m2 = ml(&bi(-2), &inv);
    let mut t = vec![vec![c0(); 9]; 8];
    let mut set = |a: usize, i: usize, j: usize, re: &B, im: &B| t[a][3 * i + j] = C::new(re.clone(), im.clone());
    let z = b0();
    set(0, 0, 1, &h, &z);
    set(0, 1, 0, &h, &z);
    set(1, 0, 1, &z, &mh);
    set(1, 1, 0, &z, &h);
    set(2, 0, 0, &h, &z);
    set(2, 1, 1, &mh, &z);
    set(3, 0, 2, &h, &z);
    set(3, 2, 0, &h, &z);
    set(4, 0, 2, &z, &mh);
    set(4, 2, 0, &z, &h);
    set(5, 1, 2, &h, &z);
    set(5, 2, 1, &h, &z);
    set(6, 1, 2, &z, &mh);
    set(6, 2, 1, &z, &h);
    set(7, 0, 0, &inv, &z);
    set(7, 1, 1, &inv, &z);
    set(7, 2, 2, &m2, &z);
    t
}

fn colour_tensors(ch: &str, t: &[Vec<C>]) -> Vec<Tensor> {
    if ch == "qqbar" {
        // (i quark, j antiquark, k top, l antitop): T^a_ji T^a_kl, delta_ji delta_kl
        let mut c1 = Tensor::zeros([3, 3, 3, 3]);
        let mut c2 = Tensor::zeros([3, 3, 3, 3]);
        for i in 0..3 {
            for j in 0..3 {
                for k in 0..3 {
                    for l in 0..3 {
                        let p = ((i * 3 + j) * 3 + k) * 3 + l;
                        let mut s = c0();
                        for a in 0..8 {
                            s = cad(&s, &cml(&t[a][3 * j + i], &t[a][3 * k + l]));
                        }
                        c1.d[p] = s;
                        if i == j && k == l {
                            c2.d[p] = cr(bi(1));
                        }
                    }
                }
            }
        }
        vec![c1, c2]
    } else {
        let mut c1 = Tensor::zeros([8, 8, 3, 3]);
        let mut c2 = Tensor::zeros([8, 8, 3, 3]);
        let mut c3 = Tensor::zeros([8, 8, 3, 3]);
        for a in 0..8 {
            for b in 0..8 {
                let ab = mm3(&t[a], &t[b]);
                let ba = mm3(&t[b], &t[a]);
                for k in 0..3 {
                    for l in 0..3 {
                        let p = ((a * 8 + b) * 3 + k) * 3 + l;
                        c1.d[p] = ab[3 * k + l].clone();
                        c2.d[p] = ba[3 * k + l].clone();
                        if a == b && k == l {
                            c3.d[p] = cr(bi(1));
                        }
                    }
                }
            }
        }
        vec![c1, c2, c3]
    }
}

/// Simplest rational inside the ball; requires width < 1e-60 and denominator <= 1000.
fn rat(b: &B) -> Option<Rational> {
    let l = b.lower_bound().to_rational();
    let u = b.upper_bound().to_rational();
    if &u - &l >= pow10(-60) {
        return None;
    }
    let r = if l == u { l } else { l.round_in_interval(l.clone(), u) };
    if r.denominator() > Integer::from(1000i64) { None } else { Some(r) }
}

fn rinv(g: &[Vec<Rational>]) -> Option<Vec<Vec<Rational>>> {
    let n = g.len();
    let mut a = g.to_vec();
    let mut inv: Vec<Vec<Rational>> = (0..n).map(|i| (0..n).map(|j| if i == j { Rational::one() } else { Rational::zero() }).collect()).collect();
    for col in 0..n {
        let piv = (col..n).find(|&r| !a[r][col].is_zero())?;
        a.swap(col, piv);
        inv.swap(col, piv);
        let p = a[col][col].clone();
        for j in 0..n {
            a[col][j] = &a[col][j] / &p;
            inv[col][j] = &inv[col][j] / &p;
        }
        for r in 0..n {
            if r != col && !a[r][col].is_zero() {
                let f = a[r][col].clone();
                for j in 0..n {
                    a[r][j] = &a[r][j] - &(&f * &a[col][j]);
                    inv[r][j] = &inv[r][j] - &(&f * &inv[col][j]);
                }
            }
        }
    }
    Some(inv)
}

struct Colour {
    gram: Vec<Vec<B>>,
    k: Vec<Vec<Vec<Vec<B>>>>, // k[i][j][n][m]
    checks: Value,
    fails: Vec<String>,
}

fn colour(ch: &str) -> Colour {
    let mut fails = vec![];
    let t = gell_mann_half();
    let mut f = vec![b0(); 512];
    for a in 0..8 {
        for b in 0..8 {
            let ab = mm3(&t[a], &t[b]);
            let ba = mm3(&t[b], &t[a]);
            for c in 0..8 {
                let x = mm3(&ab, &t[c]);
                let y = mm3(&ba, &t[c]);
                let mut tr = c0();
                for i in 0..3 {
                    tr = cad(&tr, &csb(&x[4 * i], &y[4 * i]));
                }
                f[64 * a + 8 * b + c] = ml(&bi(2), &tr.im);
            }
        }
    }
    let gens = |leg: usize, choice: bool| -> Vec<Vec<C>> {
        (0..8)
            .map(|a| {
                if ch == "gg" && leg < 2 {
                    let mut m = vec![c0(); 64];
                    for b in 0..8 {
                        for c in 0..8 {
                            let fv = &f[64 * a + 8 * b + c];
                            m[8 * b + c] = C::new(b0(), if choice { -fv.clone() } else { fv.clone() });
                        }
                    }
                    m
                } else if choice {
                    t[a].clone()
                } else {
                    let mut m = vec![c0(); 9];
                    for i in 0..3 {
                        for j in 0..3 {
                            m[3 * i + j] = C::new(-t[a][3 * j + i].re.clone(), -t[a][3 * j + i].im.clone());
                        }
                    }
                    m
                }
            })
            .collect()
    };
    let all: Vec<[Vec<Vec<C>>; 2]> = (0..4).map(|l| [gens(l, false), gens(l, true)]).collect();
    let cs = colour_tensors(ch, &t);
    let nb = cs.len();
    let tiny = tenp(-60);
    let coarse = tenp(-30);
    let mut chosen: Option<[bool; 4]> = None;
    let mut cons_best = b0();
    let mut n_conserving = 0;
    for code in 0..16u32 {
        let choice = [code & 1 != 0, code & 2 != 0, code & 4 != 0, code & 8 != 0];
        let mut worst = b0();
        let mut ok = true;
        'outer: for x in &cs {
            for a in 0..8 {
                let mut s = x.act(0, &all[0][choice[0] as usize][a]);
                for l in 1..4 {
                    s.add(&x.act(l, &all[l][choice[l] as usize][a]));
                }
                worst = bmax(worst, &s.maxabs());
                if !le(&worst, &coarse) {
                    ok = false;
                    break 'outer;
                }
            }
        }
        if ok && le(&worst, &tiny) {
            n_conserving += 1;
            if chosen.is_none() {
                chosen = Some(choice);
                cons_best = worst;
            }
        }
    }
    if n_conserving < 1 {
        fails.push(format!("{ch} colour: no colour-conserving representation choice"));
    }
    let choice = chosen.unwrap_or([true; 4]);
    // Gram (exact rational) and inverse
    let mut gq = vec![vec![Rational::zero(); nb]; nb];
    let mut rational_ok = true;
    let mut imag_ok = true;
    for m in 0..nb {
        for n in 0..nb {
            let g = cs[m].vdot(&cs[n]);
            imag_ok &= le(&babs(&g.im), &tiny);
            match rat(&g.re) {
                Some(r) => gq[m][n] = r,
                None => rational_ok = false,
            }
        }
    }
    let stored: Vec<Vec<Rational>> = if ch == "qqbar" {
        vec![vec![Rational::new(2, 1), Rational::zero()], vec![Rational::zero(), Rational::new(9, 1)]]
    } else {
        let a = Rational::new(16, 3);
        let b = Rational::new(-2, 3);
        let c = Rational::new(4, 1);
        vec![vec![a.clone(), b.clone(), c.clone()], vec![b, a, c.clone()], vec![c.clone(), c, Rational::new(24, 1)]]
    };
    let gram_equal = gq == stored;
    let ginv = rinv(&gq);
    let mut kq = vec![vec![vec![vec![Rational::zero(); nb]; nb]; 4]; 4];
    let mut closure = b0();
    if let Some(ginv) = &ginv {
        let gib: Vec<Vec<B>> = ginv.iter().map(|r| r.iter().map(brat).collect()).collect();
        for i in 0..4 {
            for j in 0..4 {
                for m in 0..nb {
                    let mut y = Tensor::zeros(cs[m].dims);
                    for a in 0..8 {
                        let inner = cs[m].act(j, &all[j][choice[j] as usize][a]);
                        y.add(&inner.act(i, &all[i][choice[i] as usize][a]));
                    }
                    let v: Vec<C> = (0..nb).map(|n| cs[n].vdot(&y)).collect();
                    let proj: Vec<C> = (0..nb).map(|n| (0..nb).fold(c0(), |s, k| cad(&s, &csc(&v[k], &gib[n][k])))).collect();
                    let mut rec = y.clone();
                    for n in 0..nb {
                        for (p, z) in rec.d.iter_mut().enumerate() {
                            *z = csb(z, &cml(&proj[n], &cs[n].d[p]));
                        }
                    }
                    closure = bmax(closure, &rec.maxabs());
                    for n in 0..nb {
                        imag_ok &= le(&babs(&proj[n].im), &tiny);
                        match rat(&proj[n].re) {
                            Some(r) => kq[i][j][n][m] = r,
                            None => rational_ok = false,
                        }
                    }
                }
            }
        }
    } else {
        fails.push(format!("{ch} colour: Gram not invertible"));
    }
    let cas: Vec<Rational> = if ch == "qqbar" {
        vec![Rational::new(4, 3); 4]
    } else {
        vec![Rational::new(3, 1), Rational::new(3, 1), Rational::new(4, 3), Rational::new(4, 3)]
    };
    let (mut cons_exact, mut cas_exact, mut herm_exact) = (true, true, true);
    for i in 0..4 {
        for n in 0..nb {
            for m in 0..nb {
                let mut s = Rational::zero();
                for j in 0..4 {
                    s = &s + &kq[i][j][n][m];
                }
                cons_exact &= s.is_zero();
                let want = if n == m { cas[i].clone() } else { Rational::zero() };
                cas_exact &= kq[i][i][n][m] == want;
            }
        }
        for j in 0..4 {
            for n in 0..nb {
                for m in 0..nb {
                    let (mut a, mut b) = (Rational::zero(), Rational::zero());
                    for l in 0..nb {
                        a = &a + &(&gq[n][l] * &kq[i][j][l][m]);
                        b = &b + &(&gq[m][l] * &kq[i][j][l][n]);
                    }
                    herm_exact &= a == b;
                }
            }
        }
    }
    let closure_ok = le(&closure, &tiny);
    for (ok, name) in [
        (rational_ok, "rational reconstruction"),
        (imag_ok, "imaginary parts"),
        (gram_equal, "Gram equals stored basis Gram"),
        (closure_ok, "basis closure"),
        (cons_exact, "sum_j T_i.T_j = 0"),
        (cas_exact, "Casimirs"),
        (herm_exact, "G K symmetric"),
    ] {
        if !ok {
            fails.push(format!("{ch} colour: {name}"));
        }
    }
    let disp = |i: usize, j: usize| -> Vec<Vec<String>> { (0..nb).map(|n| (0..nb).map(|m| kq[i][j][n][m].to_string()).collect()).collect() };
    let checks = json!({
        "leg_representation_choice": choice, "conserving_choices": n_conserving,
        "colour_conservation_upper": fnum(&cons_best.upper_bound()), "basis_closure_upper": fnum(&closure.upper_bound()),
        "rational_den_le_1000_contained": rational_ok, "imaginary_parts_contain_zero": imag_ok,
        "gram_exactly_stored": gram_equal, "sum_j_Ti_Tj_zero_exact": cons_exact, "casimirs_exact": cas_exact,
        "G_K_symmetric_exact": herm_exact,
        "gram": gq.iter().map(|r| r.iter().map(|x| x.to_string()).collect::<Vec<_>>()).collect::<Vec<_>>(),
        "T1.T2": disp(0, 1), "T3.T4": disp(2, 3), "T1.T3": disp(0, 2), "T2.T4": disp(1, 3),
    });
    let gram = gq.iter().map(|r| r.iter().map(brat).collect()).collect();
    let k = kq.iter().map(|ki| ki.iter().map(|kij| kij.iter().map(|r| r.iter().map(brat).collect()).collect()).collect()).collect();
    Colour { gram, k, checks, fails }
}

// ------------------------------------------------------------------ contractions
fn loop_f() -> B {
    let pi = b0().pi();
    bi(1) / &(bi(16) * &pi * &pi)
}
fn vsc(a: &V, s: &B) -> V {
    a.iter().map(|x| csc(x, s)).collect()
}
fn vsub(a: &V, b: &V) -> V {
    a.iter().zip(b).map(|(x, y)| csb(x, y)).collect()
}
fn vadd(a: &V, b: &V) -> V {
    a.iter().zip(b).map(|(x, y)| cad(x, y)).collect()
}
fn matv(m: &[Vec<C>], v: &V) -> V {
    (0..v.len()).map(|n| (0..v.len()).fold(c0(), |s, k| cad(&s, &cml(&m[n][k], &v[k])))).collect()
}
fn herm(x: &V, g: &[Vec<B>], y: &V, conj: bool) -> C {
    let mut s = c0();
    for m in 0..x.len() {
        let xm = if conj { x[m].conj() } else { x[m].clone() };
        for n in 0..y.len() {
            s = cad(&s, &csc(&cml(&xm, &y[n]), &g[m][n]));
        }
    }
    s
}
fn eprod(ex: &[B], g: &[Vec<B>], ey: &[B]) -> B {
    let mut s = b0();
    for m in 0..ex.len() {
        for n in 0..ey.len() {
            s = ad(&s, &ml(&ml(&ex[m], &babs(&g[m][n])), &ey[n]));
        }
    }
    s
}
fn absv(v: &V) -> Vec<B> {
    v.iter().map(cabs).collect()
}
fn mdot(p: &[B], q: &[B]) -> B {
    sb(&sb(&sb(&ml(&p[0], &q[0]), &ml(&p[1], &q[1])), &ml(&p[2], &q[2])), &ml(&p[3], &q[3]))
}

struct Gamma {
    g: Vec<Vec<C>>,
    gp: B,
    gnl: B,
}
/// Becher-Neubert one-loop anomalous dimension (colour matrix on coefficient vectors).
fn gamma0(ch: &str, col: &Colour, mom: &[Vec<B>], mt: &B, mu2: &B) -> Res<Gamma> {
    let nb = col.gram.len();
    let cusp = bi(4);
    let pi = b0().pi();
    let s12 = ml(&bi(2), &mdot(&mom[0], &mom[1]));
    let x = mdot(&mom[2], &mom[3]) / &ml(mt, mt);
    let beta = x.acosh();
    let coth = bi(1) / &beta.tanh();
    let lg12 = (mu2.clone() / &s12).log();
    if !beta.is_finite() || !lg12.is_finite() {
        return Err("gamma0: nonfinite kinematic log".into());
    }
    let l12 = C::new(ml(&cusp, &lg12), ml(&cusp, &pi));
    let l34 = C::new(-ml(&ml(&cusp, &coth), &beta), ml(&ml(&cusp, &coth), &pi));
    let mu = mu2.sqrt();
    let mut g = vec![vec![c0(); nb]; nb];
    for n in 0..nb {
        for m in 0..nb {
            let mut z = cad(&csc(&l12, &col.k[0][1][n][m]), &csc(&l34, &col.k[2][3][n][m]));
            for ii in [2usize, 3] {
                for j in [0usize, 1] {
                    let lg = (ml(mt, &mu) / &ml(&bi(2), &mdot(&mom[ii], &mom[j]))).log();
                    z = cad(&z, &cr(ml(&ml(&cusp, &lg), &col.k[ii][j][n][m])));
                }
            }
            g[n][m] = z;
        }
    }
    let cf = bq(4, 3);
    let g_light = if ch == "gg" { bi(-11) } else { ml(&bi(-3), &cf) };
    let diag = ad(&ml(&bi(2), &g_light), &ml(&bi(-4), &cf));
    for n in 0..nb {
        g[n][n] = cad(&g[n][n], &cr(diag.clone()));
    }
    let gp = ml(&bi(-8), &if ch == "gg" { bi(3) } else { cf.clone() });
    let gnl = if ch == "gg" { bq(4, 3) } else { b0() };
    Ok(Gamma { g, gp, gnl })
}

fn fact(j: usize) -> B {
    bi((1..=j as i64).product::<i64>().max(1))
}
fn transport(s: &Series, ell: &B) -> Series {
    let nb = s[0].len();
    (0..5)
        .map(|k| {
            let mut v = vec![c0(); nb];
            for j in 0..=k {
                let w = ell.pow(j as u64) / &fact(j);
                v = vadd(&v, &vsc(&s[k - j], &w));
            }
            v
        })
        .collect()
}
fn transport_err(e: &ESeries, ell: &B) -> ESeries {
    let nb = e[0].len();
    let a = babs(ell);
    (0..5)
        .map(|k| {
            let mut v = vec![b0(); nb];
            for j in 0..=k {
                let w = a.pow(j as u64) / &fact(j);
                for n in 0..nb {
                    v[n] = ad(&v[n], &ml(&w, &e[k - j][n]));
                }
            }
            v
        })
        .collect()
}
/// exact (mu^2)^eps law: fixed MS poles zA = -11 LOOP B, zL = +2/3 LOOP B removed in BOTH channels, then restored
fn scale_series(s: &Series, born: &V, z: &B, ell: &B) -> Series {
    let zz = vsc(born, &ml(z, &loop_f()));
    let mut a1 = s.clone();
    a1[1] = vsub(&a1[1], &zz);
    let mut t = transport(&a1, ell);
    t[1] = vadd(&t[1], &zz);
    t
}

struct SRow {
    born: V,
    a: Series,
    l: Series,
    ea: ESeries,
    el: ESeries,
}
fn rows_at(chn: &Channel, ell: &B, nl_in_a: i64, light_sign: i64) -> Vec<SRow> {
    chn.rows
        .iter()
        .map(|r| {
            let lsig: Series = r.l.iter().map(|v| vsc(v, &bi(light_sign))).collect();
            let a: Series = (0..5).map(|k| vsub(&r.m[k], &vsc(&lsig[k], &bi(nl_in_a)))).collect();
            let ea0: ESeries = (0..5).map(|k| (0..chn.ncol).map(|n| ad(&r.em[k][n], &ml(&bi(nl_in_a.abs()), &r.el[k][n]))).collect()).collect();
            if ell.is_zero() {
                return SRow { born: r.born.clone(), a, l: lsig, ea: ea0, el: r.el.clone() };
            }
            let at = scale_series(&a, &r.born, &bi(-11), ell);
            let lt = scale_series(&lsig, &r.born, &bq(2 * light_sign, 3), ell);
            SRow { born: r.born.clone(), a: at, l: lt, ea: transport_err(&ea0, ell), el: transport_err(&r.el, ell) }
        })
        .collect()
}

/// R1 = sum 2 Re <A0|G|L0>, linear envelope
fn r1(rows: &[SRow], g: &[Vec<B>], conj: bool) -> (B, B, B) {
    let (mut v, mut e, mut im) = (b0(), b0(), b0());
    for r in rows {
        let z = herm(&r.a[2], g, &r.l[2], conj);
        v = ad(&v, &ml(&bi(2), &z.re));
        im = ad(&im, &ml(&bi(2), &z.im));
        let t = ad(&ad(&eprod(&r.ea[2], g, &absv(&r.l[2])), &eprod(&absv(&r.a[2]), g, &r.el[2])), &eprod(&r.ea[2], g, &r.el[2]));
        e = ad(&e, &ml(&bi(2), &t));
    }
    (v, e, im)
}
fn square0(rows: &[SRow], g: &[Vec<B>]) -> (B, B) {
    let (mut v, mut e) = (b0(), b0());
    for r in rows {
        for i in 0..5usize {
            let j = 4 - i;
            v = ad(&v, &ml(&bi(2), &herm(&r.a[i], g, &r.l[j], true).re));
            let t = ad(&ad(&eprod(&r.ea[i], g, &absv(&r.l[j])), &eprod(&absv(&r.a[i]), g, &r.el[j])), &eprod(&r.ea[i], g, &r.el[j]));
            e = ad(&e, &ml(&bi(2), &t));
        }
    }
    (v, e)
}
struct Poles {
    total: B,
    env: B,
    t_l2: B,
    t_l1: B,
    t_a1: B,
}
fn pole_terms(rows: &[SRow], g: &[Vec<B>], gam: &Gamma) -> Poles {
    let lp = loop_f();
    let (mut t_l2, mut t_l1, mut t_a1, mut e) = (b0(), b0(), b0(), b0());
    for r in rows {
        let zc2 = vsc(&r.born, &(ml(&lp, &gam.gp) / &bi(4)));
        let zc1 = vsc(&matv(&gam.g, &r.born), &(lp.clone() / &bi(2)));
        let zl1 = vsc(&r.born, &(ml(&lp, &gam.gnl) / &bi(2)));
        t_l2 = ad(&t_l2, &ml(&bi(2), &herm(&zc2, g, &r.l[4], true).re));
        t_l1 = ad(&t_l1, &ml(&bi(2), &herm(&zc1, g, &r.l[3], true).re));
        t_a1 = ad(&t_a1, &ml(&bi(2), &herm(&r.a[3], g, &zl1, true).re));
        let t = ad(&ad(&eprod(&absv(&zc2), g, &r.el[4]), &eprod(&absv(&zc1), g, &r.el[3])), &eprod(&r.ea[3], g, &absv(&zl1)));
        e = ad(&e, &ml(&bi(2), &t));
    }
    Poles { total: ad(&ad(&t_l2, &t_l1), &t_a1), env: e, t_l2, t_l1, t_a1 }
}
fn vnorm(v: &V) -> B {
    nonneg_sqrt(v.iter().fold(b0(), |s, z| ad(&s, &ml(&z.re, &z.re)) + ml(&z.im, &z.im)))
}
fn pole_test(rows: &[SRow], gam: &Gamma) -> (Value, bool) {
    let lp = loop_f();
    let mut w = vec![b0(); 4];
    let mut skipped = 0;
    for r in rows {
        let nb = vnorm(&r.born);
        if nb.is_zero() {
            skipped += 1;
            continue;
        }
        let den = ml(&lp, &nb);
        let ra2 = vsub(&r.a[0], &vsc(&r.born, &(ml(&lp, &gam.gp) / &bi(4))));
        let ra1 = vsub(&r.a[1], &vsc(&matv(&gam.g, &r.born), &(lp.clone() / &bi(2))));
        let rl1 = vsub(&r.l[1], &vsc(&r.born, &(ml(&lp, &gam.gnl) / &bi(2))));
        for (i, v) in [&ra2, &ra1, &r.l[0], &rl1].into_iter().enumerate() {
            let x = vnorm(v) / &den;
            w[i] = bmax(w[i].clone(), &x);
        }
    }
    let gate = tenp(-6);
    let pass = w.iter().all(|x| le(x, &gate));
    (
        json!({"A_-2_rel_upper": fnum(&w[0].upper_bound()), "A_-1_rel_upper": fnum(&w[1].upper_bound()),
               "L_-2_rel_upper": fnum(&w[2].upper_bound()), "L_-1_rel_upper": fnum(&w[3].upper_bound()),
               "zero_born_rows_skipped": skipped, "gate_rel": "1e-6", "pass": pass}),
        pass,
    )
}

// ------------------------------------------------------------------ event evaluation
struct Spec {
    name: String,
    role: String,
    point: String,
    fixture: String,
    expected: String,
    expected_point: String,
    mixed: String,
    mixed_point: String,
    transport_target: String,
    kinematics: Value,
    calibration: Option<Value>,
}
struct Docs {
    fixture: Value,
    expected: Value,
    mixed: Value,
    released: Option<Value>,
}
struct Summary {
    // (channel, scale) -> (central, envelope upper)
    vals: Vec<(String, String, B, Float)>,
}

fn read_json(path: &str) -> Res<Value> {
    let s = std::fs::read_to_string(path).map_err(|e| format!("read {path}: {e}"))?;
    serde_json::from_str(&s).map_err(|e| format!("parse {path}: {e}"))
}
fn sstr(v: &Value, k: &str) -> Res<String> {
    at(v, k)?.as_str().map(String::from).ok_or_else(|| format!("{k}: not a string"))
}
fn load_specs(v: &Value) -> Res<Vec<Spec>> {
    if at(v, "schema")?.as_str() != Some("nl1-hard-one-loop-cross/inputs/1") {
        return Err("inputs schema".into());
    }
    arr(at(v, "events")?, "events")?
        .iter()
        .map(|e| {
            Ok(Spec {
                name: sstr(e, "name")?,
                role: sstr(e, "role")?,
                point: sstr(e, "point")?,
                fixture: sstr(e, "fixture")?,
                expected: sstr(e, "expected")?,
                expected_point: sstr(e, "expected_point")?,
                mixed: sstr(e, "mixed")?,
                mixed_point: sstr(e, "mixed_point")?,
                transport_target: sstr(e, "transport_target")?,
                kinematics: at(e, "kinematics")?.clone(),
                calibration: e.get("calibration").cloned(),
            })
        })
        .collect()
}
fn load_docs(s: &Spec) -> Res<Docs> {
    let released = match &s.calibration {
        Some(c) => Some(read_json(&sstr(c, "released")?)?),
        None => None,
    };
    Ok(Docs { fixture: read_json(&s.fixture)?, expected: read_json(&s.expected)?, mixed: read_json(&s.mixed)?, released })
}

struct Gates {
    list: Vec<(String, bool)>,
}
impl Gates {
    fn add(&mut self, name: String, ok: bool) {
        self.list.push((name, ok));
    }
    fn fails(&self) -> Vec<String> {
        self.list.iter().filter(|x| !x.1).map(|x| x.0.clone()).collect()
    }
}

fn evaluate(spec: &Spec, docs: &Docs, cols: &[Colour; 2]) -> Res<(Value, Vec<String>, Summary)> {
    let doc = &docs.fixture;
    let mut gates = Gates { list: vec![] };
    // binding
    if sstr(doc, "point")? != spec.point {
        return Err("point binding".into());
    }
    let kin = at(doc, "kinematics")?;
    for k in ["top_mass", "higgs_mass", "mu_squared"] {
        if !same_f64(at(kin, k)?, at(&spec.kinematics, k)?) {
            return Err(format!("kinematics binding: {k}"));
        }
    }
    let mom_v = arr(at(kin, "momenta")?, "momenta")?;
    let mom_f = arr(at(&spec.kinematics, "momenta")?, "frozen momenta")?;
    if mom_v.len() != 5 || mom_f.len() != 5 {
        return Err("momenta count".into());
    }
    let mut mom = vec![];
    for (p, q) in mom_v.iter().zip(mom_f) {
        let (pa, qa) = (arr(p, "momentum")?, arr(q, "momentum")?);
        if pa.len() != 4 || qa.len() != 4 || !pa.iter().zip(qa).all(|(x, y)| same_f64(x, y)) {
            return Err("kinematics binding: momenta".into());
        }
        mom.push(pa.iter().map(|x| bf(num(x, "momentum")?)).collect::<Res<Vec<B>>>()?);
    }
    let mt = bf(num(at(kin, "top_mass")?, "top_mass")?)?;
    let mu2n = bf(num(at(kin, "mu_squared")?, "mu_squared")?)?;
    let mu2t = match spec.transport_target.as_str() {
        "mu2=1" => bi(1),
        "mu2=mt^2" => ml(&mt, &mt),
        _ => return Err("transport target binding".into()),
    };
    let ell_t = (mu2t.clone() / &mu2n).log();
    let mut out = serde_json::Map::new();
    out.insert("schema".into(), json!("nl1-hard-one-loop-cross/results/1"));
    out.insert("event".into(), json!(spec.name));
    out.insert("role".into(), json!(spec.role));
    out.insert("fixture".into(), json!(spec.fixture));
    out.insert("top_mass_stored".into(), at(kin, "top_mass")?.clone());
    out.insert("mu2_S1_native".into(), at(kin, "mu_squared")?.clone());
    out.insert("mu2_S2_transport".into(), json!(spec.transport_target));
    out.insert("ell_S2".into(), jb(&ell_t));
    let mut chans = serde_json::Map::new();
    let mut summary = Summary { vals: vec![] };
    for (ci, ch) in ["qqbar", "gg"].iter().enumerate() {
        let col = &cols[ci];
        for f in &col.fails {
            gates.add(f.clone(), false);
        }
        gates.add(format!("{ch} colour gates"), col.fails.is_empty());
        let chn = load_channel(doc, ch)?;
        let g = &col.gram;
        let mut cobj = serde_json::Map::new();
        cobj.insert("colour_checks".into(), col.checks.clone());
        cobj.insert("structural_null_light_error_orders".into(), json!(chn.structural_null_orders));
        // L_ren - L_bare = (2/3) LOOP B / eps
        let mut lb_ok = true;
        let mut lb_worst = b0();
        for r in &chn.rows {
            // scale: largest light coefficient of the row over all orders (pole included)
            let sc = r.l.iter().flatten().fold(b0(), |m, z| bmax(m, &cabs(z)));
            for k in 0..5 {
                let want = if k == 1 { vsc(&r.born, &ml(&bq(2, 3), &loop_f())) } else { vec![c0(); chn.ncol] };
                let d = vsub(&vsub(&r.l[k], &r.lb[k]), &want);
                let dm = d.iter().fold(b0(), |m, z| bmax(m, &cabs(z)));
                lb_worst = bmax(lb_worst, &dm);
                if !sc.is_zero() {
                    lb_ok &= le(&dm, &ml(&tenp(-14), &sc));
                } else {
                    lb_ok &= le(&dm, &tenp(-300));
                }
            }
        }
        gates.add(format!("{}/{ch} L_ren - L_bare pure pole", spec.name), lb_ok);
        cobj.insert("L_ren_minus_L_bare_max_abs_dev_upper".into(), json!(fnum(&lb_worst.upper_bound())));
        // published S
        let skey = format!("{}/{ch}/renormalized/nl1/0", spec.expected_point);
        let spub = arr(at(&docs.expected, &skey)?, &skey)?;
        if spub.len() != 2 {
            return Err(format!("{skey}: [value, error] required"));
        }
        let s_pub = bf(num(&spub[0], &skey)?)?;
        let s_pub_err = nonneg(&spub[1], &skey)?;
        // mixed n_l n_h reference (contained once)
        let mres = at(at(&docs.mixed, "results")?, &format!("{}/{ch}", spec.mixed_point))?;
        let hard = at(at(mres, "schemes")?, "hard")?;
        let mval = arr(at(at(hard, "one_loop_cross_2L_H")?, "0")?, "mixed cross")?;
        if mval.len() != 2 {
            return Err("mixed cross [re, im]".into());
        }
        let mixed_re = num(&mval[0], "mixed cross")?;
        let mixed_err = nonneg(at(at(at(hard, "cross_error")?, "conditional_absolute_sum")?, "0")?, "mixed error")?;
        num(&mval[1], "mixed cross im")?;
        cobj.insert(
            "contained_once_nl_nh_mixed_reference_S1".into(),
            json!({"value": mixed_re, "conditional_abs_error_upper": quote_up(&mixed_err.upper_bound()),
                   "note": "published n_l n_h subset already INSIDE C; never add it again; n_h^0 remainder not shipped"}),
        );
        for (label, ell) in [("S1_native", b0()), ("S2_transport", ell_t.clone())] {
            let mu2 = if label == "S1_native" { mu2n.clone() } else { mu2t.clone() };
            let rows = rows_at(&chn, &ell, 5, 1);
            let gam = gamma0(ch, col, &mom, &mt, &mu2)?;
            let (c1, e1, im1) = r1(&rows, g, true);
            let (s0, es0) = square0(&rows, g);
            let p = pole_terms(&rows, g, &gam);
            let r2b = sb(&s0, &p.total);
            let env_r2b = ad(&es0, &p.env);
            let d_r2b = sb(&c1, &r2b);
            gates.add(format!("{}/{ch}/{label} |R1-R2b| <= env", spec.name), le(&babs(&d_r2b), &env_r2b));
            let (pt, pass) = pole_test(&rows, &gam);
            gates.add(format!("{}/{ch}/{label} pole cancellation", spec.name), pass);
            // missing orders
            let mut mo = serde_json::Map::new();
            for (nm, t) in [("L2", &p.t_l2), ("L1", &p.t_l1), ("A1", &p.t_a1)] {
                let structural_zero = *ch == "qqbar" && nm == "A1";
                if structural_zero {
                    gates.add(format!("{}/{ch}/{label} missing-order {nm} exactly zero", spec.name), t.is_zero());
                } else {
                    gates.add(format!("{}/{ch}/{label} missing-order {nm} detected", spec.name), gt(&babs(t), &env_r2b));
                }
                mo.insert(format!("drop_{nm}_shift"), jb(t));
            }
            // scale closure
            let mut clos = true;
            if label == "S2_transport" {
                let mell = -ell.clone();
                for (r, raw) in rows.iter().zip(&chn.rows) {
                    let ba = scale_series(&r.a, &raw.born, &bi(-11), &mell);
                    let bl = scale_series(&r.l, &raw.born, &bq(2, 3), &mell);
                    let a0: Series = (0..5).map(|k| vsub(&raw.m[k], &vsc(&raw.l[k], &bi(5)))).collect();
                    for k in 0..5 {
                        for n in 0..chn.ncol {
                            let d1 = csb(&ba[k][n], &a0[k][n]);
                            let d2 = csb(&bl[k][n], &raw.l[k][n]);
                            for d in [d1, d2] {
                                clos &= d.re.contains(&Float::new(PREC)) && d.im.contains(&Float::new(PREC));
                            }
                        }
                    }
                }
                gates.add(format!("{}/{ch}/{label} scale closure", spec.name), clos);
            }
            let tot = total_err(&e1, &c1);
            let mut o = json!({
                "mu2": jb(&mu2),
                "scale_kind": if label == "S1_native" { "fixture scale (native)" } else { "analytic (mu^2)^eps transport of the same amplitudes, not a native evaluation" },
                "C_R1": jb(&c1), "C_R1_envelope_upper": fnum(&e1.upper_bound()), "C_R1_quoted_abs_error": quote_up(&tot),
                "C_R1_imag_part_not_used": jb(&im1),
                "C_R2b_own_square_minus_poles": jb(&r2b), "R2b_envelope_upper": fnum(&env_r2b.upper_bound()),
                "R1_minus_R2b": jb(&d_r2b),
                "own_S_ren_nl1_eps0": jb(&s0), "own_S_envelope_upper": fnum(&es0.upper_bound()),
                "pole_terms": {"total": jb(&p.total), "Zc-2xL2": jb(&p.t_l2), "Zc-1xL1": jb(&p.t_l1), "A1xZl-1": jb(&p.t_a1), "envelope_upper": fnum(&p.env.upper_bound())},
                "missing_order_shifts": Value::Object(mo),
                "pole_cancellation": pt,
            });
            if label == "S2_transport" {
                o["scale_closure_encloses_inputs"] = json!(clos);
            }
            if label == "S1_native" {
                // published square route
                let d_s = sb(&s0, &s_pub);
                gates.add(format!("{}/{ch} own S vs published S (1e-12 rel)", spec.name), le(&babs(&d_s), &ml(&tenp(-12), &babs(&s_pub))));
                let r2 = sb(&s_pub, &p.total);
                let env_r2 = ad(&s_pub_err, &p.env);
                let d_r2 = sb(&c1, &r2);
                gates.add(format!("{}/{ch} |R1-R2(published)| <= env", spec.name), le(&babs(&d_r2), &env_r2));
                o["published_S_ren_nl1_eps0"] = json!([spub[0].clone(), spub[1].clone()]);
                o["own_S_minus_published"] = jb(&d_s);
                o["C_R2_published_square_minus_poles"] = jb(&r2);
                o["R2_envelope_upper"] = json!(fnum(&env_r2.upper_bound()));
                o["R1_minus_R2"] = jb(&d_r2);
                // injected mutations
                let ident: Vec<Vec<B>> = (0..chn.ncol).map(|i| (0..chn.ncol).map(|j| if i == j { bi(1) } else { b0() }).collect()).collect();
                let muts = [
                    ("no_conjugation", r1(&rows, g, false).0),
                    ("identity_gram", r1(&rows, &ident, true).0),
                    ("A_equals_M", r1(&rows_at(&chn, &ell, 0, 1), g, true).0),
                    ("input_light_sign_flip", r1(&rows_at(&chn, &ell, 5, -1), g, true).0),
                    ("nl_4_in_A", r1(&rows_at(&chn, &ell, 4, 1), g, true).0),
                ];
                let mut mj = serde_json::Map::new();
                for (nm, v) in &muts {
                    let det = gt(&babs(&sb(v, &c1)), &e1);
                    gates.add(format!("{}/{ch} mutation {nm} detected", spec.name), det);
                    mj.insert(nm.to_string(), json!({"C": jb(v), "detected": det}));
                }
                let mut zero_rows = 0;
                let mut zero_ok = true;
                let mut per_hel = serde_json::Map::new();
                for (r, raw) in rows.iter().zip(&chn.rows) {
                    let z = herm(&r.a[2], g, &r.l[2], true);
                    if raw.born.iter().all(exact_zero) {
                        zero_rows += 1;
                        zero_ok &= z.re.is_zero();
                    }
                    per_hel.insert(raw.hel.clone(), json!(fnum(&ml(&bi(2), &z.re).center)));
                }
                gates.add(format!("{}/{ch} zero-Born rows contribute exactly 0", spec.name), zero_ok);
                mj.insert("zero_born_rows".into(), json!(zero_rows));
                mj.insert("zero_born_rows_exactly_zero".into(), json!(zero_ok));
                o["mutations"] = Value::Object(mj);
                o["per_helicity_2Re_center"] = Value::Object(per_hel);
            }
            // calibration
            if let (Some(cal), Some(rel)) = (&spec.calibration, &docs.released) {
                let key = sstr(cal, if label == "S1_native" { "native_key" } else { "transport_key" })?;
                if sstr(cal, "rel_tol")? != "1e-11" {
                    return Err("calibration tolerance binding".into());
                }
                let field = sstr(cal, "field")?;
                let rv = bf(num(at(at(at(rel, "headline")?, &format!("{ch}/{key}"))?, &field)?, "released headline")?)?;
                let d = sb(&c1, &rv);
                let ok = le(&babs(&d), &ml(&tenp(-11), &babs(&rv)));
                gates.add(format!("{}/{ch}/{label} calibration vs released ({key})", spec.name), ok);
                o["released_reference"] = json!({"key": format!("headline/{ch}/{key}/{field}"), "value": jb(&rv), "C_minus_released": jb(&d), "pass_rel_1e-11": ok});
            }
            summary.vals.push((ch.to_string(), label.to_string(), c1.clone(), tot));
            cobj.insert(label.into(), o);
        }
        chans.insert(ch.to_string(), Value::Object(cobj));
    }
    out.insert("channels".into(), Value::Object(chans));
    let fails = gates.fails();
    out.insert("gates".into(), Value::Object(gates.list.iter().map(|(k, v)| (k.clone(), json!(v))).collect()));
    out.insert("failed_gates".into(), json!(fails));
    Ok((Value::Object(out), fails, summary))
}

fn table_string(v: &Value) -> String {
    serde_json::to_string_pretty(v).unwrap() + "\n"
}

fn check_targets(spec: &Spec, s: &Summary, targets: &Value) -> Res<Vec<String>> {
    if at(targets, "schema")?.as_str() != Some("nl1-hard-one-loop-cross/targets/1") {
        return Err("targets schema".into());
    }
    let te = at(at(targets, "events")?, &spec.name)?;
    let mut f = vec![];
    for (ch, sc, c, tot) in &s.vals {
        let t = at(at(te, ch)?, sc)?;
        let tc = bf(num(at(t, "central")?, "target central")?)?;
        let tenv = bf(num(at(t, "total_abs_error")?, "target error")?)?;
        if !gt(&tenv, &b0()) {
            f.push(format!("{}/{ch}/{sc} target error not positive", spec.name));
        }
        if !le(&babs(&sb(c, &tc)), &ml(&tenp(-15), &babs(&tc))) {
            f.push(format!("{}/{ch}/{sc} central vs target", spec.name));
        }
        let mine = RealBall::exact(tot.clone());
        if !le(&babs(&sb(&mine, &tenv)), &ml(&tenp(-9), &babs(&tenv))) {
            f.push(format!("{}/{ch}/{sc} error vs target", spec.name));
        }
    }
    Ok(f)
}

fn targets_value(specs: &[Spec], sums: &[Summary]) -> Value {
    let mut ev = serde_json::Map::new();
    for (sp, s) in specs.iter().zip(sums) {
        let mut e = serde_json::Map::new();
        for (ch, sc, c, tot) in &s.vals {
            let cm = e.entry(ch.clone()).or_insert_with(|| json!({}));
            cm[sc.as_str()] = json!({"central": fnum(&c.center), "total_abs_error": fnum(tot)});
        }
        ev.insert(sp.name.clone(), Value::Object(e));
    }
    json!({"schema": "nl1-hard-one-loop-cross/targets/1", "events": ev})
}

fn arg(args: &[String], k: &str) -> Res<String> {
    let i = args.iter().position(|a| a == k).ok_or_else(|| format!("missing {k}"))?;
    args.get(i + 1).cloned().ok_or_else(|| format!("missing value for {k}"))
}

fn licence_gate() -> Res<()> {
    if symbolica::prelude::LicenseManager::is_licensed() { Ok(()) } else { Err("refused: Symbolica licence not active".into()) }
}

fn run() -> Res<i32> {
    let args: Vec<String> = std::env::args().collect();
    let mode = args.get(1).cloned().unwrap_or_default();
    licence_gate()?;
    let inputs = read_json(&arg(&args, "--inputs")?)?;
    let specs = load_specs(&inputs)?;
    let cols = [colour("qqbar"), colour("gg")];
    match mode.as_str() {
        "results" => {
            let name = arg(&args, "--event")?;
            let outp = arg(&args, "--out")?;
            let spec = specs.iter().find(|s| s.name == name).ok_or("unknown --event")?;
            let docs = load_docs(spec)?;
            let (v, fails, _) = evaluate(spec, &docs, &cols)?;
            use std::io::Write;
            let mut fh = std::fs::OpenOptions::new().write(true).create_new(true).open(&outp).map_err(|e| format!("{outp}: {e}"))?;
            fh.write_all(table_string(&v).as_bytes()).map_err(|e| e.to_string())?;
            for f in &fails {
                eprintln!("FAIL {f}");
            }
            eprintln!("{}: {} gates, {} failed", spec.name, v["gates"].as_object().map(|m| m.len()).unwrap_or(0), fails.len());
            Ok(if fails.is_empty() { 0 } else { 1 })
        }
        "targets" => {
            // print targets from a full evaluation (used once to freeze; never to pass a replay)
            let mut sums = vec![];
            for s in &specs {
                let (_, fails, sum) = evaluate(s, &load_docs(s)?, &cols)?;
                if !fails.is_empty() {
                    return Err("refusing to emit targets with failed gates".into());
                }
                sums.push(sum);
            }
            print!("{}", table_string(&targets_value(&specs, &sums)));
            Ok(0)
        }
        "verify" => {
            let targets = read_json(&arg(&args, "--targets")?)?;
            let tables = arg(&args, "--tables")?;
            let mut nfail = 0;
            let mut base = vec![];
            for s in &specs {
                let docs = load_docs(s)?;
                let (v, mut fails, sum) = evaluate(s, &docs, &cols)?;
                fails.extend(check_targets(s, &sum, &targets)?);
                let tp = format!("{tables}/{}.json", s.name);
                let shipped = std::fs::read_to_string(&tp).map_err(|e| format!("{tp}: {e}"))?;
                if shipped != table_string(&v) {
                    fails.push(format!("{}: regenerated table differs from shipped {}.json", s.name, s.name));
                }
                for f in &fails {
                    println!("FAIL {f}");
                }
                println!("{}: {} gates + targets + table bytes: {}", s.name, v["gates"].as_object().map(|m| m.len()).unwrap_or(0), if fails.is_empty() { "PASS" } else { "FAIL" });
                nfail += fails.len();
                base.push(docs);
            }
            let (neg_ok, neg_n) = negative_tests(&specs, &base, &cols, &targets);
            println!("negative tests rejected: {neg_ok}/{neg_n}");
            let pass = nfail == 0 && neg_ok == neg_n;
            println!("verify: {}", if pass { "PASS" } else { "FAIL" });
            Ok(if pass { 0 } else { 1 })
        }
        _ => Err("usage: results|targets|verify --inputs <inputs.json> ...".into()),
    }
}

/// Semantic mutations of in-memory inputs (equivalent to re-pinning the mutated bytes): each must be rejected.
fn negative_tests(specs: &[Spec], base: &[Docs], cols: &[Colour; 2], targets: &Value) -> (usize, usize) {
    let clone_docs = |d: &Docs| Docs { fixture: d.fixture.clone(), expected: d.expected.clone(), mixed: d.mixed.clone(), released: d.released.clone() };
    type Mut = Box<dyn Fn(&mut Docs, &mut Value)>;
    let a = 0usize; // authors event index
    let cal = 1usize;
    let tests: Vec<(&str, usize, Mut)> = vec![
        ("published S key removed", a, Box::new(|d, _| {
            d.expected.as_object_mut().unwrap().remove("authors/gg/renormalized/nl1/0");
        })),
        ("published S value moved 2^20 ulp", a, Box::new(|d, _| {
            let x = d.expected["authors/qqbar/renormalized/nl1/0"][0].as_f64().unwrap();
            d.expected["authors/qqbar/renormalized/nl1/0"][0] = json!(bump(x, 1 << 20));
        })),
        ("published S error null", a, Box::new(|d, _| d.expected["authors/qqbar/renormalized/nl1/0"][1] = Value::Null)),
        ("mu^2 changed", a, Box::new(|d, _| d.fixture["kinematics"]["mu_squared"] = json!(30625.000000000004))),
        ("momentum changed", a, Box::new(|d, _| d.fixture["kinematics"]["momenta"][2][1] = json!(282.1530693762059))),
        ("helicity rows swapped", a, Box::new(|d, _| d.fixture["channels"]["gg"]["helicities"].as_array_mut().unwrap().swap(3, 5))),
        ("colour basis label changed", a, Box::new(|d, _| d.fixture["channels"]["qqbar"]["colour_basis"][1] = json!("delta_ij delta_kl"))),
        ("nonstructural null error", a, Box::new(|d, _| d.fixture["channels"]["qqbar"]["light"]["reported_abs_error"][2] = Value::Null)),
        ("negative error", a, Box::new(|d, _| d.fixture["channels"]["gg"]["helicities"][4]["colour_master_abs_error"][2][0] = json!(-1e-20))),
        ("mixed key removed", a, Box::new(|d, _| {
            d.mixed["results"]["authors/gg"]["schemes"]["hard"].as_object_mut().unwrap().remove("one_loop_cross_2L_H");
        })),
        ("mixed value null", a, Box::new(|d, _| d.mixed["results"]["authors/qqbar"]["schemes"]["hard"]["one_loop_cross_2L_H"]["0"][0] = Value::Null)),
        ("calibration reference changed", cal, Box::new(|d, _| {
            let r = d.released.as_mut().unwrap();
            let x = r["headline"]["gg/mu=mt"]["two_Re_H1const_H1light"].as_f64().unwrap();
            r["headline"]["gg/mu=mt"]["two_Re_H1const_H1light"] = json!(bump(x, 1 << 20));
        })),
        ("target central moved 64 ulp", a, Box::new(|_, t| {
            let x = t["events"]["authors_1tev"]["qqbar"]["S1_native"]["central"].as_f64().unwrap();
            t["events"]["authors_1tev"]["qqbar"]["S1_native"]["central"] = json!(bump(x, 64));
        })),
        ("target error zero", a, Box::new(|_, t| t["events"]["authors_1tev"]["gg"]["S2_transport"]["total_abs_error"] = json!(0.0))),
        ("target error x8 (exponent +3)", a, Box::new(|_, t| {
            let x = t["events"]["authors_1tev"]["gg"]["S1_native"]["total_abs_error"].as_f64().unwrap();
            t["events"]["authors_1tev"]["gg"]["S1_native"]["total_abs_error"] = json!(bump(x, 3 << 52));
        })),
    ];
    let mut ok = 0;
    for (name, ei, m) in &tests {
        let mut d = clone_docs(&base[*ei]);
        let mut t = targets.clone();
        m(&mut d, &mut t);
        let rejected = match evaluate(&specs[*ei], &d, cols) {
            Err(_) => true,
            Ok((_, fails, sum)) => !fails.is_empty() || check_targets(&specs[*ei], &sum, &t).map(|f| !f.is_empty()).unwrap_or(true),
        };
        println!("negative test '{name}': {}", if rejected { "rejected" } else { "NOT REJECTED" });
        ok += rejected as usize;
    }
    (ok, tests.len())
}

/// move a binary64 value by k units in the last place (bit-level, no arithmetic on the value)
fn bump(x: f64, k: u64) -> f64 {
    f64::from_bits(x.to_bits() + k)
}

fn main() {
    match run() {
        Ok(code) => std::process::exit(code),
        Err(e) => {
            eprintln!("error: {e}");
            std::process::exit(2);
        }
    }
}
