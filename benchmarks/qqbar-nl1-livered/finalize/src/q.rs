//! Exact cells. Every number is the exact rational value of its input decimal string; arithmetic is addition,
//! subtraction and halving only, so no rounding happens anywhere in the combination. A value that is not
//! available is `None` and carries the labels of the missing inputs; it is never replaced by zero. Errors are
//! linear sums; an unavailable error makes the sum unavailable (again with labels), never zero.
use numerica::domains::float::{Float, Real};
use numerica::domains::rational::Rational;
use qqlive_core::util::{render_decimal, rstr};
use serde_json::{Value, json};
use std::collections::BTreeSet;

pub type Q = Rational;

pub const VALUE_SIG: usize = 34;
pub const ERR_SIG: usize = 4;
/// MPFR precision for the two diagnostic normalisation constants
pub const PREC: u32 = 256;

pub fn qz() -> Q {
    Rational::new(0, 1)
}
pub fn qn(n: i64, d: i64) -> Q {
    Rational::new(n, d)
}

/// |x| <= t
pub fn le_abs(x: &Q, t: &Q) -> bool {
    x.abs() <= *t
}

/// a = 1/(16 pi^2) as an exact rational image of a 256-bit MPFR value (relative error < 2^-250)
pub fn loop_factor_q() -> Q {
    let pi = Float::with_val(PREC, 0i64).pi();
    let v = Float::with_val(PREC, 1i64) / (Float::with_val(PREC, 16i64) * pi.clone() * pi);
    v.to_rational()
}

/// short decimal (f64-like) rendering of an exact rational for diagnostics
pub fn short(x: &Q) -> String {
    render_decimal(x, 4, 0).0
}

/// A real exact quantity with its error.
#[derive(Clone, Debug)]
pub struct R {
    pub v: Option<Q>,
    pub e: Option<Q>,
    /// labels of unavailable inputs this value depends on
    pub vmiss: BTreeSet<String>,
    /// labels of unavailable errors this error depends on
    pub emiss: BTreeSet<String>,
}

impl R {
    pub fn known(v: Q, e: Option<Q>, elabel: &str) -> R {
        let mut emiss = BTreeSet::new();
        if e.is_none() {
            emiss.insert(elabel.to_string());
        }
        R { v: Some(v), e, vmiss: BTreeSet::new(), emiss }
    }
    pub fn missing(label: &str) -> R {
        let mut vmiss = BTreeSet::new();
        vmiss.insert(label.to_string());
        R { v: None, e: None, vmiss, emiss: BTreeSet::new() }
    }
    pub fn exact(v: Q) -> R {
        R { v: Some(v), e: Some(qz()), vmiss: BTreeSet::new(), emiss: BTreeSet::new() }
    }
    pub fn add(&self, o: &R) -> R {
        let v = match (&self.v, &o.v) {
            (Some(a), Some(b)) => Some(a + b),
            _ => None,
        };
        let mut vmiss = self.vmiss.clone();
        vmiss.extend(o.vmiss.iter().cloned());
        let mut emiss = self.emiss.clone();
        emiss.extend(o.emiss.iter().cloned());
        let e = if v.is_none() {
            None
        } else {
            match (&self.e, &o.e) {
                (Some(a), Some(b)) => Some(a + b),
                _ => None,
            }
        };
        if v.is_none() {
            emiss.clear();
        }
        R { v, e, vmiss, emiss }
    }
    pub fn neg(&self) -> R {
        R { v: self.v.as_ref().map(|x| -x.clone()), ..self.clone() }
    }
    pub fn sub(&self, o: &R) -> R {
        self.add(&o.neg())
    }
    /// multiply by an exact rational constant (errors scale by its absolute value)
    pub fn scale(&self, c: &Q) -> R {
        R { v: self.v.as_ref().map(|x| x * c), e: self.e.as_ref().map(|x| x * &c.abs()), ..self.clone() }
    }
    pub fn avail(&self) -> bool {
        self.v.is_some()
    }
    pub fn to_json(&self) -> Value {
        match &self.v {
            None => json!({"value": null, "err": null, "exact": null, "unavailable_inputs": self.vmiss}),
            Some(v) => {
                let (vs, vr) = render_decimal(v, VALUE_SIG, 0);
                let resid = (v - &vr).abs();
                let es = self.e.as_ref().map(|e| render_decimal(&(e + &resid), ERR_SIG, 1).0);
                let mut o = json!({"value": vs, "err": es, "exact": rstr(v)});
                if es.is_none() {
                    o["err_unavailable_inputs"] = json!(self.emiss);
                }
                o
            }
        }
    }
}

/// A complex exact quantity: Re and Im with separate errors.
#[derive(Clone, Debug)]
pub struct Cx {
    pub re: R,
    pub im: R,
}

impl Cx {
    pub fn add(&self, o: &Cx) -> Cx {
        Cx { re: self.re.add(&o.re), im: self.im.add(&o.im) }
    }
    pub fn sub(&self, o: &Cx) -> Cx {
        Cx { re: self.re.sub(&o.re), im: self.im.sub(&o.im) }
    }
    pub fn neg(&self) -> Cx {
        Cx { re: self.re.neg(), im: self.im.neg() }
    }
    pub fn avail(&self) -> bool {
        self.re.avail() && self.im.avail()
    }
    pub fn zero() -> Cx {
        Cx { re: R::exact(qz()), im: R::exact(qz()) }
    }
    pub fn to_json(&self) -> Value {
        json!({"re": self.re.to_json(), "im": self.im.to_json()})
    }
}

/// Laurent coefficients eps^-4..eps^0
pub type Ser = [Cx; 5];

pub fn ser_add(a: &Ser, b: &Ser) -> Ser {
    std::array::from_fn(|k| a[k].add(&b[k]))
}
pub fn ser_sub(a: &Ser, b: &Ser) -> Ser {
    std::array::from_fn(|k| a[k].sub(&b[k]))
}
pub fn ser_json(s: &Ser) -> Value {
    Value::Array(s.iter().map(|c| c.to_json()).collect())
}
pub fn order_label(k: usize) -> String {
    format!("eps^{}", k as i32 - 4)
}
