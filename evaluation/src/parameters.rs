//! Masses, couplings and exact numbers of the input.
use super::error::{Error, Result};
use rug::{Float, Integer, Rational, ops::Pow};

/// A decimal number or a fraction as it stands in the input, without a detour through a double.
pub fn exact(text: &str) -> Result<Rational> {
    let t = text.trim();
    let bad = || Error::InvalidInput(format!("{:?} is not a decimal number or a fraction", t.chars().take(60).collect::<String>()));
    let decimal = |s: &str| -> Option<Rational> {
        let (mantissa, exponent) = match s.find(['e', 'E']) {
            Some(i) => (&s[..i], s[i + 1..].parse::<i32>().ok()?),
            None => (s, 0),
        };
        let (negative, plain) = match mantissa.strip_prefix('-') {
            Some(m) => (true, m),
            None => (false, mantissa.strip_prefix('+').unwrap_or(mantissa)),
        };
        let (whole, part) = plain.split_once('.').unwrap_or((plain, ""));
        if whole.len() + part.len() == 0 || whole.len() + part.len() > 400 || exponent.unsigned_abs() > 1000 {
            return None;
        }
        if !whole.bytes().chain(part.bytes()).all(|c| c.is_ascii_digit()) {
            return None;
        }
        let digits = Integer::from_str_radix(&format!("0{whole}{part}"), 10).ok()?;
        let shift = exponent - part.len() as i32;
        let power = Integer::from(10).pow(shift.unsigned_abs());
        let x = if shift < 0 { Rational::from((digits, power)) } else { Rational::from(digits * power) };
        Some(if negative { -x } else { x })
    };
    match t.split_once('/') {
        None => decimal(t).ok_or_else(bad),
        Some((n, d)) => {
            let (n, d) = (decimal(n).ok_or_else(bad)?, decimal(d).ok_or_else(bad)?);
            if d.is_zero() { Err(bad()) } else { Ok(n / d) }
        }
    }
}

/// A double as the shortest decimal number that gives it back: 173.3 is 1733/10.
pub fn shortest(x: f64) -> Result<Rational> {
    if !x.is_finite() {
        return Err(Error::InvalidInput("numbers must be finite".into()));
    }
    exact(&format!("{x:e}"))
}

/// `n/d`, as the programs for one event read it.
pub(super) fn fraction(x: &Rational) -> String {
    format!("{}/{}", x.numer(), x.denom())
}

/// The masses, the couplings and the number of light flavours. All numbers are kept exactly.
#[derive(Clone, Debug, PartialEq)]
pub struct Parameters {
    /// Top mass in GeV, on shell.
    pub mt: Rational,
    /// Higgs mass in GeV.
    pub mh: Rational,
    /// Strong coupling, five light flavours, the top decoupled. Only for `Normalization::MatrixElement`.
    pub alpha_s: Rational,
    /// Fermi constant in GeV^-2. Only for `Normalization::MatrixElement`: the Yukawa coupling is m_t/v.
    pub gf: Rational,
    /// Number of massless flavours in the loops and in the running of the coupling.
    pub n_light: u32,
}

impl Default for Parameters {
    fn default() -> Self {
        let number = |t: &str| exact(t).expect("a literal");
        Self { mt: number("173.3"), mh: number("125"), alpha_s: number("0.118"), gf: number("1.16639e-5"), n_light: 5 }
    }
}

impl Parameters {
    pub fn validate(&self) -> Result<()> {
        for (name, x) in [("mt", &self.mt), ("mh", &self.mh), ("alpha_s", &self.alpha_s), ("gf", &self.gf)] {
            if *x <= 0 {
                return Err(Error::InvalidInput(format!("{name} must be positive")));
            }
        }
        if self.n_light > 5 {
            return Err(Error::InvalidInput("n_light must be 0 to 5".into()));
        }
        Ok(())
    }
    /// Vacuum expectation value of the Higgs field in GeV, (sqrt(2) G_F)^(-1/2).
    pub fn vev(&self) -> f64 {
        (std::f64::consts::SQRT_2 * nearest(&self.gf)).sqrt().recip()
    }
    /// The inputs as text, in the order of the constructor: decimal where they are, else fractions.
    pub fn inputs(&self) -> [(&'static str, String); 5] {
        [
            ("mt", plain(&self.mt)),
            ("mh", plain(&self.mh)),
            ("alpha_s", plain(&self.alpha_s)),
            ("gf", plain(&self.gf)),
            ("n_light", self.n_light.to_string()),
        ]
    }
}

/// The nearest double; `Rational::to_f64` rounds towards zero.
pub fn nearest(x: &Rational) -> f64 {
    Float::with_val(53, x).to_f64()
}

/// The shortest text: a double's decimal if that is the number, else the fraction.
pub fn plain(x: &Rational) -> String {
    let d = nearest(x);
    if exact(&format!("{d:e}")).is_ok_and(|y| y == *x) { format!("{d}") } else { x.to_string() }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn numbers_are_read_exactly() {
        for (a, b) in [("173.3", "1733/10"), ("1.733e2", "1733/10"), (" -0.25 ", "-1/4"), ("+3", "3"), ("1.5/0.5", "3"), ("1e-3", "1/1000")] {
            assert_eq!(exact(a).unwrap(), exact(b).unwrap(), "{a}");
        }
        for bad in ["", "x", "1.2.3", "1/0", "--1", "1e", ".", "nan", "1/2/3", "0x3", "1e9999", "inf"] {
            assert!(exact(bad).is_err(), "{bad}");
        }
        assert_eq!(shortest(173.3).unwrap(), exact("173.3").unwrap());
        assert!(shortest(f64::NAN).is_err());
        assert_eq!(Parameters::default().inputs().map(|x| x.1), ["173.3", "125", "0.118", "0.0000116639", "5"]);
        assert!((Parameters::default().vev() - 246.2186).abs() < 1e-3);
    }
}
