//! Original binary64 samples and exact rational source differences share the unrounded arithmetic path.
use rug::Rational;
use serde::Deserialize;
#[derive(Deserialize)]
#[serde(untagged)]
pub enum Number {
    Binary64(f64),
    Rational(String),
}
impl Number {
    pub fn exact(&self) -> Result<Rational, String> {
        match self {
            Self::Binary64(x) => {
                Rational::from_f64(*x).ok_or_else(|| "nonfinite native weight".into())
            }
            Self::Rational(s) => Rational::parse(s)
                .map(Rational::from)
                .map_err(|e| e.to_string()),
        }
    }
}
