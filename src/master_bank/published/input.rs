//! Read numeric literals and integral definitions in the authors' ancillary
//! files as data. No Mathematica expression is evaluated.
use super::*;
use std::collections::BTreeMap;

pub(super) struct Sample {
    pub value: ComplexFloat,
    pub error: Float,
}

fn compact(s: &str) -> String {
    s.replace("\\\n", "")
        .chars()
        .filter(|c| !c.is_whitespace())
        .collect()
}

pub(in crate::master_bank) fn uncomment(input: &str) -> Result<String> {
    let bytes = input.as_bytes();
    let mut out = Vec::new();
    let (mut pos, mut nesting) = (0, 0usize);
    while pos < bytes.len() {
        if bytes[pos..].starts_with(b"(*") {
            nesting += 1;
            pos += 2;
        } else if bytes[pos..].starts_with(b"*)") {
            nesting = nesting
                .checked_sub(1)
                .ok_or_else(|| bad("unexpected comment delimiter"))?;
            pos += 2;
        } else {
            if nesting == 0 {
                out.push(bytes[pos]);
            }
            pos += 1;
        }
    }
    if nesting != 0 {
        return Err(bad("unterminated Mathematica comment"));
    }
    String::from_utf8(out).map_err(|e| bad(e.to_string()))
}

pub(super) fn targets(script: &str) -> Result<Vec<(Family, Vec<u16>)>> {
    let code = compact(&uncomment(script)?);
    let mut shifts = BTreeMap::new();
    let mut masses = BTreeMap::new();
    for statement in code.split(';') {
        let statement = statement.trim();
        if let Some(t) = statement.strip_prefix("Momenta[") {
            let (name, data) = t
                .split_once("]={")
                .ok_or_else(|| bad("malformed momentum declaration"))?;
            let mut slots = Vec::new();
            for item in data.trim_end_matches('}').split(',') {
                let mut terms = item.split('+');
                if terms.next() != Some("k1") {
                    return Err(bad("expected the loop momentum k1"));
                }
                let mut shift = [0; 4];
                for term in terms {
                    let i = match term {
                        "p1" => 0,
                        "p2" => 1,
                        "p3" => 2,
                        "p4" => 3,
                        _ => return Err(bad("unknown external momentum")),
                    };
                    shift[i] += if i < 2 { 1 } else { -1 };
                }
                slots.push(shift);
            }
            shifts.insert(name, slots);
        } else if let Some(t) = statement.strip_prefix("Masses[") {
            let (name, data) = t
                .split_once("]={")
                .ok_or_else(|| bad("malformed mass declaration"))?;
            let slots = data
                .trim_end_matches('}')
                .split(',')
                .map(|m| match m {
                    "0" => Ok(Mass::Zero),
                    "mt2" => Ok(Mass::Top),
                    _ => Err(bad("unknown internal mass")),
                })
                .collect::<Result<Vec<_>>>()?;
            masses.insert(name, slots);
        }
    }
    let (_, t) = code
        .split_once("Masters={")
        .ok_or_else(|| bad("missing master definitions"))?;
    let (t, _) = t
        .split_once("};")
        .ok_or_else(|| bad("unterminated master definitions"))?;
    t.split("Term[")
        .skip(1)
        .map(|term| {
            let (name, indices) = term
                .split_once(",D,{")
                .ok_or_else(|| bad("unsupported target dimension"))?;
            let (indices, _) = indices
                .split_once("}]")
                .ok_or_else(|| bad("malformed power vector"))?;
            let powers = indices
                .split(',')
                .map(|v| v.parse::<u16>().map_err(|e| bad(e.to_string())))
                .collect::<Result<Vec<_>>>()?;
            let q = shifts
                .get(name)
                .ok_or_else(|| bad(format!("missing chords for {name}")))?;
            let m = masses
                .get(name)
                .ok_or_else(|| bad(format!("missing masses for {name}")))?;
            if q.len() != powers.len() || m.len() != powers.len() {
                return Err(bad("inconsistent family and powers"));
            }
            let propagators = q
                .iter()
                .zip(m)
                .map(|(&shift, &mass)| Propagator { shift, mass })
                .collect();
            Ok((Family { propagators }, powers))
        })
        .collect()
}

pub(super) fn config(text: &str) -> Result<Vec<Rational>> {
    let data = compact(text);
    let (vars, rest) = data
        .strip_prefix("{{")
        .and_then(|d| d.split_once("},{"))
        .ok_or_else(|| bad("malformed reference configuration"))?;
    let (samples, precision) = rest
        .split_once("},")
        .ok_or_else(|| bad("missing reference precision"))?;
    if precision != "36}" {
        return Err(bad("unexpected source precision"));
    }
    let expected = dimensionful();
    let parse = |s: &str| {
        rug::Rational::parse(s)
            .map(|q| Rational::from(rug::Rational::from(q)))
            .map_err(|e| bad(e.to_string()))
    };
    let settings = vars
        .split(',')
        .map(|s| {
            let (key, v) = s
                .split_once("->")
                .ok_or_else(|| bad("unsupported configuration entry"))?;
            Ok((key, parse(v)?))
        })
        .collect::<Result<BTreeMap<_, _>>>()?;
    for (key, value) in ["s12", "s13", "s14", "s23", "s24", "s34", "mt2"]
        .into_iter()
        .zip(expected)
    {
        if settings.get(key) != Some(&value) {
            return Err(bad(format!(
                "source coordinate {key} does not match the published point"
            )));
        }
    }
    let eps = samples.split(',').map(parse).collect::<Result<Vec<_>>>()?;
    if eps
        != (101..=108)
            .map(|v| Rational::from((v, 1_000_000)))
            .collect::<Vec<_>>()
    {
        return Err(bad("unexpected regulator samples"));
    }
    Ok(eps)
}

pub(in crate::master_bank) fn literal(s: &str, p: Precision) -> Result<(Float, Float)> {
    let (a, exp) = match s.split_once("*^") {
        Some((a, b)) => (a, b.parse::<i32>().map_err(|e| bad(e.to_string()))?),
        None => (s, 0),
    };
    let (mantissa, digits) = a
        .split_once('`')
        .ok_or_else(|| bad("missing source precision"))?;
    let absolute = digits.starts_with('`');
    let digits = digits
        .trim_start_matches('`')
        .parse::<f64>()
        .map_err(|e| bad(e.to_string()))?;
    let input = mantissa.parse::<f64>().map_err(|e| bad(e.to_string()))?;
    if !digits.is_finite() || !input.is_finite() {
        return Err(bad("nonfinite reference literal"));
    }
    let exponent = exp - digits.floor() as i32
        + if absolute {
            0
        } else if input == 0. {
            1
        } else {
            input.abs().log10().floor() as i32 + 1
        };
    let text = format!("{mantissa}e{exp}");
    let value = rug::Float::parse(&text).map_err(|e| bad(e.to_string()))?;
    let value = Float::with_val(p.bits, rug::Float::with_val(p.bits, value));
    let err = p.powi(&p.i(10), i64::from(exponent)).re;
    Ok((value, err))
}

pub(super) fn values(text: &str, p: Precision) -> Result<Vec<Vec<Sample>>> {
    let text = compact(text);
    let rows = text
        .strip_prefix("{{")
        .and_then(|x| x.strip_suffix("}}"))
        .ok_or_else(|| bad("malformed numeric table"))?;
    rows.split("},{")
        .map(|row| {
            row.split(',')
                .map(|item| {
                    let expr = item
                        .strip_suffix("*I")
                        .ok_or_else(|| bad("expected a complex measurement"))?;
                    let bytes = expr.as_bytes();
                    let split = (1..bytes.len())
                        .find(|&i| (bytes[i] == b'+' || bytes[i] == b'-') && bytes[i - 1] != b'^')
                        .ok_or_else(|| bad("invalid complex literal"))?;
                    let (re, ar) = literal(&expr[..split], p)?;
                    let (im, ai) = literal(&expr[split..], p)?;
                    Ok(Sample {
                        value: Complex::new(re, im),
                        error: ar + ai,
                    })
                })
                .collect()
        })
        .collect()
}
