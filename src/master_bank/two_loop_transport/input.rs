//! Read the arithmetic, compressed sparse matrices and measured values in
//! the published tables without evaluating Wolfram Language programs.
use super::*;
use crate::master_bank::published::input::{literal, uncomment};

fn wrapped<'a>(s: &'a str, prefix: &str, suffix: &str) -> Result<&'a str> {
    s.trim()
        .strip_prefix(prefix)
        .and_then(|x| x.strip_suffix(suffix))
        .ok_or_else(|| {
            bad(format!(
                "expected {prefix}…{suffix} in the penta-bubble table"
            ))
        })
}

fn fields(s: &str) -> Result<Vec<&str>> {
    if s.trim().is_empty() {
        return Ok(vec![]);
    }
    let mut depth = 0i32;
    let mut start = 0;
    let mut out = vec![];
    for (i, c) in s.char_indices() {
        match c {
            '(' | '[' | '{' => depth += 1,
            ')' | ']' | '}' => depth -= 1,
            ',' if depth == 0 => {
                out.push(s[start..i].trim());
                start = i + 1
            }
            _ => (),
        }
        if depth < 0 {
            return Err(bad("unbalanced bracket in the ancillary data"));
        }
    }
    if depth != 0 {
        return Err(bad("unterminated bracket in the ancillary data"));
    }
    out.push(s[start..].trim());
    Ok(out)
}

pub(super) fn list(s: &str) -> Result<Vec<&str>> {
    fields(wrapped(s, "{", "}")?)
}

pub(super) fn rational(s: &str) -> Result<Rational> {
    let s = s.replace(['(', ')', ' '], "");
    rug::Rational::parse(s)
        .map(|v| Rational::from(rug::Rational::from(v)))
        .map_err(|e| bad(e.to_string()))
}

pub(super) fn points(source: &str) -> Result<Vec<Coordinates>> {
    list(source)?
        .into_iter()
        .map(|data| {
            let mut coords = BTreeMap::new();
            for element in list(data)? {
                let (name, value) = element
                    .split_once("->")
                    .ok_or_else(|| bad("expected a labelled invariant"))?;
                coords.insert(name.trim(), rational(value.trim())?);
            }
            VARIABLES
                .map(|name| {
                    coords
                        .remove(name)
                        .ok_or_else(|| bad(format!("missing invariant {name}")))
                })
                .into_iter()
                .collect::<Result<Vec<_>>>()?
                .try_into()
                .map_err(|_| bad("wrong chart dimension"))
        })
        .collect()
}

pub(super) fn roots(source: &str) -> Result<BTreeMap<String, String>> {
    let s = uncomment(source)?;
    let mut roots = BTreeMap::new();
    for row in list(&s)? {
        let (name, body) = row
            .split_once("->")
            .ok_or_else(|| bad("invalid root definition"))?;
        if let Some(radicand) = body
            .trim()
            .strip_prefix("root[")
            .and_then(|s| s.strip_suffix(']'))
        {
            roots.insert(name.trim().to_owned(), radicand.to_owned());
        }
    }
    Ok(roots)
}

/// Retain exact rational entries. Mathematica stores zero-based CSR offsets
/// and one-based columns in singleton arrays.
type LetterMatrix = (String, Vec<Vec<Atom>>);
pub(super) fn letters(
    matrices: &str,
    forms: &str,
    rank: usize,
    initial: &[usize],
) -> Result<(Vec<usize>, Vec<LetterMatrix>)> {
    let text = uncomment(forms)?;
    let forms = list(&text)?;
    let matrices = list(matrices)?;
    if forms.len() != 152 || matrices.len() != forms.len() {
        return Err(bad("expected 152 paired canonical one-forms and matrices"));
    }
    let mut sparse = Vec::new();
    for (matrix, form) in matrices.into_iter().zip(forms) {
        let outer = fields(wrapped(matrix, "SparseArray[", "]")?)?;
        if outer.len() != 4
            || outer[0] != "Automatic"
            || outer[2] != "0"
            || list(outer[1])? != [rank.to_string(), rank.to_string()]
        {
            return Err(bad("invalid published sparse-array dimension"));
        }
        let structure = list(outer[3])?;
        if structure.len() != 3 || structure[0] != "1" {
            return Err(bad("invalid CSR header"));
        }
        let positions = list(structure[1])?;
        if positions.len() != 2 {
            return Err(bad("invalid CSR row/column table"));
        }
        let index = |s: &str| s.parse::<usize>().map_err(|e| bad(e.to_string()));
        let offsets = list(positions[0])?
            .into_iter()
            .map(index)
            .collect::<Result<Vec<_>>>()?;
        let cols = list(positions[1])?
            .into_iter()
            .map(|s| index(wrapped(s, "{", "}")?))
            .collect::<Result<Vec<_>>>()?;
        let values = list(structure[2])?;
        if offsets.len() != rank + 1
            || offsets[0] != 0
            || offsets.windows(2).any(|v| v[0] > v[1])
            || offsets[rank] != values.len()
            || cols.len() != values.len()
            || cols.iter().any(|i| !(1..=rank).contains(i))
        {
            return Err(bad("out-of-range CSR structure"));
        }
        if values.is_empty() {
            continue;
        }
        let mut entries = Vec::new();
        for row in 0..rank {
            for k in offsets[row]..offsets[row + 1] {
                entries.push((row + 1, cols[k], rational(values[k])?));
            }
        }
        sparse.push((form, entries));
    }
    let mut closure = initial.iter().copied().collect::<BTreeSet<_>>();
    loop {
        let previous = closure.len();
        for (_, rows) in &sparse {
            for (i, j, _) in rows {
                if closure.contains(i) {
                    closure.insert(*j);
                }
            }
        }
        if previous == closure.len() {
            break;
        }
    }
    let rows = closure.into_iter().collect::<Vec<_>>();
    let position = rows
        .iter()
        .enumerate()
        .map(|(i, r)| (*r, i))
        .collect::<BTreeMap<_, _>>();
    let mut out = Vec::new();
    for (form, entries) in sparse {
        let mut selected = entries
            .iter()
            .filter(|(i, _, _)| position.contains_key(i))
            .peekable();
        if selected.peek().is_none() {
            continue;
        }
        let formula=wrapped(form,"dLog[","]").map_err(|_|Error::Unsupported(
            "this penta-box derivative closure contains non-dlog one-forms with nested square roots; its auxiliary basis is required".into()))?;
        let mut m = vec![vec![Atom::zero(); rows.len()]; rows.len()];
        for (i, j, x) in selected {
            m[position[i]][position[j]] = Atom::num(x.clone());
        }
        out.push((formula.to_owned(), m));
    }
    Ok((rows, out))
}

/// Read the physical AMFlow boundary or its held-out DiffExp table. Every
/// printed component keeps the absolute precision annotated beside that value.
pub fn measured_values(path: &Path, p: Precision) -> Result<CanonicalValues> {
    let text = uncomment(&std::fs::read_to_string(path)?)?
        .replace("\\\n", "")
        .chars()
        .filter(|c| !c.is_whitespace())
        .collect::<String>();
    let mut values = vec![Vec::new(); 5];
    let mut errors = vec![Vec::new(); 5];
    let mut verified = 100u32;
    let components = list(&text)?;
    if !matches!(components.len(), 18 | 19 | 111) {
        return Err(bad("incomplete two-loop canonical master table"));
    }
    for component in components {
        let row = list(component)?;
        if row.len() != 5 {
            return Err(bad(
                "penta-bubble source must cover weights zero through four",
            ));
        }
        for (k, entry) in row.into_iter().enumerate() {
            let number = |s: &str| {
                if s.contains('`') {
                    literal(s, p)
                } else {
                    Ok((p.rational(&rational(s)?).re, p.real(0)))
                }
            };
            let estimate = if let Some(v) = entry.strip_suffix("*I") {
                let pos = v
                    .as_bytes()
                    .windows(2)
                    .position(|q| q[0] != b'^' && (q[1] == b'+' || q[1] == b'-'))
                    .map(|i| i + 1);
                let (real, imaginary) = match pos {
                    Some(i) => (&v[..i], &v[i..]),
                    None => ("0", v),
                };
                let (a, ea) = number(real)?;
                let (b, eb) = number(imaginary)?;
                (Complex::new(a, b), ea + eb)
            } else {
                let (a, ea) = number(entry)?;
                (Complex::new(a, p.real(0)), ea)
            };
            let scale = p.norm(&estimate.0).to_f64().max(1.);
            verified = verified.min(
                (-(estimate.1.to_f64() / scale).log10())
                    .floor()
                    .clamp(0., 100.) as u32,
            );
            values[k].push(estimate.0);
            errors[k].push(estimate.1);
        }
    }
    Ok(CanonicalValues {
        coefficients: values,
        errors,
        verified_digits: verified,
    })
}
/// Literal support of the published T1 masters in a propagator sector.
/// The first eight topology indices correspond to rho1 through rho8.
pub(super) fn t1_sector_masks(text: &str) -> Result<Vec<u8>> {
    let mut result = Vec::new();
    for line in text
        .lines()
        .filter_map(|s| s.trim().strip_prefix("Topology[{"))
    {
        let indices = line
            .split_once('}')
            .ok_or_else(|| bad("missing end of T1 topology indices"))?
            .0
            .split(',')
            .map(|p| {
                p.trim()
                    .parse::<i32>()
                    .map_err(|_| bad("malformed T1 topology power"))
            })
            .collect::<Result<Vec<_>>>()?;
        if indices.len() != 11 || indices[8..].iter().any(|p| *p != 0) {
            return Err(bad(
                "expected eight propagators and three unused ISP slots in T1 basis",
            ));
        }
        result.push(
            indices[..8]
                .iter()
                .enumerate()
                .fold(0u8, |mask, (i, p)| mask | ((u8::from(*p > 0)) << i)),
        );
    }
    if result.len() != 111 {
        return Err(bad("incomplete 111-master published T1 basis"));
    }
    Ok(result)
}
