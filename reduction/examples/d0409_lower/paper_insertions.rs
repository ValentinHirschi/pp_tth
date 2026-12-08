//! Evaluate the published T1 and T2 insertions at exact regulator and independent propagator values.
use super::*;
struct Parser<'a> {
    s: &'a [u8],
    i: usize,
    env: &'a BTreeMap<String, C>,
}
impl Parser<'_> {
    fn next(&self) -> Option<u8> {
        self.s.get(self.i).copied()
    }
    fn expr(&mut self) -> Result<C, String> {
        let mut out = self.term()?;
        loop {
            match self.next() {
                Some(b'+') => {
                    self.i += 1;
                    add(&mut out, &self.term()?);
                }
                Some(b'-') => {
                    self.i += 1;
                    let a = self.term()?;
                    out[0] -= &a[0];
                    out[1] -= &a[1];
                }
                _ => return Ok(out),
            }
        }
    }
    fn term(&mut self) -> Result<C, String> {
        let mut out = self.unary()?;
        loop {
            match self.next() {
                Some(b'*') => {
                    self.i += 1;
                    out = mul(&out, &self.unary()?);
                }
                Some(b'/') => {
                    self.i += 1;
                    out = mul(&out, &inv(&self.unary()?));
                }
                _ => return Ok(out),
            }
        }
    }
    fn unary(&mut self) -> Result<C, String> {
        if self.next() == Some(b'-') {
            self.i += 1;
            return Ok(self.unary()?.map(|c| -c));
        }
        let mut out = self.atom()?;
        if self.next() == Some(b'^') {
            self.i += 1;
            let p = self.unary()?;
            if p[1] != 0 || p[0].denom() != &1 {
                return Err("noninteger exponent in published master".into());
            }
            let n = p[0].numer().to_i32().ok_or("exponent too large")?;
            if n < 0 {
                out = inv(&out);
            }
            let y = out;
            out = [Q::from(1), Q::new()];
            for _ in 0..n.unsigned_abs() {
                out = mul(&out, &y);
            }
        }
        Ok(out)
    }
    fn atom(&mut self) -> Result<C, String> {
        if self.next() == Some(b'(') {
            self.i += 1;
            let v = self.expr()?;
            if self.next() != Some(b')') {
                return Err("unmatched published parenthesis".into());
            }
            self.i += 1;
            return Ok(v);
        }
        let a = self.i;
        while self
            .next()
            .is_some_and(|v| v.is_ascii_alphanumeric() || v == b'_')
        {
            self.i += 1;
        }
        if self.i == a {
            return Err("invalid atom in published insertion".into());
        }
        let t = std::str::from_utf8(&self.s[a..self.i]).unwrap();
        if t.as_bytes()[0].is_ascii_digit() {
            Ok([q(t)?, Q::new()])
        } else {
            self.env
                .get(t)
                .cloned()
                .ok_or_else(|| format!("unknown published atom {t}"))
        }
    }
}
fn insertion(line: &str, env: &BTreeMap<String, C>) -> Result<C, String> {
    let raw = line
        .split_once("Insertion[")
        .ok_or("missing Insertion")?
        .1
        .split(']')
        .next()
        .unwrap()
        .split_whitespace()
        .collect::<String>();
    let mut src = Parser {
        s: raw.as_bytes(),
        i: 0,
        env,
    };
    let c = src.expr()?;
    if src.next().is_some() {
        return Err("trailing insertion tokens".into());
    }
    Ok(c)
}
fn raw_insertion(key: &str, env: &BTreeMap<String, C>) -> Result<C, String> {
    let (_, word) = key.split_once('_').ok_or("bad raw label")?;
    let prop = |k: char| inv(&env[&format!("z{k}")]);
    if word == "unit" {
        Ok([Q::from(1), Q::new()])
    } else if word == "mu5" {
        Ok(mul(&env["Mu11"], &prop('5')))
    } else if matches!(word, "2plus3" | "3plus4") {
        let (a, b) = if word == "2plus3" {
            ('2', '3')
        } else {
            ('3', '4')
        };
        let mut v = prop(a);
        add(&mut v, &prop(b));
        Ok(v)
    } else {
        Ok(word
            .chars()
            .fold([Q::from(1), Q::new()], |c, k| mul(&c, &prop(k))))
    }
}
pub(super) fn check(
    lines: &[&str],
    env: &BTreeMap<String, C>,
    links: &[Link],
) -> Result<(usize, Vec<Value>), String> {
    let raw = links
        .iter()
        .map(|s| s.raw.as_str())
        .collect::<BTreeSet<_>>();
    let mut count = 0;
    let mut definitions = vec![];
    let used = links.iter().map(|l| l.row).collect::<BTreeSet<_>>();
    for row in used {
        definitions.push(json!({"row":row,"source":lines[row-1]}));
    }
    for e in [
        Q::from((-2, 7)),
        Q::from((1, 13)),
        Q::from((3, 19)),
        Q::from((-4, 31)),
    ] {
        for seed in [5, 13, 19] {
            let mut env = env.clone();
            env.insert("ep".into(), [e.clone(), Q::new()]);
            env.insert("Mu11".into(), [Q::from((seed + 2, seed + 7)), Q::new()]);
            for i in 1..=11 {
                env.insert(
                    format!("z{i}"),
                    [Q::from((seed + 3 * i, 2 * i + 1)), Q::new()],
                );
            }
            for key in &raw {
                let mut result = zero();
                for l in links.iter().filter(|x| x.raw == *key) {
                    let val = poly::eval(&l.n, &e) / poly::eval(&l.d, &e);
                    let a = if l.root == "one" {
                        [val, Q::new()]
                    } else {
                        mul(&[val, Q::new()], &inv(&env[l.root]))
                    };
                    add(&mut result, &mul(&a, &insertion(lines[l.row - 1], &env)?));
                }
                if result != raw_insertion(key, &env)? {
                    return Err(format!(
                        "literal paper normalizations fail for {key} at {e}"
                    ));
                }
                count += 1;
            }
        }
    }
    Ok((count, definitions))
}
