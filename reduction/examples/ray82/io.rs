use super::*;
use std::{
    io::{BufRead, BufReader, BufWriter, Write},
    process::{Child, ChildStdin, ChildStdout, Command, Stdio},
};
#[derive(Default, Serialize, Deserialize, Clone)]
pub struct Counts {
    pub attempted: usize,
    pub accepted: usize,
    pub errors: usize,
    pub bank_seconds: f64,
    pub discarded_z: usize,
    pub first_error: Option<String>,
}
pub struct Oracle {
    child: Child,
    input: BufWriter<ChildStdin>,
    out: BufReader<ChildStdout>,
    pub meta: Value,
}
impl Oracle {
    pub fn new(exe: &Path, inventory: &Path) -> Result<Self, String> {
        let mut c = Command::new(exe)
            .arg(inventory)
            .env("SYMBOLICA_HIDE_BANNER", "1")
            .stdin(Stdio::piped())
            .stdout(Stdio::piped())
            .spawn()
            .map_err(|e| e.to_string())?;
        let input = BufWriter::new(c.stdin.take().unwrap());
        let out = BufReader::new(c.stdout.take().unwrap());
        let mut s = Self {
            child: c,
            input,
            out,
            meta: Value::Null,
        };
        s.meta = s.call(json!({"op":"meta"}))?;
        if s.meta["basis"].as_array().map(Vec::len) != Some(N) {
            return Err("expected 82 master keys".into());
        }
        Ok(s)
    }
    pub fn call(&mut self, msg: Value) -> Result<Value, String> {
        serde_json::to_writer(&mut self.input, &msg).map_err(|e| e.to_string())?;
        writeln!(self.input)
            .and_then(|_| self.input.flush())
            .map_err(|e| e.to_string())?;
        let mut line = String::new();
        if self.out.read_line(&mut line).map_err(|e| e.to_string())? == 0 {
            return Err(format!(
                "directional oracle exited {:?}",
                self.child.try_wait()
            ));
        }
        let v: Value =
            serde_json::from_str(&line).map_err(|e| format!("invalid oracle response: {e}"))?;
        if let Some(m) = v["error"].as_str() {
            return Err(m.into());
        }
        Ok(v)
    }
    pub fn sample(
        &mut self,
        p: u64,
        z: u64,
        eps: &[u64],
        counts: &mut Counts,
    ) -> Result<Option<Vec<Sparse>>, String> {
        let v = self.call(json!({"op":"mod","prime":p,"z":z,"eps":eps}))?;
        counts.bank_seconds += v["seconds"].as_f64().ok_or("missing oracle timing")?;
        let a = v["samples"].as_array().ok_or("missing samples")?;
        if a.len() != eps.len() {
            return Err("incomplete matrix batch".into());
        }
        let mut out = Vec::new();
        for item in a {
            counts.attempted += 1;
            if let Some(e) = item["error"].as_str() {
                counts.errors += 1;
                counts.first_error.get_or_insert_with(|| e.to_owned());
            } else {
                counts.accepted += 1;
                let row: Vec<(usize, u64)> =
                    serde_json::from_value(item.clone()).map_err(|e| e.to_string())?;
                if row.iter().any(|&(k, w)| k >= N * N || w == 0 || w >= p)
                    || row.windows(2).any(|v| v[0].0 >= v[1].0)
                {
                    return Err("malformed sparse directional matrix".into());
                }
                out.push(row.into_iter().collect());
            }
        }
        Ok((out.len() == eps.len()).then_some(out))
    }
}
impl Drop for Oracle {
    fn drop(&mut self) {
        let _ = self.child.kill();
        let _ = self.child.wait();
    }
}
pub fn read<T: serde::de::DeserializeOwned>(path: &Path) -> Result<T, String> {
    serde_json::from_slice(&fs::read(path).map_err(|e| format!("{}: {e}", path.display()))?)
        .map_err(|e| e.to_string())
}
pub fn write<T: Serialize>(path: &Path, v: &T) -> Result<(), String> {
    let mut b = serde_json::to_vec(v).map_err(|e| e.to_string())?;
    b.push(b'\n');
    let tmp = path.with_extension(format!("{}.tmp", std::process::id()));
    fs::write(&tmp, b)
        .and_then(|_| fs::rename(&tmp, path))
        .map_err(|e| e.to_string())
}
pub fn hash(path: &Path) -> Result<String, String> {
    Ok(blake3::hash(&fs::read(path).map_err(|e| e.to_string())?)
        .to_hex()
        .to_string())
}
