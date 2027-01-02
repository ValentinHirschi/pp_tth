//! Finished transports in a folder, so that a call that ends early does not lose them.
use crate::calculator::TransportKey;
use crate::common::hexadecimal;
use crate::error::{Error, Result};
use crate::grid;
use crate::integrals::{Integrals, TransportReport};
use rug::Complex;
use serde::{Deserialize, Serialize};
use std::io::{Read, Write};
use std::path::{Path, PathBuf};

/// A folder of finished transports. A file is used only for exactly the same transport: same
/// equations, start values, end point, values of eps and settings.
#[derive(Debug, Clone)]
pub struct Saved {
    folder: PathBuf,
}

#[derive(Serialize, Deserialize)]
struct File {
    transport: String,
    report: TransportReport,
    /// `values[master][eps]`, real and imaginary part, hexadecimal and exact.
    values: Vec<Vec<[String; 2]>>,
    errors: Vec<Vec<f64>>,
}

impl Saved {
    /// Makes the folder if it is not there, and refuses one that cannot be written.
    pub fn open(folder: &Path) -> Result<Self> {
        let failed = |e: std::io::Error| Error::Data(format!("the folder for transports {}: {e}", folder.display()));
        std::fs::create_dir_all(folder).map_err(failed)?;
        let test = folder.join(format!("test-{}", std::process::id()));
        std::fs::write(&test, b"").and_then(|()| std::fs::remove_file(&test)).map_err(failed)?;
        Ok(Self { folder: folder.into() })
    }

    fn name(key: &TransportKey) -> String {
        // The table of digits by system changes the digits in the key. More guard digits do not make
        // an earlier result wrong: its stated errors hold.
        format!("1 {} {} {key:?}", grid::RESERVE, grid::CHECK)
    }

    fn path(&self, name: &str) -> PathBuf {
        self.folder.join(format!("{}.gz", &blake3::hash(name.as_bytes()).to_hex()[..40]))
    }

    /// The transport if it is there and whole. One that is damaged is carried again.
    pub(crate) fn read(&self, key: &TransportKey) -> Option<Integrals> {
        let name = Self::name(key);
        let bytes = std::fs::read(self.path(&name)).ok()?;
        let mut text = vec![];
        flate2::read::GzDecoder::new(&bytes[..]).read_to_end(&mut text).ok()?;
        let (digest, text) = text.split_at_checked(64)?;
        if blake3::hash(text).to_hex().as_bytes() != digest {
            return None;
        }
        let file: File = serde_json::from_slice(text).ok()?;
        let number = |[re, im]: &[String; 2]| Some(Complex::from((hexadecimal(re).ok()?, hexadecimal(im).ok()?)));
        let values = file.values.iter().map(|m| m.iter().map(number).collect()).collect::<Option<Vec<Vec<_>>>>()?;
        (file.transport == name).then_some(Integrals { values, errors: file.errors, report: TransportReport { saved: true, ..file.report } })
    }

    /// Whole or not at all: the file gets its name when it is complete.
    pub(crate) fn write(&self, key: &TransportKey, found: &Integrals) -> std::io::Result<()> {
        let text = |x: &rug::Float| x.to_string_radix(16, None);
        let name = Self::name(key);
        let path = self.path(&name);
        let values = found.values.iter().map(|m| m.iter().map(|z| [text(z.real()), text(z.imag())]).collect()).collect();
        let file = File { transport: name, report: found.report.clone(), values, errors: found.errors.clone() };
        let text = serde_json::to_vec(&file)?;
        let open = path.with_extension(format!("{}-{:?}", std::process::id(), std::thread::current().id()));
        let mut out = flate2::write::GzEncoder::new(std::fs::File::create(&open)?, flate2::Compression::fast());
        out.write_all(blake3::hash(&text).to_hex().as_bytes())?;
        out.write_all(&text)?;
        out.finish()?.sync_all()?;
        std::fs::rename(open, path)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use rug::{Float, Rational};

    #[test]
    fn a_transport_comes_back_exactly_and_only_for_its_own_key() {
        let folder = std::env::temp_dir().join(format!("pp_tth-saved-{}", std::process::id()));
        let saved = Saved::open(&folder).unwrap();
        let key = |digits| TransportKey {
            system: "M1".into(),
            equations: "a".into(),
            node: "b".into(),
            target: [1, 2, 3, 4, 5].map(Rational::from),
            eps: vec!["1/701".into()],
            digits,
            guard: String::new(),
            check: false,
            functions: 1,
        };
        let third = Float::with_val(crate::common::WORKING_BITS, 1) / 3u32;
        let report = TransportReport {
            start: "T2".into(),
            seconds: 1.5,
            cpu_seconds: 1.25,
            samples: 7,
            cells: 1,
            steps: 1,
            own_error: 1e-20,
            inherited_error: 0.1,
            close_poles: "NotTested".into(),
            error_growth: "NotTested".into(),
            way: Default::default(),
            start_ways: vec![],
            start_guarded: false,
            guarded: false,
            saved: false,
        };
        let found = Integrals { values: vec![vec![Complex::from((third.clone(), -third))]], errors: vec![vec![0.1 + 0.2]], report };
        assert!(saved.read(&key(14)).is_none());
        saved.write(&key(14), &found).unwrap();
        let again = saved.read(&key(14)).unwrap();
        assert_eq!((&again.values, &again.errors), (&found.values, &found.errors));
        assert!(again.report.saved && !again.report.guarded && again.report.samples == 7);
        assert!(saved.read(&key(15)).is_none());
        // A damaged file is as good as none.
        let path = saved.path(&Saved::name(&key(14)));
        let mut bytes = std::fs::read(&path).unwrap();
        let middle = bytes.len() / 2;
        bytes[middle] ^= 1;
        std::fs::write(&path, bytes).unwrap();
        assert!(saved.read(&key(14)).is_none());
        std::fs::remove_dir_all(folder).unwrap();
    }
}
