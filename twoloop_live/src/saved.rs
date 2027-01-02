//! Finished transports and charts in a folder, so that a call that ends early does not lose them.
use crate::calculator::TransportKey;
use crate::chart::{Channel, Evaluation, Line, LineName, Points};
use crate::common::{WORKING_BITS, fraction, hexadecimal};
use crate::error::{Error, Result};
use crate::grid;
use crate::integrals::{Integrals, TransportReport};
use crate::laurent::Fits;
use rug::Complex;
use serde::{Deserialize, Serialize};
use std::io::{Read, Write};
use std::path::{Path, PathBuf};
use std::sync::Arc;

/// A folder of finished transports and charts. A file is used only for exactly the same transport,
/// with the same equations, start values, end point, values of eps and settings, or the same
/// chart, with the same equations, numerators and transports.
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

/// The lines of a chart.
#[derive(Serialize, Deserialize)]
struct ChartFile {
    chart: String,
    name: String,
    channel: Channel,
    guarded: bool,
    /// Values of eps of the points of all lines that have some.
    eps: Vec<String>,
    /// Length of the numbers of the coefficients.
    doubles: u32,
    lines: Vec<LineFile>,
    transports: Vec<TransportReport>,
}

#[derive(Serialize, Deserialize)]
struct LineFile {
    name: LineName,
    values: Vec<[String; 2]>,
    errors: Vec<f64>,
    cut: Vec<f64>,
    /// Values and errors at the values of eps.
    points: Option<(Vec<[String; 2]>, Vec<f64>)>,
    second_start_difference: Option<Vec<f64>>,
}

fn text(z: &Complex) -> [String; 2] {
    [z.real(), z.imag()].map(|x| x.to_string_radix(16, None))
}

fn number([re, im]: &[String; 2]) -> Option<Complex> {
    Some(Complex::from((hexadecimal(re).ok()?, hexadecimal(im).ok()?)))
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

    /// Whether there is a file with its name.
    pub(crate) fn has(&self, key: &TransportKey) -> bool {
        self.path(&Self::name(key)).is_file()
    }

    /// The transport if it is there and whole. One that is damaged is carried again.
    pub(crate) fn read(&self, key: &TransportKey) -> Option<Integrals> {
        let name = Self::name(key);
        let file: File = self.take(&name)?;
        let values = file.values.iter().map(|m| m.iter().map(number).collect()).collect::<Option<Vec<Vec<_>>>>()?;
        (file.transport == name).then_some(Integrals { values, errors: file.errors, report: TransportReport { saved: true, ..file.report } })
    }

    pub(crate) fn write(&self, key: &TransportKey, found: &Integrals) -> std::io::Result<()> {
        let name = Self::name(key);
        let values = found.values.iter().map(|m| m.iter().map(text).collect()).collect();
        self.put(&name, &File { transport: name.clone(), report: found.report.clone(), values, errors: found.errors.clone() })
    }

    /// The chart with this key, if it is there and whole. The time of its making is not counted again.
    pub(crate) fn read_chart(&self, key: &str) -> Option<Evaluation> {
        let file: ChartFile = self.take(key)?;
        (file.chart == key).then_some(())?;
        let numbers = |x: &[[String; 2]]| x.iter().map(number).collect::<Option<Vec<_>>>();
        let eps = file.eps.iter().map(|e| fraction(e).ok()).collect::<Option<Vec<_>>>()?;
        let fits = if eps.is_empty() { None } else { Some(Arc::new(Fits::new(eps, WORKING_BITS).ok()?)) };
        let line = |l: LineFile| {
            let points = match l.points {
                None => None,
                Some((values, errors)) => Some(Points { fits: fits.clone()?, values: numbers(&values)?, errors }),
            };
            Some(Line { name: l.name, values: numbers(&l.values)?, errors: l.errors, cut: l.cut, points, second_start_difference: l.second_start_difference })
        };
        Some(Evaluation {
            chart: file.name,
            channel: file.channel,
            lines: file.lines.into_iter().map(line).collect::<Option<_>>()?,
            transports: file.transports.into_iter().map(|t| TransportReport { saved: true, ..t }).collect(),
            guarded: file.guarded,
            seconds_numerators: 0.0,
            seconds_coefficients: 0.0,
            doubles: file.doubles,
            seconds_total: 0.0,
            cpu_seconds: 0.0,
            // Charts from neighbours are not saved.
            around: None,
        })
    }

    pub(crate) fn write_chart(&self, key: &str, found: &Evaluation) -> std::io::Result<()> {
        let texts = |x: &[Complex]| x.iter().map(text).collect::<Vec<_>>();
        let line = |l: &Line| LineFile {
            name: l.name.clone(),
            values: texts(&l.values),
            errors: l.errors.clone(),
            cut: l.cut.clone(),
            points: l.points.as_ref().map(|p| (texts(&p.values), p.errors.clone())),
            second_start_difference: l.second_start_difference.clone(),
        };
        // All lines of a chart share their values of eps.
        let eps = found.lines.iter().find_map(|l| l.points.as_ref()).map_or_else(Vec::new, |p| p.fits.eps.iter().map(ToString::to_string).collect());
        let lines = found.lines.iter().map(line).collect();
        self.put(key, &ChartFile { chart: key.into(), name: found.chart.clone(), channel: found.channel, guarded: found.guarded, eps, doubles: found.doubles, lines, transports: found.transports.clone() })
    }

    fn take<T: serde::de::DeserializeOwned>(&self, name: &str) -> Option<T> {
        let bytes = std::fs::read(self.path(name)).ok()?;
        let mut text = vec![];
        flate2::read::GzDecoder::new(&bytes[..]).read_to_end(&mut text).ok()?;
        let (digest, text) = text.split_at_checked(64)?;
        if blake3::hash(text).to_hex().as_bytes() != digest {
            return None;
        }
        // Errors that are no numbers cannot be read back: such a result is made again.
        serde_json::from_slice(text).ok()
    }

    /// Whole or not at all: the file gets its name when it is complete.
    fn put(&self, name: &str, file: &impl Serialize) -> std::io::Result<()> {
        let path = self.path(name);
        let text = serde_json::to_vec(file)?;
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
            convergence: None,
            outside: false,
            two_starts: None,
            difference: None,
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
        let eps = (1..=4).flat_map(|n| [Rational::from((n, 701)), Rational::from((-n, 701))]).collect::<Vec<_>>();
        let points = Points { fits: Arc::new(Fits::new(eps.clone(), WORKING_BITS).unwrap()), values: vec![found.values[0][0].clone(); 8], errors: vec![0.3; 8] };
        let line = Line {
            name: LineName { graph: "D1".into(), kind: crate::chart::Kind::TwoLoopTree, power_of_n: -2, heavy_loops: 0, light_loops: 1, born_order: None },
            values: found.values[0].clone(),
            errors: vec![0.1],
            cut: vec![0.05],
            points: Some(points.clone()),
            second_start_difference: None,
        };
        let chart = Evaluation {
            chart: "C".into(),
            channel: Channel::Quarks,
            lines: vec![line],
            transports: vec![found.report.clone()],
            guarded: false,
            seconds_numerators: 1.0,
            seconds_coefficients: 1.0,
            doubles: 10,
            seconds_total: 1.0,
            cpu_seconds: 1.0,
            around: None,
        };
        assert!(saved.read_chart("key").is_none());
        saved.write_chart("key", &chart).unwrap();
        let back = saved.read_chart("key").unwrap();
        assert_eq!((&back.chart, &back.lines[0].name, &back.lines[0].values, back.guarded), (&chart.chart, &chart.lines[0].name, &chart.lines[0].values, false));
        let same = back.lines[0].points.as_ref().unwrap();
        assert_eq!((&same.fits.eps, &same.values, &same.errors, &back.lines[0].cut), (&eps, &points.values, &points.errors, &vec![0.05]));
        assert!(back.transports[0].saved && back.cpu_seconds == 0.0 && back.doubles == 10);
        std::fs::remove_dir_all(folder).unwrap();
    }
}
