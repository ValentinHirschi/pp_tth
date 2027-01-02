//! `pp_tth eval`, `pp_tth terms` and `pp_tth data`. The program is in `bin/pp_tth_eval.rs`.
use super::{Availability, Calculator, Channel, Error, Evaluation, Monitor, Normalization, Number, Parameters, Points, Request, Report, Result, Scheme, SecondSet, Settings, Term, availability, exact, shortest, terms::{ALL, long}};
use crate::two_loop::Field;
use oneloop_live::json::Json;
use std::fmt::Write as _;
use std::io::Read as _;
use std::time::{Duration, Instant};

pub const HELP: &str = "\
pp_tth eval [FILE] --channel CHANNEL --term TERM [options]
    FILE       points as JSON, as a list or under \"points\" or \"momenta\" or \"invariants\", or as text, one point per line with numbers
               separated by blanks or commas; - or nothing for standard input. 20 numbers are the momenta E px py pz in GeV of beam,
               beam, top, antitop, Higgs; 5 numbers are the invariants s12 t13 t14 t23 t24 in units of m_t^2. Fractions are allowed.
    --invariants \"S12 T13 T14 T23 T24\"    one point here instead of FILE; can be repeated
    --channel gg | qq~ | q~q
    --term NAME            as `pp_tth terms` shows it; can be repeated
    --scheme NAME          bare, renormalised (default) or subtracted
    --mu-r GEV             renormalisation scale (default m_t)
    --precision X          relative precision asked for (default 1e-5)
    --threads N            (default 1). Without a Symbolica key the complete two-loop part runs on one
    --mt GEV --mh GEV --alpha-s X --gf X --n-light N
    --normalization NAME   coefficient (default): coefficient of g_s^4 (m_t/v)^2 (alpha_s/(4 pi))^loops, summed over spins and colours;
                           averaged: coefficient of g_s^(4 + 2 loops) (m_t/v)^2, averaged over the beams;
                           matrix-element: with these couplings, averaged over the beams
  For the complete two-loop part, which takes CPU hours per point and uses all threads on one point after the other:
    --memory GIB           what the parts running side by side may need together (default 32)
    --save FOLDER          for finished parts; the same call again takes them (default ~/.cache/pp_tth). Ctrl-C loses no finished part
    --data FOLDER          of the data (default $PP_TTH_DATA_DIR, else ~/.local/share/pp_tth)
    --start NAME           the stored event to start from (default: the nearest for each part)
    --second-start         carry the integrals over a second way too and compare; twice the time. A proof only if the values at the two stored events were calculated independently
    --second-set never     do not calculate families of graphs again whose error is too large for the precision (default: auto)
    --all-sets             take all values of eps for all families from the start: about twice the time
    --require-guarded      refuse every path that is not known to be regular, also those that only converged
    --unguarded            give a number although its path crosses a threshold or another way gave other values
    --csv | --json         instead of a table
    --output FILE          write there instead of standard output
pp_tth terms [--csv]       the terms, and what is there for which channel and scheme
pp_tth data status | fetch [--channel gg|qqbar] | ...   the data of the complete two-loop part; see pp_tth data --help
pp_tth licence             what needs a licence of Symbolica, and whether a key is there
pp_tth                     without a subcommand: the program for one event, JSON on standard input (see README.md)
Exit code: 0; 1 if a point failed or the request is refused; 2 for a wrong command line; 4 if a number misses the precision.
";

/// Runs `arguments` (the subcommand first) and returns the exit code.
pub fn run(arguments: &[String]) -> u8 {
    let result = match arguments.first().map(String::as_str) {
        Some("terms") => terms(&arguments[1..]),
        Some("eval") => eval(&arguments[1..]),
        Some("data") => return data(&arguments[1..]),
        _ => Err((2, "eval, terms or data expected".into())),
    };
    match result {
        Ok((text, output, code)) => match output {
            Some(path) => match std::fs::write(&path, text) {
                Ok(()) => code,
                Err(e) => { eprintln!("pp_tth: {path}: {e}"); 1 }
            },
            None => {
                use std::io::Write as _;
                // A closed pipe, for example of `head`, is no failure.
                let _ = std::io::stdout().write_all(text.as_bytes());
                code
            }
        },
        Err((code, text)) => { eprintln!("pp_tth: {text}"); code }
    }
}

/// `pp_tth data ...`
pub fn data(arguments: &[String]) -> u8 {
    match twoloop_data::cli::run(arguments.iter().cloned()) {
        Ok(good) => !good as u8,
        Err(e) => { eprintln!("pp_tth: {e}"); 1 }
    }
}

/// Text, where to write it, and the exit code; or an exit code and a reason.
type Done = std::result::Result<(String, Option<String>, u8), (u8, String)>;

fn terms(arguments: &[String]) -> Done {
    let csv = match arguments { [] => false, [x] if x == "--csv" => true, _ => return Err((2, "pp_tth terms takes only --csv".into())) };
    let mut out = if csv { "id,name,state,long,text\n".to_string() } else { String::new() };
    for x in &ALL {
        let there: Vec<String> = [Channel::Gluons, Channel::Quarks].iter().filter_map(|c| {
            let s: Vec<_> = Scheme::ALL.iter().filter(|s| availability(&x.term, *c, **s) == Availability::There).map(|s| s.name()).collect();
            (!s.is_empty()).then(|| format!("{}: {}", c.name(), s.join(", ")))
        }).collect();
        let state = if there.is_empty() { "not in this build".to_string() } else { there.join("; ") };
        let long: Vec<&str> = [Channel::Gluons, Channel::Quarks].iter().filter(|c| long(&x.term, **c)).map(|c| c.name()).collect();
        let _ = if csv { writeln!(out, "{},{},{},{},{}", x.id, field(&x.term.name()), field(&state), long.join(" "), field(x.text)) }
            else {
                let note = if long.is_empty() { String::new() } else { format!("; long for {}", long.join(" and ")) };
                writeln!(out, "{:<30}  {:<20}  {state}\n{:<30}  {}{note}", x.term.name(), x.id, "", x.text)
            };
    }
    if !csv { out += "\nlong: needs the complete two-loop part, CPU hours per point and its data (pp_tth data fetch)\n"; }
    Ok((out, None, 0))
}

fn field(x: &str) -> String {
    if x.contains([',', '"', '\n']) { format!("\"{}\"", x.replace('"', "\"\"")) } else { x.to_string() }
}

#[derive(Clone, Copy, PartialEq)]
enum Format { Text, Csv, Json }

fn eval(arguments: &[String]) -> Done {
    let usage = |m: String| (2, format!("{m}; see pp_tth --help"));
    let (mut p, mut precision, mut threads) = (Parameters::default(), 1e-5, 1);
    let mut settings = Settings::default();
    let (mut file, mut output, mut channel, mut format) = (None, None, None, Format::Text);
    let (mut names, mut given, mut scheme, mut mu_r, mut normalization) = (vec![], vec![], Scheme::Renormalised, vec![], Normalization::default());
    let mut rest = arguments.iter();
    while let Some(a) = rest.next() {
        // `--name value` and `--name=value`
        let (name, attached) = match a.split_once('=') { Some((n, v)) if a.starts_with("--") => (n, Some(v.to_string())), _ => (a.as_str(), None) };
        let mut value = || attached.clone().or_else(|| rest.next().cloned()).ok_or_else(|| usage(format!("{name} needs a value")));
        let number = |x: String| exact(&x).map_err(|e| usage(format!("{name}: {}", e.message())));
        let wrong = |e: Error| usage(e.message().to_string());
        match name {
            "--channel" => channel = Some(Channel::parse(&value()?).map_err(wrong)?),
            "--term" => names.push(value()?),
            "--scheme" => scheme = Scheme::parse(&value()?).map_err(wrong)?,
            "--normalization" => normalization = Normalization::parse(&value()?).map_err(wrong)?,
            "--mu-r" => mu_r = vec![number(value()?)?],
            "--mt" => p.mt = number(value()?)?,
            "--mh" => p.mh = number(value()?)?,
            "--alpha-s" => p.alpha_s = number(value()?)?,
            "--gf" => p.gf = number(value()?)?,
            "--n-light" => p.n_light = value()?.parse().map_err(|_| usage("--n-light: a whole number expected".into()))?,
            "--threads" => threads = value()?.parse().map_err(|_| usage("--threads: a whole number expected".into()))?,
            "--precision" => precision = value()?.parse().map_err(|_| usage("--precision: a number expected".into()))?,
            "--invariants" => given.push(value()?),
            "--memory" => settings.memory = value()?.parse().map_err(|_| usage("--memory: a number of GiB expected".into()))?,
            "--save" => settings.save = Some(value()?.into()),
            "--data" => settings.data = Some(value()?.into()),
            "--start" => settings.start = Some(value()?),
            "--second-start" if attached.is_none() => settings.second_start = true,
            "--second-set" => settings.second_set = SecondSet::parse(&value()?).map_err(wrong)?,
            "--all-sets" if attached.is_none() => settings.all_sets = true,
            "--require-guarded" if attached.is_none() => settings.require_guarded = true,
            "--unguarded" if attached.is_none() => settings.unguarded = true,
            "--output" => output = Some(value()?),
            "--csv" if attached.is_none() => format = Format::Csv,
            "--json" if attached.is_none() => format = Format::Json,
            x if x.starts_with("--") => return Err(usage(format!("unknown option {x}"))),
            x if file.is_none() => file = Some(x.to_string()),
            x => return Err(usage(format!("a second file {x}"))),
        }
    }
    let channel = channel.ok_or_else(|| usage("--channel is missing".into()))?;
    if names.is_empty() { return Err(usage("--term is missing".into())); }
    if file.is_some() && !given.is_empty() { return Err(usage("give either a file or --invariants".into())); }
    let refused = |e: Error| (1, e.to_string());
    let points = if given.is_empty() {
        let mut text = String::new();
        match file.as_deref() {
            None | Some("-") => std::io::stdin().read_to_string(&mut text).map(|_| ()).map_err(|e| (1, format!("standard input: {e}")))?,
            Some(f) => text = std::fs::read_to_string(f).map_err(|e| (1, format!("{f}: {e}")))?,
        }
        points(&text).map_err(refused)?
    } else {
        lines(&given.join("\n")).map_err(refused)?
    };
    let terms = names.iter().map(|t| Term::parse(t)).collect::<Result<Vec<_>>>().map_err(|e| usage(e.message().to_string()))?;
    let request = Request { points, channel, terms, scheme, mu_r, normalization };
    let calculator = Calculator { settings, ..Calculator::new(p, precision, threads).map_err(|e| usage(e.message().to_string()))? };
    let x = watched(&calculator, &request).map_err(refused)?;
    for m in x.warnings() { eprintln!("pp_tth: {m}"); }
    let text = match format { Format::Text => table(&request, &calculator, &x), Format::Csv => csv(&x), Format::Json => json(&request, &calculator, &x) };
    let failed = x.failures.iter().any(|f| !f.is_empty());
    for (i, f) in x.failures.iter().enumerate() {
        for (t, e) in f { eprintln!("pp_tth: point {i}, {}: {e}", x.terms[*t].term.name()); }
    }
    if let (false, Some(m)) = (failed, x.shortfall(precision)) { eprintln!("pp_tth: {m}"); return Ok((text, output, 4)); }
    Ok((text, output, failed as u8))
}

/// With a line on standard error after ten seconds and then every minute.
fn watched(calculator: &Calculator, request: &Request) -> Result<Evaluation> {
    let monitor = Monitor::new();
    std::thread::scope(|scope| {
        let (caller, monitor) = (std::thread::current(), &monitor);
        let work = scope.spawn(move || { let x = calculator.evaluate(request, monitor); caller.unpark(); x });
        let mut next = Instant::now() + Duration::from_secs(10);
        while !work.is_finished() {
            std::thread::park_timeout(next.saturating_duration_since(Instant::now()).clamp(Duration::from_millis(1), Duration::from_secs(1)));
            for line in monitor.lines() { eprintln!("pp_tth: {line}"); }
            if Instant::now() >= next && !work.is_finished() {
                next += Duration::from_secs(60);
                let s = monitor.snapshot();
                let left = s.left.map_or_else(String::new, |x| format!(", about {} left", duration(x)));
                eprintln!("pp_tth: {} since the start, {}{left}", duration(s.elapsed), s.detail);
            }
        }
        let result = work.join();
        for line in monitor.lines() { eprintln!("pp_tth: {line}"); }
        result.unwrap_or_else(|_| Err(Error::Internal("the calculation ended without a result".into())))
    })
}

fn duration(seconds: f64) -> String {
    let s = seconds.round() as u64;
    match s { 0..60 => format!("{s} s"), 60..3600 => format!("{} min {:02} s", s / 60, s % 60), _ => format!("{} h {:02} min", s / 3600, s % 3600 / 60) }
}

/// JSON or lines of numbers.
pub fn points(text: &str) -> Result<Points> {
    if !text.trim_start().starts_with(['[', '{']) { return lines(text); }
    let bad = || Error::InvalidInput("points must be lists of 5 invariants or of 5 momenta with 4 components".into());
    let wire = Json::parse(text).map_err(|e| Error::InvalidInput(format!("points: {e}")))?;
    let list = ["points", "momenta", "invariants"].iter().find_map(|k| wire.get(k)).unwrap_or(&wire).list().ok_or_else(bad)?;
    // One point alone is taken as well: five numbers, or five lists of four.
    let numbers = |x: &Json| x.list().is_some_and(|l| l.iter().all(|x| x.list().is_none()));
    let alone = list.len() == 5 && (list.iter().all(|x| x.list().is_none()) || list.iter().all(|x| numbers(x) && x.list().is_some_and(|l| l.len() == 4)));
    if alone { read(&[Json::List(list.to_vec())]) } else { read(list) }
}

fn read(list: &[Json]) -> Result<Points> {
    let bad = || Error::InvalidInput("points must be lists of 5 invariants or of 5 momenta with 4 components".into());
    let first = list.first().and_then(Json::list).and_then(<[Json]>::first).ok_or_else(bad)?;
    if first.list().is_some() {
        let component = |x: &Json| match x {
            Json::Number(x) => Ok(Number::double(*x)),
            Json::Text(t) => Number::parse(t).map_err(Error::InvalidInput),
            _ => Err(bad()),
        };
        list.iter().map(|p| {
            let rows = p.list().ok_or_else(bad)?.iter().map(|v| v.list().ok_or_else(bad)?.iter().map(component).collect::<Result<Vec<_>>>()?.try_into().map_err(|_| bad()));
            rows.collect::<Result<Vec<[Number; 4]>>>()?.try_into().map_err(|_| bad())
        }).collect::<Result<_>>().map(Points::Momenta)
    } else {
        list.iter().map(|p| {
            let x = p.list().ok_or_else(bad)?.iter().map(|x| match x { Json::Number(x) => shortest(*x), Json::Text(t) => exact(t), _ => Err(bad()) });
            x.collect::<Result<Vec<_>>>()?.try_into().map_err(|_| bad())
        }).collect::<Result<_>>().map(Points::Invariants)
    }
}

/// One point per line; what follows `#` is left out, and so is a first line of names.
fn lines(text: &str) -> Result<Points> {
    let rows: Vec<Vec<&str>> = text.lines().map(|l| l.split('#').next().unwrap_or("").split([' ', '\t', ',', ';']).filter(|x| !x.is_empty()).collect()).filter(|r: &Vec<&str>| !r.is_empty()).collect();
    let rows = match rows.first() { Some(r) if r.iter().all(|x| exact(x).is_err()) => &rows[1..], _ => &rows[..] };
    let Some(n) = rows.first().map(Vec::len) else { return Err(Error::InvalidInput("no point is given".into())) };
    let bad = |i: usize, r: &[&str]| Error::InvalidInput(format!("point {i} has {} numbers; 5 invariants or 20 components of momenta expected, the same for all points", r.len()));
    if n == 5 {
        rows.iter().enumerate().map(|(i, r)| r.iter().map(|x| exact(x)).collect::<Result<Vec<_>>>()?.try_into().map_err(|_| bad(i, r))).collect::<Result<_>>().map(Points::Invariants)
    } else {
        rows.iter().enumerate().map(|(i, r)| {
            if r.len() != 20 { return Err(bad(i, r)); }
            let x: Vec<Number> = r.iter().map(|x| Number::parse(x).map_err(Error::InvalidInput)).collect::<Result<_>>()?;
            Ok(std::array::from_fn(|i| std::array::from_fn(|m| x[4 * i + m].clone())))
        }).collect::<Result<_>>().map(Points::Momenta)
    }
}

fn state(x: &Evaluation, i: usize, term: usize, v: &super::Value) -> &'static str {
    if x.failures[i].iter().any(|f| f.0 == term) { "failed" } else if v.zero { "zero" } else if v.met { "met" } else { "missed" }
}

/// The columns of `Evaluation.to_csv` in Python.
fn csv(x: &Evaluation) -> String {
    let mut out = "point,term,eps,value,error,state,digits\n".to_string();
    for i in 0..x.failures.len() {
        for (k, t) in x.terms.iter().enumerate() {
            for (o, v) in t.values[i].iter().enumerate() {
                let _ = writeln!(out, "{i},{},{},{:e},{:.3e},{},{}", field(&t.term.name()), t.powers.0 + o as i32, v.value, v.error, state(x, i, k, v), v.text);
            }
        }
    }
    out
}

fn table(r: &Request, c: &Calculator, x: &Evaluation) -> String {
    let mut out = format!("{}, {}, precision {:.0e}, {:.2} s\n", r.channel.process(), r.scheme.name(), c.precision, x.seconds);
    out += match r.normalization {
        Normalization::Coefficient => "Coefficients of g_s^4 (m_t/v)^2 (alpha_s/(4 pi))^loops, summed over spins and colours, in GeV^-2.\n",
        Normalization::Averaged => "Coefficients of g_s^(4 + 2 loops) (m_t/v)^2, averaged over the spins and colours of the beams, in GeV^-2.\n",
        Normalization::MatrixElement => "With couplings, averaged over the spins and colours of the beams, in GeV^-2; no flux factor.\n",
    };
    for i in 0..x.failures.len() {
        let _ = writeln!(out, "point {i}: sqrt(s) = {:.6} GeV, mu = {:.6} GeV", x.invariants[i][0].sqrt() * crate::nearest(&c.parameters.mt), x.mu_r[i]);
        for (k, t) in x.terms.iter().enumerate() {
            let _ = writeln!(out, "  {}", t.term.name());
            if let Some((_, e)) = x.failures[i].iter().find(|f| f.0 == k) { let _ = writeln!(out, "    failed: {e}"); continue; }
            for (o, v) in t.values[i].iter().enumerate() {
                let note = match state(x, i, k, v) { "zero" => "  zero by theory", "missed" => "  missed", _ => "" };
                let _ = writeln!(out, "    eps^{:<+3} {: >24} +- {:.1e}{note}", t.powers.0 + o as i32, format!("{:.15e}", v.value), v.error);
            }
        }
        if let Some(r) = &x.reports[i] { out += &report(r); }
    }
    out
}

/// What the complete two-loop part says about its calculation.
fn report(r: &Report) -> String {
    let mut out = format!("  complete two-loop part: {} charts, start {}; {}\n", r.charts, if r.start.is_empty() { "none".into() } else { r.start.join(", ") }, r.way);
    let _ = writeln!(out, "    {} poles agree with those predicted from one loop", r.poles_compared);
    let _ = writeln!(out, "    {:.0} CPU s, {} on {} thread{}, {:.1} GiB; {} of {} ways were saved already, all parts are in {}", r.cpu_seconds, duration(r.elapsed_seconds), r.threads, if r.threads == 1 { "" } else { "s" }, r.peak_gib, r.ways_saved, r.ways, r.save);
    if !r.repeated.is_empty() { let _ = writeln!(out, "    {} charts were calculated once more, as their errors were too large", r.repeated.len()); }
    if !r.from_neighbours.is_empty() { let _ = writeln!(out, "    {} charts were interpolated from points close by, as a denominator of the equations vanishes at this point", r.from_neighbours.len()); }
    for m in &r.not_met { let _ = writeln!(out, "    not met: {m}"); }
    out
}

fn json(r: &Request, c: &Calculator, x: &Evaluation) -> String {
    let text = |x: &str| Json::Text(x.into());
    let number = |x: f64| if x.is_finite() { Json::Number(x) } else { Json::Null };
    let object = |x: Vec<(&str, Json)>| Json::Object(x.into_iter().map(|(k, v)| (k.to_string(), v)).collect());
    let terms = x.terms.iter().enumerate().map(|(k, t)| {
        let each = |f: &dyn Fn(usize, &super::Value) -> Json| Json::List(t.values.iter().enumerate().map(|(i, v)| Json::List(v.iter().map(|v| f(i, v)).collect())).collect());
        object(vec![
            ("name", text(&t.term.name())),
            ("powers", Json::List((t.powers.0..=t.powers.1).map(|p| Json::Number(p.into())).collect())),
            ("values", each(&|_, v| number(v.value))),
            ("errors", each(&|_, v| number(v.error))),
            ("state", each(&|i, v| text(state(x, i, k, v)))),
            ("digits", each(&|_, v| text(&v.text))),
            ("seconds", number(t.seconds)),
        ])
    });
    let reports = x.reports.iter().map(|r| r.as_ref().map_or(Json::Null, |r| object(r.fields().into_iter().map(|(k, v)| (k, match v {
        Field::Number(x) => number(x),
        Field::Flag(x) => Json::Bool(x),
        Field::Text(x) => text(&x),
        Field::List(x) => Json::List(x.iter().map(|x| text(x)).collect()),
    })).collect())));
    let failures = x.failures.iter().enumerate().flat_map(|(i, f)| f.iter().map(move |(t, e)| (i, *t, e)));
    let out = object(vec![
        ("channel", text(r.channel.name())),
        ("process", text(r.channel.process())),
        ("scheme", text(r.scheme.name())),
        ("normalization", text(r.normalization.name())),
        ("precision", number(c.precision)),
        ("parameters", object(c.parameters.inputs().iter().map(|(k, v)| (*k, text(v))).collect())),
        ("invariants", Json::List(x.invariants.iter().map(|p| Json::List(p.iter().map(|v| number(*v)).collect())).collect())),
        ("mu_r", Json::List(x.mu_r.iter().map(|v| number(*v)).collect())),
        ("terms", Json::List(terms.collect())),
        ("failures", Json::List(failures.map(|(i, t, e)| object(vec![("point", Json::Number(i as f64)), ("term", text(&x.terms[t].term.name())), ("reason", text(&e.to_string()))])).collect())),
        ("two_loop", Json::List(reports.collect())),
        ("seconds", number(x.seconds)),
    ]);
    let mut s = String::new();
    out.write(&mut s);
    s.push('\n');
    s
}

#[cfg(test)]
mod tests {
    use super::*;

    const LINE: &str = "2343056035488559/281474976710656 -759/625 -11531/5000 -57999/20000 -4131/2500";

    fn call(x: &[&str]) -> Done {
        let x: Vec<String> = x.iter().map(|x| x.to_string()).collect();
        if x[0] == "eval" { eval(&x[1..]) } else { terms(&x[1..]) }
    }

    #[test]
    fn points_of_every_form() {
        let m = "[[1,0,0,1],[1,0,0,-1],[0.5,0,0,0],[0.5,0,0,0],[1,\"0\",0,0]]";
        let five = "[\"9/2\", -1.5, -2, \"-3\", -4]";
        for (text, n, momenta) in [
            (format!("[{m},{m}]"), 2, true), (m.to_string(), 1, true), (format!("{{\"points\":[{m}]}}"), 1, true),
            (format!("[{five},{five},{five}]"), 3, false), (five.to_string(), 1, false), (format!("[{five},{five},{five},{five},{five}]"), 5, false),
            ("s12,t13,t14,t23,t24\n9/2,-1.5,-2,-3,-4 # first\n\n5 -1 -2 -3 -4\n".to_string(), 2, false),
            (["1 0 0 1"; 5].join(" "), 1, true),
        ] {
            let p = points(&text).unwrap();
            assert_eq!((p.len(), matches!(p, Points::Momenta(_))), (n, momenta), "{text}");
        }
        for bad in ["", "[]", "{}", "1 2 3", "[1,2,3]", "[[1,2],[3,4]]", "[[[1,2],[3,4]]]", "1 2 3 4 5\n1 2 3 4", "[1,2,3,4,null]", "a b c d e\n"] {
            assert!(matches!(points(bad), Err(Error::InvalidInput(_))), "{bad}");
        }
    }

    #[test]
    fn eval_prints_the_same_numbers_in_every_format() {
        let ask = ["eval", "--channel", "gg", "--term", "|tree|^2", "--term=loop1_tree_nl1", "--invariants", LINE];
        let with = |x: &str| { let mut a = ask.to_vec(); a.push(x); let (t, o, code) = call(&a).unwrap(); assert_eq!((o, code), (None, 0)); t };
        let csv = with("--csv");
        let rows: Vec<Vec<&str>> = csv.lines().map(|l| l.split(',').collect()).collect();
        assert_eq!((rows.len(), rows[1][1], rows[1][5]), (6, "|tree|^2", "met"));
        let wire = Json::parse(&with("--json")).unwrap();
        let tree = wire.get("terms").unwrap().list().unwrap()[0].get("values").unwrap().list().unwrap()[0].list().unwrap()[0].number().unwrap();
        assert_eq!(tree, rows[1][3].parse::<f64>().unwrap());
        assert!(with("--threads=2").contains(&format!("{tree:.15e}")));
    }

    #[test]
    fn wrong_command_lines_and_refusals() {
        for (x, code) in [
            (vec!["eval", "--term", "tree2", "--invariants", LINE], 2), (vec!["eval", "--channel", "gg", "--invariants", LINE], 2),
            (vec!["eval", "--channel", "gg", "--term", "x", "--invariants", LINE], 2), (vec!["eval", "--channel", "gg", "--term"], 2),
            (vec!["eval", "--what"], 2), (vec!["eval", "--channel", "gg", "--term", "2Re(2loop tree*)[N^1]", "--invariants", LINE], 1),
            (vec!["eval", "--channel", "gg", "--term", "tree2", "--threads", "0", "--invariants", LINE], 2), (vec!["terms", "x"], 2),
        ] {
            assert_eq!(call(&x).unwrap_err().0, code, "{x:?}");
        }
        assert_eq!(call(&["terms"]).unwrap().0.contains("not in this build"), cfg!(not(feature = "two-loop")));
        assert_eq!([7.4, 61.0, 3700.0].map(duration), ["7 s", "1 min 01 s", "1 h 01 min"]);
        assert_eq!(call(&["terms", "--csv"]).unwrap().0.lines().count(), ALL.len() + 1);
    }
}
