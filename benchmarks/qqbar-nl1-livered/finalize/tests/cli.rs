//! Command line on LABELLED SYNTHETIC fixtures (files are offline records: labelled untrusted).
mod common;
use common::*;
use std::process::Command;

fn bin() -> Command {
    Command::new(env!("CARGO_BIN_EXE_qqlive-finalize"))
}

#[test]
fn c01_cli_positive_and_negative() {
    let dir = std::path::PathBuf::from(env!("CARGO_TARGET_TMPDIR")).join("c01");
    std::fs::create_dir_all(&dir).unwrap();
    let l = line("C");
    let w = |n: &str, s: &str| {
        let p = dir.join(n);
        std::fs::write(&p, s).unwrap();
        p.to_str().unwrap().to_string()
    };
    let ev = w("ev.nl1", &l);
    let lo = w("lower.json", &synthetic_text(&l));
    let lob = w("lowerB.json", &synthetic_text(&line("B")));
    let ps: Vec<String> = hash_packets(&l).iter().enumerate().map(|(i, p)| w(&format!("p{i}.json"), p)).collect();
    let mut a = vec!["finalize-untrusted-offline".to_string(), ev.clone(), lo.clone()];
    a.extend(ps.iter().cloned());
    let o = bin().args(&a).output().unwrap();
    assert_eq!(o.status.code(), Some(0), "{}", String::from_utf8_lossy(&o.stderr));
    let j: serde_json::Value = serde_json::from_slice(&o.stdout).unwrap();
    assert_eq!(j["schema"], "qqlive-finalize-v2");
    assert_eq!(j["status"], "untrusted_offline_diagnostic");
    assert_eq!(j["inputs"]["lower_source"], "untrusted_offline_packet");
    let o = bin().args(["check-untrusted-offline", &ev, &lo]).output().unwrap();
    assert_eq!(o.status.code(), Some(0));
    assert!(String::from_utf8_lossy(&o.stdout).contains("untrusted_offline_packet"));
    let o = bin().args(["structural-zero", "cell", "4e-25", "0"]).output().unwrap();
    assert_eq!(o.status.code(), Some(0));
    assert!(String::from_utf8_lossy(&o.stdout).contains("inconsistent_nonzero_with_zero_uncertainty"));
    // negatives: exit 2, no panic, nothing on stdout
    let mut seven = vec!["finalize-untrusted-offline".to_string(), ev.clone(), lo.clone()];
    seven.extend(ps[..7].iter().cloned());
    let mut nine = a.clone();
    nine.push(ps[0].clone());
    let mut wrong_lower = vec!["finalize-untrusted-offline".to_string(), ev.clone(), lob.clone()];
    wrong_lower.extend(ps.iter().cloned());
    let negs: Vec<Vec<String>> = vec![
        vec![],
        vec!["unknown".into()],
        vec!["finalize".into(), ev.clone(), lo.clone()],
        vec!["check-lower".into(), ev.clone(), lo.clone()],
        seven,
        nine,
        wrong_lower,
        vec!["check-untrusted-offline".into(), ev.clone()],
        vec!["check-untrusted-offline".into(), ev.clone(), lob.clone()],
        vec!["check-untrusted-offline".into(), ev.clone(), lo.clone(), "--extra".into()],
        vec!["check-untrusted-offline".into(), ev.clone(), dir.join("missing").to_str().unwrap().into()],
        vec!["structural-zero".into(), "c".into(), "1e-3".into(), "-1".into()],
        vec!["structural-zero".into(), "c".into(), "NaN".into(), "0".into()],
    ];
    for n in negs {
        let o = bin().args(&n).output().unwrap();
        assert_eq!(o.status.code(), Some(2), "{n:?}");
        assert!(o.stdout.is_empty(), "{n:?}");
        assert!(!String::from_utf8_lossy(&o.stderr).contains("panicked"));
    }
}
