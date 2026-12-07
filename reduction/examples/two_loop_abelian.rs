fn main() -> Result<(), String> {
    let path = std::path::PathBuf::from(
        std::env::args_os()
            .nth(1)
            .ok_or("usage: two_loop_abelian output.json")?,
    );
    let file = std::env::args_os()
        .nth(2)
        .map(std::fs::read_to_string)
        .transpose()
        .map_err(|e| e.to_string())?;
    let data: serde_json::Value = serde_json::from_str(
        file.as_deref()
            .unwrap_or(include_str!("../fixtures/point-table-campaign.json")),
    )
    .map_err(|e| e.to_string())?;
    let mut points = vec![];
    for e in data["events"]
        .as_array()
        .ok_or("missing exact physical event list")?
    {
        if !matches!(e["archive_index"].as_u64(), Some(0) | Some(3)) {
            continue;
        }
        let s = e["point"]["coordinates"][1]
            .as_str()
            .ok_or("missing exact s")?
            .parse::<rug::Rational>()
            .map_err(|e| e.to_string())?;
        points.push((
            e["archive_id"]
                .as_str()
                .ok_or("missing event label")?
                .to_owned(),
            symbolica::prelude::Rational::from(s),
        ));
    }
    let report = pp_tth_reduction::two_loop_nf::abelian::reconstruct(&points)?;
    let tmp = path.with_extension(format!("tmp-{}", std::process::id()));
    std::fs::write(
        &tmp,
        serde_json::to_vec_pretty(&report).map_err(|e| e.to_string())?,
    )
    .map_err(|e| e.to_string())?;
    std::fs::rename(tmp, path).map_err(|e| e.to_string())
}
