//! What a whole channel must contain, each part once. The lists in `parts/` are kept apart from
//! the data and from the run: a chart that is lost in the data is missed here. They were written
//! from the sums at N600, whose poles are the predicted ones and whose finite parts are the
//! published ones.
use crate::chart::{Channel, Evaluation, Kind};
use std::collections::BTreeMap;

/// Graph (with the chart if it is a sum of graphs), closed top loops, closed light loops, colour
/// order of the Born amplitude, power of `N`.
type Key = (String, u8, u8, String, i32);

/// The parts that come from other crates and have no lines.
pub fn apart(channel: Channel) -> &'static [&'static str] {
    match channel {
        Channel::Gluons => &["one_loop_squared", "n_l^2"],
        // Linear in the light flavours; for the gluons these are graphs in the list.
        Channel::Quarks => &["one_loop_squared", "n_l^2", "n_l"],
    }
}

fn expected(channel: Channel) -> Vec<Key> {
    let text = match channel {
        Channel::Gluons => include_str!("parts/gg.txt"),
        Channel::Quarks => include_str!("parts/qqbar.txt"),
    };
    let row = |line: &str| {
        let [graph, heavy, light, born, powers] = line.split(' ').collect::<Vec<_>>()[..] else { panic!("the list of parts: {line:?}") };
        let number = |x: &str| x.parse::<i32>().expect("the list of parts has numbers");
        powers.split(',').map(|p| (graph.into(), number(heavy) as u8, number(light) as u8, born.into(), number(p))).collect::<Vec<Key>>()
    };
    text.lines().filter(|l| !l.starts_with('#')).flat_map(row).collect()
}

/// What is missing, double or unknown in a whole channel, in words; empty if nothing is.
pub fn faults(channel: Channel, evaluations: &[Evaluation], others: &[&str]) -> Vec<String> {
    let mut words = faults_of_graphs(channel, evaluations, &|_, _| true);
    let wanted = apart(channel);
    for part in wanted {
        match others.iter().filter(|o| *o == part).count() {
            1 => {}
            n => words.push(format!("the part {part} is there {n} times")),
        }
    }
    words.extend(others.iter().filter(|o| !wanted.contains(o)).map(|o| format!("unknown: the part {o}")));
    words
}

/// The same for the graphs with chosen closed loops, `wanted(light, top)`; the lines must have no
/// others.
pub fn faults_of_graphs(channel: Channel, evaluations: &[Evaluation], wanted: &dyn Fn(u8, u8) -> bool) -> Vec<String> {
    let mut count: BTreeMap<Key, (usize, usize)> = BTreeMap::new();
    for key in expected(channel).into_iter().filter(|k| wanted(k.2, k.1)) {
        count.entry(key).or_default().0 += 1;
    }
    for evaluation in evaluations.iter().filter(|e| e.channel == channel) {
        for name in evaluation.lines.iter().map(|l| &l.name) {
            let graph = if name.graph == "sum" { format!("sum:{}", evaluation.chart) } else { name.graph.clone() };
            // Squares of one loop are no lines of the charts: one would be a part put in twice.
            let graph = if name.kind == Kind::TwoLoopTree { graph } else { format!("{graph}, {:?}", name.kind) };
            let born = name.born_order.clone().unwrap_or_else(|| "-".into());
            count.entry((graph, name.heavy_loops, name.light_loops, born, name.power_of_n)).or_default().1 += 1;
        }
    }
    let mut words = vec![];
    for (what, wrong) in [
        ("missing", (|(wanted, found)| found < wanted) as fn((usize, usize)) -> bool),
        ("double", |(wanted, found)| wanted > 0 && found > wanted),
        ("unknown", |(wanted, found)| wanted == 0 && found > 0),
    ] {
        let all = count.iter().filter(|(_, c)| wrong(**c)).map(|(k, _)| k).collect::<Vec<_>>();
        if let Some(first) = all.first() {
            words.push(format!("{what}: {} of {} lines, the first one {first:?}", all.len(), count.len()));
        }
    }
    words
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::chart::{Line, LineName};

    fn whole(channel: Channel) -> Vec<Evaluation> {
        let mut charts: BTreeMap<String, Vec<Line>> = BTreeMap::new();
        for (graph, heavy_loops, light_loops, born, power_of_n) in expected(channel) {
            let (graph, chart) = graph.split_once(':').map_or((graph.clone(), String::new()), |(g, c)| (g.into(), c.into()));
            let name = LineName { graph, kind: Kind::TwoLoopTree, power_of_n, heavy_loops, light_loops, born_order: (born != "-").then_some(born) };
            charts.entry(chart).or_default().push(Line { name, values: vec![], errors: vec![], cut: vec![], second_start_difference: None, points: None });
        }
        let one = |(chart, lines)| Evaluation {
            chart,
            channel,
            lines,
            transports: vec![],
            guarded: true,
            seconds_numerators: 0.0,
            seconds_coefficients: 0.0,
            doubles: 0,
            seconds_total: 0.0,
            cpu_seconds: 0.0,
            around: None,
        };
        charts.into_iter().map(one).collect()
    }

    #[test]
    fn a_lost_a_double_and_a_foreign_part_are_seen() {
        for (channel, lines) in [(Channel::Quarks, 755), (Channel::Gluons, 17360)] {
            assert_eq!(expected(channel).len(), lines);
            let good = whole(channel);
            assert_eq!(faults(channel, &good, apart(channel)), Vec::<String>::new());
            // A whole pair of flavours is lost: no pole would tell.
            let mut lost = good.clone();
            lost.iter_mut().for_each(|e| e.lines.retain(|l| l.name.heavy_loops != 2));
            assert!(faults(channel, &lost, apart(channel))[0].starts_with("missing"));
            let mut twice = good.clone();
            twice.push(good[0].clone());
            assert!(faults(channel, &twice, apart(channel))[0].starts_with("double"));
            let mut foreign = good.clone();
            foreign[0].lines[0].name.kind = Kind::OneLoopSquared;
            assert_eq!(faults(channel, &foreign, apart(channel)).len(), 2);
            // The square of one loop twice, and the light loops forgotten.
            assert_eq!(faults(channel, &good, &["one_loop_squared", "one_loop_squared"]).len(), apart(channel).len());
        }
    }
}
