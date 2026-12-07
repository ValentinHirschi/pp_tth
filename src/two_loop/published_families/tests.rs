use super::*;

#[test]
fn paper_scalar_products_invert_all_eleven_lines_and_external_constants() {
    for family in PaperFamily::ALL {
        let inverse = family.scalar_products();
        for (i, p) in family.propagators().iter().enumerate() {
            let [_, _, a, b, c, d] = p.coeff;
            let mut constant = square([a, b, c, d]);
            if p.mass == Mass::Top {
                constant[0] -= 1;
            }
            for j in 0..18 {
                let variable: i32 = p
                    .loop_coefficients()
                    .iter()
                    .zip(&inverse)
                    .map(|(a, row)| a * row[j])
                    .sum();
                let external = if j >= 11 { constant[j - 11] } else { 0 };
                assert_eq!(variable + external, i32::from(i == j));
            }
        }
    }
}

#[test]
fn physical_paper_lines_keep_dots_pinch_signs_and_the_auxiliary_slots() {
    let change = Transform {
        new_from_native: [[2, 3, -3, 1, 1, 2], [1, 2, 2, -3, 1, -1]],
    };
    for family in PaperFamily::ALL {
        let lines = family.propagators();
        let n = family.physical_lines();
        let mut native = lines[..n]
            .iter()
            .enumerate()
            .rev()
            .map(|(i, p)| {
                let sign = if i % 2 == 0 { -1 } else { 1 };
                (
                    100 + i,
                    line(p.mass, change.apply(p.coeff).map(|v| v * sign)),
                )
            })
            .collect::<Vec<_>>();
        let duplicate = native[2].1;
        native.push((77, line(duplicate.mass, duplicate.coeff.map(|v| -v))));
        let matched = family.match_lines(&native).unwrap();
        assert_eq!(matched.powers.iter().sum::<usize>(), n + 1);
        assert_eq!(matched.powers.iter().filter(|&&p| p == 2).count(), 1);
        assert!(matched.powers[n..].iter().all(|&p| p == 0));
        for (i, p) in &native {
            let edge = matched.edges.iter().find(|edge| edge.edge == *i).unwrap();
            let paper = lines[edge.rho - 1];
            assert_eq!(paper.mass, p.mass);
            assert_eq!(
                matched.to_paper_momentum(p.coeff),
                paper.coeff.map(|v| i32::from(v) * i32::from(edge.sign))
            );
        }
        let pinch = native
            .iter()
            .copied()
            .filter(|(i, _)| *i != 100)
            .collect::<Vec<_>>();
        let pinched = family.match_lines(&pinch).unwrap();
        assert_eq!(pinched.powers[..n].iter().filter(|&&p| p == 0).count(), 1);
        // A further distinct ISP cannot become a physical propagator.
        native.push((999, line(lines[n].mass, change.apply(lines[n].coeff))));
        assert!(family.match_lines(&native).is_none());
    }
}

#[test]
fn the_two_six_line_parents_are_distinct_on_labelled_momenta() {
    let lines = PaperFamily::PentaBubble.propagators();
    let mut native = lines[..6].iter().copied().enumerate().collect::<Vec<_>>();
    assert!(PaperFamily::PentaBubble.match_lines(&native).is_some());
    assert!(
        PaperFamily::CrossedPentaBubble
            .match_lines(&native)
            .is_none()
    );
    native[0].1.mass = Mass::Higgs;
    assert!(PaperFamily::PentaBubble.match_lines(&native).is_none());
}

#[test]
fn a_published_top_sector_pinch_preserves_squared_lines_and_identifies_removed_edges() {
    let family = PaperFamily::PentaBubble;
    let paper = family.propagators();
    let mut edges = paper[..6].iter().copied().enumerate().collect::<Vec<_>>();
    edges.push((17, line(paper[1].mass, paper[1].coeff.map(|x| -x))));
    assert!(family.proper_pinch(&edges).is_none());
    edges.push((33, line(Mass::Higgs, [0, 1, 0, 0, 1, 0])));
    let pinch = family.proper_pinch(&edges).unwrap();
    assert_eq!(pinch.removed, [33]);
    assert_eq!(pinch.powers.iter().sum::<usize>(), 7);
    for e in pinch.retained {
        let native = edges.iter().find(|(id, _)| *id == e.edge).unwrap().1;
        assert_eq!(
            pinch.paper_loops_in_native.apply(native.coeff),
            paper[e.rho - 1].coeff.map(|v| e.sign * v)
        );
    }
}
