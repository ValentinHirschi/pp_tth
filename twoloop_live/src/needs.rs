//! What a transport needs beyond the usual settings, by the system of its equations.
//!
//! - **More digits.** In some charts the coefficients cancel, and the error that their integrals
//!   state would spoil the whole channel. Then the chart is calculated twice, see
//!   [`crate::calculator::evaluate_open`].
//! - **More guard digits.** In some systems errors grow so much on the way that the usual guard
//!   digits do not hold them. The transport sees that and begins again with longer numbers,
//!   and all its samples so far are lost.
//!
//! Systems known for it get both from the start. The tables are fixed and not learned from
//! earlier calls, so that the numbers at an event do not depend on what was calculated before. A
//! system that is missing in them costs time and nothing else.
//!
//! The reserve, more points for the same digits, is no property of a system: one and the same
//! needs 3 digits on one way and 24 on another. Too small a reserve only adds points, and those
//! already taken stay.

/// Digits more than asked for, so that `eps^0` of every gluon line of the system states an error
/// below `1e-9` of its largest order with 14 digits. Measured at the event N600 from T2;
/// those that need one or two digits are left out. M50201ed2d8 and M7aef0889cb spoiled the quark
/// channel at other events and have more than the gluon lines need: with 14 digits their quark
/// lines stated up to 2.7e-5, with 18 at most 5e-13.
const DIGITS: [(u32, &[&str]); 5] = [
    (3, &["M17a252c00d", "M2a3d7c1766", "M3a595bc92d", "M4a4903674b", "M5a08cd7164", "Mca74e01615", "Me86f17a041"]),
    (4, &["M371dfcbedd", "M7aef0889cb", "M9290afcf03", "M9ffb3040ab", "Mc988a2037b", "Md553a7978f", "Medabaeea29", "Mf6dbf453e1"]),
    (5, &["M4e373b0d74", "Mffd58b148c"]),
    (6, &["M1fe5b46788", "M50201ed2d8"]),
    (7, &["M6d20856da8"]),
];

/// Systems with a way that began again with 14 digits and the usual guard digits: from T2 to
/// N600, D02 or D05, or between other stored events. Gluon charts; quark charts were not searched.
const LONG: [&str; 8] =
    ["M0bf3c4dff3", "M17a252c00d", "M2dc9c8feb8", "M6d20856da8", "M6eca1e1e41", "M7f3b91e008", "Mbd696efb09", "Mced3585186"];

const USUAL_GUARD: u32 = 16;
/// Digits and guard digits that fit into 192 bits, three words of 64.
const THREE_WORDS: u32 = 54;

/// The name without what follows a `-`, a version or a placement.
fn bare(system: &str) -> &str {
    system.split('-').next().unwrap_or_default()
}

/// The digits of a transport of `system` if `asked` are asked of all.
pub(crate) fn digits(system: &str, asked: u32) -> u32 {
    let more = DIGITS.iter().find(|(_, systems)| systems.contains(&bare(system)));
    asked.saturating_add(more.map_or(0, |(more, _)| *more))
}

/// The guard digits beside `digits`, those of [`digits`].
pub(crate) fn guard(system: &str, digits: u32) -> u32 {
    if LONG.contains(&bare(system)) { THREE_WORDS.saturating_sub(digits).max(USUAL_GUARD) } else { USUAL_GUARD }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn needs_belong_to_systems() {
        let of = |system, asked| (digits(system, asked), guard(system, digits(system, asked)));
        assert_eq!(of("M0025aa4e94", 14), (14, 16));
        assert_eq!(of("M50201ed2d8", 14), (20, 16));
        assert_eq!(of("M7aef0889cb-v3", 14), (18, 16));
        assert_eq!(of("M2dc9c8feb8", 14), (14, 40));
        assert_eq!(of("M6d20856da8-FamId", 14), (21, 33));
        assert_eq!(of("M6d20856da8", 60), (67, 16));
    }

    #[test]
    fn no_system_has_two_numbers_of_digits() {
        let all: Vec<_> = DIGITS.iter().flat_map(|(_, s)| s.iter()).collect();
        assert_eq!(all.iter().collect::<std::collections::BTreeSet<_>>().len(), all.len());
    }
}
