//! Bound texts and constants of the `qqlive-lower/1` record emitted by the lower package
//! `benchmarks/qqbar-nl1-livered/lower` (package `qqlive-lower 0.1.0`, `lower.rs` render() and `provenance.rs`).
//! Binding these texts binds the sign conventions, chart, scale, units, scheme and definitions of every lower
//! field. Texts are compared byte for byte; they are never matched by prefix or pattern. A different producer
//! text needs a reviewed release of this crate.

pub const QQLIVE_LOWER_SCHEMA: &str = "qqlive-lower/1";
/// Variant label reported in `Lower::method_variant`.
pub const QQLIVE_LOWER_VARIANT: &str = "qqlive-lower/1";
pub const QQLIVE_LOWER_METHOD: &str = "HEPKit Rust: exact NL1v1 event -> 256-bit realization -> binary64 momenta; Born and internal-mass derivative; native grouped spin/colour projection of the one-loop q qbar amplitude with masters transported along a certified mass ray from the committed native AMF bank; closed-top masters by gather of the five all-top masters from the same transport (or direct RustFlow AMF with --heavy-direct); the epsilon-shear demand of tadpole/two-point masters through eps^+2 generated in-process for this exact event by the elementary subcrate (checked, never read from outside); analytic massless bubble; TwoLoopUvScheme UV additions (n_l, n_l n_h); own Becher-Neubert light poles and finite subtraction; n_l^1 one-loop square and finite hard cross; exp chart, mu = mt";
pub const QQLIVE_LOWER_PACKAGE: &str = "qqlive-lower 0.1.0";

pub const DEF_T: &str = "T = BN_l - UV_l - UV_lh: predicted coefficients of n_l (at n_h = 1) of the bare 2<B|M2_bare>, eps^-4..-1 poles; eps^0 = finite parts of these additive pieces only";
pub const DEF_BN: &str = "minimal Becher-Neubert: eps^-4..-1 = light poles of 2<B|M2_ren>|n_l; eps^0 = minimal finite IR subtraction (Z1 residues on L_ren^+2, L_ren^+1)";
pub const DEF_SQ: &str = "sum_{i+j=k} 2Re<A_i|G|L_j>, eps^-4..0";
pub const DEF_CROSS: &str = "2 Re sum_h <A_ren^(0)|G|L_ren^(0)>, counted once";
pub const BORN_D: &str = "m d/dm on internal top propagators only, fixed external states";
pub const UV_SCHEME: &str = "αs^(n_l)(μ) MS-bar with the massive top subtracted at zero momentum; on-shell top mass, Yukawa (Z_y=Z_m), top residue and external residues; a=αs/(4π), MS-bar measure with (μ²)^ε per loop; HV or CDR follows the supplied projections";
pub const UNC_MODEL: &str = "linear worst-case per order; components: transported gauge masters (measured), heavy closed-top masters (master error + 10^-digits relative floor, digits = transport verified digits for gather or 12 for direct AMF), light/Born/BN 16-ulp roundoff, realization 64 x max chart offset";
/// conventions object: (key, value) for the string fields; masses_GeV is bound separately
pub const CONVENTIONS: [(&str, &str); 8] = [
    ("chart", "exp: (4 pi)^eps e^{-gamma_E eps} stripped per loop, (mu^2)^eps with mu = mt"),
    ("couplings_units", "g_s = |g_Htt| = 1; (16 pi^2)^-1 per loop included; unaveraged colour and helicity sums; values in GeV^-2"),
    ("flavour", "coefficient of n_l^1 at n_h = 1 unless labelled"),
    ("pairs", "[value, err] decimal strings for real quantities"),
    ("process", "q(p1) qbar(p2) -> t(p3) tbar(p4) H(p5), all momenta realized from s,t13,t14,t23,t24 in mt^2 units, h = 1562500/3003289"),
    ("projection", "2<B|X> = 2 sum_h sum_c conj(B_c) Gram_cc X_c, Gram diag(2,9), signed complex"),
    ("scheme", "HV, D = 4 - 2 eps, 16 four-dimensional helicities, Feynman gauge, +i0, SU(3), T_F = 1/2, n_h = 1 decoupled top, on-shell masses/Yukawa/fields"),
    ("tuples", "[Re, Im, errRe, errIm] decimal strings for eps^-4..eps^0 (one-loop: eps^-2..eps^1); an unavailable entry refuses the whole evaluation (no null)"),
];
pub const MASSES_GEV: [(&str, &str); 2] = [("mH", "125"), ("mt", "1733/10")];

/// provenance.data_sha256: committed public data files embedded by the producer (path, SHA-256)
pub const QQLIVE_LOWER_DATA_SHA256: [(&str, &str); 4] = [
    ("benchmarks/qqbar-native-amf-8192/results/scalar_bank.json", "e59da6915f1c89b0a8f00425cf84eca8f712ade9e387530d8ce2cdd94aaaeef7"),
    ("benchmarks/one-loop-families.json", "634f47d80b336e5461241a5a06e0823433ad0775ef25a134afa364cba8182613"),
    ("benchmarks/qqbar-native-amf-8192/results/observables_nearby2.csv", "e46eedfed0f4c69c7af7f5c2460d71bd0e9b570b9205051cc43b593204da1283"),
    ("benchmarks/qqbar-native-amf-8192/results/born_nearby2.csv", "913b8568c3ccec97b0866c8462ef5ad2eeadb7e7086949d60f6de41d26a3517e"),
];
/// ordered bank key list hash (projection master order and elementary column binding)
pub const QQLIVE_LOWER_BANK_ORDERED_KEYS_SHA256: &str = "6c84526f6cc3e1b57b57dcbab8ffde1de93f912fc3224ab97bceb0dbc0c6dc40";
pub const QQLIVE_LOWER_ELEMENTARY_PACKAGE: &str = "qqbar-elementary";
pub const QQLIVE_LOWER_ELEMENTARY_SCHEMA: &str = "qqbar-elementary-cells/1";
/// SHA-256 of the canonical binding of bank columns 0..=10 to the elementary key list. It is a function of the
/// bound bank and the elementary key list only (the producer computes it from those, not from the event).
pub const QQLIVE_LOWER_COLUMNS_KEY_BINDING_SHA256: &str = "a1fe1d59e1c98ab8e91113e9bbe937131ebf3d881257a0f87603af633bcadadc";
/// Elementary coverage of the bound bank: the master columns the bank transport leaves at order eps^+2 (the
/// epsilon-shear demand), generated in process by the producer, and the order range of the generated cells.
pub const QQLIVE_LOWER_ELEMENTARY_COLUMNS: [i64; 9] = [0, 1, 2, 3, 4, 5, 6, 7, 10];
pub const QQLIVE_LOWER_ELEMENTARY_ORDERS: [i64; 2] = [-1, 2];
/// closed list of heavy closed-top master routes
pub const QQLIVE_LOWER_HEAVY_ROUTES: [&str; 2] = ["Key-matched gather of the five all-top masters from the transported bank", "direct RustFlow AMF at exact (s,u,h), 12 digits"];
/// Born loop factor as rendered by the producer (shortest round-trip binary64 of 1/(16 pi^2)).
pub const BORN_LOOP_FACTOR_TEXT: &str = "6.332573977646111e-3";
