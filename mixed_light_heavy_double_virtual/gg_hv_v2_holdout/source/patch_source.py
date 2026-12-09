"""Apply the private V2 numerator-holdout hooks to the archived source copy.

PRIVATE DIAGNOSTIC. The default variant leaves every native code path
bitwise unchanged (checked against the released inputs.json by the driver).
"""
import pathlib, sys

crate = pathlib.Path(sys.argv[1])
poly = crate / "src/contraction/polynomial.rs"
s = poly.read_text()

def sub(old, new, count=1):
    global s
    if s.count(old) != count:
        raise SystemExit(f"anchor count {s.count(old)} != {count}: {old[:60]!r}")
    s = s.replace(old, new)

sub('''fn node(axis: usize, n: u8) -> f64 {
    if axis == 4 {
        f64::from(n)
    } else if n % 2 == 0 {
        -f64::from(n / 2)
    } else {
        f64::from(n.div_ceil(2))
    }
}''', '''fn native_node(axis: usize, n: u8) -> f64 {
    if axis == 4 {
        f64::from(n)
    } else if n % 2 == 0 {
        -f64::from(n / 2)
    } else {
        f64::from(n.div_ceil(2))
    }
}

/// PRIVATE V2 numerator-holdout diagnostic (not a release path).
/// `Default` reproduces the native sampling bit for bit.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct HoldoutVariant {
    /// x -> scale*x + shift on the four physical axes.
    pub node_shift: f64,
    /// mu^2 -> scale*n + mu2_shift.
    pub mu2_shift: f64,
    pub node_scale: f64,
    /// Two fitting spin dimensions and the D-holdout dimension.
    pub dims: [usize; 3],
    /// Multiplier of the fitted epsilon (spin-dimension) coefficient.
    pub eps_scale: f64,
    /// Nonzero: perturb every training sample by a deterministic random +-1 ulp.
    pub sample_ulp_seed: u64,
}

impl HoldoutVariant {
    pub const NATIVE: Self = Self {
        node_shift: 0.,
        mu2_shift: 0.,
        node_scale: 1.,
        dims: [5, 6, 7],
        eps_scale: 1.,
        sample_ulp_seed: 0,
    };
    fn native_nodes(&self) -> bool {
        self.node_shift == 0. && self.mu2_shift == 0. && self.node_scale == 1.
    }
}

static HOLDOUT_VARIANT: std::sync::RwLock<HoldoutVariant> =
    std::sync::RwLock::new(HoldoutVariant::NATIVE);

/// Select the sampling variant used by subsequently constructed projectors.
pub fn set_holdout_variant(v: HoldoutVariant) {
    *HOLDOUT_VARIANT.write().unwrap() = v;
}

pub fn holdout_variant() -> HoldoutVariant {
    *HOLDOUT_VARIANT.read().unwrap()
}

fn node(axis: usize, n: u8) -> f64 {
    let base = native_node(axis, n);
    let v = holdout_variant();
    if v.native_nodes() {
        return base;
    }
    if axis == 4 {
        v.node_scale * base + v.mu2_shift
    } else {
        v.node_scale * base + v.node_shift
    }
}

fn ulp_noise(seed: u64, site: &[u8; 5], dim: usize, slot: usize) -> f64 {
    // splitmix64 over (seed, site, dim, slot) -> {-1, +1}
    let mut z = seed ^ (dim as u64).wrapping_mul(0x9E37_79B9_7F4A_7C15);
    for &b in site {
        z = z.wrapping_mul(0x100_0000_01B3) ^ u64::from(b);
    }
    z ^= (slot as u64).wrapping_mul(0xBF58_476D_1CE4_E5B9);
    z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
    z ^= z >> 31;
    if z & 1 == 0 { 1. } else { -1. }
}

fn one_ulp(x: f64, sign: f64) -> f64 {
    if x == 0. {
        return 0.;
    }
    let up = (sign > 0.) == (x > 0.);
    let bits = x.to_bits();
    f64::from_bits(if up { bits + 1 } else { bits - 1 })
}''')

sub('''    let mut values = BTreeMap::new();
    for &p in sites {
        let x = std::array::from_fn(|i| node(i, p[i]));
        values.insert(p, graph.evaluate(&loop_vector(x, dim))?);
    }''', '''    let mut values = BTreeMap::new();
    let seed = holdout_variant().sample_ulp_seed;
    for &p in sites {
        let x = std::array::from_fn(|i| node(i, p[i]));
        let mut v = graph.evaluate(&loop_vector(x, dim))?;
        if seed != 0 {
            for (slot, z) in v.iter_mut().flatten().enumerate() {
                z.re = one_ulp(z.re, ulp_noise(seed, &p, dim, 2 * slot));
                z.im = one_ulp(z.im, ulp_noise(seed, &p, dim, 2 * slot + 1));
            }
        }
        values.insert(p, v);
    }''')

sub('''        let low = GraphContraction::new(g, ch, 5)?;
        let sites = bounded(low.rank());''', '''        let dims = holdout_variant().dims;
        let low = GraphContraction::new(g, ch, dims[0])?;
        let sites = bounded(low.rank());''')
sub('''            high: GraphContraction::new(g, ch, 6)?,
            verify: GraphContraction::new(g, ch, 7)?,''', '''            high: GraphContraction::new(g, ch, dims[1])?,
            verify: GraphContraction::new(g, ch, dims[2])?,
            dims,''')
sub('''    coordinate_slots: [usize; 5],
    scalar_slots: usize,
}

impl DiagramProjector {''', '''    coordinate_slots: [usize; 5],
    scalar_slots: usize,
    dims: [usize; 3],
}

impl DiagramProjector {''')

sub('''        let lo = interpolate(&low.prepare_with_states(p, *states)?, &sites, 5)?;
        let hi = interpolate(&high.prepare_with_states(p, *states)?, &sites, 6)?;
        let mut result = signed_targets(
            low,
            p,
            sites,
            self.coordinates,
            self.coordinate_slots,
            self.scalar_slots,
            |site| {
                let mut d = hi[&site];
                add_scaled(&mut d, &lo[&site], -1.);
                let mut val4 = lo[&site];
                add_scaled(&mut val4, &d, -1.);
                [val4, scale(d, -2.)]
            },
        )?;''', '''        let [da, db, _] = self.dims;
        let lo = interpolate(&low.prepare_with_states(p, *states)?, &sites, da)?;
        let hi = interpolate(&high.prepare_with_states(p, *states)?, &sites, db)?;
        let eps_scale = holdout_variant().eps_scale;
        let native_dims = self.dims[..2] == [5, 6] && eps_scale == 1.;
        let mut result = signed_targets(
            low,
            p,
            sites,
            self.coordinates,
            self.coordinate_slots,
            self.scalar_slots,
            |site| {
                if native_dims {
                    let mut d = hi[&site];
                    add_scaled(&mut d, &lo[&site], -1.);
                    let mut val4 = lo[&site];
                    add_scaled(&mut val4, &d, -1.);
                    return [val4, scale(d, -2.)];
                }
                // N(D) = A + (D-4) B, D - 4 = -2 eps.
                let mut b = hi[&site];
                add_scaled(&mut b, &lo[&site], -1.);
                let b = scale(b, 1. / (db as f64 - da as f64));
                let mut a = lo[&site];
                add_scaled(&mut a, &b, -(da as f64 - 4.));
                [a, scale(b, -2. * eps_scale)]
            },
        )?;''')
sub('''            let k = loop_vector(x, 7);
            let reference = prepared.evaluate(&k)?;
            let predicted = result.at_numerator(&p, &k, 7)?;''', '''            let k = loop_vector(x, self.dims[2]);
            let reference = prepared.evaluate(&k)?;
            let predicted = result.at_numerator(&p, &k, self.dims[2])?;''')
poly.write_text(s)

c = crate / "src/contraction.rs"
t = c.read_text()
old = "pub use polynomial::{"
assert t.count(old) == 1
t = t.replace(old, "pub use polynomial::{HoldoutVariant, holdout_variant, set_holdout_variant};\npub use polynomial::{")
c.write_text(t)

toml = crate / "Cargo.toml"
u = toml.read_text()
old = '''[workspace]
members = ["python"]
default-members = ["."]
exclude = ["reduction"]
resolver = "3"'''
assert u.count(old) == 1
u = u.replace(old, '[workspace]\nresolver = "3"')
toml.write_text(u)
print("patched")
