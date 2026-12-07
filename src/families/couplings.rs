//! Resolve the numerical unit-coupling convention from the loaded SM rules.
//! The signs are fixed by the UFO rule expressions at G=1 and yt/sqrt(2)=1.
//! Coupling names are read from the actual colour/Lorentz coupling matrix.

use feynkit_model::{Model, ModelFingerprint};
use std::{
    collections::BTreeMap,
    sync::{Arc, Mutex, OnceLock},
};
use symbolica::atom::Atom;

pub type UnitCouplings = BTreeMap<String, [i8; 2]>;

pub fn unit_qcd_couplings(model: &Model) -> Result<Arc<UnitCouplings>, String> {
    static CACHE: OnceLock<Mutex<BTreeMap<ModelFingerprint, Arc<UnitCouplings>>>> = OnceLock::new();
    let cache = CACHE.get_or_init(Default::default);
    let fingerprint = model.fingerprint();
    if let Some(result) = cache
        .lock()
        .map_err(|_| "unit-coupling cache lock failed")?
        .get(&fingerprint)
        .cloned()
    {
        return Ok(result);
    }
    let specifications = [
        ("-1*UFO::{}::G", [-1, 0], "QCD", 1),
        ("1𝑖*UFO::{}::G", [0, 1], "QCD", 1),
        ("1𝑖*UFO::{}::G^2", [0, 1], "QCD", 2),
        ("(1/2)^(1/2)*-1𝑖*UFO::{}::yt", [0, -1], "QED", 1),
    ];
    let expressions = specifications
        .iter()
        .map(|(expr, ..)| Atom::parse(expr, "UFO", Default::default()))
        .collect::<Result<Vec<_>, _>>()
        .map_err(|e| e.to_string())?;
    let mut result = UnitCouplings::new();
    let mut found = [false; 4];
    for rule in model.vertex_rules() {
        let mut legs = rule
            .particles
            .iter()
            .map(|id| model.particle_by_id(*id).map(|p| p.pdg_code))
            .collect::<Result<Vec<_>, _>>()
            .map_err(|e| e.to_string())?;
        legs.sort_unstable();
        let role = match legs.as_slice() {
            [21, 21, 21] | [-9000005, 21, 9000005] => 0,
            [anti, q, 21] if *anti == -*q && (1..=6).contains(q) => 1,
            [21, 21, 21, 21] => 2,
            [-6, 6, 25] => 3,
            _ => continue,
        };
        let (_, value, order, power) = specifications[role];
        for binding in rule.couplings.iter().flatten().flatten() {
            let c = model.coupling_by_id(*binding).map_err(|e| e.to_string())?;
            if c.expression != expressions[role]
                || c.orders.len() != 1
                || c.orders.get(order) != Some(&power)
            {
                return Err(format!(
                    "unsupported unit-coupling convention in rule {} for {} = {}",
                    rule.name, c.name, c.expression
                ));
            }
            if let Some(previous) = result.insert(c.name.clone(), value)
                && previous != value
            {
                return Err(format!("inconsistent unit coupling {}", c.name));
            }
            found[role] = true;
        }
    }
    if found.contains(&false) {
        return Err("missing required QCD/top Yukawa vertex role".into());
    }
    let result = Arc::new(result);
    cache
        .lock()
        .map_err(|_| "unit-coupling cache lock failed")?
        .insert(fingerprint, result.clone());
    Ok(result)
}

pub(crate) fn pinned_unit_couplings() -> Result<Arc<UnitCouplings>, String> {
    static PINNED: OnceLock<Result<Arc<UnitCouplings>, String>> = OnceLock::new();
    PINNED
        .get_or_init(|| super::tt_h_model().and_then(|m| unit_qcd_couplings(&m)))
        .clone()
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn pinned_vertex_couplings_give_the_stripped_qcd_and_yukawa_phases() {
        let map = pinned_unit_couplings().unwrap();
        assert_eq!(map.len(), 4);
        assert_eq!(map["GC_10"], [-1, 0]);
        assert_eq!(map["GC_11"], [0, 1]);
        assert_eq!(map["GC_12"], [0, 1]);
        assert_eq!(map["GC_94"], [0, -1]);
    }
}
