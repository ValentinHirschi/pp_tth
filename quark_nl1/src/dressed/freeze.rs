//! The graphs of each group.
use crate::dressed::checks::{CROSS, PENTA};
use crate::dressed::top::*;

pub fn members(role: &str) -> Vec<&'static str> {
    match role {
        "topside6" => TOPSIDE.to_vec(),
        "topline8" => TOPLINE.to_vec(),
        "crossline8" => CROSS.to_vec(),
        "penta4" => PENTA.to_vec(),
        _ => panic!("unknown role {}", role),
    }
}
