//! What `pp_tth licence` and `pp_tth.licence_status()` say. This crate has no Symbolica in it yet.

pub struct Status {
    /// Whether a term that is there today needs a licence of Symbolica.
    pub needed: bool,
    /// Whether SYMBOLICA_LICENSE is set; the key itself is not looked at.
    pub key_set: bool,
    pub summary: String,
}

pub fn status() -> Status {
    let key_set = std::env::var_os("SYMBOLICA_LICENSE").is_some_and(|x| !x.is_empty());
    let key = if key_set { "SYMBOLICA_LICENSE is set." } else { "SYMBOLICA_LICENSE is not set; a licence for one core is free: https://symbolica.io" };
    Status {
        needed: false,
        key_set,
        summary: format!("No term that is there today uses Symbolica, so none needs its licence, on any number of threads. Only the calls for one event with an anchor or a boundary cache use it. {key}"),
    }
}
