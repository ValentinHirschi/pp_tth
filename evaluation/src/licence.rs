//! What `pp_tth licence` and `pp_tth.licence_status()` say.

pub struct Status {
    /// Whether a term of this build needs a licence of Symbolica.
    pub needed: bool,
    /// Whether SYMBOLICA_LICENSE is set; the key itself is not looked at.
    pub key_set: bool,
    pub summary: String,
}

pub fn status() -> Status {
    let key_set = std::env::var_os("SYMBOLICA_LICENSE").is_some_and(|x| !x.is_empty());
    let key = if key_set { "SYMBOLICA_LICENSE is set." } else { "SYMBOLICA_LICENSE is not set; for a key see https://symbolica.io/license (free for students and hobbyists, and for a trial)." };
    let needed = cfg!(feature = "two-loop");
    let which = if needed {
        "The complete two-loop part uses Symbolica on several threads and needs its licence. All other terms need none: tree, one loop, its square, the poles, two light-quark loops, and one light-quark loop for qq~ in the scheme subtracted at mu_r = m_t."
    } else {
        "No term of this build uses Symbolica, so none needs its licence, on any number of threads."
    };
    Status { needed, key_set, summary: format!("{which} {key}") }
}
