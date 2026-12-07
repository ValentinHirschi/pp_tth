//! Persist RustFlow's exact, path-independent connection preparation.
use super::boundary::lock_file;
use std::fs;
use std::io::{ErrorKind, Write};
use std::path::Path;
use symbolica_amflow::algebraic::{AlgebraicKinematicSystem, PreparedAlgebraicConnection};
use symbolica_amflow::{Error, Result};

pub(super) struct Prepared {
    pub connection: PreparedAlgebraicConnection,
    pub hit: bool,
    pub key: Option<String>,
}

/// The caller's boundary identity binds the full exact matrices, ordered
/// basis, sheet, normalization, domain and the pinned dependency provenance.
pub(super) fn prepare(
    system: &AlgebraicKinematicSystem,
    first: i32,
    last: i32,
    cache: Option<(&Path, &str)>,
    compile: impl FnOnce() -> Result<PreparedAlgebraicConnection>,
) -> Result<Prepared> {
    let Some((directory, identity)) = cache else {
        return Ok(Prepared {
            connection: compile()?,
            hit: false,
            key: None,
        });
    };
    let order = usize::try_from(i64::from(last) - i64::from(first))
        .map_err(|_| Error::InvalidInput("invalid physical kernel epsilon window".into()))?;
    let mut id = blake3::Hasher::new();
    id.update(b"pp-tth-portable-exact-connection-v1\0");
    id.update(PreparedAlgebraicConnection::SOURCE_DIGEST.as_bytes());
    id.update(&PreparedAlgebraicConnection::FORMAT_VERSION.to_le_bytes());
    id.update(&first.to_le_bytes());
    id.update(&last.to_le_bytes());
    id.update(identity.as_bytes());
    let digest = id.finalize();
    let key = digest.to_hex().to_string();
    let parent = directory.join("prepared-connections");
    let path = parent.join(format!("connection-{key}.bin"));
    let signature = system.connection_signature(order);
    let load = || -> Result<Option<Prepared>> {
        match fs::read(&path) {
            Ok(bytes) => Ok(Some(Prepared {
                connection: PreparedAlgebraicConnection::from_bytes(
                    &bytes,
                    &signature,
                    digest.as_bytes(),
                )?,
                key: Some(key.clone()),
                hit: true,
            })),
            Err(e) if e.kind() == ErrorKind::NotFound => Ok(None),
            Err(e) => Err(e.into()),
        }
    };
    if let Some(prepared) = load()? {
        return Ok(prepared);
    }
    // An older, read-only numerical source remains usable even if it predates
    // this optional compiled cache. A corrupt existing kernel is an error.
    let lock = fs::create_dir_all(&parent).and_then(|_| lock_file(&path.with_extension("lock")));
    let _lock = match lock {
        Ok(file) => file,
        Err(e)
            if matches!(
                e.kind(),
                ErrorKind::PermissionDenied | ErrorKind::ReadOnlyFilesystem
            ) =>
        {
            return Ok(Prepared {
                connection: compile()?,
                hit: false,
                key: None,
            });
        }
        Err(e) => return Err(e.into()),
    };
    if let Some(prepared) = load()? {
        return Ok(prepared);
    }
    let connection = compile()?;
    let bytes = connection.to_bytes(digest.as_bytes())?;
    let tmp = path.with_extension(format!("{}.part", std::process::id()));
    let write = || -> std::io::Result<()> {
        let mut file = fs::File::create(&tmp)?;
        file.write_all(&bytes)?;
        file.sync_all()?;
        fs::rename(&tmp, &path)?;
        Ok(())
    };
    if let Err(e) = write() {
        let _ = fs::remove_file(tmp);
        if matches!(
            e.kind(),
            ErrorKind::PermissionDenied | ErrorKind::ReadOnlyFilesystem
        ) {
            return Ok(Prepared {
                connection,
                hit: false,
                key: None,
            });
        }
        return Err(e.into());
    }
    Ok(Prepared {
        connection,
        hit: false,
        key: Some(key),
    })
}
