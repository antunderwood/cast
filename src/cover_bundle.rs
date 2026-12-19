//! A release bundle for one cover table version (record 0021, draft): the table file, the
//! profiles of the founders and a manifest with the profile hashes, the chain id and the
//! spec version, so that a lab can rebuild and check a table without asking anyone.
//!
//! A bundle is a directory:
//!
//! ```text
//! manifest.tsv            #cast_cover_bundle<TAB>1, header lines, one row per founder
//! table.tsv               the founder table file (cast cover build)
//! profiles/<acc>.castp    the profile of each founder
//! log.tsv                 optional, the alias log of the cluster names (record 0022, draft)
//! manifest.sig            optional, reserved: a detached signature over manifest.tsv
//! ```
//!
//! What is checked here is integrity, not authenticity: the profiles against the hashes of
//! the manifest and of the table, the table against its own chain id, and the manifest against
//! the table. The signature scheme and the signer are not fixed by any record, so
//! `manifest.sig` is reported as present or absent and is never verified. A bundle that
//! passes shows that its parts agree; it does not show who made it.

use std::collections::BTreeSet;
use std::fs;
use std::path::Path;

use sha2::{Digest, Sha256};
use thiserror::Error;

use crate::cover::{read_table_text, Table, NO_HASH};

/// The first line of `manifest.tsv`.
pub const MANIFEST_MAGIC: &str = "#cast_cover_bundle\t1";

#[derive(Debug, Error)]
pub enum BundleError {
    #[error("bundle: {0}")]
    Bad(String),
    #[error("bundle: {path}: {source}")]
    Io {
        path: String,
        source: std::io::Error,
    },
}

fn io(path: &Path) -> impl Fn(std::io::Error) -> BundleError + '_ {
    move |source| BundleError::Io {
        path: path.display().to_string(),
        source,
    }
}

/// An accession that may name a file: `[A-Za-z0-9._-]+`, no `..`, not starting with a dot.
/// Anything else (a slash, a backslash, a space, a dot path) is refused before it reaches a path.
pub fn valid_accession(a: &str) -> bool {
    !a.is_empty()
        && !a.starts_with('.')
        && !a.contains("..")
        && a.bytes()
            .all(|b| b.is_ascii_alphanumeric() || matches!(b, b'.' | b'_' | b'-'))
}

/// True if `p` is a symbolic link (or cannot be inspected for a reason other than absence).
fn is_symlink(p: &Path) -> bool {
    fs::symlink_metadata(p).is_ok_and(|m| m.file_type().is_symlink())
}

/// Read a file of the bundle as text. Absence is `Ok(None)`; any other failure (permission,
/// invalid UTF-8, a directory) is an error, never "missing". A symbolic link is refused.
fn read_opt(p: &Path) -> Result<Option<String>, BundleError> {
    match fs::symlink_metadata(p) {
        Err(e) if e.kind() == std::io::ErrorKind::NotFound => return Ok(None),
        Err(e) => return Err(io(p)(e)),
        Ok(m) if m.file_type().is_symlink() => {
            return Err(BundleError::Bad(format!(
                "{} is a symbolic link: a bundle holds files only",
                p.display()
            )))
        }
        Ok(_) => {}
    }
    fs::read_to_string(p).map(Some).map_err(io(p))
}

fn hex(b: &[u8]) -> String {
    b.iter().map(|x| format!("{x:02x}")).collect()
}

/// The founders of a table (a genome that founds a cell at any level), in table order.
pub fn founder_accessions(t: &Table) -> Vec<&str> {
    let mut pos: Vec<usize> = t.founders.iter().flatten().copied().collect();
    pos.sort_unstable();
    pos.dedup();
    pos.into_iter().map(|g| t.accessions[g].as_str()).collect()
}

/// Write a bundle for `table` (the text of its file, `table_text`) into `out`, taking each
/// founder's profile from `profiles_dir/<accession>.castp`. Every profile is read and its hash
/// checked against the table before it is copied, so a bundle is never made from a profile that
/// the table does not name. `out` must not exist.
pub fn make_bundle(
    table_text: &str,
    profiles_dir: &Path,
    out: &Path,
) -> Result<usize, BundleError> {
    make_bundle_with_log(table_text, None, profiles_dir, out)
}

/// As `make_bundle`, with the alias log (the text of its file) when there is one. The log
/// must be a valid log of this very table (its table id, its order, its head) or no bundle
/// is made; the manifest then pins the log's file hash, row count and head, which also
/// covers the table, so the bundle carries one head for table and log.
pub fn make_bundle_with_log(
    table_text: &str,
    log_text: Option<&str>,
    profiles_dir: &Path,
    out: &Path,
) -> Result<usize, BundleError> {
    let (t, spec) = read_table_text(table_text).map_err(|e| BundleError::Bad(e.to_string()))?;
    if out.exists() {
        return Err(BundleError::Bad(format!(
            "{} already exists; a bundle is written once",
            out.display()
        )));
    }
    let log_info = match log_text {
        Some(lt) => Some((lt, check_log_text(&t, &spec, lt)?)),
        None => None,
    };
    let mut rows = Vec::new();
    for acc in &t.accessions {
        if !valid_accession(acc) {
            return Err(BundleError::Bad(format!(
                "accession {acc:?} is not [A-Za-z0-9._-]+ and cannot name a file"
            )));
        }
    }
    for acc in founder_accessions(&t) {
        let g = t.accessions.iter().position(|a| a == acc).expect("founder");
        let want = &t.meta[g].profile_hash;
        if want == NO_HASH {
            return Err(BundleError::Bad(format!(
                "founder {acc} has no profile hash in the table, so its profile cannot be pinned"
            )));
        }
        let src = profiles_dir.join(format!("{acc}.castp"));
        let p = crate::io::read_profile(&src).map_err(|e| BundleError::Bad(e.to_string()))?;
        let got = crate::io::profile_hash(&p);
        if &got != want {
            return Err(BundleError::Bad(format!(
                "profile of {acc} has hash {got}, the table says {want}"
            )));
        }
        rows.push((acc.to_string(), got, src));
    }
    fs::create_dir_all(out.join("profiles")).map_err(io(out))?;
    for (acc, _, src) in &rows {
        let dst = out.join("profiles").join(format!("{acc}.castp"));
        fs::copy(src, &dst).map_err(io(&dst))?;
    }
    fs::write(out.join("table.tsv"), table_text).map_err(io(out))?;
    if let Some((lt, _)) = &log_info {
        fs::write(out.join("log.tsv"), lt).map_err(io(out))?;
    }
    let mut m = format!("{MANIFEST_MAGIC}\n");
    let mut line = |k: &str, v: &str| m.push_str(&format!("{k}\t{v}\n"));
    line("spec_version", &spec);
    line("species", &t.species);
    line("table_version", &t.version.to_string());
    line("chain_version", &t.chain_version.to_string());
    line("table_id", &crate::cover::table_id(&t, &spec));
    line("table_sha256", &hex(&Sha256::digest(table_text.as_bytes())));
    if let Some((lt, (n, head))) = &log_info {
        line("log_sha256", &hex(&Sha256::digest(lt.as_bytes())));
        line("log_rows", &n.to_string());
        line("head", head);
    }
    m.push_str("accession\tprofile_hash\tfile\n");
    for (acc, h, _) in &rows {
        m.push_str(&format!("{acc}\t{h}\tprofiles/{acc}.castp\n"));
    }
    fs::write(out.join("manifest.tsv"), m).map_err(io(out))?;
    Ok(rows.len())
}

/// Read a log against its table: same table id and spec version, rows in the table's order.
/// Returns the row count and the head over table and log.
fn check_log_text(t: &Table, spec: &str, lt: &str) -> Result<(usize, String), BundleError> {
    let e = |x: crate::cluster::ClusterError| BundleError::Bad(format!("log: {x}"));
    let (rows, lspec, ltid) = crate::cluster::read_log_text(lt).map_err(e)?;
    let id = crate::cover::table_id(t, spec);
    if ltid != id || lspec != spec {
        return Err(BundleError::Bad(
            "log: it extends another table or spec version than the bundle's table".into(),
        ));
    }
    crate::cluster::check_log(t, &rows).map_err(e)?;
    Ok((rows.len(), crate::cluster::head(&id, &rows)))
}

/// What the signature file says. Nothing is verified.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Signature {
    Absent,
    /// `manifest.sig` exists. No scheme is fixed, so it is not checked.
    PresentNotVerified,
}

/// The result of checking a bundle.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Report {
    pub table_id: String,
    pub spec_version: String,
    pub founders: usize,
    pub profiles_checked: usize,
    /// The head over table and log, when the bundle carries a log.
    pub head: Option<String>,
    pub log_rows: Option<usize>,
    pub signature: Signature,
    /// Everything that is wrong, in a stable order. Empty means the parts agree.
    pub problems: Vec<String>,
}

impl Report {
    /// The parts of the bundle agree with each other. This says nothing about who made the
    /// bundle: a signature is never verified here (see `signature` and `authenticated`).
    pub fn integrity_ok(&self) -> bool {
        self.problems.is_empty()
    }

    /// Always false: no signature scheme is fixed, so no bundle is ever authenticated here.
    pub fn authenticated(&self) -> bool {
        false
    }
}

/// Check a bundle directory: integrity only (see the module note).
pub fn verify_bundle(dir: &Path) -> Result<Report, BundleError> {
    let bad = |m: String| BundleError::Bad(m);
    let mtext = read_opt(&dir.join("manifest.tsv"))?
        .ok_or_else(|| bad("manifest.tsv is missing".into()))?;
    let mut lines = mtext.lines();
    if lines.next() != Some(MANIFEST_MAGIC) {
        return Err(bad(
            "manifest.tsv: expected the magic line #cast_cover_bundle<TAB>1".into(),
        ));
    }
    let mut kv = std::collections::BTreeMap::new();
    let mut rows: Vec<(String, String, String)> = Vec::new();
    let mut in_rows = false;
    for l in lines.filter(|l| !l.is_empty()) {
        if in_rows {
            let f: Vec<&str> = l.split('\t').collect();
            if f.len() != 3 {
                return Err(bad(format!("manifest.tsv: row {l:?}: expected 3 fields")));
            }
            rows.push((f[0].into(), f[1].into(), f[2].into()));
        } else if l == "accession\tprofile_hash\tfile" {
            in_rows = true;
        } else if let Some((k, v)) = l.split_once('\t') {
            if kv.insert(k.to_string(), v.to_string()).is_some() {
                return Err(bad(format!("manifest.tsv: {k} given twice")));
            }
        } else {
            return Err(bad(format!("manifest.tsv: bad line {l:?}")));
        }
    }
    let get = |k: &str| {
        kv.get(k)
            .cloned()
            .ok_or_else(|| bad(format!("manifest.tsv: missing {k}")))
    };
    let mut problems = Vec::new();

    // the files of the bundle: nothing else at the root, no symbolic links
    let mut root: Vec<String> = fs::read_dir(dir)
        .map_err(io(dir))?
        .filter_map(|e| e.ok())
        .map(|e| e.file_name().to_string_lossy().into_owned())
        .collect();
    root.sort();
    for f in &root {
        if !matches!(
            f.as_str(),
            "manifest.tsv" | "table.tsv" | "log.tsv" | "manifest.sig" | "profiles"
        ) {
            problems.push(format!(
                "{f} is in the bundle root but is not part of a bundle"
            ));
        }
        if is_symlink(&dir.join(f)) {
            problems.push(format!("{f} is a symbolic link"));
        }
    }
    {
        let mut seen = BTreeSet::new();
        for (acc, _, _) in &rows {
            if !seen.insert(acc.as_str()) {
                problems.push(format!("the manifest lists {acc} twice"));
            }
        }
    }

    // the table
    let ttext =
        read_opt(&dir.join("table.tsv"))?.ok_or_else(|| bad("table.tsv is missing".into()))?;
    if hex(&Sha256::digest(ttext.as_bytes())) != get("table_sha256")? {
        problems.push("table.tsv does not match table_sha256 of the manifest".into());
    }
    let (t, spec) = match read_table_text(&ttext) {
        Ok(x) => x,
        Err(e) => {
            problems.push(format!("table.tsv: {e}"));
            return Ok(Report {
                table_id: get("table_id")?,
                spec_version: get("spec_version")?,
                founders: rows.len(),
                profiles_checked: 0,
                head: None,
                log_rows: None,
                signature: sig(dir),
                problems,
            });
        }
    };
    let id = crate::cover::table_id(&t, &spec);
    for (k, v) in [
        ("table_id", id.clone()),
        ("spec_version", spec.clone()),
        ("species", t.species.clone()),
        ("table_version", t.version.to_string()),
        ("chain_version", t.chain_version.to_string()),
    ] {
        if get(k)? != v {
            problems.push(format!(
                "manifest {k} {:?} differs from the table {v:?}",
                get(k)?
            ));
        }
    }

    // the log
    let (mut head, mut log_rows) = (None, None);
    match read_opt(&dir.join("log.tsv"))? {
        Some(lt) => match kv.get("log_sha256") {
            None => problems.push("log.tsv is in the bundle but not in the manifest".into()),
            Some(want) => {
                if &hex(&Sha256::digest(lt.as_bytes())) != want {
                    problems.push("log.tsv does not match log_sha256 of the manifest".into());
                }
                match check_log_text(&t, &spec, &lt) {
                    Ok((n, h)) => {
                        if kv.get("log_rows").map(String::as_str) != Some(&n.to_string()) {
                            problems.push(format!("manifest log_rows differs from the log's {n}"));
                        }
                        if kv.get("head").map(String::as_str) != Some(h.as_str()) {
                            problems.push(format!("manifest head differs from the log's head {h}"));
                        }
                        head = Some(h);
                        log_rows = Some(n);
                    }
                    Err(e) => problems.push(e.to_string()),
                }
            }
        },
        None => {
            if kv.contains_key("log_sha256") {
                problems.push("the manifest names a log but log.tsv is missing".into());
            }
        }
    }

    // the profiles
    let founders: BTreeSet<&str> = founder_accessions(&t).into_iter().collect();
    let listed: BTreeSet<&str> = rows.iter().map(|r| r.0.as_str()).collect();
    for f in founders.difference(&listed) {
        problems.push(format!("founder {f} has no row in the manifest"));
    }
    for l in listed.difference(&founders) {
        problems.push(format!(
            "manifest lists {l}, which is not a founder of the table"
        ));
    }
    let mut checked = 0;
    let mut files = BTreeSet::new();
    for (acc, h, file) in &rows {
        files.insert(file.clone());
        if let Some(g) = t.accessions.iter().position(|a| a == acc) {
            let th = &t.meta[g].profile_hash;
            if th != h {
                problems.push(format!(
                    "{acc}: manifest hash {h} differs from the table's {th}"
                ));
            }
        }
        if !valid_accession(acc) {
            problems.push(format!(
                "{acc:?} is not [A-Za-z0-9._-]+, so it cannot name a file"
            ));
            continue;
        }
        if file != &format!("profiles/{acc}.castp") {
            problems.push(format!(
                "{acc}: file path {file:?} is not profiles/{acc}.castp"
            ));
            continue;
        }
        if is_symlink(&dir.join(file)) {
            problems.push(format!("{acc}: {file} is a symbolic link"));
            continue;
        }
        match crate::io::read_profile(&dir.join(file)) {
            Ok(p) => {
                checked += 1;
                let got = crate::io::profile_hash(&p);
                if &got != h {
                    problems.push(format!(
                        "{acc}: profile hash is {got}, the manifest says {h}"
                    ));
                }
            }
            Err(e) => problems.push(format!("{acc}: {e}")),
        }
    }
    if let Ok(rd) = fs::read_dir(dir.join("profiles")) {
        let mut extra: Vec<String> = rd
            .filter_map(|e| e.ok())
            .map(|e| format!("profiles/{}", e.file_name().to_string_lossy()))
            .filter(|f| !files.contains(f))
            .collect();
        extra.sort();
        for f in extra {
            problems.push(format!("{f} is in the bundle but not in the manifest"));
        }
    }
    Ok(Report {
        table_id: id,
        spec_version: spec,
        founders: founders.len(),
        profiles_checked: checked,
        head,
        log_rows,
        signature: sig(dir),
        problems,
    })
}

fn sig(dir: &Path) -> Signature {
    if dir.join("manifest.sig").exists() {
        Signature::PresentNotVerified
    } else {
        Signature::Absent
    }
}
