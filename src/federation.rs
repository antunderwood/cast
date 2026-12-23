//! The minimum federation object (SPEC 6.1, record 0025, proposed; a proof of
//! concept).
//!
//! A lab publishes, for each of its public genomes, one signed **entry**: the
//! row of a snapshot list (record 0013) with the spec version, the species, the
//! snapshot and the flags. An entry holds no name. Its **record file** (JSON
//! lines) is append-only: each entry carries its place in the file of its lab
//! and the SHA-256 of the entry before it. A node merges record files by set
//! union, verifies every signature, and derives the founder table and the
//! labels from the union with the leader rule of `cast name build`. So no lab
//! issues a name, and the order of the files cannot change the result.
//!
//! Distribution is left to any file channel. There is no gossip and no index.

use crate::name::{json_str, read_snapshot, write_atomic, NameError, Snapshot, SnapshotGenome};
use crate::name_records::{json_list, json_string, json_u64, Json};
use ed25519_dalek::{Signature, Signer, SigningKey, VerifyingKey};
use sha2::{Digest, Sha256};
use std::collections::{BTreeMap, BTreeSet};
use std::fmt::Write as _;
use std::path::{Path, PathBuf};

/// The layout version of an entry.
pub const ENTRY_LAYOUT: u64 = 1;
/// The suffix of a record file inside a node directory.
pub const RECORD_FILE_SUFFIX: &str = ".fed.jsonl";
/// Signed before the entry body, so that a CAST signature cannot be passed off
/// as a signature of another protocol.
const SIGN_DOMAIN: &[u8] = b"cast-fed-v1\n";
const KEY_MAGIC: &str = "#cast_secret_key\t1";
const TRUST_MAGIC: &str = "#cast_trust\t1";
const TRUST_HEADER: &str = "lab\tpublic_key";

#[derive(Debug, thiserror::Error)]
pub enum FedError {
    #[error("{}: {source}", path.display())]
    Io {
        path: PathBuf,
        source: std::io::Error,
    },
    #[error("{}:{line}: {reason}", path.display())]
    Entry {
        path: PathBuf,
        line: usize,
        reason: String,
    },
    #[error("{0}")]
    Refused(String),
    #[error(transparent)]
    Name(#[from] NameError),
}

fn io_err(path: &Path) -> impl Fn(std::io::Error) -> FedError + '_ {
    |source| FedError::Io {
        path: path.to_path_buf(),
        source,
    }
}

fn hex(b: &[u8]) -> String {
    b.iter().fold(String::new(), |mut s, x| {
        write!(s, "{x:02x}").unwrap();
        s
    })
}

fn unhex<const N: usize>(s: &str) -> Option<[u8; N]> {
    let ok = s.len() == 2 * N && s.bytes().all(|c| matches!(c, b'0'..=b'9' | b'a'..=b'f'));
    ok.then(|| {
        std::array::from_fn(|i| u8::from_str_radix(&s[2 * i..2 * i + 2], 16).expect("hex digits"))
    })
}

/// What a lab claims about one genome. Two labs that claim the same are one
/// genome; two labs that claim different things are a conflict.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Claim {
    pub spec_version: String,
    pub species: String,
    pub snapshot_id: String,
    pub cutoff_date: String,
    pub genome: SnapshotGenome,
    /// The genome has the flag `mixed` (record 0017).
    pub mixed: bool,
}

/// One signed entry of a record file.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Entry {
    pub claim: Claim,
    /// UTC, `YYYY-MM-DDTHH:MM:SSZ`, as the lab gave it.
    pub published: String,
    /// The public key of the lab, 64 hex digits.
    pub lab_key: String,
    /// Place in the file of the lab, from 1.
    pub seq: u64,
    /// [`Entry::id`] of entry `seq - 1`; empty for entry 1.
    pub previous: String,
    pub signature: String,
}

impl Entry {
    /// The signed text: the line without its signature, keys in a fixed order.
    fn body(&self) -> String {
        let c = &self.claim;
        let previous = if self.previous.is_empty() {
            "null".to_string()
        } else {
            json_str(&self.previous)
        };
        format!(
            "{{\"cast_fed\":{ENTRY_LAYOUT},\"spec_version\":{},\"species\":{},\
             \"snapshot_id\":{},\"cutoff_date\":{},\"accession\":{},\"first_public_date\":{},\
             \"profile_hash\":{},\"read_platform\":{},\"flags\":[{}],\"published\":{},\
             \"lab_key\":{},\"seq\":{},\"previous\":{previous}}}",
            json_str(&c.spec_version),
            json_str(&c.species),
            json_str(&c.snapshot_id),
            json_str(&c.cutoff_date),
            json_str(&c.genome.accession),
            json_str(&c.genome.first_public_date),
            json_str(&c.genome.profile_hash),
            json_str(&c.genome.read_platform),
            if c.mixed { "\"mixed\"" } else { "" },
            json_str(&self.published),
            json_str(&self.lab_key),
            self.seq,
        )
    }

    /// The line of the record file, without the line end.
    pub fn line(&self) -> String {
        let body = self.body();
        format!(
            "{},\"signature\":{}}}",
            &body[..body.len() - 1],
            json_str(&self.signature)
        )
    }

    /// SHA-256 of the line, lowercase hex.
    pub fn id(&self) -> String {
        hex(&Sha256::digest(self.line().as_bytes()))
    }

    /// Read one line. The line must be the one byte form of the entry, and its
    /// signature must verify under its own key.
    fn parse(line: &str) -> Result<Entry, String> {
        let v = Json::parse(line)?;
        if json_u64(&v, "cast_fed")? != ENTRY_LAYOUT {
            return Err("unknown entry layout".into());
        }
        let text = |k: &str| json_string(&v, k);
        let flags = json_list(&v, "flags")?;
        let mixed = match flags {
            [] => false,
            [Json::Str(w)] if w == "mixed" => true,
            _ => return Err("flags: the only known word is mixed".into()),
        };
        let previous = match v.get("previous") {
            Some(Json::Null) => String::new(),
            _ => text("previous")?,
        };
        let e = Entry {
            claim: Claim {
                spec_version: text("spec_version")?,
                species: text("species")?,
                snapshot_id: text("snapshot_id")?,
                cutoff_date: text("cutoff_date")?,
                genome: SnapshotGenome {
                    accession: text("accession")?,
                    first_public_date: text("first_public_date")?,
                    profile_hash: text("profile_hash")?,
                    read_platform: text("read_platform")?,
                },
                mixed,
            },
            published: text("published")?,
            lab_key: text("lab_key")?,
            seq: json_u64(&v, "seq")?,
            previous,
            signature: text("signature")?,
        };
        if e.line() != line {
            return Err(
                "not the one byte form of an entry (the signature does not match these bytes)"
                    .into(),
            );
        }
        let key = unhex::<32>(&e.lab_key)
            .and_then(|b| VerifyingKey::from_bytes(&b).ok())
            .ok_or("lab_key is not an Ed25519 public key")?;
        let signature = unhex::<64>(&e.signature).ok_or("signature is not 128 hex digits")?;
        let message = [SIGN_DOMAIN, e.body().as_bytes()].concat();
        key.verify_strict(&message, &Signature::from_bytes(&signature))
            .map_err(|_| "the signature does not match the entry".to_string())?;
        Ok(e)
    }
}

/// Make a new lab key, write it to `path` (never over a file) and return the
/// public key as hex.
pub fn keygen(path: &Path) -> Result<String, FedError> {
    use std::io::Write as _;
    let mut secret = [0u8; 32];
    getrandom::fill(&mut secret)
        .map_err(|e| FedError::Refused(format!("no random bytes from the system: {e}")))?;
    let public = hex(SigningKey::from_bytes(&secret).verifying_key().as_bytes());
    let mut o = std::fs::OpenOptions::new();
    o.write(true).create_new(true);
    #[cfg(unix)]
    std::os::unix::fs::OpenOptionsExt::mode(&mut o, 0o600);
    let mut f = o.open(path).map_err(io_err(path))?;
    writeln!(f, "{KEY_MAGIC}\n{}", hex(&secret)).map_err(io_err(path))?;
    Ok(public)
}

fn read_key(path: &Path) -> Result<SigningKey, FedError> {
    let text = std::fs::read_to_string(path).map_err(io_err(path))?;
    let mut lines = text.lines();
    let secret = (lines.next() == Some(KEY_MAGIC))
        .then(|| lines.next().and_then(unhex::<32>))
        .flatten()
        .ok_or_else(|| {
            FedError::Refused(format!("{}: not a key of cast fed keygen", path.display()))
        })?;
    Ok(SigningKey::from_bytes(&secret))
}

/// The keys a node accepts: public key to lab name.
pub fn read_trust(path: &Path) -> Result<BTreeMap<String, String>, FedError> {
    let text = std::fs::read_to_string(path).map_err(io_err(path))?;
    let bad = |line: usize, reason: &str| FedError::Entry {
        path: path.to_path_buf(),
        line,
        reason: reason.into(),
    };
    let mut lines = text.lines().enumerate();
    if lines.next().map(|l| l.1) != Some(TRUST_MAGIC) {
        return Err(bad(1, "expected #cast_trust<TAB>1"));
    }
    if lines.next().map(|l| l.1) != Some(TRUST_HEADER) {
        return Err(bad(2, "expected lab<TAB>public_key"));
    }
    let mut out = BTreeMap::new();
    let mut names = BTreeSet::new();
    for (i, l) in lines {
        let (lab, key) = l
            .split_once('\t')
            .ok_or_else(|| bad(i + 1, "expected 2 tab-separated fields"))?;
        if lab.is_empty() || unhex::<32>(key).is_none() {
            return Err(bad(i + 1, "expected a lab name and 64 hex digits"));
        }
        if !names.insert(lab.to_string()) || out.insert(key.to_string(), lab.to_string()).is_some()
        {
            return Err(bad(i + 1, "a lab name or key is given twice"));
        }
    }
    Ok(out)
}

/// The entries of one record file. Every bad line is reported, not only the
/// first.
fn read_file(path: &Path) -> Result<Vec<Entry>, Vec<FedError>> {
    let text = std::fs::read_to_string(path).map_err(|e| vec![io_err(path)(e)])?;
    let (mut entries, mut errors) = (Vec::new(), Vec::new());
    if !text.is_empty() && !text.ends_with('\n') {
        errors.push(FedError::Refused(format!(
            "{}: the last line has no line end (a cut file?)",
            path.display()
        )));
    }
    for (i, line) in text.lines().enumerate() {
        match Entry::parse(line) {
            Ok(e) => entries.push(e),
            Err(reason) => errors.push(FedError::Entry {
                path: path.to_path_buf(),
                line: i + 1,
                reason,
            }),
        }
    }
    if errors.is_empty() {
        Ok(entries)
    } else {
        Err(errors)
    }
}

/// The record files of the given paths: a file as it is, and for a directory
/// every `*.fed.jsonl` file in it.
fn record_files(paths: &[PathBuf]) -> Result<Vec<PathBuf>, FedError> {
    let mut out = Vec::new();
    for p in paths {
        if !p.is_dir() {
            out.push(p.clone());
            continue;
        }
        let mut found = Vec::new();
        for entry in std::fs::read_dir(p).map_err(io_err(p))? {
            let entry = entry.map_err(io_err(p))?;
            if entry
                .file_name()
                .to_string_lossy()
                .ends_with(RECORD_FILE_SUFFIX)
            {
                found.push(entry.path());
            }
        }
        if found.is_empty() {
            return Err(FedError::Refused(format!(
                "{}: no {RECORD_FILE_SUFFIX} file",
                p.display()
            )));
        }
        found.sort();
        out.extend(found);
    }
    Ok(out)
}

/// The end of the chain of one lab: compare it with what the lab says to see
/// that no entry was cut from the end.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Head {
    pub lab: String,
    pub entries: u64,
    pub id: String,
}

/// A verified union of record files.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Union {
    /// Sorted by lab key, then `seq`.
    pub entries: Vec<Entry>,
    /// Sorted by lab name.
    pub heads: Vec<Head>,
    /// One claim for each accession, in accession order.
    pub claims: Vec<Claim>,
}

impl Union {
    /// SHA-256 over the claims, so that two nodes can see by one line that they
    /// name the same set of genomes, whoever published each.
    pub fn genome_set_id(&self) -> String {
        let mut h = Sha256::new();
        for c in &self.claims {
            let e = Entry {
                claim: c.clone(),
                published: String::new(),
                lab_key: String::new(),
                seq: 0,
                previous: String::new(),
                signature: String::new(),
            };
            h.update(e.body().as_bytes());
            h.update(b"\n");
        }
        hex(&h.finalize())
    }

    /// The union as one record file.
    pub fn text(&self) -> String {
        self.entries.iter().map(|e| e.line() + "\n").collect()
    }

    /// Write [`Union::text`] to a file (atomic).
    pub fn write(&self, path: &Path) -> Result<(), FedError> {
        Ok(write_atomic(path, self.text().as_bytes())?)
    }

    /// The snapshot lists that the claims give, in cut-off date order, and the
    /// genomes flagged `mixed`.
    pub fn snapshots(&self) -> Result<(Vec<Snapshot>, BTreeSet<String>), FedError> {
        let mut by_id: BTreeMap<&str, Snapshot> = BTreeMap::new();
        let mut mixed = BTreeSet::new();
        for c in &self.claims {
            let s = by_id.entry(&c.snapshot_id).or_insert_with(|| Snapshot {
                spec_version: c.spec_version.clone(),
                species: c.species.clone(),
                snapshot_id: c.snapshot_id.clone(),
                cutoff_date: c.cutoff_date.clone(),
                genomes: Vec::new(),
            });
            if s.cutoff_date != c.cutoff_date {
                return Err(FedError::Refused(format!(
                    "snapshot {}: two cut-off dates, {} and {}",
                    c.snapshot_id, s.cutoff_date, c.cutoff_date
                )));
            }
            s.genomes.push(c.genome.clone());
            if c.mixed {
                mixed.insert(c.genome.accession.clone());
            }
        }
        let mut lists: Vec<Snapshot> = by_id.into_values().collect();
        lists.sort_by(|a, b| a.cutoff_date.cmp(&b.cutoff_date));
        if let Some(w) = lists
            .windows(2)
            .find(|w| w[0].cutoff_date == w[1].cutoff_date)
        {
            return Err(FedError::Refused(format!(
                "snapshots {} and {} have one cut-off date, so their order is not defined",
                w[0].snapshot_id, w[1].snapshot_id
            )));
        }
        Ok((lists, mixed))
    }
}

/// Read, verify and merge record files by set union. Refused, with nothing
/// used: a line that is not a signed entry; a key that is not trusted; a lab
/// whose entries are not one unbroken chain (one missing, or two at one place);
/// another spec version; two claims about one accession.
pub fn union(paths: &[PathBuf], trust: &BTreeMap<String, String>) -> Result<Union, FedError> {
    let mut by_place: BTreeMap<(String, u64), Entry> = BTreeMap::new();
    let mut errors: Vec<String> = Vec::new();
    for path in record_files(paths)? {
        match read_file(&path) {
            Err(e) => errors.extend(e.iter().map(ToString::to_string)),
            Ok(entries) => {
                for (i, e) in entries.into_iter().enumerate() {
                    let at = format!("{}:{}", path.display(), i + 1);
                    if !trust.contains_key(&e.lab_key) {
                        errors.push(format!(
                            "{at}: the key {} is not in the trust list",
                            e.lab_key
                        ));
                    } else if e.claim.spec_version != crate::SPEC_VERSION {
                        errors.push(format!(
                            "{at}: spec version {}, expected {}",
                            e.claim.spec_version,
                            crate::SPEC_VERSION
                        ));
                    } else {
                        let place = (e.lab_key.clone(), e.seq);
                        match by_place.get(&place) {
                            Some(old) if *old != e => errors.push(format!(
                                "{at}: {} has two different entries at place {}",
                                trust[&e.lab_key], e.seq
                            )),
                            _ => {
                                by_place.insert(place, e);
                            }
                        }
                    }
                }
            }
        }
    }
    if !errors.is_empty() {
        return Err(FedError::Refused(errors.join("\n")));
    }

    let mut heads: BTreeMap<&str, Head> = BTreeMap::new();
    for e in by_place.values() {
        let lab = &trust[&e.lab_key];
        let head = heads.entry(lab).or_insert_with(|| Head {
            lab: lab.clone(),
            entries: 0,
            id: String::new(),
        });
        if e.seq != head.entries + 1 {
            return Err(FedError::Refused(format!(
                "{lab}: entry {} is missing from the chain",
                head.entries + 1
            )));
        }
        if e.previous != head.id {
            return Err(FedError::Refused(format!(
                "{lab}: entry {} does not follow entry {}",
                e.seq, head.entries
            )));
        }
        head.entries = e.seq;
        head.id = e.id();
    }
    let heads = heads.into_values().collect();

    let mut claims: BTreeMap<&str, (&Claim, &str)> = BTreeMap::new();
    for e in by_place.values() {
        let lab = trust[&e.lab_key].as_str();
        let (old, first) = *claims
            .entry(&e.claim.genome.accession)
            .or_insert((&e.claim, lab));
        if *old != e.claim {
            // Names in order, so the message does not depend on the keys.
            let (first, lab) = (first.min(lab), first.max(lab));
            return Err(FedError::Refused(format!(
                "{}: {first} and {lab} disagree (snapshot, date, profile hash, platform, flags \
                 or species)",
                e.claim.genome.accession
            )));
        }
    }
    let claims = claims.into_values().map(|(c, _)| c.clone()).collect();
    let union = Union {
        entries: by_place.into_values().collect(),
        heads,
        claims,
    };
    // Refuse snapshot conflicts here, so that merge and verify see them too.
    union.snapshots()?;
    Ok(union)
}

fn is_utc_time(s: &str) -> bool {
    s.len() == 20
        && s.bytes().zip(b"0000-00-00T00:00:00Z").all(|(c, &p)| {
            if p == b'0' {
                c.is_ascii_digit()
            } else {
                c == p
            }
        })
}

/// Append one signed entry to `record_file` for each genome of the snapshot
/// lists that the file does not hold yet, and return how many were appended.
/// The bytes already in the file are kept as they are. Refused: a file with a
/// bad line, a broken chain or an entry of another key; a genome that the file
/// holds with another claim.
pub fn publish(
    key: &Path,
    snapshots: &[PathBuf],
    mixed: &BTreeSet<String>,
    published: &str,
    record_file: &Path,
) -> Result<usize, FedError> {
    if !is_utc_time(published) {
        return Err(FedError::Refused(format!(
            "published time {published:?}: expected YYYY-MM-DDTHH:MM:SSZ"
        )));
    }
    let key = read_key(key)?;
    let lab_key = hex(key.verifying_key().as_bytes());
    let old = if record_file.exists() {
        let trust = BTreeMap::from([(lab_key.clone(), "this lab".to_string())]);
        let entries = read_file(record_file).map_err(|mut e| e.remove(0))?;
        if entries.iter().any(|e| e.lab_key != lab_key) {
            return Err(FedError::Refused(format!(
                "{}: holds entries of another key; a lab appends to its own file only",
                record_file.display()
            )));
        }
        union(&[record_file.to_path_buf()], &trust)?.entries
    } else {
        Vec::new()
    };
    let mut held: BTreeMap<String, Claim> = old
        .iter()
        .map(|e| (e.claim.genome.accession.clone(), e.claim.clone()))
        .collect();
    let mut seq = old.last().map_or(0, |e| e.seq);
    let mut previous = old.last().map_or_else(String::new, Entry::id);
    let mut text = old.iter().map(|e| e.line() + "\n").collect::<String>();
    let mut appended = 0;
    for path in snapshots {
        let s = read_snapshot(path)?;
        for g in &s.genomes {
            let claim = Claim {
                spec_version: s.spec_version.clone(),
                species: s.species.clone(),
                snapshot_id: s.snapshot_id.clone(),
                cutoff_date: s.cutoff_date.clone(),
                genome: g.clone(),
                mixed: mixed.contains(&g.accession),
            };
            if claim.spec_version != crate::SPEC_VERSION {
                return Err(FedError::Refused(format!(
                    "{}: spec version {}, expected {}",
                    path.display(),
                    claim.spec_version,
                    crate::SPEC_VERSION
                )));
            }
            match held.get(&g.accession) {
                Some(c) if *c == claim => continue,
                Some(_) => {
                    return Err(FedError::Refused(format!(
                        "{}: already published with another claim; an entry is never changed",
                        g.accession
                    )))
                }
                None => held.insert(g.accession.clone(), claim.clone()),
            };
            seq += 1;
            let mut e = Entry {
                claim,
                published: published.to_string(),
                lab_key: lab_key.clone(),
                seq,
                previous,
                signature: String::new(),
            };
            let message = [SIGN_DOMAIN, e.body().as_bytes()].concat();
            e.signature = hex(&key.sign(&message).to_bytes());
            previous = e.id();
            writeln!(text, "{}", e.line()).unwrap();
            appended += 1;
        }
    }
    if appended > 0 {
        write_atomic(record_file, text.as_bytes())?;
    }
    Ok(appended)
}

/// The label of each accession of a records file of `cast name build`.
fn labels(path: &Path) -> Result<BTreeMap<String, String>, FedError> {
    let mut out = BTreeMap::new();
    crate::name_records::read_json_lines(path, |line, v| {
        let bad = |reason| NameError::Format {
            path: path.to_path_buf(),
            line,
            reason,
        };
        crate::name::check_spec(
            format!("record file {}", path.display()),
            &json_string(&v, "spec_version").map_err(bad)?,
        )?;
        out.insert(
            json_string(&v, "accession").map_err(bad)?,
            json_string(&v, "label").map_err(bad)?,
        );
        Ok(())
    })?;
    Ok(out)
}

/// Refuse a derivation that changes a name of `frozen`, the records of an
/// earlier derivation: every genome there must keep its label (SPEC 7.3, 7.6).
pub fn check_frozen(frozen: &Path, records: &[crate::name::Record]) -> Result<(), FedError> {
    let new: BTreeMap<&str, &str> = records
        .iter()
        .map(|r| (r.accession.as_str(), r.label.as_str()))
        .collect();
    let changed: Vec<String> = labels(frozen)?
        .into_iter()
        .filter(|(a, l)| new.get(a.as_str()) != Some(&l.as_str()))
        .map(|(a, l)| {
            let now = new.get(a.as_str()).copied().unwrap_or("absent");
            format!("{a}: {l} -> {now}")
        })
        .collect();
    if changed.is_empty() {
        return Ok(());
    }
    Err(FedError::Refused(format!(
        "the union would change a name already given ({} genomes); an entry that arrives late \
         for a frozen month belongs in the next month (SPEC 7.6)\n{}",
        changed.len(),
        changed.join("\n")
    )))
}
