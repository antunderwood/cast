//! Labels for eligible genomes under the leader rule (docs/SPEC.md section 7,
//! decision records 0004, 0005 and 0013; spec issue 57).
//!
//! Genomes are taken in a fixed public order: the snapshot in which each first
//! became eligible, then its INSDC first-public date, then its accession. Each
//! genome joins, at each level of the ladder, the earliest founder within `t`
//! SNPs inside its cluster at the next coarser level, or founds a cluster there
//! and at every finer level. A genome is compared only with genomes that come
//! before it, so a genome added later never changes a label already given.
//!
//! The leader rule compares each genome with every founder before it in its
//! parent cluster. The record also lists, at each level, every genome before
//! it (founder or not) within `t` (issue 64), so each genome is compared with
//! every earlier genome. Thus a run reads the profile of every earlier genome,
//! not only of the founders. A lab that names private isolates needs the
//! founder table, all published records and the profile of every public genome.
//!
//! Since issue 71, the distances come first and the names after them. The
//! genomes to name are taken in blocks; each block is compared with every
//! earlier genome, read in windows, and then named from those distances and
//! the site counts. So a run holds a fixed number of profiles
//! ([`Resources::max_profiles`]) and reads an earlier profile again for each
//! later block. The output does not depend on the limit.

use crate::profile::Profile;
use crate::recomb::{filtered_distance, FilterParams, FilteredComparison};
use std::collections::{BTreeSet, HashMap, HashSet};
use std::fmt::Write as _;
use std::io::{BufRead, BufReader, Write};
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicUsize, Ordering};
use thiserror::Error;

/// Threshold ladder in SNPs, coarse to fine (SPEC 7.1; SPEC 1 pins it).
pub const LADDER: [u64; 8] = [250, 100, 50, 25, 10, 5, 2, 0];

/// Index of the t50 level in [`LADDER`]: the first number of a label.
pub(crate) const T50: usize = 2;

/// Species codes (SPEC 7.5): code, species.
pub const SPECIES_CODES: &[(&str, &str)] = &[
    ("SAL", "Salmonella enterica"),
    ("TST", "test data only; never for real isolates"),
];

/// Anchors in a record (SPEC 7.4).
const ANCHORS: usize = 3;

const SNAPSHOT_MAGIC: &str = "#cast_snapshot\t1";
const TABLE_MAGIC: &str = "#cast_founder_table\t1";
/// Layout 2 of the founder table (issue 87): the number of each founder at each
/// level where it founds is written in columns `n250` to `n0`, because after a
/// migration across spec versions (record 0014) the numbers need not follow the
/// row order. A table whose numbers follow the row order is written in layout 1.
const TABLE_MAGIC_2: &str = "#cast_founder_table\t2";
const SNAPSHOT_HEADER: &str = "accession\tfirst_public_date\tprofile_hash\tread_platform";
const TABLE_HEADER: &str = "accession\tprofile_hash\tsnapshot_id\tfirst_public_date\tfounds_at\t\
                            f250\tf100\tf50\tf25\tf10\tf5\tf2\tf0\tlabel";
const TABLE_HEADER_2: &str = "accession\tprofile_hash\tsnapshot_id\tfirst_public_date\tfounds_at\t\
                              f250\tf100\tf50\tf25\tf10\tf5\tf2\tf0\t\
                              n250\tn100\tn50\tn25\tn10\tn5\tn2\tn0\tlabel";

/// Mask statement written into every record made by `build` (SPEC 7.2).
pub const MASK_STATEMENT: &str =
    "eligible genome: per-base mask applied before profiling (SPEC 7.2); not checked by cast";

/// Errors of the naming step.
#[derive(Debug, Error)]
pub enum NameError {
    #[error("{path}: {source}")]
    Io {
        path: PathBuf,
        source: std::io::Error,
    },
    #[error("{path}, line {line}: {reason}")]
    Format {
        path: PathBuf,
        line: usize,
        reason: String,
    },
    #[error("unknown species code {0}; known codes: {1}")]
    Species(String, String),
    #[error("{what}: spec version {found} differs from {expected}")]
    SpecVersion {
        what: String,
        found: String,
        expected: String,
    },
    #[error("{what}: species {found} differs from {expected}")]
    SpeciesMismatch {
        what: String,
        found: String,
        expected: String,
    },
    #[error("{what}: ladder {found} differs from {expected}")]
    Ladder {
        what: String,
        found: String,
        expected: String,
    },
    #[error("snapshot {0} is given twice (or is already in the founder table)")]
    SnapshotRepeated(String),
    #[error("accession {0} is given twice")]
    AccessionRepeated(String),
    #[error("{accession}: profile hash is {found}, expected {expected}")]
    HashMismatch {
        accession: String,
        found: String,
        expected: String,
    },
    #[error("{accession}: profile: {source}")]
    Profile {
        accession: String,
        source: crate::io::CastIoError,
    },
    #[error("founder table: {accession} has label {found}, the founder columns give {expected}")]
    LabelMismatch {
        accession: String,
        found: String,
        expected: String,
    },
    #[error("{0}")]
    Compare(#[from] crate::distance::VersionError),
    #[error(
        "{isolate}: would found a cluster at t{t}, so its label needs a provisional part \
         P-<LABCODE>-<counter>-<hash> (SPEC 7.5); give --lab and --counter"
    )]
    NeedsProvisional { isolate: String, t: u64 },
    #[error("{path}: counter file: {reason}")]
    Counter { path: PathBuf, reason: String },
    #[error("lab code {0:?} must be 1 or more ASCII letters or digits")]
    LabCode(String),
    #[error("isolate {0} is given twice (profile file stems must differ)")]
    IsolateRepeated(String),
    #[error("isolate name {0:?} (the profile file stem) must be one word with no comma or \"")]
    IsolateName(String),
    #[error(
        "isolate {0} has the accession of a founder in the table; a private isolate needs \
         another name (rename its profile file)"
    )]
    IsolateIsFounder(String),
    #[error(
        "isolate {0} has the accession of a public genome in the records; a private isolate \
         needs another name (rename its profile file)"
    )]
    IsolateIsPublic(String),
    #[error("{accession}: no founder profile file {path} (every public genome of the records needs one)")]
    FounderFile { accession: String, path: PathBuf },
    #[error("{path}: output folder does not exist")]
    OutputFolder { path: PathBuf },
    #[error(
        "{lock}: lock file exists: another assign run holds the counter {counter}, or remove \
         the stale lock"
    )]
    CounterLocked { lock: PathBuf, counter: PathBuf },
    #[error("merged view: {0}")]
    Merged(String),
    #[error("query: {0}")]
    Query(String),
    #[error("triangle check: {0}")]
    Triangle(String),
    #[error("migrate: {0}")]
    Migrate(String),
    /// An error found in one record of a records file.
    #[error("{}, line {line}: {source}", path.display())]
    InRecord {
        path: PathBuf,
        line: usize,
        source: Box<NameError>,
    },
    #[error("records: {0}")]
    Records(String),
    #[error(
        "--max-profiles-in-memory {0}: the limit must be {MIN_PROFILES_IN_MEMORY} or more, \
         because one comparison holds 2 profiles"
    )]
    MemoryLimit(usize),
    #[error(
        "--mask-reports: the mixture limit for species {0} is not yet set (record 0017: it is \
         fixed per species by the spec version after calibration), so no genome can be \
         flagged mixed"
    )]
    NoMixtureLimit(String),
    #[error(
        "--min-n-guard: species {0} has no minimum-n value in this spec version, so no genome \
         of it can be flagged low-n (data/min_n.tsv)"
    )]
    NoMinN(String),
    #[error("--mask-reports {}: no mask report <accession>.mask.tsv for {missing}", dir.display())]
    MaskReportsMissing { dir: PathBuf, missing: String },
}

/// The smallest limit on the profiles in memory: one comparison holds 2.
pub const MIN_PROFILES_IN_MEMORY: usize = 2;

/// What a naming run may use (issue 71): threads for the distances, and the
/// most profiles that it holds in memory at once. Neither changes the output.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Resources {
    /// Threads for the distances (0 is taken as 1).
    pub threads: usize,
    /// At most this many profiles in memory at once, [`MIN_PROFILES_IN_MEMORY`]
    /// or more. `None`: every genome to name is held at once.
    pub max_profiles: Option<usize>,
}

impl Default for Resources {
    /// 1 thread, no limit.
    fn default() -> Self {
        Self {
            threads: 1,
            max_profiles: None,
        }
    }
}

impl Resources {
    /// Refuse a limit under [`MIN_PROFILES_IN_MEMORY`].
    pub(crate) fn check(&self) -> Result<(), NameError> {
        match self.max_profiles {
            Some(n) if n < MIN_PROFILES_IN_MEMORY => Err(NameError::MemoryLimit(n)),
            _ => Ok(()),
        }
    }
    /// The number of genomes to name that one block holds, out of `rows`. One
    /// place of the limit is kept for the earlier genome that the block is
    /// compared with. Call [`Resources::check`] first.
    pub(crate) fn block(&self, rows: usize) -> usize {
        self.max_profiles.map_or(rows, |n| n - 1).max(1)
    }
    /// The number of earlier genomes read at once for a block of `rows`
    /// genomes: every place of the limit that the block leaves free, so that
    /// the threads have `rows` times this many pairs to share. Without a limit,
    /// one for each thread.
    pub(crate) fn window(&self, rows: usize) -> usize {
        self.max_profiles
            .map_or(self.threads, |n| n.saturating_sub(rows))
            .max(1)
    }
}

/// One genome of a snapshot list.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct SnapshotGenome {
    pub accession: String,
    /// INSDC first-public date, YYYY-MM-DD.
    pub first_public_date: String,
    /// SHA-256 of the profile (record 0010), lowercase hex.
    pub profile_hash: String,
    pub read_platform: String,
}

/// One snapshot list (record 0013): the genomes that first became eligible in it.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Snapshot {
    pub spec_version: String,
    pub species: String,
    pub snapshot_id: String,
    pub cutoff_date: String,
    pub genomes: Vec<SnapshotGenome>,
}

/// One founder: a genome that founds a cluster at one level or more.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct FounderRow {
    pub accession: String,
    pub profile_hash: String,
    pub snapshot_id: String,
    pub first_public_date: String,
    /// Index into [`LADDER`] of the coarsest level at which it founds.
    pub founds_at: usize,
    /// Founder accession at each level of [`LADDER`]; its own from `founds_at` on.
    pub founders: [String; 8],
    /// Its number at each level from `founds_at` on (SPEC 7.5); 0 above. Set
    /// when the row enters the naming state, and read from the table.
    pub numbers: [usize; 8],
    pub label: String,
}

/// The founder table of one species after a sequence of snapshots (record 0013).
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct FounderTable {
    pub spec_version: String,
    pub species: String,
    /// Snapshot IDs in order; a genome's snapshot index is its position here.
    pub snapshots: Vec<String>,
    /// Founders in order-key order.
    pub rows: Vec<FounderRow>,
}

/// One level of a record: the founder and the distance to it.
#[derive(Debug, Clone, PartialEq)]
pub struct RecordLevel {
    pub t: u64,
    pub founder: String,
    pub founder_profile_hash: String,
    pub comparison: FilteredComparison,
    /// Every genome before this one in the order (founder or not), across the
    /// species, that passes the rule of SPEC 7.3 step 3 at `t`, in order-key
    /// order (issue 64, record 0013). The founder joined is one of them.
    pub within_t: Vec<WithinT>,
}

/// One genome within `t` at one level of a record (issue 64).
#[derive(Debug, Clone, PartialEq)]
pub struct WithinT {
    pub accession: String,
    pub profile_hash: String,
    /// The founder of that genome at this level: its cluster. Empty, written
    /// as `null`, where the genome has no cluster: a genome flagged `mixed`
    /// below the last level it joined (issue 85).
    pub founder: String,
    pub comparison: FilteredComparison,
    /// The listed genome is flagged `mixed` (issue 85): written as
    /// `"mixed":true` after the distances, only when true.
    pub mixed: bool,
}

/// A public genome named earlier: what the list of genomes within `t` needs
/// (issue 64). `cast name build` keeps one per genome; `cast name assign` and
/// `cast name build --previous` read them from the published records.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct PublicGenome {
    pub accession: String,
    pub profile_hash: String,
    pub snapshot_id: String,
    pub first_public_date: String,
    /// Founder accession at each level of [`LADDER`]. Empty below the last
    /// level that a genome flagged `mixed` joined (issue 85).
    pub founders: [String; 8],
    /// The genome is flagged `mixed` in its record (issue 85).
    pub mixed: bool,
}

impl PublicGenome {
    /// The genome of a record made by `cast name build`.
    pub fn of_record(r: &Record) -> Option<Self> {
        if r.private.is_some() || r.levels.len() != LADDER.len() {
            return None;
        }
        Some(Self {
            accession: r.accession.clone(),
            profile_hash: r.profile_hash.clone(),
            snapshot_id: r.snapshot_id.clone(),
            first_public_date: r.first_public_date.clone()?,
            founders: std::array::from_fn(|i| r.levels[i].founder.clone()),
            mixed: r.mixed,
        })
    }
}

/// One anchor of a record (SPEC 7.4).
#[derive(Debug, Clone, PartialEq)]
pub struct Anchor {
    pub accession: String,
    pub profile_hash: String,
    pub comparison: FilteredComparison,
}

/// The published record of one genome (SPEC 7.4, record 0013).
#[derive(Debug, Clone, PartialEq)]
pub struct Record {
    pub spec_version: String,
    pub species: String,
    pub snapshot_id: String,
    pub label: String,
    /// The INSDC accession, or for a private isolate the profile file stem.
    pub accession: String,
    /// `Some` for a private isolate named by `cast name assign` (record 0013).
    pub private: Option<PrivateMark>,
    pub profile_hash: String,
    /// `None` for a private isolate: it has no INSDC date.
    pub first_public_date: Option<String>,
    /// `None` when not given (a private isolate named without --read-platform).
    pub read_platform: Option<String>,
    /// The mask report of the genome has the flag `mixed` (record 0017, issue
    /// 85): the genome founds no cluster and bridges no two clusters.
    pub mixed: bool,
    /// The genome has the flag `low-n` (record 0018 draft): its best shared-site
    /// count with the species reference set is under half the species median, so
    /// a 0 to 2 SNP call is refused. It founds no cluster and bridges no two
    /// clusters, like `mixed`, and keeps a label.
    pub low_n: bool,
    pub mask: String,
    /// Coarse to fine. A private isolate has only the levels it joined. A
    /// genome flagged `mixed` has all 8; below the last level it joined, the
    /// founder is empty (written as null) and the list is kept (issue 85).
    pub levels: Vec<RecordLevel>,
    /// Anchors were chosen when the genome was named, in this snapshot.
    pub anchors_snapshot_id: String,
    pub anchors: Vec<Anchor>,
}

/// What a record of a private isolate adds (record 0013).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct PrivateMark {
    /// The level at which it would found a cluster, where its label has the
    /// provisional part; `None` if it joined a founder at every level.
    pub provisional_at: Option<u64>,
    /// The isolate has ONT reads only: its record carries the flag `ont-only`
    /// (SPEC 7.2).
    pub ont_only: bool,
}

/// Check a species code against [`SPECIES_CODES`].
pub fn check_species(code: &str) -> Result<(), NameError> {
    if SPECIES_CODES.iter().any(|(c, _)| *c == code) {
        Ok(())
    } else {
        let known: Vec<&str> = SPECIES_CODES.iter().map(|(c, _)| *c).collect();
        Err(NameError::Species(code.to_string(), known.join(", ")))
    }
}

/// Refuse `found` unless it is this build's spec version: an artefact of
/// another version is never compared (CLAUDE.md, SPEC 1).
pub fn check_spec(what: impl Into<String>, found: &str) -> Result<(), NameError> {
    if found == crate::SPEC_VERSION {
        Ok(())
    } else {
        Err(NameError::SpecVersion {
            what: what.into(),
            found: found.to_string(),
            expected: crate::SPEC_VERSION.to_string(),
        })
    }
}

/// Refuse a founder table of another spec version or of another species than
/// `species` (when given), and a table with an unknown species code.
pub fn check_table(table: &FounderTable, species: Option<&str>) -> Result<(), NameError> {
    check_table_as(table, species, crate::SPEC_VERSION)
}

/// [`check_table`] against the spec version `version`: for `cast name
/// migrate`, which reads the founder table of the version before (issue 87).
pub(crate) fn check_table_as(
    table: &FounderTable,
    species: Option<&str>,
    version: &str,
) -> Result<(), NameError> {
    check_species(&table.species)?;
    if table.spec_version != version {
        return Err(NameError::SpecVersion {
            what: "founder table".into(),
            found: table.spec_version.clone(),
            expected: version.to_string(),
        });
    }
    match species {
        Some(s) if s != table.species => Err(NameError::SpeciesMismatch {
            what: "founder table".into(),
            found: table.species.clone(),
            expected: s.to_string(),
        }),
        _ => Ok(()),
    }
}

/// The order key of SPEC 7.3 step 1: snapshot (its index in the published
/// order), INSDC first-public date, accession (bytes). The profile hash is not
/// in the key, because it changes with the spec version and the order must not
/// (Ant, 2026-12-09). Every sort by the order key uses this function.
pub(crate) fn order_key<'a>(
    snapshot_index: usize,
    first_public_date: &'a str,
    accession: &'a str,
) -> (usize, &'a str, &'a str) {
    (snapshot_index, first_public_date, accession)
}

/// `cast:1-dev.1` and `cast:1` both give 1.
pub(crate) fn spec_major(version: &str) -> &str {
    let rest = version.strip_prefix("cast:").unwrap_or(version);
    rest.split('-').next().unwrap_or(rest)
}

fn ladder_text() -> String {
    LADDER.map(|t| t.to_string()).join(",")
}

fn is_date(s: &str) -> bool {
    let b = s.as_bytes();
    if b.len() != 10 || b[4] != b'-' || b[7] != b'-' {
        return false;
    }
    let digits = |r: std::ops::Range<usize>| b[r].iter().all(u8::is_ascii_digit);
    if !(digits(0..4) && digits(5..7) && digits(8..10)) {
        return false;
    }
    let month: u32 = s[5..7].parse().unwrap();
    let day: u32 = s[8..10].parse().unwrap();
    (1..=12).contains(&month) && (1..=31).contains(&day)
}

fn is_hash(s: &str) -> bool {
    s.len() == 64 && s.bytes().all(|c| matches!(c, b'0'..=b'9' | b'a'..=b'f'))
}

pub(crate) fn is_token(s: &str) -> bool {
    !s.is_empty() && !s.chars().any(|c| c.is_whitespace() || c == ',' || c == '"')
}

/// An accession also names a profile file, `<accession>.castp`, so it must not
/// hold a path separator or start with a dot.
fn is_accession(s: &str) -> bool {
    is_token(s) && !s.starts_with('.') && !s.contains(['/', '\\'])
}

/// Lines of a text file, with 1-based line numbers.
fn lines(path: &Path) -> Result<Vec<(usize, String)>, NameError> {
    let io = |source| NameError::Io {
        path: path.to_path_buf(),
        source,
    };
    let f = std::fs::File::open(path).map_err(io)?;
    let mut out = Vec::new();
    for (i, l) in BufReader::new(f).lines().enumerate() {
        out.push((i + 1, l.map_err(io)?));
    }
    Ok(out)
}

/// Reads `#key<TAB>value` lines in the given order, then the column header.
struct Header<'a> {
    path: &'a Path,
    lines: &'a [(usize, String)],
    at: usize,
}

impl<'a> Header<'a> {
    fn bad(&self, line: usize, reason: impl Into<String>) -> NameError {
        NameError::Format {
            path: self.path.to_path_buf(),
            line,
            reason: reason.into(),
        }
    }
    fn exact(&mut self, want: &str) -> Result<(), NameError> {
        let (n, l) = self
            .lines
            .get(self.at)
            .ok_or_else(|| self.bad(self.at + 1, format!("expected \"{want}\"")))?;
        if l != want {
            return Err(self.bad(*n, format!("expected \"{want}\"")));
        }
        self.at += 1;
        Ok(())
    }
    fn value(&mut self, key: &str) -> Result<String, NameError> {
        let (n, l) = self
            .lines
            .get(self.at)
            .ok_or_else(|| self.bad(self.at + 1, format!("expected #{key}")))?;
        let v = l
            .strip_prefix('#')
            .and_then(|r| r.strip_prefix(key))
            .and_then(|r| r.strip_prefix('\t'))
            .ok_or_else(|| self.bad(*n, format!("expected #{key}<TAB>value")))?;
        self.at += 1;
        Ok(v.to_string())
    }
}

/// Read a snapshot list (record 0013).
pub fn read_snapshot(path: &Path) -> Result<Snapshot, NameError> {
    let ls = lines(path)?;
    let mut h = Header {
        path,
        lines: &ls,
        at: 0,
    };
    h.exact(SNAPSHOT_MAGIC)?;
    let spec_version = h.value("spec_version")?;
    let species = h.value("species")?;
    let snapshot_id = h.value("snapshot_id")?;
    let cutoff_date = h.value("cutoff_date")?;
    if !is_token(&snapshot_id) {
        return Err(h.bad(4, "snapshot_id must be one word with no comma"));
    }
    if !is_date(&cutoff_date) {
        return Err(h.bad(5, "cutoff_date must be YYYY-MM-DD"));
    }
    h.exact(SNAPSHOT_HEADER)?;
    let mut genomes = Vec::new();
    for (n, l) in &ls[h.at..] {
        let f: Vec<&str> = l.split('\t').collect();
        if f.len() != 4 {
            return Err(h.bad(*n, "expected 4 tab-separated fields"));
        }
        if !is_accession(f[0]) {
            return Err(h.bad(
                *n,
                "accession must be one word with no comma, no / or \\ and no leading dot",
            ));
        }
        if !is_date(f[1]) {
            return Err(h.bad(*n, "first_public_date must be YYYY-MM-DD"));
        }
        if f[1] > cutoff_date.as_str() {
            return Err(h.bad(*n, "first_public_date is after the cut-off date"));
        }
        if !is_hash(f[2]) {
            return Err(h.bad(*n, "profile_hash must be 64 lowercase hex digits"));
        }
        if !is_token(f[3]) {
            return Err(h.bad(*n, "read_platform must be one word with no comma"));
        }
        genomes.push(SnapshotGenome {
            accession: f[0].to_string(),
            first_public_date: f[1].to_string(),
            profile_hash: f[2].to_string(),
            read_platform: f[3].to_string(),
        });
    }
    Ok(Snapshot {
        spec_version,
        species,
        snapshot_id,
        cutoff_date,
        genomes,
    })
}

/// Read a founder table (record 0013).
pub fn read_founder_table(path: &Path) -> Result<FounderTable, NameError> {
    let ls = lines(path)?;
    let mut h = Header {
        path,
        lines: &ls,
        at: 0,
    };
    // Layout 1 (numbers from the row order) or 2 (numbers written; issue 87).
    let layout2 = ls.first().is_some_and(|(_, l)| l == TABLE_MAGIC_2);
    h.exact(if layout2 { TABLE_MAGIC_2 } else { TABLE_MAGIC })?;
    let spec_version = h.value("spec_version")?;
    let species = h.value("species")?;
    let ladder = h.value("ladder")?;
    if ladder != ladder_text() {
        return Err(NameError::Ladder {
            what: path.display().to_string(),
            found: ladder,
            expected: ladder_text(),
        });
    }
    let snapshots: Vec<String> = h
        .value("snapshots")?
        .split(',')
        .map(str::to_string)
        .collect();
    let snap_line = h.at;
    if snapshots.iter().any(|s| !is_token(s)) {
        return Err(h.bad(
            snap_line,
            "#snapshots must be snapshot IDs separated by commas",
        ));
    }
    if snapshots.iter().collect::<HashSet<_>>().len() != snapshots.len() {
        return Err(h.bad(snap_line, "#snapshots names a snapshot twice"));
    }
    h.exact(if layout2 {
        TABLE_HEADER_2
    } else {
        TABLE_HEADER
    })?;
    let fields = if layout2 { 22 } else { 14 };
    // Row index of each accession, for the checks of the founder columns.
    let mut row_of: HashMap<String, usize> = HashMap::new();
    let mut rows = Vec::new();
    // Layout 1: founders so far at each level, so the next number. Layout 2:
    // the numbers used at each level, each once.
    let mut count = [0usize; 8];
    let mut used: HashSet<(usize, usize)> = HashSet::new();
    for (n, l) in &ls[h.at..] {
        let f: Vec<&str> = l.split('\t').collect();
        if f.len() != fields {
            return Err(h.bad(*n, format!("expected {fields} tab-separated fields")));
        }
        let founds_at = LADDER
            .iter()
            .position(|t| t.to_string() == f[4])
            .ok_or_else(|| h.bad(*n, "founds_at is not a level of the ladder"))?;
        if !snapshots.iter().any(|s| s == f[2]) {
            return Err(h.bad(*n, "snapshot_id is not in #snapshots"));
        }
        if !is_accession(f[0]) {
            return Err(h.bad(*n, "bad accession"));
        }
        if !is_hash(f[1]) || !is_date(f[3]) {
            return Err(h.bad(*n, "bad profile_hash or first_public_date"));
        }
        let founders: [String; 8] = std::array::from_fn(|i| f[5 + i].to_string());
        if founders[founds_at..].iter().any(|a| a != f[0]) {
            return Err(h.bad(*n, "a founder must be its own founder from founds_at on"));
        }
        // Above founds_at, each founder is an earlier row that founds at that
        // level or coarser, inside the same parent cluster.
        for level in 0..founds_at {
            let ok = row_of.get(&founders[level]).is_some_and(|&r| {
                let p: &FounderRow = &rows[r];
                p.founds_at <= level && (level == 0 || p.founders[level - 1] == founders[level - 1])
            });
            if !ok {
                return Err(h.bad(
                    *n,
                    format!(
                        "founder {} at level {} is not an earlier founder of that level in the same parent cluster",
                        founders[level], LADDER[level]
                    ),
                ));
            }
        }
        if row_of.insert(f[0].to_string(), rows.len()).is_some() {
            return Err(h.bad(*n, format!("accession {} is listed twice", f[0])));
        }
        if let Some(prev) = rows.last() {
            let si = |id: &str| snapshots.iter().position(|s| s == id);
            let a = (
                si(&prev.snapshot_id),
                prev.first_public_date.as_str(),
                prev.accession.as_str(),
            );
            let b = (si(f[2]), f[3], f[0]);
            if a >= b {
                return Err(h.bad(*n, "rows are not in order-key order"));
            }
        }
        let mut numbers = [0usize; 8];
        for level in 0..LADDER.len() {
            if layout2 {
                let v = f[13 + level];
                if level < founds_at {
                    if v != "." {
                        return Err(h.bad(*n, "a number column above founds_at must be ."));
                    }
                    continue;
                }
                let k: usize = v
                    .parse()
                    .ok()
                    .filter(|&k: &usize| k > 0 && v == k.to_string())
                    .ok_or_else(|| h.bad(*n, "a number must be a whole number from 1"))?;
                if !used.insert((level, k)) {
                    return Err(h.bad(
                        *n,
                        format!("number {k} at t{} is given twice", LADDER[level]),
                    ));
                }
                numbers[level] = k;
            } else if level >= founds_at {
                count[level] += 1;
                numbers[level] = count[level];
            }
        }
        rows.push(FounderRow {
            accession: f[0].to_string(),
            profile_hash: f[1].to_string(),
            snapshot_id: f[2].to_string(),
            first_public_date: f[3].to_string(),
            founds_at,
            founders,
            numbers,
            label: f[fields - 1].to_string(),
        });
    }
    // One table has one byte form: layout 2 only where layout 1 cannot
    // hold the numbers.
    if layout2 && numbers_follow_row_order(&rows) {
        return Err(h.bad(
            1,
            "layout 2, but the numbers follow the row order: write the table in layout 1",
        ));
    }
    Ok(FounderTable {
        spec_version,
        species,
        snapshots,
        rows,
    })
}

/// Write a file under a temporary name beside `path`, then rename it.
pub(crate) fn write_atomic(path: &Path, bytes: &[u8]) -> Result<(), NameError> {
    let mut tmp_name = path.file_name().unwrap_or_default().to_os_string();
    tmp_name.push(format!(".tmp{}", std::process::id()));
    let tmp = path.with_file_name(tmp_name);
    let write = || -> std::io::Result<()> {
        let mut f = std::fs::File::create(&tmp)?;
        f.write_all(bytes)?;
        f.sync_all()?;
        std::fs::rename(&tmp, path)
    };
    write().map_err(|source| {
        let _ = std::fs::remove_file(&tmp);
        NameError::Io {
            path: path.to_path_buf(),
            source,
        }
    })
}

/// The founder table as text (record 0013).
///
/// Layout 1 when every number is the one the row order gives (so every table
/// of `cast name build` keeps its bytes); otherwise layout 2, with the numbers
/// written (issue 87).
pub fn founder_table_text(t: &FounderTable) -> String {
    let layout2 = !numbers_follow_row_order(&t.rows);
    let mut s = String::new();
    writeln!(s, "{}", if layout2 { TABLE_MAGIC_2 } else { TABLE_MAGIC }).unwrap();
    writeln!(s, "#spec_version\t{}", t.spec_version).unwrap();
    writeln!(s, "#species\t{}", t.species).unwrap();
    writeln!(s, "#ladder\t{}", ladder_text()).unwrap();
    writeln!(s, "#snapshots\t{}", t.snapshots.join(",")).unwrap();
    writeln!(
        s,
        "{}",
        if layout2 {
            TABLE_HEADER_2
        } else {
            TABLE_HEADER
        }
    )
    .unwrap();
    for r in &t.rows {
        write!(
            s,
            "{}\t{}\t{}\t{}\t{}\t{}\t",
            r.accession,
            r.profile_hash,
            r.snapshot_id,
            r.first_public_date,
            LADDER[r.founds_at],
            r.founders.join("\t"),
        )
        .unwrap();
        if layout2 {
            for (level, k) in r.numbers.iter().enumerate() {
                if level < r.founds_at {
                    s.push_str(".\t");
                } else {
                    write!(s, "{k}\t").unwrap();
                }
            }
        }
        writeln!(s, "{}", r.label).unwrap();
    }
    s
}

/// The numbers of every row are the ones that layout 1 gives: at each level,
/// the founders numbered 1, 2, ... in row order.
fn numbers_follow_row_order(rows: &[FounderRow]) -> bool {
    let mut count = [0usize; 8];
    rows.iter().all(|r| {
        (r.founds_at..LADDER.len()).all(|level| {
            count[level] += 1;
            r.numbers[level] == count[level]
        })
    })
}

/// Write a founder table (atomic).
pub fn write_founder_table(path: &Path, t: &FounderTable) -> Result<(), NameError> {
    write_atomic(path, founder_table_text(t).as_bytes())
}

pub(crate) fn json_str(s: &str) -> String {
    let mut o = String::from("\"");
    for c in s.chars() {
        match c {
            '"' => o.push_str("\\\""),
            '\\' => o.push_str("\\\\"),
            c if (c as u32) < 0x20 => write!(o, "\\u{:04x}", c as u32).unwrap(),
            c => o.push(c),
        }
    }
    o.push('"');
    o
}

fn json_comparison(c: &FilteredComparison) -> String {
    let per_mb = match c.unfiltered.d_per_mb_shared() {
        Some(v) => format!("{v:.3}"),
        None => "null".to_string(),
    };
    format!(
        "\"d\":{},\"n\":{},\"d_filtered\":{},\"n_filtered\":{},\"d_per_mb_shared\":{}",
        c.unfiltered.d, c.unfiltered.n, c.filtered.d, c.filtered.n, per_mb
    )
}

/// One record as one line of JSON, keys in a fixed order (record 0013).
pub fn record_json(r: &Record) -> String {
    let opt = |v: &Option<String>| v.as_deref().map_or_else(|| "null".to_string(), json_str);
    let mut s = String::from("{");
    write!(
        s,
        "\"spec_version\":{},\"species\":{},\"snapshot_id\":{},\"label\":{},\"accession\":{},",
        json_str(&r.spec_version),
        json_str(&r.species),
        json_str(&r.snapshot_id),
        json_str(&r.label),
        json_str(&r.accession),
    )
    .unwrap();
    // Only records of private isolates carry these two keys (record 0013).
    if let Some(m) = r.private {
        let at = m
            .provisional_at
            .map_or("null".to_string(), |t| t.to_string());
        write!(s, "\"private\":true,\"provisional_at\":{at},").unwrap();
    }
    write!(
        s,
        "\"profile_hash\":{},\"first_public_date\":{},\"read_platform\":{},",
        json_str(&r.profile_hash),
        opt(&r.first_public_date),
        opt(&r.read_platform),
    )
    .unwrap();
    // Records of private isolates always carry the flags (record 0013); a
    // record of `build` only when it has one, so that the bytes of a record
    // without a flag do not change (issue 85). The words come in a fixed
    // order.
    let words: Vec<&str> = [
        (r.private.is_some_and(|m| m.ont_only), "\"ont-only\""),
        (r.mixed, "\"mixed\""),
        (r.low_n, "\"low-n\""),
    ]
    .iter()
    .filter(|(on, _)| *on)
    .map(|(_, w)| *w)
    .collect();
    if r.private.is_some() || !words.is_empty() {
        write!(s, "\"flags\":[{}],", words.join(",")).unwrap();
    }
    write!(s, "\"mask\":{},\"levels\":[", json_str(&r.mask)).unwrap();
    for (i, l) in r.levels.iter().enumerate() {
        if i > 0 {
            s.push(',');
        }
        // No founder (a flagged genome below its cut, issue 85): null values.
        let (founder, hash, comparison) = if l.founder.is_empty() {
            let nulls = "\"d\":null,\"n\":null,\"d_filtered\":null,\"n_filtered\":null,\
                         \"d_per_mb_shared\":null";
            ("null".to_string(), "null".to_string(), nulls.to_string())
        } else {
            (
                json_str(&l.founder),
                json_str(&l.founder_profile_hash),
                json_comparison(&l.comparison),
            )
        };
        write!(
            s,
            "{{\"t\":{},\"founder\":{founder},\"founder_profile_hash\":{hash},{comparison},\
             \"within_t\":[",
            l.t,
        )
        .unwrap();
        for (i, w) in l.within_t.iter().enumerate() {
            if i > 0 {
                s.push(',');
            }
            // No cluster at this level (a flagged genome cut above it): null.
            let founder = if w.founder.is_empty() {
                "null".to_string()
            } else {
                json_str(&w.founder)
            };
            write!(
                s,
                "{{\"accession\":{},\"profile_hash\":{},\"founder\":{founder},{}{}}}",
                json_str(&w.accession),
                json_str(&w.profile_hash),
                json_comparison(&w.comparison),
                if w.mixed { ",\"mixed\":true" } else { "" }
            )
            .unwrap();
        }
        s.push_str("]}");
    }
    write!(
        s,
        "],\"anchors_snapshot_id\":{},\"anchors\":[",
        json_str(&r.anchors_snapshot_id)
    )
    .unwrap();
    for (i, a) in r.anchors.iter().enumerate() {
        if i > 0 {
            s.push(',');
        }
        write!(
            s,
            "{{\"accession\":{},\"profile_hash\":{},{}}}",
            json_str(&a.accession),
            json_str(&a.profile_hash),
            json_comparison(&a.comparison)
        )
        .unwrap();
    }
    s.push_str("]}");
    s
}

/// Write records as JSON lines, in the given order (atomic).
pub fn write_records(path: &Path, records: &[Record]) -> Result<(), NameError> {
    let mut s = String::new();
    for r in records {
        s.push_str(&record_json(r));
        s.push('\n');
    }
    write_atomic(path, s.as_bytes())
}

/// A genome in processing order.
pub(crate) struct Entry {
    pub(crate) snapshot_index: usize,
    pub(crate) snapshot_id: String,
    pub(crate) genome: SnapshotGenome,
}

/// The state of the leader rule: the founders so far.
pub(crate) struct State {
    pub(crate) rows: Vec<FounderRow>,
    /// (level index, parent founder accession) -> founder rows at that level in
    /// that parent, in order. The parent of level 0 is "".
    by_parent: HashMap<(usize, String), Vec<usize>>,
    /// The largest number given so far at each level, across the species (the
    /// count of founders, unless numbers were kept across a migration).
    count: [usize; 8],
    /// (level index, founder accession) -> its number at that level: founders of
    /// one level are numbered across the species in order (SnapperDB style; Ant,
    /// 2026-12-09), so a fine number never depends on the levels above it.
    pub(crate) number: HashMap<(usize, String), usize>,
}

impl State {
    pub(crate) fn new() -> Self {
        Self {
            rows: Vec::new(),
            by_parent: HashMap::new(),
            count: [0; 8],
            number: HashMap::new(),
        }
    }
    fn parent_key(level: usize, founders: &[String; 8]) -> (usize, String) {
        let parent = if level == 0 {
            String::new()
        } else {
            founders[level - 1].clone()
        };
        (level, parent)
    }
    /// The state after a founder table, with the spec version (`spec_version`)
    /// and species of the table checked ([`check_table_as`]), and every label
    /// checked against its founder columns and numbers. `spec_version` is the
    /// one the table was written with: this build's, except for the table
    /// before a migration (issue 87).
    pub(crate) fn from_table(
        table: FounderTable,
        species: &str,
        spec_version: &str,
    ) -> Result<(Self, Vec<String>), NameError> {
        check_table_as(&table, Some(species), spec_version)?;
        let mut state = Self::new();
        for row in table.rows {
            let (acc, label, founders, numbers) = (
                row.accession.clone(),
                row.label.clone(),
                row.founders.clone(),
                row.numbers,
            );
            state.add_numbered(row, &|level| Some(numbers[level]));
            let want = state.label(species, spec_version, &founders);
            if label != want {
                return Err(NameError::LabelMismatch {
                    accession: acc,
                    found: label,
                    expected: want,
                });
            }
        }
        Ok((state, table.snapshots))
    }
    /// Add a founder row. At each level where it founds, its number is
    /// `kept(level)` where that gives one (a number read from a table, or kept
    /// across a migration, record 0014 step 5), else the next free number at
    /// that level: one more than the largest so far.
    pub(crate) fn add_numbered(
        &mut self,
        mut row: FounderRow,
        kept: &dyn Fn(usize) -> Option<usize>,
    ) {
        let r = self.rows.len();
        for level in row.founds_at..LADDER.len() {
            self.by_parent
                .entry(Self::parent_key(level, &row.founders))
                .or_default()
                .push(r);
            let k = kept(level).unwrap_or(self.count[level] + 1);
            self.count[level] = self.count[level].max(k);
            row.numbers[level] = k;
            self.number.insert((level, row.accession.clone()), k);
        }
        self.rows.push(row);
    }
    /// Make every new number at `level` larger than `largest` (a migration
    /// keeps the numbers of the founders of the version before, record 0014).
    pub(crate) fn reserve(&mut self, level: usize, largest: usize) {
        self.count[level] = self.count[level].max(largest);
    }
    /// The label for a genome with these founders (SPEC 7.5).
    pub(crate) fn label(
        &self,
        species: &str,
        spec_version: &str,
        founders: &[String; 8],
    ) -> String {
        let number = |level: usize| self.number[&(level, founders[level].clone())];
        let mut s = format!("{species}{}-L{}:", spec_major(spec_version), number(T50));
        for level in T50 + 1..LADDER.len() {
            if level > T50 + 1 {
                s.push('.');
            }
            write!(s, "{}", number(level)).unwrap();
        }
        s
    }
    /// The label of a genome that joined only the first `joined` levels and
    /// founds nowhere: a genome flagged `mixed` (issue 85; spec issue 81
    /// section 3.4). It keeps the numbers of the levels it joined and has no
    /// finer level, and no provisional part, because it is public. With all 8
    /// levels joined, it is the full label. Where it joined no level from t50
    /// down, no level is numbered, so the label is the species code and spec
    /// major version only (`TST1`).
    pub(crate) fn label_cut(
        &self,
        species: &str,
        spec_version: &str,
        founders: &[String; 8],
        joined: usize,
    ) -> String {
        if joined >= LADDER.len() {
            return self.label(species, spec_version, founders);
        }
        let mut s = format!("{species}{}", spec_major(spec_version));
        for (level, f) in founders.iter().enumerate().take(joined).skip(T50) {
            let sep = match level {
                T50 => "-L",
                l if l == T50 + 1 => ":",
                _ => ".",
            };
            let n = self.number[&(level, f.clone())];
            write!(s, "{sep}{n}").unwrap();
        }
        s
    }
}

/// A candidate passes step 2 of the leader rule (SPEC 7.3): filtered `d <= t`,
/// and `n` before the filter at least 90% of the smaller profile (Ant, 2026-12-09).
fn passes(c: &FilteredComparison, t: u64, sites_g: usize, sites_f: usize) -> bool {
    let smaller = sites_g.min(sites_f) as u64;
    c.filtered.d <= t && 10 * c.unfiltered.n >= 9 * smaller
}

/// Build or extend a founder table from snapshots (spec issue 57, section 3).
///
/// `previous` is the founder table of the earlier snapshots, if any, with
/// every genome of its records (issue 64: the lists of genomes within `t`
/// need the genomes that found nowhere too), in order-key order, as
/// [`crate::name_records::read_public_records`] gives them.
/// `load` reads the profile of an accession and must give a profile whose hash
/// is the one the snapshot list or table names (checked here, at each read).
/// Returns the new table and one record for each genome of the new snapshots,
/// in order-key order.
///
/// Memory (issue 71): every new profile is first read once (as many at a
/// time as there are threads, never more than the limit), to check its spec version and hash before any distance. Then the genomes to
/// name are taken in order, in blocks of `res.max_profiles - 1` (all of them
/// without a limit). The profiles of one block are read, then every genome
/// before the block is read once, in windows of the places the block leaves
/// free ([`Resources::window`]), and compared with each genome of the block. Then the genomes of the
/// block are compared with each other, and their profiles are dropped. Last,
/// the leader rule and the lists of genomes within `t` run on those distances
/// and the site counts, one genome after the other. So at most
/// `res.max_profiles` profiles are held at once. Each distance depends on its
/// two profiles only (CLAUDE.md, pairwise intrinsic) and is computed with the
/// later genome first, as before issue 71, so the blocks, the order of the
/// work and the threads cannot change the output.
pub fn build(
    species: &str,
    previous: Option<(FounderTable, Vec<PublicGenome>)>,
    snapshots: &[Snapshot],
    load: &Loader<'_>,
    res: Resources,
) -> Result<(FounderTable, Vec<Record>), NameError> {
    build_flagged(species, previous, snapshots, &BTreeSet::new(), load, res)
}

/// [`build`], with the genomes whose accession is in `mixed` flagged `mixed`
/// by their mask report (record 0017, issue 85). A flagged genome follows
/// steps 2 and 3 of the leader rule like any other, but is not eligible to
/// found a cluster: where it would found one, its record stops at the last
/// level it joined ([`State::label_cut`]), it lists genomes within `t` only
/// at those levels, and it adds no row to the founder table. So it is never a
/// candidate for a later genome, and every other label is the one it would
/// have without the flagged genome. Accessions in `mixed` that the snapshots
/// do not name are not used.
pub fn build_flagged(
    species: &str,
    previous: Option<(FounderTable, Vec<PublicGenome>)>,
    snapshots: &[Snapshot],
    mixed: &BTreeSet<String>,
    load: &Loader<'_>,
    res: Resources,
) -> Result<(FounderTable, Vec<Record>), NameError> {
    build_guarded(species, previous, snapshots, mixed, false, load, res)
}

/// [`build_flagged`], and with `min_n_guard` the minimum shared-site guard (record
/// 0018 draft): a genome whose best `n` with the genomes before it is under half
/// the species median `n` ([`crate::minn::median_n`]) is flagged `low-n`. It
/// follows the leader rule like any other genome, but founds nothing and keeps
/// the levels it joined, as a `mixed` genome does, and its record carries the flag
/// word `low-n`. Refused for a species with no value.
pub fn build_guarded(
    species: &str,
    previous: Option<(FounderTable, Vec<PublicGenome>)>,
    snapshots: &[Snapshot],
    mixed: &BTreeSet<String>,
    min_n_guard: bool,
    load: &Loader<'_>,
    res: Resources,
) -> Result<(FounderTable, Vec<Record>), NameError> {
    check_species(species)?;
    let min_n_median = if min_n_guard {
        Some(crate::minn::median_n(species).ok_or_else(|| NameError::NoMinN(species.to_string()))?)
    } else {
        None
    };
    res.check()?;
    let spec_version = crate::SPEC_VERSION.to_string();
    let mut state = State::new();
    let mut ids: Vec<String> = Vec::new();
    let mut seen_acc = HashSet::new();
    // Every genome named so far, in order-key order (issue 64).
    let mut earlier: Vec<PublicGenome> = Vec::new();
    if let Some((p, genomes)) = previous {
        (state, ids) = State::from_table(p, species, &spec_version)?;
        // Every accession named so far. `read_public_records` has refused a
        // repeated accession, so this is not checked again here.
        seen_acc.extend(state.rows.iter().map(|r| r.accession.clone()));
        seen_acc.extend(genomes.iter().map(|g| g.accession.clone()));
        earlier = genomes;
    }
    let mut entries = Vec::new();
    for s in snapshots {
        check_spec(format!("snapshot {}", s.snapshot_id), &s.spec_version)?;
        if s.species != species {
            return Err(NameError::SpeciesMismatch {
                what: format!("snapshot {}", s.snapshot_id),
                found: s.species.clone(),
                expected: species.into(),
            });
        }
        if ids.contains(&s.snapshot_id) {
            return Err(NameError::SnapshotRepeated(s.snapshot_id.clone()));
        }
        ids.push(s.snapshot_id.clone());
        for g in &s.genomes {
            if !seen_acc.insert(g.accession.clone()) {
                return Err(NameError::AccessionRepeated(g.accession.clone()));
            }
            entries.push(Entry {
                snapshot_index: ids.len() - 1,
                snapshot_id: s.snapshot_id.clone(),
                genome: g.clone(),
            });
        }
    }
    // The order key (SPEC 7.3 step 1).
    fn key(e: &Entry) -> (usize, &str, &str) {
        order_key(
            e.snapshot_index,
            &e.genome.first_public_date,
            &e.genome.accession,
        )
    }
    entries.sort_by(|a, b| key(a).cmp(&key(b)));
    let flagged = |acc: &str| mixed.contains(acc);
    let leader =
        |state: &State, _: &Entry, sites_g: usize, pair: &PairFn| -> Result<Naming, NameError> {
            name_one(state, sites_g, pair)
        };
    name_entries(
        Run {
            species,
            spec_version,
            state,
            ids,
            earlier,
            entries,
            min_n_median,
        },
        &flagged,
        &leader,
        &|_, _| None,
        load,
        res,
    )
}

/// How a naming step reads the comparison of the genome being named with
/// founder row `r`, and the site count of that founder.
pub(crate) type PairFn<'a> = dyn Fn(usize) -> Result<(FilteredComparison, usize), NameError> + 'a;

/// Steps 2 and 3 for one genome: the leader rule ([`name_one`]), or the
/// migration rule of record 0014 (issue 87). Given the state, the genome, its
/// site count and its comparisons with the founders.
pub(crate) type NameFn<'a> =
    dyn Fn(&State, &Entry, usize, &PairFn) -> Result<Naming, NameError> + 'a;

/// What [`name_entries`] starts from: the state after the founders before,
/// the snapshot IDs, every genome named before (order-key order), and the
/// genomes to name (order-key order, every profile hash known).
pub(crate) struct Run<'a> {
    pub(crate) species: &'a str,
    pub(crate) spec_version: String,
    pub(crate) state: State,
    pub(crate) ids: Vec<String>,
    pub(crate) earlier: Vec<PublicGenome>,
    pub(crate) entries: Vec<Entry>,
    /// The species median `n` of the minimum shared-site guard (record 0018
    /// draft), or `None` for no guard. A genome whose best `n` with the genomes
    /// named before it is under half of it is flagged `low-n`; the first genome
    /// of a species has no reference set and is never flagged.
    pub(crate) min_n_median: Option<u64>,
}

/// The distances and the naming of [`build_flagged`] (see there), with the
/// naming step `name` and the numbers kept by `kept(accession, level)` (none
/// for a build; the numbers of the version before for a migration, issue 87).
/// `flagged(accession)`: the genome is flagged `mixed`.
pub(crate) fn name_entries(
    run: Run<'_>,
    flagged: &dyn Fn(&str) -> bool,
    name: &NameFn<'_>,
    kept: &dyn Fn(&str, usize) -> Option<usize>,
    load: &Loader<'_>,
    res: Resources,
) -> Result<(FounderTable, Vec<Record>), NameError> {
    let Run {
        species,
        spec_version,
        mut state,
        ids,
        mut earlier,
        entries,
        min_n_median,
    } = run;
    let params = FilterParams::default();
    let cx = Compare {
        load,
        spec_version: &spec_version,
        params: &params,
        threads: res.threads,
    };
    // Index in `earlier` of every genome named so far, and its site count at
    // the same index (filled when its profile is first read).
    let mut index_of: HashMap<String, usize> = earlier
        .iter()
        .enumerate()
        .map(|(i, g)| (g.accession.clone(), i))
        .collect();
    let mut sites: Vec<usize> = Vec::with_capacity(earlier.len() + entries.len());
    // Check every new profile (spec version and hash) before the long scan, so
    // a bad profile is refused before any distance. They are read on the
    // threads, as many at a time as there are threads (never more than the
    // limit), and the first bad one in order is reported. Each is read again
    // in its block.
    let at_once = res
        .threads
        .max(1)
        .min(res.max_profiles.unwrap_or(usize::MAX));
    for group in entries.chunks(at_once) {
        par_map(group, res.threads, |e| {
            load_checked(
                load,
                &e.genome.accession,
                &e.genome.profile_hash,
                &spec_version,
            )
            .map(drop)
        })
        .into_iter()
        .collect::<Result<(), NameError>>()?;
    }
    let mut records = Vec::with_capacity(entries.len());
    for block in entries.chunks(res.block(entries.len())) {
        // Every genome before the block is in `earlier`, named.
        let base = earlier.len();
        let rows = par_map(block, res.threads, |e| {
            load_checked(
                load,
                &e.genome.accession,
                &e.genome.profile_hash,
                &spec_version,
            )
        })
        .into_iter()
        .collect::<Result<Vec<Profile>, NameError>>()?;
        // dist[m][i]: row m against genome i of `earlier`, for i < base + m.
        let mut dist: Vec<Vec<FilteredComparison>> = (0..rows.len())
            .map(|m| Vec::with_capacity(base + m))
            .collect();
        let window = res.window(rows.len());
        compare_columns(&rows, &earlier, window, &mut sites, &mut dist, &cx)?;
        let own = compare_inside(&rows, &mut dist, &cx)?;
        sites.extend(rows.iter().map(|p| p.sites().len()));
        drop(rows);
        for ((m, e), selfc) in block.iter().enumerate().zip(own) {
            let g = &e.genome;
            let gi = base + m;
            debug_assert_eq!((earlier.len(), dist[m].len()), (gi, gi));
            let Naming {
                mut founders,
                mut levels,
                compared,
                founds_at,
            } = {
                let pair = |r: usize| {
                    let acc = &state.rows[r].accession;
                    let i = *index_of.get(acc).ok_or_else(|| {
                        NameError::Records(format!(
                            "founder {acc} of the founder table has no record among the \
                             earlier genomes"
                        ))
                    })?;
                    Ok((dist[m][i], sites[i]))
                };
                name(&state, e, sites[gi], &pair)?
            };
            // A genome flagged `mixed` is not eligible to found (record 0017):
            // it keeps the levels it joined and founds nowhere. A genome flagged
            // `low-n` (record 0018 draft) is treated in the same way.
            let mixed_flag = flagged(&g.accession);
            let best_n = dist[m].iter().map(|c| c.unfiltered.n).max().unwrap_or(0);
            let low_n =
                min_n_median.is_some_and(|med| gi > 0 && crate::minn::is_low_n(best_n, med));
            let flagged = mixed_flag || low_n;
            let joined = levels.len();
            if flagged {
                // Below its cut it has no founder, but keeps its lists (Ant,
                // 2026-12-14): the outbreak query still finds it there.
                for &tl in &LADDER[joined..] {
                    levels.push(RecordLevel {
                        t: tl,
                        founder: String::new(),
                        founder_profile_hash: String::new(),
                        comparison: selfc,
                        within_t: Vec::new(),
                    });
                }
            }
            let founds_at = founds_at.filter(|_| !flagged);
            // Step 3: the genome founds a cluster here and at every finer level.
            if let Some(level) = founds_at {
                for (l, &tl) in LADDER.iter().enumerate().skip(level) {
                    founders[l] = g.accession.clone();
                    levels.push(RecordLevel {
                        t: tl,
                        founder: g.accession.clone(),
                        founder_profile_hash: g.profile_hash.clone(),
                        comparison: selfc,
                        within_t: Vec::new(),
                    });
                }
            }
            // Genomes within t (issue 64): every genome before this one.
            let within = within_t_genomes(sites[gi], &earlier, &dist[m], &sites);
            for (l, w) in levels.iter_mut().zip(within) {
                l.within_t = w;
            }
            if let Some(at) = founds_at {
                state.add_numbered(
                    FounderRow {
                        accession: g.accession.clone(),
                        profile_hash: g.profile_hash.clone(),
                        snapshot_id: e.snapshot_id.clone(),
                        first_public_date: g.first_public_date.clone(),
                        founds_at: at,
                        founders: founders.clone(),
                        numbers: [0; 8],
                        label: String::new(),
                    },
                    &|level| kept(&g.accession, level),
                );
            }
            // All 8 levels unless the genome is flagged and would found.
            let joined = if flagged { joined } else { LADDER.len() };
            let label = state.label_cut(species, &spec_version, &founders, joined);
            if founds_at.is_some() {
                let last = state.rows.len() - 1;
                state.rows[last].label = label.clone();
            }
            let anchors = anchors(&state, compared);
            index_of.insert(g.accession.clone(), gi);
            earlier.push(PublicGenome {
                accession: g.accession.clone(),
                profile_hash: g.profile_hash.clone(),
                snapshot_id: e.snapshot_id.clone(),
                first_public_date: g.first_public_date.clone(),
                founders: founders.clone(),
                mixed: mixed_flag,
            });
            records.push(Record {
                spec_version: spec_version.clone(),
                species: species.to_string(),
                snapshot_id: e.snapshot_id.clone(),
                label,
                accession: g.accession.clone(),
                private: None,
                profile_hash: g.profile_hash.clone(),
                first_public_date: Some(g.first_public_date.clone()),
                read_platform: Some(g.read_platform.clone()),
                mixed: mixed_flag,
                low_n,
                mask: MASK_STATEMENT.to_string(),
                levels,
                anchors_snapshot_id: e.snapshot_id.clone(),
                anchors,
            });
        }
    }
    let table = FounderTable {
        spec_version,
        species: species.to_string(),
        snapshots: ids,
        rows: state.rows,
    };
    Ok((table, records))
}

/// How a naming run reads the profile of an accession. Profiles are read on
/// several threads at once, so the reader must be `Sync`.
pub type Loader<'a> = dyn Fn(&str) -> Result<Profile, NameError> + Sync + 'a;

/// Read the profile of `acc`, and check its spec version and its hash.
pub(crate) fn load_checked(
    load: &Loader<'_>,
    acc: &str,
    hash: &str,
    spec_version: &str,
) -> Result<Profile, NameError> {
    let p = load(acc)?;
    if p.spec_version() != spec_version {
        return Err(NameError::SpecVersion {
            what: format!("profile of {acc}"),
            found: p.spec_version().to_string(),
            expected: spec_version.to_string(),
        });
    }
    let h = p.hash();
    if h != hash {
        return Err(NameError::HashMismatch {
            accession: acc.to_string(),
            found: h,
            expected: hash.to_string(),
        });
    }
    // Make the position order of the filter here, on the thread that read
    // the profile, rather than in the first comparison that needs it.
    p.position_order();
    Ok(p)
}

/// What every comparison of a naming run needs: how to read a profile, the
/// spec version that profiles must have, the filter parameters, and the
/// number of threads.
pub(crate) struct Compare<'a> {
    pub(crate) load: &'a Loader<'a>,
    pub(crate) spec_version: &'a str,
    pub(crate) params: &'a FilterParams,
    pub(crate) threads: usize,
}

/// Compare each profile of `rows` (a block of genomes to name) with every
/// genome of `columns`, in order (issue 71). The columns are read with
/// [`load_checked`] in windows of `window` genomes; the pairs of the rows and
/// the window share the threads, and the window is dropped before the next is
/// read. So the run holds the rows and one window. `filtered_distance(row,
/// column)` is appended to `dist` of each row, in column order. `sites[i]`
/// gets the site count of column `i` the first time it is read (when
/// `i == sites.len()`).
pub(crate) fn compare_columns(
    rows: &[Profile],
    columns: &[PublicGenome],
    window: usize,
    sites: &mut Vec<usize>,
    dist: &mut [Vec<FilteredComparison>],
    cx: &Compare,
) -> Result<(), NameError> {
    let mut first = 0;
    for chunk in columns.chunks(window.max(1)) {
        // The window is read on the threads; the first error in order stops the run.
        let cols = par_map(chunk, cx.threads, |c| {
            load_checked(cx.load, &c.accession, &c.profile_hash, cx.spec_version)
        })
        .into_iter()
        .collect::<Result<Vec<Profile>, NameError>>()?;
        for (j, col) in cols.iter().enumerate() {
            if first + j == sites.len() {
                sites.push(col.sites().len());
            }
        }
        // Column-major, so each row receives its columns in order.
        let pairs: Vec<(usize, usize)> = (0..cols.len())
            .flat_map(|j| (0..rows.len()).map(move |m| (j, m)))
            .collect();
        let results = par_map(&pairs, cx.threads, |&(j, m)| {
            filtered_distance(&rows[m], &cols[j], cx.params)
        });
        for (&(_, m), c) in pairs.iter().zip(results) {
            dist[m].push(c?);
        }
        first += chunk.len();
    }
    Ok(())
}

/// Compare each profile of `rows` with the rows before it and with itself.
/// Appends to `dist[m]` the comparisons of row `m` with rows `0..m`, in that
/// order, and returns the comparison of each row with itself: a genome that
/// founds a cluster is its own founder, with its comparison to itself (record
/// 0013).
fn compare_inside(
    rows: &[Profile],
    dist: &mut [Vec<FilteredComparison>],
    cx: &Compare,
) -> Result<Vec<FilteredComparison>, NameError> {
    let pairs: Vec<(usize, usize)> = (0..rows.len())
        .flat_map(|m| (0..=m).map(move |e| (m, e)))
        .collect();
    let results = par_map(&pairs, cx.threads, |&(m, e)| {
        filtered_distance(&rows[m], &rows[e], cx.params)
    });
    let mut own = Vec::with_capacity(rows.len());
    for (&(m, e), c) in pairs.iter().zip(results) {
        if m == e {
            own.push(c?);
        } else {
            dist[m].push(c?);
        }
    }
    Ok(own)
}

/// `f` on each item, on up to `threads` threads, with the results in the
/// order of `items`. Each thread takes the next item not yet taken. Each
/// result depends on its item only, so neither the thread count nor the
/// schedule can change the output.
pub(crate) fn par_map<T: Sync, R: Send>(
    items: &[T],
    threads: usize,
    f: impl Fn(&T) -> R + Sync,
) -> Vec<R> {
    let threads = threads.max(1).min(items.len());
    if threads <= 1 {
        return items.iter().map(f).collect();
    }
    let next = AtomicUsize::new(0);
    let mut out: Vec<Option<R>> = std::iter::repeat_with(|| None).take(items.len()).collect();
    std::thread::scope(|s| {
        let handles: Vec<_> = (0..threads)
            .map(|_| {
                s.spawn(|| {
                    let mut done = Vec::new();
                    loop {
                        let i = next.fetch_add(1, Ordering::Relaxed);
                        if i >= items.len() {
                            return done;
                        }
                        done.push((i, f(&items[i])));
                    }
                })
            })
            .collect();
        for h in handles {
            for (i, r) in h.join().expect("thread") {
                out[i] = Some(r);
            }
        }
    });
    out.into_iter().map(|r| r.expect("every item")).collect()
}

/// What steps 2 and 3 of the leader rule give for one genome.
pub(crate) struct Naming {
    /// Founder accession at each level it joined; empty from `founds_at` on.
    pub(crate) founders: [String; 8],
    /// One level for each level it joined, coarse to fine.
    pub(crate) levels: Vec<RecordLevel>,
    /// Founder rows compared, each once, in the order first compared.
    pub(crate) compared: Vec<(usize, FilteredComparison)>,
    /// The level (index into [`LADDER`]) where no candidate passes, if any.
    pub(crate) founds_at: Option<usize>,
}

/// Steps 2 and 3 of the leader rule (SPEC 7.3) for a genome with `sites_g`
/// sites against the founders in `state`, from t250 down, up to the first
/// level where no candidate passes. `pair(r)` gives the comparison of the
/// genome with founder row `r` and the site count of that founder (or an
/// error if the founder has no distance); the
/// distances are computed before (issue 71). Candidates are taken in order
/// and the first that passes is chosen. It does not change `state`: `build`
/// adds the founder row, `assign` never does (spec issue 57, rule 10).
pub(crate) fn name_one(
    state: &State,
    sites_g: usize,
    pair: &dyn Fn(usize) -> Result<(FilteredComparison, usize), NameError>,
) -> Result<Naming, NameError> {
    let mut founders: [String; 8] = Default::default();
    let mut levels: Vec<RecordLevel> = Vec::with_capacity(LADDER.len());
    let mut compared: Vec<(usize, FilteredComparison)> = Vec::new();
    let mut seen: HashSet<usize> = HashSet::new();
    let mut founds_at = None;
    for (level, &t) in LADDER.iter().enumerate() {
        let key = State::parent_key(level, &founders);
        let candidates = state.by_parent.get(&key).map_or(&[][..], Vec::as_slice);
        let mut chosen = None;
        for &r in candidates {
            let (c, sites_f) = pair(r)?;
            if seen.insert(r) {
                compared.push((r, c));
            }
            if passes(&c, t, sites_g, sites_f) {
                chosen = Some((r, c));
                break;
            }
        }
        match chosen {
            Some((r, c)) => {
                founders[level] = state.rows[r].accession.clone();
                levels.push(RecordLevel {
                    t,
                    founder: state.rows[r].accession.clone(),
                    founder_profile_hash: state.rows[r].profile_hash.clone(),
                    comparison: c,
                    within_t: Vec::new(),
                });
            }
            None => {
                founds_at = Some(level);
                break;
            }
        }
    }
    Ok(Naming {
        founders,
        levels,
        compared,
        founds_at,
    })
}

/// Steps 2 and 3 of the migration rule (record 0014, decision steps 2 and 3;
/// issue 87) for a genome with `sites_g` sites, named under v2 against the
/// v2 founders in `state`, from t250 down to the first level where it founds.
///
/// `old_founders` are its v1 founders (empty below the cut of a genome flagged
/// `mixed`), `old_founds_at` the coarsest level where it founded under v1, and
/// `band` the band h_t of each level. At each level:
///
/// 1. a genome that founded at this level under v1 founds here (a founder is
///    never demoted);
/// 2. else it keeps its v1 founder F if F is a founder of this level inside the
///    genome's v2 parent cluster and the v2 filtered d to F is at most
///    `t + h_t` (record 0014 step 2: d only; the genome passed the 90% rule on
///    `n` against F under v1, and a fall in `n` between versions comes from the
///    method, not from the isolates);
/// 3. else the candidates of this level in the parent cluster are tried in
///    order with strict `t` ([`name_one`]); if none passes, it founds here.
///
/// It does not change `state`.
pub(crate) fn name_migrated(
    state: &State,
    sites_g: usize,
    pair: &PairFn,
    old_founders: &[String; 8],
    old_founds_at: Option<usize>,
    band: &[u64; 8],
) -> Result<Naming, NameError> {
    let mut founders: [String; 8] = Default::default();
    let mut levels: Vec<RecordLevel> = Vec::with_capacity(LADDER.len());
    let mut compared: Vec<(usize, FilteredComparison)> = Vec::new();
    let mut seen: HashSet<usize> = HashSet::new();
    let mut founds_at = None;
    let mut look = |r: usize| -> Result<(FilteredComparison, usize), NameError> {
        let (c, sites_f) = pair(r)?;
        if seen.insert(r) {
            compared.push((r, c));
        }
        Ok((c, sites_f))
    };
    for (level, &t) in LADDER.iter().enumerate() {
        if old_founds_at.is_some_and(|at| level >= at) {
            founds_at = Some(level);
            break;
        }
        let key = State::parent_key(level, &founders);
        let candidates = state.by_parent.get(&key).map_or(&[][..], Vec::as_slice);
        let mut chosen = None;
        let old = &old_founders[level];
        if let Some(&r) = candidates
            .iter()
            .find(|&&r| !old.is_empty() && state.rows[r].accession == *old)
        {
            let (c, _) = look(r)?;
            if c.filtered.d <= t + band[level] {
                chosen = Some((r, c));
            }
        }
        if chosen.is_none() {
            for &r in candidates {
                let (c, sites_f) = look(r)?;
                if passes(&c, t, sites_g, sites_f) {
                    chosen = Some((r, c));
                    break;
                }
            }
        }
        match chosen {
            Some((r, c)) => {
                founders[level] = state.rows[r].accession.clone();
                levels.push(RecordLevel {
                    t,
                    founder: state.rows[r].accession.clone(),
                    founder_profile_hash: state.rows[r].profile_hash.clone(),
                    comparison: c,
                    within_t: Vec::new(),
                });
            }
            None => {
                founds_at = Some(level);
                break;
            }
        }
    }
    Ok(Naming {
        founders,
        levels,
        compared,
        founds_at,
    })
}

/// Genomes within `t` at every level (issue 64): every genome of `earlier`
/// (in order-key order) that passes the rule of SPEC 7.3 step 3 at `t` against
/// a genome with `sites_g` sites. `comps[i]` is the comparison of the genome
/// with `earlier[i]`, and `sites[i]` the site count of `earlier[i]`; the
/// distances are computed before (issue 71).
pub(crate) fn within_t_genomes(
    sites_g: usize,
    earlier: &[PublicGenome],
    comps: &[FilteredComparison],
    sites: &[usize],
) -> [Vec<WithinT>; 8] {
    debug_assert_eq!(earlier.len(), comps.len());
    let mut out: [Vec<WithinT>; 8] = Default::default();
    for ((e, c), &sites_e) in earlier.iter().zip(comps).zip(sites) {
        for (level, &t) in LADDER.iter().enumerate() {
            if passes(c, t, sites_g, sites_e) {
                out[level].push(WithinT {
                    accession: e.accession.clone(),
                    profile_hash: e.profile_hash.clone(),
                    founder: e.founders[level].clone(),
                    comparison: *c,
                    mixed: e.mixed,
                });
            }
        }
    }
    out
}

/// Founder rows with their comparisons, as written in a record.
pub(crate) fn founder_list(state: &State, list: &[(usize, FilteredComparison)]) -> Vec<Anchor> {
    list.iter()
        .map(|(r, c)| Anchor {
            accession: state.rows[*r].accession.clone(),
            profile_hash: state.rows[*r].profile_hash.clone(),
            comparison: *c,
        })
        .collect()
}

/// The 3 nearest founders compared while naming (Ant, 2026-12-09), by
/// filtered d, then order (row index follows the order key).
pub(crate) fn anchors(
    state: &State,
    mut compared: Vec<(usize, FilteredComparison)>,
) -> Vec<Anchor> {
    compared.sort_by_key(|(r, c)| (c.filtered.d, *r));
    compared.truncate(ANCHORS);
    founder_list(state, &compared)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn spec_major_of_dev_and_release() {
        assert_eq!(spec_major("cast:1-dev.1"), "1");
        assert_eq!(spec_major("cast:2"), "2");
    }

    #[test]
    fn dates() {
        assert!(is_date("2020-01-31"));
        assert!(!is_date("2020-13-01"));
        assert!(!is_date("2020-1-01"));
        assert!(!is_date("20200101xx"));
    }

    #[test]
    fn json_escapes() {
        assert_eq!(json_str("a\"b\\c\n"), "\"a\\\"b\\\\c\\u000a\"");
    }

    /// Issue 87: numbers kept across a migration need not follow the row
    /// order. Such a table is written in layout 2, reads back to the same
    /// rows, and a new founder gets one more than the largest number.
    #[test]
    fn layout_2_keeps_numbers_and_next_is_free() {
        let row = |acc: &str| FounderRow {
            accession: acc.to_string(),
            profile_hash: "0".repeat(64),
            snapshot_id: "S1".to_string(),
            first_public_date: "2020-01-01".to_string(),
            founds_at: 0,
            founders: std::array::from_fn(|_| acc.to_string()),
            numbers: [0; 8],
            label: String::new(),
        };
        let mut state = State::new();
        state.add_numbered(row("TEST_A.1"), &|_| Some(1));
        state.add_numbered(row("TEST_B.1"), &|_| Some(3));
        state.add_numbered(row("TEST_C.1"), &|_| None);
        assert_eq!(state.rows[2].numbers, [4; 8]);
        state.reserve(7, 9);
        state.add_numbered(row("TEST_D.1"), &|_| None);
        assert_eq!(state.rows[3].numbers, [5, 5, 5, 5, 5, 5, 5, 10]);
        for r in 0..state.rows.len() {
            let f = state.rows[r].founders.clone();
            state.rows[r].label = state.label("TST", "cast:1-dev.1", &f);
        }
        let table = FounderTable {
            spec_version: "cast:1-dev.1".to_string(),
            species: "TST".to_string(),
            snapshots: vec!["S1".to_string()],
            rows: state.rows.clone(),
        };
        let text = founder_table_text(&table);
        assert!(text.starts_with("#cast_founder_table\t2\n"));
        let dir = std::env::temp_dir().join(format!("cast_layout2_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let path = dir.join("t.tsv");
        std::fs::write(&path, &text).unwrap();
        let back = read_founder_table(&path).unwrap();
        assert_eq!(back, table);
        let (again, _) = State::from_table(back, "TST", "cast:1-dev.1").unwrap();
        assert_eq!(again.count, [5, 5, 5, 5, 5, 5, 5, 10]);
        // A number given twice at one level is refused.
        std::fs::write(
            &path,
            text.replace("\t3\t3\t3\t3\t3\t3\t3\t3\t", "\t1\t1\t1\t1\t1\t1\t1\t1\t"),
        )
        .unwrap();
        assert!(read_founder_table(&path).is_err());
        std::fs::remove_dir_all(&dir).unwrap();
    }

    #[test]
    fn unknown_species_is_refused() {
        assert!(check_species("SAL").is_ok());
        assert!(matches!(check_species("XYZ"), Err(NameError::Species(..))));
    }
}
