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
//! parent cluster: this reads the founders' profiles, and nothing else.

use crate::profile::Profile;
use crate::recomb::{filtered_distance, FilterParams, FilteredComparison};
use std::collections::{HashMap, HashSet};
use std::fmt::Write as _;
use std::io::{BufRead, BufReader, Write};
use std::path::{Path, PathBuf};
use thiserror::Error;

/// Threshold ladder in SNPs, coarse to fine (SPEC 7.1; SPEC 1 pins it).
pub const LADDER: [u64; 8] = [250, 100, 50, 25, 10, 5, 2, 0];

/// Index of the t50 level in [`LADDER`]: the first number of a label.
const T50: usize = 2;

/// Species codes (SPEC 7.5): code, species.
pub const SPECIES_CODES: &[(&str, &str)] = &[
    ("SAL", "Salmonella enterica"),
    ("TST", "test data only; never for real isolates"),
];

/// Anchors in a record (SPEC 7.4).
const ANCHORS: usize = 3;

const SNAPSHOT_MAGIC: &str = "#cast_snapshot\t1";
const TABLE_MAGIC: &str = "#cast_founder_table\t1";
const SNAPSHOT_HEADER: &str = "accession\tfirst_public_date\tprofile_hash\tread_platform";
const TABLE_HEADER: &str = "accession\tprofile_hash\tsnapshot_id\tfirst_public_date\tfounds_at\t\
                            f250\tf100\tf50\tf25\tf10\tf5\tf2\tf0\tlabel";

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
    #[error("{accession}: profile hash is {found}, the snapshot list says {expected}")]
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
    pub accession: String,
    pub profile_hash: String,
    pub first_public_date: String,
    pub read_platform: String,
    pub mask: String,
    pub levels: Vec<RecordLevel>,
    /// Anchors were chosen when the genome was named, in this snapshot.
    pub anchors_snapshot_id: String,
    pub anchors: Vec<Anchor>,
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

/// `cast:1-dev.1` and `cast:1` both give 1.
fn spec_major(version: &str) -> &str {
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

fn is_token(s: &str) -> bool {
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
    h.exact(TABLE_MAGIC)?;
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
    h.exact(TABLE_HEADER)?;
    // Row index of each accession, for the checks of the founder columns.
    let mut row_of: HashMap<String, usize> = HashMap::new();
    let mut rows = Vec::new();
    for (n, l) in &ls[h.at..] {
        let f: Vec<&str> = l.split('\t').collect();
        if f.len() != 14 {
            return Err(h.bad(*n, "expected 14 tab-separated fields"));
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
        rows.push(FounderRow {
            accession: f[0].to_string(),
            profile_hash: f[1].to_string(),
            snapshot_id: f[2].to_string(),
            first_public_date: f[3].to_string(),
            founds_at,
            founders,
            label: f[13].to_string(),
        });
    }
    Ok(FounderTable {
        spec_version,
        species,
        snapshots,
        rows,
    })
}

/// Write a file under a temporary name beside `path`, then rename it.
fn write_atomic(path: &Path, bytes: &[u8]) -> Result<(), NameError> {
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
pub fn founder_table_text(t: &FounderTable) -> String {
    let mut s = String::new();
    writeln!(s, "{TABLE_MAGIC}").unwrap();
    writeln!(s, "#spec_version\t{}", t.spec_version).unwrap();
    writeln!(s, "#species\t{}", t.species).unwrap();
    writeln!(s, "#ladder\t{}", ladder_text()).unwrap();
    writeln!(s, "#snapshots\t{}", t.snapshots.join(",")).unwrap();
    writeln!(s, "{TABLE_HEADER}").unwrap();
    for r in &t.rows {
        writeln!(
            s,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}",
            r.accession,
            r.profile_hash,
            r.snapshot_id,
            r.first_public_date,
            LADDER[r.founds_at],
            r.founders.join("\t"),
            r.label
        )
        .unwrap();
    }
    s
}

/// Write a founder table (atomic).
pub fn write_founder_table(path: &Path, t: &FounderTable) -> Result<(), NameError> {
    write_atomic(path, founder_table_text(t).as_bytes())
}

fn json_str(s: &str) -> String {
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
    let mut s = String::from("{");
    write!(
        s,
        "\"spec_version\":{},\"species\":{},\"snapshot_id\":{},\"label\":{},\"accession\":{},\
         \"profile_hash\":{},\"first_public_date\":{},\"read_platform\":{},\"mask\":{},\"levels\":[",
        json_str(&r.spec_version),
        json_str(&r.species),
        json_str(&r.snapshot_id),
        json_str(&r.label),
        json_str(&r.accession),
        json_str(&r.profile_hash),
        json_str(&r.first_public_date),
        json_str(&r.read_platform),
        json_str(&r.mask)
    )
    .unwrap();
    for (i, l) in r.levels.iter().enumerate() {
        if i > 0 {
            s.push(',');
        }
        write!(
            s,
            "{{\"t\":{},\"founder\":{},\"founder_profile_hash\":{},{}}}",
            l.t,
            json_str(&l.founder),
            json_str(&l.founder_profile_hash),
            json_comparison(&l.comparison)
        )
        .unwrap();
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
struct Entry {
    snapshot_index: usize,
    snapshot_id: String,
    genome: SnapshotGenome,
}

/// The state of the leader rule: the founders so far.
struct State {
    rows: Vec<FounderRow>,
    /// (level index, parent founder accession) -> founder rows at that level in
    /// that parent, in order. The parent of level 0 is "".
    by_parent: HashMap<(usize, String), Vec<usize>>,
    /// Founders so far at each level, across the species.
    count: [usize; 8],
    /// (level index, founder accession) -> its number at that level: founders of
    /// one level are numbered across the species in order (SnapperDB style; Ant,
    /// 2026-12-09), so a fine number never depends on the levels above it.
    number: HashMap<(usize, String), usize>,
}

impl State {
    fn new() -> Self {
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
    fn add(&mut self, row: FounderRow) {
        let r = self.rows.len();
        for level in row.founds_at..LADDER.len() {
            self.by_parent
                .entry(Self::parent_key(level, &row.founders))
                .or_default()
                .push(r);
            self.count[level] += 1;
            self.number
                .insert((level, row.accession.clone()), self.count[level]);
        }
        self.rows.push(row);
    }
    /// The label for a genome with these founders (SPEC 7.5).
    fn label(&self, species: &str, spec_version: &str, founders: &[String; 8]) -> String {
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
}

/// A candidate passes step 2 of the leader rule (SPEC 7.3): filtered `d <= t`,
/// and `n` before the filter at least 90% of the smaller profile (Ant, 2026-12-09).
fn passes(c: &FilteredComparison, t: u64, sites_g: usize, sites_f: usize) -> bool {
    let smaller = sites_g.min(sites_f) as u64;
    c.filtered.d <= t && 10 * c.unfiltered.n >= 9 * smaller
}

/// Build or extend a founder table from snapshots (spec issue 57, section 3).
///
/// `previous` is the founder table of the earlier snapshots, if any.
/// `load` reads the profile of an accession and must give a profile whose hash
/// is the one the snapshot list or table names (checked here). Returns the new
/// table and one record for each genome of the new snapshots, in order-key order.
pub fn build(
    species: &str,
    previous: Option<FounderTable>,
    snapshots: &[Snapshot],
    load: &dyn Fn(&str) -> Result<Profile, NameError>,
    threads: usize,
) -> Result<(FounderTable, Vec<Record>), NameError> {
    check_species(species)?;
    let spec_version = crate::SPEC_VERSION.to_string();
    let mut state = State::new();
    let mut ids: Vec<String> = Vec::new();
    let mut seen_acc = HashSet::new();
    if let Some(p) = previous {
        if p.spec_version != spec_version {
            return Err(NameError::SpecVersion {
                what: "founder table".into(),
                found: p.spec_version,
                expected: spec_version,
            });
        }
        if p.species != species {
            return Err(NameError::SpeciesMismatch {
                what: "founder table".into(),
                found: p.species,
                expected: species.into(),
            });
        }
        ids = p.snapshots;
        for row in p.rows {
            seen_acc.insert(row.accession.clone());
            let (acc, label, founders) = (
                row.accession.clone(),
                row.label.clone(),
                row.founders.clone(),
            );
            state.add(row);
            let want = state.label(species, &spec_version, &founders);
            if label != want {
                return Err(NameError::LabelMismatch {
                    accession: acc,
                    found: label,
                    expected: want,
                });
            }
        }
    }
    let mut entries = Vec::new();
    for s in snapshots {
        if s.spec_version != spec_version {
            return Err(NameError::SpecVersion {
                what: format!("snapshot {}", s.snapshot_id),
                found: s.spec_version.clone(),
                expected: spec_version,
            });
        }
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
    // The order key (SPEC 7.3 step 1): snapshot, date, accession (bytes). The
    // profile hash is not in the key, because it changes with the spec version
    // and the order must not (Ant, 2026-12-09).
    entries.sort_by(|a, b| {
        (
            a.snapshot_index,
            &a.genome.first_public_date,
            &a.genome.accession,
        )
            .cmp(&(
                b.snapshot_index,
                &b.genome.first_public_date,
                &b.genome.accession,
            ))
    });

    let mut cache: HashMap<String, Profile> = HashMap::new();
    let get = |cache: &mut HashMap<String, Profile>, acc: &str, hash: &str| {
        ensure_loaded(cache, load, acc, hash, &spec_version)
    };
    let params = FilterParams::default();
    let mut records = Vec::with_capacity(entries.len());
    for e in &entries {
        let g = &e.genome;
        get(&mut cache, &g.accession, &g.profile_hash)?;
        // Every founder that this genome may be compared with must be loaded.
        let mut founders: [String; 8] = Default::default();
        let mut levels: Vec<RecordLevel> = Vec::with_capacity(LADDER.len());
        let mut compared: Vec<(usize, FilteredComparison)> = Vec::new();
        let mut done: HashMap<usize, FilteredComparison> = HashMap::new();
        let mut founds_at = None;
        for (level, &t) in LADDER.iter().enumerate() {
            let key = State::parent_key(level, &founders);
            let candidates: Vec<usize> = state.by_parent.get(&key).cloned().unwrap_or_default();
            // Candidates are taken in order and the first that passes is chosen.
            // Distances run `threads` at a time; the choice still runs in order, so
            // the thread count cannot change the result.
            let mut chosen = None;
            'scan: for batch in candidates.chunks(threads.max(1)) {
                for &r in batch {
                    let row = &state.rows[r];
                    get(&mut cache, &row.accession, &row.profile_hash)?;
                }
                let gp = &cache[&g.accession];
                let todo: Vec<usize> = batch
                    .iter()
                    .copied()
                    .filter(|r| !done.contains_key(r))
                    .collect();
                let results = compare_all(gp, &todo, &state, &cache, &params)?;
                done.extend(todo.into_iter().zip(results));
                for &r in batch {
                    let c = done[&r];
                    if !compared.iter().any(|(x, _)| *x == r) {
                        compared.push((r, c));
                    }
                    let fp = &cache[&state.rows[r].accession];
                    if passes(&c, t, gp.sites().len(), fp.sites().len()) {
                        chosen = Some((r, c));
                        break 'scan;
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
                    });
                }
                None => {
                    founds_at = Some(level);
                    let gp = &cache[&g.accession];
                    let selfc = filtered_distance(gp, gp, &params)?;
                    for (l, &tl) in LADDER.iter().enumerate().skip(level) {
                        founders[l] = g.accession.clone();
                        levels.push(RecordLevel {
                            t: tl,
                            founder: g.accession.clone(),
                            founder_profile_hash: g.profile_hash.clone(),
                            comparison: selfc,
                        });
                    }
                    break;
                }
            }
        }
        if let Some(at) = founds_at {
            state.add(FounderRow {
                accession: g.accession.clone(),
                profile_hash: g.profile_hash.clone(),
                snapshot_id: e.snapshot_id.clone(),
                first_public_date: g.first_public_date.clone(),
                founds_at: at,
                founders: founders.clone(),
                label: String::new(),
            });
        }
        let label = state.label(species, &spec_version, &founders);
        if founds_at.is_some() {
            let last = state.rows.len() - 1;
            state.rows[last].label = label.clone();
        }
        // Anchors: the 3 nearest founders compared while naming (Ant, 2026-12-09),
        // by filtered d, then order (row index follows the order key).
        compared.sort_by_key(|(r, c)| (c.filtered.d, *r));
        let anchors = compared
            .iter()
            .take(ANCHORS)
            .map(|(r, c)| Anchor {
                accession: state.rows[*r].accession.clone(),
                profile_hash: state.rows[*r].profile_hash.clone(),
                comparison: *c,
            })
            .collect();
        // Only founders are ever compared again: drop the profile of a genome
        // that founds nowhere.
        if founds_at.is_none() {
            cache.remove(&g.accession);
        }
        records.push(Record {
            spec_version: spec_version.clone(),
            species: species.to_string(),
            snapshot_id: e.snapshot_id.clone(),
            label,
            accession: g.accession.clone(),
            profile_hash: g.profile_hash.clone(),
            first_public_date: g.first_public_date.clone(),
            read_platform: g.read_platform.clone(),
            mask: MASK_STATEMENT.to_string(),
            levels,
            anchors_snapshot_id: e.snapshot_id.clone(),
            anchors,
        });
    }
    let table = FounderTable {
        spec_version,
        species: species.to_string(),
        snapshots: ids,
        rows: state.rows,
    };
    Ok((table, records))
}

/// Read the profile of `acc` into `cache` once, and check its version and hash.
fn ensure_loaded(
    cache: &mut HashMap<String, Profile>,
    load: &dyn Fn(&str) -> Result<Profile, NameError>,
    acc: &str,
    hash: &str,
    spec_version: &str,
) -> Result<(), NameError> {
    if cache.contains_key(acc) {
        return Ok(());
    }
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
    cache.insert(acc.to_string(), p);
    Ok(())
}

/// Filtered distances from `g` to the founder rows `todo`, one thread each, in
/// the order of `todo`.
fn compare_all(
    g: &Profile,
    todo: &[usize],
    state: &State,
    cache: &HashMap<String, Profile>,
    params: &FilterParams,
) -> Result<Vec<FilteredComparison>, NameError> {
    let one = |r: &usize| filtered_distance(g, &cache[&state.rows[*r].accession], params);
    if todo.len() <= 1 {
        return todo
            .iter()
            .map(|r| one(r).map_err(NameError::from))
            .collect();
    }
    std::thread::scope(|s| {
        let handles: Vec<_> = todo.iter().map(|r| s.spawn(move || one(r))).collect();
        handles
            .into_iter()
            .map(|h| h.join().expect("thread").map_err(NameError::from))
            .collect()
    })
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

    #[test]
    fn unknown_species_is_refused() {
        assert!(check_species("SAL").is_ok());
        assert!(matches!(check_species("XYZ"), Err(NameError::Species(..))));
    }
}
