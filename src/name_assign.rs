//! Labels for private isolates against a published founder table (`cast name
//! assign`; docs/SPEC.md 7.3 and 7.5, decision records 0005 and 0013, spec
//! issue 57 rules 4 and 10).
//!
//! A private isolate follows steps 2 and 3 of the leader rule against the
//! founders of the table, with the same code as `cast name build`
//! ([`crate::name`]). It never founds a cluster and never adds a row to the
//! table. Where it would found one, its label ends with a provisional part
//! `P-<LABCODE>-<counter>-<hash>`, and has no finer levels. `<hash>` is the
//! first 4 hex digits of the isolate's profile hash. The counter is kept by the
//! lab in a text file. Provisional parts do not converge between labs.
//!
//! At each level it joins, the record also lists every public genome within
//! `t` (issue 64). So `assign` reads the published records, which name every
//! public genome (founders and genomes that found nowhere), and compares the
//! isolate with each of them: it needs the profile of every public genome.
//!
//! Memory (issue 71): the isolates are taken in blocks of
//! `max_profiles - 1`, and every public genome is read once per block, in
//! windows of the places the block leaves free, as `cast name build` does ([`crate::name::build`]). The output does
//! not depend on the limit.
//!
//! [`run`] is the whole command: it reads and checks the inputs, takes the
//! counter lock, names the isolates and writes the counter and the records.

use crate::name::{
    anchors, check_spec, check_table, compare_columns, is_token, name_one, read_founder_table,
    spec_major, within_t_genomes, write_atomic, write_records, Compare, FounderTable, NameError,
    Naming, PrivateMark, PublicGenome, Record, Resources, State, LADDER, T50,
};
use crate::profile::Profile;
use crate::recomb::{FilterParams, FilteredComparison};
use std::collections::{BTreeSet, HashMap, HashSet};
use std::fmt::Write as _;
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicU64, Ordering};

/// Mask statement written into every record made by `assign` (SPEC 7.2).
pub const PRIVATE_MASK_STATEMENT: &str =
    "private isolate: the per-base mask (SPEC 7.2) is the lab's to apply; not checked by cast";

/// Hex digits of the profile hash at the end of a provisional part (SPEC 7.5).
const HASH_TAG: usize = 4;

/// The inputs of one `cast name assign` run.
pub struct Options<'a> {
    /// Founder table (record 0013).
    pub table: &'a Path,
    /// Folder of the profiles of every public genome in `records`,
    /// `<accession>.castp` (the founders and the genomes that found nowhere).
    pub founders: &'a Path,
    /// The published records of the runs that made the table (issue 64):
    /// they name every public genome, founder or not.
    pub records: &'a [PathBuf],
    /// Profiles of the private isolates; the file stem names the isolate.
    pub profiles: &'a [PathBuf],
    /// Lab code and counter file for provisional parts (both or neither).
    pub provisional: Option<(&'a str, &'a Path)>,
    /// Read platform for the records, or `None` (written as null).
    pub read_platform: Option<&'a str>,
    /// The isolates have ONT reads only (SPEC 7.2): the records carry `ont-only`.
    pub ont_only: bool,
    /// Output records, JSON lines.
    pub output: &'a Path,
    pub threads: usize,
    /// At most this many profiles in memory at once (issue 71), 2 or more;
    /// `None`: every isolate is held at once.
    pub max_profiles: Option<usize>,
    /// Apply the minimum shared-site guard (record 0018 draft): an isolate whose
    /// best `n` with the public genomes is under half the species median carries
    /// the flag `low-n`. Refused for a species with no value.
    pub min_n_guard: bool,
}

/// What a run did.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Summary {
    /// Records written.
    pub isolates: usize,
    /// Counter values used for provisional parts.
    pub provisional: u64,
    /// (isolate, label) of each record, in the order written.
    pub labels: Vec<(String, String)>,
    /// Profile files read (issue 71): each isolate twice, and every public
    /// genome once for each block of isolates (SPEC 7.9).
    pub profile_reads: u64,
    /// What the mask reports gave (issue 85), when a folder was given.
    pub mask_reports: Option<crate::name_records::MaskFlags>,
}

/// One private isolate: its name (the profile file stem), its profile file and
/// the hash of the profile read at the start of the run. The profile is read
/// again when its block is compared (issue 71); the hash must not change.
struct Isolate {
    name: String,
    path: PathBuf,
    hash: String,
}

impl Isolate {
    /// Read the profile of the isolate: a supported spec version (the reader
    /// refuses an unknown one; this refuses a known one that is not this
    /// build's).
    fn read(name: &str, path: &Path, reads: &AtomicU64) -> Result<Profile, NameError> {
        reads.fetch_add(1, Ordering::Relaxed);
        let profile = crate::read_profile(path).map_err(|source| NameError::Profile {
            accession: name.to_string(),
            source,
        })?;
        check_spec(format!("profile of {name}"), profile.spec_version())?;
        Ok(profile)
    }
    /// Read the profile again, and refuse it if its hash changed since the
    /// start of the run.
    fn read_again(&self, reads: &AtomicU64) -> Result<Profile, NameError> {
        let profile = Self::read(&self.name, &self.path, reads)?;
        let h = profile.hash();
        if h != self.hash {
            return Err(NameError::HashMismatch {
                accession: self.name.clone(),
                found: h,
                expected: self.hash.clone(),
            });
        }
        Ok(profile)
    }
}

/// Where provisional parts come from: the lab code and the next counter value.
struct Provisional<'a> {
    lab: &'a str,
    counter: &'a Path,
    next: u64,
}

/// Check a lab code: 1 or more ASCII letters or digits. A `-` would make the
/// provisional part `P-<LABCODE>-<counter>-<hash>` ambiguous.
fn check_lab_code(lab: &str) -> Result<(), NameError> {
    if !lab.is_empty() && lab.bytes().all(|b| b.is_ascii_alphanumeric()) {
        Ok(())
    } else {
        Err(NameError::LabCode(lab.to_string()))
    }
}

/// Read a counter file: one integer, 1 or more, optionally followed by `\n`.
/// A missing file is refused rather than taken as 1, so that a lost file can
/// never hand out a number twice.
fn read_counter(path: &Path) -> Result<u64, NameError> {
    let bad = |reason: String| NameError::Counter {
        path: path.to_path_buf(),
        reason,
    };
    let text = std::fs::read_to_string(path).map_err(|e| {
        bad(format!(
            "{e}; create it with the next number, for example 1"
        ))
    })?;
    let v = text.strip_suffix('\n').unwrap_or(&text);
    if v.is_empty() || !v.bytes().all(|b| b.is_ascii_digit()) {
        return Err(bad(format!("expected one integer, found {v:?}")));
    }
    match v.parse::<u64>() {
        Ok(n) if n >= 1 => Ok(n),
        _ => Err(bad(format!("expected an integer from 1, found {v:?}"))),
    }
}

/// Write the next counter value (atomic).
fn write_counter(path: &Path, next: u64) -> Result<(), NameError> {
    write_atomic(path, format!("{next}\n").as_bytes())
}

/// An exclusive lock on a counter file: `<counter>.lock`, made with
/// `create_new`, so a second run refuses while the first holds it. Removed when
/// dropped, on success and on error.
struct CounterLock {
    path: PathBuf,
}

impl CounterLock {
    fn take(counter: &Path) -> Result<Self, NameError> {
        let mut name = counter.file_name().unwrap_or_default().to_os_string();
        name.push(".lock");
        let path = counter.with_file_name(name);
        match std::fs::OpenOptions::new()
            .write(true)
            .create_new(true)
            .open(&path)
        {
            Ok(_) => Ok(Self { path }),
            Err(e) if e.kind() == std::io::ErrorKind::AlreadyExists => {
                Err(NameError::CounterLocked {
                    lock: path,
                    counter: counter.to_path_buf(),
                })
            }
            Err(source) => Err(NameError::Io { path, source }),
        }
    }
}

impl Drop for CounterLock {
    fn drop(&mut self) {
        let _ = std::fs::remove_file(&self.path);
    }
}

/// Run `cast name assign` (SPEC 7.3 steps 2 and 3, SPEC 7.5, record 0013).
///
/// Every check that needs no distance comes first: the limit on the profiles
/// in memory, the table (species, spec version, ladder), the lab code, the
/// isolate names (one word, not twice, not a founder's accession), a profile
/// file for every founder, the output folder and the spec version of the
/// private profiles (each read once and dropped). Then, if a counter is given,
/// it takes `<counter>.lock` for the whole read, name and write span, reads the
/// counter, names the isolates, writes the counter back and then the records.
/// The counter is written first: if the records then fail to write, numbers
/// are skipped, never given twice. Nothing is written if a check fails.
pub fn run(o: &Options) -> Result<Summary, NameError> {
    run_with_mask_reports(o, None)
}

/// [`run`], with a folder of mask reports of `cast mask` (issue 85): the
/// report of an isolate is `<isolate>.mask.tsv`, where `<isolate>` is the
/// profile file stem. Every isolate must have one. An isolate above the
/// mixture limit of the species (fixed by the spec version; see
/// [`crate::name_records::read_mask_flags`]) carries the flag `mixed` in its
/// record, and the merged view joins no two clusters through it. The public
/// genomes keep the flags of their records. The reports are read before any
/// distance.
pub fn run_with_mask_reports(
    o: &Options,
    mask_reports: Option<&Path>,
) -> Result<Summary, NameError> {
    Resources {
        threads: o.threads,
        max_profiles: o.max_profiles,
    }
    .check()?;
    let table = read_founder_table(o.table)?;
    check_table(&table, None)?;
    if let Some((lab, _)) = o.provisional {
        check_lab_code(lab)?;
    }
    if o.min_n_guard && crate::minn::median_n(&table.species).is_none() {
        return Err(NameError::NoMinN(table.species.clone()));
    }
    let public = crate::name_records::read_public_records(o.records, &table)?;
    let founders: HashSet<&str> = table.rows.iter().map(|r| r.accession.as_str()).collect();
    let others: HashSet<&str> = public.iter().map(|g| g.accession.as_str()).collect();
    let mut names = Vec::with_capacity(o.profiles.len());
    let mut seen = HashSet::new();
    for p in o.profiles {
        let name = p
            .file_stem()
            .and_then(|s| s.to_str())
            .filter(|s| is_token(s))
            .ok_or_else(|| NameError::IsolateName(p.display().to_string()))?;
        if !seen.insert(name) {
            return Err(NameError::IsolateRepeated(name.to_string()));
        }
        if founders.contains(name) {
            return Err(NameError::IsolateIsFounder(name.to_string()));
        }
        if others.contains(name) {
            return Err(NameError::IsolateIsPublic(name.to_string()));
        }
        names.push(name.to_string());
    }
    let flags = mask_reports
        .map(|dir| {
            crate::name_records::read_mask_flags(
                dir,
                &table.species,
                names.iter().map(String::as_str),
            )
        })
        .transpose()?;
    let mixed: BTreeSet<String> = flags.as_ref().map(|f| f.mixed.clone()).unwrap_or_default();
    // Fail before any distance: the profile file of every public genome
    // (founders included) must exist. Hashes are checked when each is read.
    for g in &public {
        let path = o.founders.join(format!("{}.castp", g.accession));
        if !path.is_file() {
            return Err(NameError::FounderFile {
                accession: g.accession.clone(),
                path,
            });
        }
    }
    let dir = o.output.parent().filter(|d| !d.as_os_str().is_empty());
    if dir.is_some_and(|d| !d.is_dir()) {
        return Err(NameError::OutputFolder {
            path: o.output.to_path_buf(),
        });
    }
    let reads = AtomicU64::new(0);
    let mut isolates = Vec::with_capacity(names.len());
    for (name, p) in names.into_iter().zip(o.profiles) {
        // One profile at a time: read, checked, hashed and dropped.
        let hash = Isolate::read(&name, p, &reads)?.hash();
        isolates.push(Isolate {
            name,
            path: p.clone(),
            hash,
        });
    }
    let load = |acc: &str| {
        reads.fetch_add(1, Ordering::Relaxed);
        crate::read_profile(&o.founders.join(format!("{acc}.castp"))).map_err(|source| {
            NameError::Profile {
                accession: acc.to_string(),
                source,
            }
        })
    };
    let Some((lab, counter)) = o.provisional else {
        let (records, _) = assign(table, &public, &isolates, &mixed, &load, &reads, None, o)?;
        write_records(o.output, &records)?;
        return Ok(Summary {
            isolates: records.len(),
            provisional: 0,
            labels: labels_of(&records),
            profile_reads: reads.load(Ordering::Relaxed),
            mask_reports: flags,
        });
    };
    let _lock = CounterLock::take(counter)?;
    let first = read_counter(counter)?;
    let p = Provisional {
        lab,
        counter,
        next: first,
    };
    let (records, next) = assign(
        table,
        &public,
        &isolates,
        &mixed,
        &load,
        &reads,
        Some(&p),
        o,
    )?;
    if next != first {
        write_counter(counter, next)?;
    }
    write_records(o.output, &records)?;
    Ok(Summary {
        isolates: records.len(),
        provisional: next - first,
        labels: labels_of(&records),
        profile_reads: reads.load(Ordering::Relaxed),
        mask_reports: flags,
    })
}

fn labels_of(records: &[Record]) -> Vec<(String, String)> {
    records
        .iter()
        .map(|r| (r.accession.clone(), r.label.clone()))
        .collect()
}

/// The label of a private isolate (SPEC 7.5). `joined` is the number of levels
/// at which it joined a founder; `provisional` is the provisional part where it
/// would found at level `joined`.
fn private_label(
    state: &State,
    species: &str,
    spec_version: &str,
    founders: &[String; 8],
    joined: usize,
    provisional: Option<&str>,
) -> String {
    let Some(p) = provisional else {
        return state.label(species, spec_version, founders);
    };
    let major = spec_major(spec_version);
    if joined <= T50 {
        // It would found at t50 or coarser: no L number (SPEC 7.5; record
        // 0013). The record holds its t250 and t100 founders.
        return format!("{species}{major}-{p}");
    }
    let number = |level: usize| state.number[&(level, founders[level].clone())];
    let mut s = format!("{species}{major}-L{}:", number(T50));
    for level in T50 + 1..joined {
        write!(s, "{}.", number(level)).unwrap();
    }
    s.push_str(p);
    s
}

/// Name private isolates against a founder table (SPEC 7.3 steps 2 and 3).
/// The inputs are checked by [`run`].
///
/// `load` reads the profile of a public genome by accession; its hash and
/// spec version are checked against the table or the records. `public` holds
/// every public genome of the records, in order-key order (issue 64). Isolates
/// are named in the order given, each against the table only: an isolate
/// never founds, so it is never a candidate for a later one (spec issue 57,
/// rule 10). An isolate that would found takes the next counter value of
/// `provisional`; without it, the run is refused. Returns one record per
/// isolate, in the order given, and the next counter value (the first one if
/// no isolate took one, 0 without a counter).
///
/// An isolate in `mixed` carries the flag `mixed` (issue 85). It is named as
/// any other isolate: a private isolate never founds, and where it would, its
/// label keeps its provisional part.
///
/// Memory (issue 71): the isolates are taken in blocks of `o.max_profiles - 1`
/// (all of them without a limit). The profiles of a block are read, every
/// public genome is read once, in windows, and compared with each of them,
/// and the block is dropped. Then each isolate of the block is named from
/// those distances and the site counts.
#[allow(clippy::too_many_arguments)]
fn assign(
    table: FounderTable,
    public: &[PublicGenome],
    isolates: &[Isolate],
    mixed: &BTreeSet<String>,
    load: &crate::name::Loader<'_>,
    reads: &AtomicU64,
    provisional: Option<&Provisional>,
    o: &Options,
) -> Result<(Vec<Record>, u64), NameError> {
    let res = Resources {
        threads: o.threads,
        max_profiles: o.max_profiles,
    };
    res.check()?;
    let spec_version = crate::SPEC_VERSION.to_string();
    let species = table.species.clone();
    let (state, snapshots) = State::from_table(table, &species, &spec_version)?;
    // The isolate is named against the latest snapshot of the table (SPEC 7.6).
    let snapshot_id = snapshots.last().cloned().unwrap_or_default();
    let mut next = provisional.map_or(0, |p| p.next);
    let params = FilterParams::default();
    let cx = Compare {
        load,
        spec_version: &spec_version,
        params: &params,
        threads: o.threads,
    };
    // Every founder has a record (`read_public_records`), so it is in `public`.
    let index_of: HashMap<&str, usize> = public
        .iter()
        .enumerate()
        .map(|(i, g)| (g.accession.as_str(), i))
        .collect();
    // Site count of each public genome, filled when it is first read.
    let mut sites: Vec<usize> = Vec::with_capacity(public.len());
    let mut records = Vec::with_capacity(isolates.len());
    for block in isolates.chunks(res.block(isolates.len())) {
        let rows = block
            .iter()
            .map(|i| i.read_again(reads))
            .collect::<Result<Vec<Profile>, NameError>>()?;
        let mut dist: Vec<Vec<FilteredComparison>> = (0..rows.len())
            .map(|_| Vec::with_capacity(public.len()))
            .collect();
        let window = res.window(rows.len());
        compare_columns(&rows, public, window, &mut sites, &mut dist, &cx)?;
        let own_sites: Vec<usize> = rows.iter().map(|p| p.sites().len()).collect();
        // The best shared-site count with any public genome: the isolate's `n`
        // against the species reference set (record 0018 draft).
        let best_n: Vec<u64> = dist
            .iter()
            .map(|row| row.iter().map(|c| c.unfiltered.n).max().unwrap_or(0))
            .collect();
        drop(rows);
        for (m, i) in block.iter().enumerate() {
            let Naming {
                founders,
                mut levels,
                compared,
                founds_at,
            } = {
                let pair = |r: usize| {
                    let acc = state.rows[r].accession.as_str();
                    let k = *index_of.get(acc).ok_or_else(|| {
                        NameError::Records(format!(
                            "founder {acc} of the founder table has no record"
                        ))
                    })?;
                    Ok((dist[m][k], sites[k]))
                };
                name_one(&state, own_sites[m], &pair)?
            };
            // Genomes within t (issue 64): every public genome of the records,
            // at the levels the isolate joined.
            let within = within_t_genomes(own_sites[m], public, &dist[m], &sites);
            for (l, w) in levels.iter_mut().zip(within) {
                l.within_t = w;
            }
            let part = match (founds_at, provisional) {
                (None, _) => None,
                (Some(_), Some(p)) => {
                    let part = format!("P-{}-{}-{}", p.lab, next, &i.hash[..HASH_TAG]);
                    next = next.checked_add(1).ok_or_else(|| NameError::Counter {
                        path: p.counter.to_path_buf(),
                        reason: format!("{next} is the largest value; it cannot be increased"),
                    })?;
                    Some(part)
                }
                (Some(level), None) => {
                    return Err(NameError::NeedsProvisional {
                        isolate: i.name.clone(),
                        t: LADDER[level],
                    })
                }
            };
            let joined = founds_at.unwrap_or(LADDER.len());
            let label = private_label(
                &state,
                &species,
                &spec_version,
                &founders,
                joined,
                part.as_deref(),
            );
            records.push(Record {
                spec_version: spec_version.clone(),
                species: species.clone(),
                snapshot_id: snapshot_id.clone(),
                label,
                accession: i.name.clone(),
                private: Some(PrivateMark {
                    provisional_at: founds_at.map(|l| LADDER[l]),
                    ont_only: o.ont_only,
                }),
                profile_hash: i.hash.clone(),
                first_public_date: None,
                read_platform: o.read_platform.map(str::to_string),
                mixed: mixed.contains(&i.name),
                low_n: o.min_n_guard
                    && crate::minn::guard(&species, best_n[m], false)
                        .map_err(|_| NameError::NoMinN(species.clone()))?
                        .low_n,
                mask: PRIVATE_MASK_STATEMENT.to_string(),
                levels,
                anchors_snapshot_id: snapshot_id.clone(),
                anchors: anchors(&state, compared),
            });
        }
    }
    Ok((records, next))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn lab_codes() {
        assert!(check_lab_code("LABX").is_ok());
        assert!(check_lab_code("ukhsa1").is_ok());
        assert!(check_lab_code("").is_err());
        assert!(check_lab_code("LAB-X").is_err());
        assert!(check_lab_code("LAB X").is_err());
    }

    #[test]
    fn counter_file() {
        let d = std::env::temp_dir().join(format!("cast_counter_{}", std::process::id()));
        std::fs::create_dir_all(&d).unwrap();
        let f = d.join("counter");
        assert!(read_counter(&f).is_err(), "a missing file is refused");
        for (text, ok) in [
            ("1\n", Some(1)),
            ("42", Some(42)),
            ("0\n", None),
            ("-1\n", None),
            ("1 \n", None),
            ("\n", None),
            ("1\n2\n", None),
        ] {
            std::fs::write(&f, text).unwrap();
            assert_eq!(read_counter(&f).ok(), ok, "{text:?}");
        }
        write_counter(&f, 7).unwrap();
        assert_eq!(std::fs::read_to_string(&f).unwrap(), "7\n");
        std::fs::remove_dir_all(&d).unwrap();
    }
}
