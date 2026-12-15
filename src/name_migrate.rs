//! `cast name migrate`: carry every label from spec major version v1 to v2 by
//! founder-anchored migration (decision record 0014; spec issue 81 sections
//! 3.3 and 4; issue 87).
//!
//! Inputs: the v1 founder table and every v1 record (the only input across the
//! versions), the v2 profile of every genome that v1 named, and a band file
//! (h_t per level). A v1 profile is never read: a profile of any version other
//! than v2 is refused, so no v1 profile is ever compared with a v2 profile.
//!
//! Genomes are taken in the v1 order key, which does not depend on the spec
//! version. Each genome is compared with every genome before it under v2, as
//! in `cast name build`, and named by the migration rule
//! ([`crate::name::name_migrated`]): a v1 founder founds again at every level
//! where it founded; a genome keeps its v1 founder while that founder is inside
//! its v2 parent cluster and within `t + h_t`; otherwise it looks again with
//! strict `t`, and founds if none passes. Founders keep their v1 numbers; a new
//! founder gets the next free number at its level (record 0014 step 5). A
//! genome flagged `mixed` in v1 keeps the rule of issue 85 in v2: it founds
//! nowhere and its label stops at the last level it joined. The flag is
//! carried from the v1 record: no v2 mask report is read, so a genome whose
//! flag would differ under v2 keeps its v1 status.
//!
//! Outputs: the v2 founder table (layout 2 when the numbers do not follow the
//! row order), the v2 records, and the old-to-new label map of every genome
//! whose numbers changed. The spec major in a label always changes from v1 to
//! v2, so the map does not count it. The band calibration, the churn report
//! and the release gate are issue 88.

use crate::name::{
    name_entries, name_migrated, par_map, read_founder_table, spec_major, write_atomic,
    write_founder_table, write_records, Entry, FounderTable, Loader, NameError, PairFn, Record,
    Resources, Run, SnapshotGenome, State, LADDER,
};
use crate::name_records::{json_string, read_json_lines, read_public_records_as};
use std::collections::HashMap;
use std::fmt::Write as _;
use std::path::{Path, PathBuf};

const BAND_MAGIC: &str = "#cast_band\t1";
const BAND_HEADER: &str = "t\th_t\tpairs\tpercentile";
const MAP_MAGIC: &str = "#cast_label_map\t1";
const MAP_HEADER: &str = "accession\told_label\tnew_label";

/// The migrations this build can run: (v1, v2) spec versions. A released
/// build knows none yet: there is no earlier spec major version. Test builds
/// (feature `test-versions`) know one, from this build's version to the
/// test-only [`crate::TEST_V2_SPEC_VERSION`] (spec issue 81 section 4), so no
/// released binary reads two spec versions.
#[cfg(not(feature = "test-versions"))]
pub const MIGRATIONS: &[(&str, &str)] = &[];
#[cfg(feature = "test-versions")]
pub const MIGRATIONS: &[(&str, &str)] = &[(crate::SPEC_VERSION, crate::TEST_V2_SPEC_VERSION)];

fn merr(msg: impl Into<String>) -> NameError {
    NameError::Migrate(msg.into())
}

/// The band h_t of each level of [`LADDER`], in SNPs (record 0014 step 6).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Band {
    pub h: [u64; 8],
}

/// Read a band file: magic line `#cast_band<TAB>1`, the column line
/// `t h_t pairs percentile`, then one row per level of the ladder, coarse to
/// fine. `h_t` is a whole number of SNPs, 0 or more. `pairs` (a whole number)
/// and `percentile` (a number) are written by the calibration (issue 88); a
/// band given by hand has `NA` there. They do not change the migration.
pub fn read_band(path: &Path) -> Result<Band, NameError> {
    let text = std::fs::read_to_string(path).map_err(|source| NameError::Io {
        path: path.to_path_buf(),
        source,
    })?;
    let bad = |line: usize, reason: &str| NameError::Format {
        path: path.to_path_buf(),
        line,
        reason: reason.to_string(),
    };
    let lines: Vec<&str> = text.lines().collect();
    if lines.first() != Some(&BAND_MAGIC) {
        return Err(bad(1, &format!("expected \"{BAND_MAGIC}\"")));
    }
    if lines.get(1) != Some(&BAND_HEADER) {
        return Err(bad(2, &format!("expected \"{BAND_HEADER}\"")));
    }
    if lines.len() != 2 + LADDER.len() {
        return Err(bad(
            (lines.len() + 1).min(2 + LADDER.len() + 1),
            &format!(
                "found {} rows, expected one row for each level of the ladder \
                 250,100,50,25,10,5,2,0",
                lines.len() - 2
            ),
        ));
    }
    let whole = |v: &str| v.parse::<u64>().ok().filter(|k| v == k.to_string());
    let mut h = [0u64; 8];
    for (level, &t) in LADDER.iter().enumerate() {
        let n = level + 3;
        let f: Vec<&str> = lines[level + 2].split('\t').collect();
        if f.len() != 4 {
            return Err(bad(n, "expected 4 tab-separated fields"));
        }
        if f[0] != t.to_string() {
            return Err(bad(
                n,
                &format!("expected t = {t}: rows follow the ladder, coarse to fine"),
            ));
        }
        h[level] =
            whole(f[1]).ok_or_else(|| bad(n, "h_t must be a whole number of SNPs, 0 or more"))?;
        if t.checked_add(h[level]).is_none() {
            return Err(bad(n, &format!("h_t at t{t} is too large")));
        }
        if f[2] != "NA" && whole(f[2]).is_none() {
            return Err(bad(n, "pairs must be a whole number or NA"));
        }
        if f[3] != "NA" && !f[3].parse::<f64>().is_ok_and(f64::is_finite) {
            return Err(bad(n, "percentile must be a number or NA"));
        }
    }
    Ok(Band { h })
}

/// One genome of the v1 records, with what the migration needs.
#[derive(Debug, Clone)]
pub struct OldGenome {
    pub genome: crate::name::PublicGenome,
    pub read_platform: String,
}

/// One row of the label map: a genome whose numbers changed.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct MapRow {
    pub accession: String,
    pub old_label: String,
    pub new_label: String,
}

/// What [`migrate`] gives.
#[derive(Debug, Clone)]
pub struct Migrated {
    pub table: FounderTable,
    /// One record per genome, in the v1 order key.
    pub records: Vec<Record>,
    /// Genomes whose numbers changed, in the v1 order key.
    pub map: Vec<MapRow>,
    pub from_version: String,
    /// The band used, written into the map (record 0014: the band is
    /// published with the release).
    pub band: Band,
}

/// The v2 spec version that this build migrates `from` to, or a refusal.
pub fn migration_target(from: &str) -> Result<&'static str, NameError> {
    MIGRATIONS
        .iter()
        .find(|(f, _)| *f == from)
        .map(|(_, to)| *to)
        .ok_or_else(|| {
            let known: Vec<String> = MIGRATIONS
                .iter()
                .map(|(f, t)| format!("{f} -> {t}"))
                .collect();
            merr(format!(
                "this build knows no migration from spec version {from} (known: {})",
                if known.is_empty() {
                    "none".to_string()
                } else {
                    known.join(", ")
                }
            ))
        })
}

/// The label without its species code and spec major version: the part that
/// says which clusters a genome is in.
fn numbered_part<'a>(label: &'a str, species: &str, version: &str) -> Result<&'a str, NameError> {
    let prefix = format!("{species}{}", spec_major(version));
    label
        .strip_prefix(&prefix)
        .ok_or_else(|| merr(format!("label {label} does not start with {prefix}")))
}

/// Migrate the v1 founder table and the genomes of its records to the spec
/// version `to` (record 0014). `genomes` are in the v1 order key, as
/// [`read_old`] gives them. `load` reads the v2 profile of an accession; a
/// profile of another version is refused. Deterministic: the order of the
/// work, the threads and the memory limit do not change the output.
pub fn migrate(
    table: FounderTable,
    genomes: Vec<OldGenome>,
    to: &str,
    band: &Band,
    load: &Loader<'_>,
    res: Resources,
) -> Result<Migrated, NameError> {
    res.check()?;
    let species = table.species.clone();
    let from = table.spec_version.clone();
    let ids = table.snapshots.clone();
    // The v1 state: numbers and labels of v1 (labels checked against the table).
    let (old_state, _) = State::from_table(table, &species, &from)?;
    let old_rows: HashMap<&str, usize> = old_state
        .rows
        .iter()
        .enumerate()
        .map(|(i, r)| (r.accession.as_str(), i))
        .collect();
    // Every v2 profile once, on the threads: its spec version (only v2) and
    // its hash, which the v2 records carry.
    let at_once = res
        .threads
        .max(1)
        .min(res.max_profiles.unwrap_or(usize::MAX));
    let mut hashes = Vec::with_capacity(genomes.len());
    for group in genomes.chunks(at_once) {
        let got = par_map(group, res.threads, |g| -> Result<String, NameError> {
            let acc = &g.genome.accession;
            let p = load(acc)?;
            if p.spec_version() != to {
                return Err(NameError::SpecVersion {
                    what: format!("profile of {acc} (migrate reads only v2 profiles)"),
                    found: p.spec_version().to_string(),
                    expected: to.to_string(),
                });
            }
            Ok(p.hash())
        });
        for h in got {
            hashes.push(h?);
        }
    }
    let snap_index: HashMap<&str, usize> = ids
        .iter()
        .enumerate()
        .map(|(i, s)| (s.as_str(), i))
        .collect();
    let entries: Vec<Entry> = genomes
        .iter()
        .zip(&hashes)
        .map(|(g, h)| {
            let snapshot_index =
                *snap_index
                    .get(g.genome.snapshot_id.as_str())
                    .ok_or_else(|| {
                        merr(format!(
                            "{}: snapshot {} is not in the v1 founder table",
                            g.genome.accession, g.genome.snapshot_id
                        ))
                    })?;
            Ok(Entry {
                snapshot_index,
                snapshot_id: g.genome.snapshot_id.clone(),
                genome: SnapshotGenome {
                    accession: g.genome.accession.clone(),
                    first_public_date: g.genome.first_public_date.clone(),
                    profile_hash: h.clone(),
                    read_platform: g.read_platform.clone(),
                },
            })
        })
        .collect::<Result<_, NameError>>()?;
    let old: HashMap<&str, &OldGenome> = genomes
        .iter()
        .map(|g| (g.genome.accession.as_str(), g))
        .collect();
    let mut state = State::new();
    for level in 0..LADDER.len() {
        let largest = old_state
            .rows
            .iter()
            .map(|r| r.numbers[level])
            .max()
            .unwrap_or(0);
        state.reserve(level, largest);
    }
    let flagged = |acc: &str| old[acc].genome.mixed;
    let rule = |state: &State, e: &Entry, sites_g: usize, pair: &PairFn| {
        let acc = e.genome.accession.as_str();
        let founds_at = old_rows.get(acc).map(|&r| old_state.rows[r].founds_at);
        name_migrated(
            state,
            sites_g,
            pair,
            &old[acc].genome.founders,
            founds_at,
            &band.h,
        )
    };
    let kept = |acc: &str, level: usize| {
        old_rows
            .get(acc)
            .map(|&r| old_state.rows[r].numbers[level])
            .filter(|&k| k > 0)
    };
    let (new_table, records) = name_entries(
        Run {
            species: &species,
            spec_version: to.to_string(),
            state,
            ids,
            earlier: Vec::new(),
            entries,
        },
        &flagged,
        &rule,
        &kept,
        load,
        res,
    )?;
    let mut map = Vec::new();
    for (g, r) in genomes.iter().zip(&records) {
        let f = &g.genome.founders;
        let joined = f.iter().take_while(|a| !a.is_empty()).count();
        let old_label = old_state.label_cut(&species, &from, f, joined);
        if numbered_part(&old_label, &species, &from)? != numbered_part(&r.label, &species, to)? {
            map.push(MapRow {
                accession: r.accession.clone(),
                old_label,
                new_label: r.label.clone(),
            });
        }
    }
    Ok(Migrated {
        table: new_table,
        records,
        map,
        from_version: from,
        band: *band,
    })
}

/// Read the v1 founder table and every v1 record: the table must be of a spec
/// version this build migrates from ([`MIGRATIONS`]), and every record of
/// that version and species, public, and checked against the table (as
/// `cast name build --previous` checks them). Returns the table, the genomes
/// in the v1 order key, and the v2 spec version.
pub fn read_old(
    table: &Path,
    records: &[PathBuf],
) -> Result<(FounderTable, Vec<OldGenome>, &'static str), NameError> {
    let t = read_founder_table(table)?;
    let to = migration_target(&t.spec_version)?;
    crate::name::check_table_as(&t, None, &t.spec_version)?;
    let genomes = read_public_records_as(records, &t, &t.spec_version)?;
    // The read platform of each record, for the v2 record.
    let mut platform: HashMap<String, String> = HashMap::new();
    for path in records {
        read_json_lines(path, |line, v| {
            let bad = |reason: String| NameError::Format {
                path: path.clone(),
                line,
                reason,
            };
            let acc = json_string(&v, "accession").map_err(bad)?;
            let p = json_string(&v, "read_platform").map_err(bad)?;
            platform.insert(acc, p);
            Ok(())
        })?;
    }
    let genomes = genomes
        .into_iter()
        .map(|g| {
            let read_platform = platform
                .get(&g.accession)
                .cloned()
                .ok_or_else(|| merr(format!("{}: the record has no read_platform", g.accession)))?;
            Ok(OldGenome {
                genome: g,
                read_platform,
            })
        })
        .collect::<Result<_, NameError>>()?;
    Ok((t, genomes, to))
}

/// The label map as text: magic line, the two spec versions, the column line,
/// then one row per genome whose numbers changed.
pub fn map_text(m: &Migrated) -> String {
    let mut s = String::new();
    writeln!(s, "{MAP_MAGIC}").unwrap();
    writeln!(s, "#from\t{}", m.from_version).unwrap();
    writeln!(s, "#to\t{}", m.table.spec_version).unwrap();
    let h: Vec<String> = m.band.h.iter().map(u64::to_string).collect();
    writeln!(s, "#band_h\t{}", h.join(",")).unwrap();
    writeln!(s, "{MAP_HEADER}").unwrap();
    for r in &m.map {
        writeln!(s, "{}\t{}\t{}", r.accession, r.old_label, r.new_label).unwrap();
    }
    s
}

/// What `cast name migrate` needs.
pub struct Options<'a> {
    pub old_table: &'a Path,
    pub old_records: &'a [PathBuf],
    /// Folder of v2 profiles, `<accession>.castp`.
    pub profiles: &'a Path,
    pub band: &'a Path,
    pub out_table: &'a Path,
    pub out_records: &'a Path,
    pub map: &'a Path,
    pub res: Resources,
}

/// Run `cast name migrate`. Every input is read and checked before any
/// output is written; the records, then the map, then the table are written
/// (the table last, as in `cast name build`). Each file is written whole or
/// not at all, but the three are not one atomic set: if a later write fails,
/// the earlier outputs stay, and the run must be repeated.
pub fn run(o: &Options) -> Result<Migrated, NameError> {
    let band = read_band(o.band)?;
    let (table, genomes, to) = read_old(o.old_table, o.old_records)?;
    for g in &genomes {
        let p = o.profiles.join(format!("{}.castp", g.genome.accession));
        if !p.is_file() {
            return Err(merr(format!(
                "{}: no v2 profile file {}",
                g.genome.accession,
                p.display()
            )));
        }
    }
    let outputs = [o.out_table, o.out_records, o.map];
    for out in outputs {
        let dir = out.parent().filter(|d| !d.as_os_str().is_empty());
        if dir.is_some_and(|d| !d.is_dir()) {
            return Err(NameError::OutputFolder {
                path: out.to_path_buf(),
            });
        }
    }
    // The v1 table and records are the only source of the v1 numbers: no
    // output may overwrite an input, and the outputs must differ.
    let same = |a: &Path, b: &Path| match (a.canonicalize(), b.canonicalize()) {
        (Ok(x), Ok(y)) => x == y,
        _ => a == b,
    };
    let inputs: Vec<&Path> = std::iter::once(o.old_table)
        .chain(o.old_records.iter().map(PathBuf::as_path))
        .chain([o.band])
        .collect();
    for (i, out) in outputs.iter().enumerate() {
        if let Some(inp) = inputs.iter().find(|p| same(p, out)) {
            return Err(merr(format!(
                "output {} is also the input {}",
                out.display(),
                inp.display()
            )));
        }
        if outputs[..i].iter().any(|p| same(p, out)) {
            return Err(merr(format!("output {} is given twice", out.display())));
        }
    }
    let load = |acc: &str| {
        // Only v2 profiles are read: a profile of v1 (or any other version)
        // is refused here, before any comparison.
        crate::io::read_profile_of(&o.profiles.join(format!("{acc}.castp")), &[to]).map_err(
            |source| NameError::Profile {
                accession: acc.to_string(),
                source,
            },
        )
    };
    let m = migrate(table, genomes, to, &band, &load, o.res)?;
    write_records(o.out_records, &m.records)?;
    write_atomic(o.map, map_text(&m).as_bytes())?;
    write_founder_table(o.out_table, &m.table)?;
    Ok(m)
}
