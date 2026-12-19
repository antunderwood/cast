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
//! v2, so the map does not count it. With `--calibrate` the band is measured
//! from the v1 records and the v2 profiles ([`calibrate`], record 0014 step 6)
//! instead of read; with `--churn` the report of kept and moved numbers per
//! level and the release gate are written ([`Churn`], record 0014 step 7;
//! issue 88).

use crate::name::{
    name_entries, name_migrated, par_map, read_founder_table, spec_major, write_atomic,
    write_founder_table, write_records, Entry, FounderTable, Loader, NameError, PairFn, Record,
    Resources, Run, SnapshotGenome, State, LADDER,
};
use crate::name_records::{json_list, json_string, read_json_lines, read_public_records_as};
use crate::recomb::{filtered_distance, FilterParams};
use std::collections::HashMap;
use std::fmt::Write as _;
use std::path::{Path, PathBuf};

const BAND_MAGIC: &str = "#cast_band\t1";
const BAND_HEADER: &str = "t\th_t\tpairs\tpercentile";
const MAP_MAGIC: &str = "#cast_label_map\t1";
const MAP_HEADER: &str = "accession\told_label\tnew_label";
const CHURN_MAGIC: &str = "#cast_churn\t1";
const CHURN_HEADER: &str = "level\tkept\tmoved\tfraction";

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

/// A band measured from the change in filtered d between v1 and v2 (record 0014
/// step 6), with the number of pairs behind each level.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Calibration {
    pub band: Band,
    /// Pairs of a genome and its founder behind each h_t.
    pub pairs: [usize; 8],
}

/// The percentile of the band, in percent (record 0014 step 6).
pub const BAND_PERCENTILE: usize = 99;

/// The smallest h_t that the band takes (record 0014 step 6: at least 1 SNP).
pub const BAND_FLOOR: u64 = 1;

/// The nearest-rank percentile of `changes` (sorted in place): the smallest
/// value that at least `percentile` percent of the values do not exceed. `None`
/// for no value. Whole numbers only, so the result does not depend on a
/// floating-point rule.
fn nearest_rank(changes: &mut [u64], percentile: usize) -> Option<u64> {
    if changes.is_empty() {
        return None;
    }
    changes.sort_unstable();
    let rank = (percentile * changes.len()).div_ceil(100).max(1);
    Some(changes[rank - 1])
}

/// Measure the band h_t of every level (record 0014 step 6).
///
/// The pairs of a level are the genome and its v1 founder at that level, for
/// every genome that is not the founder itself, whose v1 filtered d is above
/// t/2 (all pairs at t0): only a pair near t can cross t + h_t, and many close
/// pairs would make the band too narrow. For each pair the change is the
/// absolute difference between the v1 filtered d (from the v1 record) and the
/// v2 filtered d (from the two v2 profiles). h_t is the 99th percentile of the
/// changes (nearest rank), and at least [`BAND_FLOOR`] SNP; a level with no
/// pair has h_t = [`BAND_FLOOR`]. The result does not depend on the order of
/// the genomes or the threads. A profile of another spec version than `to` is
/// refused.
pub fn calibrate(
    genomes: &[OldGenome],
    to: &str,
    load: &Loader<'_>,
    res: Resources,
) -> Result<Calibration, NameError> {
    res.check()?;
    let params = FilterParams::default();
    let mut changes: Vec<Vec<u64>> = vec![Vec::new(); LADDER.len()];
    // A genome and one founder at a time are held: two profiles for each
    // thread.
    let at_once = (res.threads.max(1)).min(res.max_profiles.map_or(usize::MAX, |m| (m / 2).max(1)));
    let load_v2 = |acc: &str| -> Result<crate::profile::Profile, NameError> {
        let p = load(acc)?;
        if p.spec_version() != to {
            return Err(NameError::SpecVersion {
                what: format!("profile of {acc} (migrate reads only v2 profiles)"),
                found: p.spec_version().to_string(),
                expected: to.to_string(),
            });
        }
        Ok(p)
    };
    let work: Vec<&OldGenome> = genomes
        .iter()
        .filter(|g| pairs_of(g).next().is_some())
        .collect();
    for group in work.chunks(at_once) {
        let got = par_map(
            group,
            res.threads,
            |g| -> Result<Vec<(usize, u64)>, NameError> {
                let p = load_v2(&g.genome.accession)?;
                let mut out = Vec::new();
                // Founders repeat from one level to the next: compare each once.
                let mut last: Option<(&str, u64)> = None;
                for (level, founder, d1) in pairs_of(g) {
                    let d2 = match last {
                        Some((f, d2)) if f == founder => d2,
                        _ => {
                            let q = load_v2(founder)?;
                            let c = filtered_distance(&p, &q, &params).map_err(|e| {
                                merr(format!("{} and {founder}: {e}", g.genome.accession))
                            })?;
                            c.filtered.d
                        }
                    };
                    last = Some((founder, d2));
                    out.push((level, d1.abs_diff(d2)));
                }
                Ok(out)
            },
        );
        for r in got {
            for (level, change) in r? {
                changes[level].push(change);
            }
        }
    }
    let mut h = [BAND_FLOOR; 8];
    let mut pairs = [0usize; 8];
    for (level, c) in changes.iter_mut().enumerate() {
        pairs[level] = c.len();
        if let Some(v) = nearest_rank(c, BAND_PERCENTILE) {
            h[level] = v.max(BAND_FLOOR);
        }
    }
    for (level, &t) in LADDER.iter().enumerate() {
        if t.checked_add(h[level]).is_none() {
            return Err(merr(format!("h_t at t{t} is too large")));
        }
    }
    Ok(Calibration {
        band: Band { h },
        pairs,
    })
}

/// The pairs that count for the band of one genome: (level index, founder,
/// v1 filtered d), where the genome is not its own founder and its v1 d is
/// above t/2 (any d at t0).
fn pairs_of(g: &OldGenome) -> impl Iterator<Item = (usize, &str, u64)> {
    LADDER.iter().enumerate().filter_map(move |(level, &t)| {
        let founder = g.genome.founders[level].as_str();
        let d1 = g.v1_d[level]?;
        let counts = !founder.is_empty() && founder != g.genome.accession && (t == 0 || 2 * d1 > t);
        counts.then_some((level, founder, d1))
    })
}

/// The band file of a calibration: the format of [`read_band`], with the
/// number of pairs and the percentile of each level (`NA` where no pair).
pub fn band_text(c: &Calibration) -> String {
    let mut s = String::new();
    writeln!(s, "{BAND_MAGIC}").unwrap();
    writeln!(s, "{BAND_HEADER}").unwrap();
    for (level, &t) in LADDER.iter().enumerate() {
        let (pairs, pct) = if c.pairs[level] == 0 {
            ("0".to_string(), "NA".to_string())
        } else {
            (c.pairs[level].to_string(), BAND_PERCENTILE.to_string())
        };
        writeln!(s, "{t}\t{}\t{pairs}\t{pct}", c.band.h[level]).unwrap();
    }
    s
}

/// The churn report: one row per level (kept, moved, fraction moved), the row
/// of t250 to t5 (each genome once), then the gate line. The gate line is
/// `gate<TAB>pass`, or `gate<TAB>fail<TAB><fraction>` (record 0014 step 7).
pub fn churn_text(m: &Migrated) -> String {
    let c = &m.churn;
    let frac = |moved: usize, kept: usize| -> String {
        let n = moved + kept;
        if n == 0 {
            "NA".to_string()
        } else {
            format!("{:.6}", moved as f64 / n as f64)
        }
    };
    let mut s = String::new();
    writeln!(s, "{CHURN_MAGIC}").unwrap();
    writeln!(s, "#from\t{}", m.from_version).unwrap();
    writeln!(s, "#to\t{}", m.table.spec_version).unwrap();
    writeln!(s, "{CHURN_HEADER}").unwrap();
    for (level, &t) in LADDER.iter().enumerate() {
        writeln!(
            s,
            "t{t}\t{}\t{}\t{}",
            c.kept[level],
            c.moved[level],
            frac(c.moved[level], c.kept[level])
        )
        .unwrap();
    }
    writeln!(
        s,
        "t250_to_t5\t{}\t{}\t{}",
        c.any_kept,
        c.any_moved,
        frac(c.any_moved, c.any_kept)
    )
    .unwrap();
    if c.gate_passes() {
        writeln!(s, "gate\tpass").unwrap();
    } else {
        writeln!(s, "gate\tfail\t{}", frac(c.any_moved, c.any_kept)).unwrap();
    }
    s
}

/// One genome of the v1 records, with what the migration needs.
#[derive(Debug, Clone)]
pub struct OldGenome {
    pub genome: crate::name::PublicGenome,
    pub read_platform: String,
    /// The filtered d of the v1 record to the founder at each level of
    /// [`LADDER`]; `None` where the record has no founder (a genome flagged
    /// `mixed`, below its cut). A founder's own row at a level it founds has
    /// d 0 to itself.
    pub v1_d: [Option<u64>; 8],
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
    /// Which labels moved, per level and from t250 to t5 (issue 88).
    pub churn: Churn,
}

/// The release gate of record 0014 step 7: the most label churn, from t250
/// down to t5, that a spec version may have without a justification, as a
/// percentage of the eligible genomes.
pub const GATE_PERCENT: u64 = 1;

/// Label churn of a migration (issue 88). A genome is eligible at a level when
/// its v1 record has a founder there (a genome flagged `mixed` has none below
/// its cut). At a level it is kept when its number there is the same in v2 and
/// moved when not; the number is the one of the table, so it counts the levels
/// t250 and t100, which a label does not show. `any_*` counts each genome once:
/// moved when its number changed at any level from t250 to t5.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub struct Churn {
    pub kept: [usize; 8],
    pub moved: [usize; 8],
    pub any_kept: usize,
    pub any_moved: usize,
}

impl Churn {
    /// Eligible genomes for the gate: those with a label down to t5.
    pub fn eligible(&self) -> usize {
        self.any_kept + self.any_moved
    }
    /// The release gate passes when the genomes moved from t250 to t5 are at
    /// most [`GATE_PERCENT`] of the eligible genomes (record 0014 step 7).
    pub fn gate_passes(&self) -> bool {
        gate_passes(self.any_moved, self.eligible())
    }
}

/// `moved` of `eligible` genomes is at most [`GATE_PERCENT`]: whole numbers,
/// so the edge is exact.
pub fn gate_passes(moved: usize, eligible: usize) -> bool {
    (moved as u128) * 100 <= (eligible as u128) * GATE_PERCENT as u128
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
            // The guard (record 0018 draft) is not re-applied by a migration: a
            // stated limit, see the record.
            min_n_median: None,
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
    let churn = churn_of(&old_state.rows, &new_table.rows, &genomes, &records);
    Ok(Migrated {
        table: new_table,
        records,
        map,
        from_version: from,
        band: *band,
        churn,
    })
}

/// Count kept and moved numbers per level (see [`Churn`]). `old` and `new`
/// are the founder rows of the two versions; `genomes` and `records` are in
/// the v1 order key.
fn churn_of(
    old: &[crate::name::FounderRow],
    new: &[crate::name::FounderRow],
    genomes: &[OldGenome],
    records: &[Record],
) -> Churn {
    let old_rows: HashMap<&str, &crate::name::FounderRow> =
        old.iter().map(|r| (r.accession.as_str(), r)).collect();
    let new_rows: HashMap<&str, &crate::name::FounderRow> =
        new.iter().map(|r| (r.accession.as_str(), r)).collect();
    let t5 = LADDER.iter().position(|&t| t == 5).unwrap();
    let mut c = Churn::default();
    for (g, r) in genomes.iter().zip(records) {
        let mut moved_any = false;
        for level in 0..LADDER.len() {
            let (Some(o), Some(n)) = (
                old_rows.get(g.genome.founders[level].as_str()),
                r.levels
                    .get(level)
                    .and_then(|l| new_rows.get(l.founder.as_str())),
            ) else {
                continue;
            };
            if o.numbers[level] == n.numbers[level] {
                c.kept[level] += 1;
            } else {
                c.moved[level] += 1;
                if level <= t5 {
                    moved_any = true;
                }
            }
        }
        // Eligible for the gate: a label down to t5 in v1.
        if !g.genome.founders[t5].is_empty() {
            if moved_any {
                c.any_moved += 1;
            } else {
                c.any_kept += 1;
            }
        }
    }
    c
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
    let mut v1_d: HashMap<String, [Option<u64>; 8]> = HashMap::new();
    for path in records {
        read_json_lines(path, |line, v| {
            let bad = |reason: String| NameError::Format {
                path: path.clone(),
                line,
                reason,
            };
            let acc = json_string(&v, "accession").map_err(bad)?;
            let p = json_string(&v, "read_platform").map_err(bad)?;
            // The filtered d to the founder at each level (null below the cut
            // of a genome flagged `mixed`).
            let mut d: [Option<u64>; 8] = Default::default();
            for (slot, l) in d.iter_mut().zip(json_list(&v, "levels").map_err(bad)?) {
                *slot = match l.get("d_filtered") {
                    Some(crate::name_records::Json::Null) => None,
                    _ => Some(crate::name_records::json_u64(l, "d_filtered").map_err(bad)?),
                };
            }
            platform.insert(acc.clone(), p);
            v1_d.insert(acc, d);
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
            let v1_d = v1_d
                .get(&g.accession)
                .copied()
                .ok_or_else(|| merr(format!("{}: the record has no levels", g.accession)))?;
            Ok(OldGenome {
                genome: g,
                read_platform,
                v1_d,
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

/// Where the band comes from.
#[derive(Debug, Clone, Copy)]
pub enum BandSource<'a> {
    /// A band file (see [`read_band`]).
    File(&'a Path),
    /// Measured from the data ([`calibrate`]); written to `band_out` if given.
    Calibrate,
}

/// What `cast name migrate` needs.
pub struct Options<'a> {
    pub old_table: &'a Path,
    pub old_records: &'a [PathBuf],
    /// Folder of v2 profiles, `<accession>.castp`.
    pub profiles: &'a Path,
    pub band: BandSource<'a>,
    /// Output (with [`BandSource::Calibrate`]): the measured band, as a band file.
    pub band_out: Option<&'a Path>,
    /// Output: the churn report and the release gate (issue 88).
    pub churn: Option<&'a Path>,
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
    let given = match o.band {
        BandSource::File(p) => Some(read_band(p)?),
        BandSource::Calibrate => None,
    };
    if o.band_out.is_some() && given.is_some() {
        return Err(merr(
            "--band-out needs --calibrate: a given band is not measured",
        ));
    }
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
    let mut outputs = vec![o.out_table, o.out_records, o.map];
    outputs.extend(o.band_out);
    outputs.extend(o.churn);
    for &out in &outputs {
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
        .chain(match o.band {
            BandSource::File(p) => Some(p),
            BandSource::Calibrate => None,
        })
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
    let (band, calibration) = match given {
        Some(b) => (b, None),
        None => {
            let c = calibrate(&genomes, to, &load, o.res)?;
            (c.band, Some(c))
        }
    };
    let m = migrate(table, genomes, to, &band, &load, o.res)?;
    if o.churn.is_some() && m.churn.eligible() == 0 {
        return Err(merr(
            "no genome has a label down to t5: the release gate cannot be checked",
        ));
    }
    // The gate fails or passes after every output is written (issue 88).
    write_records(o.out_records, &m.records)?;
    write_atomic(o.map, map_text(&m).as_bytes())?;
    if let (Some(path), Some(c)) = (o.band_out, &calibration) {
        write_atomic(path, band_text(c).as_bytes())?;
    }
    if let Some(path) = o.churn {
        write_atomic(path, churn_text(&m).as_bytes())?;
    }
    write_founder_table(o.out_table, &m.table)?;
    Ok(m)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The gate edge is exact: 1 moved of 100 passes, 2 of 100 fails; 1 of 99
    /// fails (1.01%); no moved passes.
    #[test]
    fn gate_edge_is_exact() {
        assert!(gate_passes(1, 100));
        assert!(!gate_passes(2, 100));
        assert!(!gate_passes(1, 99));
        assert!(gate_passes(0, 1));
        assert!(gate_passes(10, 1000));
        assert!(!gate_passes(11, 1000));
    }

    /// Nearest rank: the smallest value that 99% of the values do not exceed.
    #[test]
    fn nearest_rank_by_hand() {
        let mut v: Vec<u64> = (1..=100).collect();
        v.reverse();
        assert_eq!(nearest_rank(&mut v, 99), Some(99));
        let mut v: Vec<u64> = (1..=101).collect();
        assert_eq!(nearest_rank(&mut v, 99), Some(100));
        // 3 values: rank ceil(2.97) = 3, the largest.
        let mut v = vec![3, 0, 3];
        assert_eq!(nearest_rank(&mut v, 99), Some(3));
        let mut one = vec![7];
        assert_eq!(nearest_rank(&mut one, 99), Some(7));
        assert_eq!(nearest_rank(&mut [], 99), None);
    }

    fn genome(acc: &str, founders: [&str; 8], d: [Option<u64>; 8]) -> OldGenome {
        OldGenome {
            genome: crate::name::PublicGenome {
                accession: acc.to_string(),
                profile_hash: String::new(),
                snapshot_id: String::new(),
                first_public_date: String::new(),
                founders: founders.map(str::to_string),
                mixed: false,
            },
            read_platform: String::new(),
            v1_d: d,
        }
    }

    /// Which pairs count (record 0014 step 6): v1 d strictly above t/2; any d at
    /// t0; never a genome with itself; none where the record has no founder.
    #[test]
    fn pairs_count_by_the_half_rule() {
        // Levels 250, 100, 50, 25, 10, 5, 2, 0, with t/2 = 125, 50, 25, 12.5, 5,
        // 2.5, 1, 0. d 100 at t250 and 25 at t50 and 12 at t25 do not count (not
        // above 125, 25, 12.5); d 100 at t100 counts (above 50); d 6 at t10
        // counts (above 5); d 3 at t5 counts (above 2.5); d 1 at t2 does not
        // (not above 1); any d at t0 counts.
        let f = ["F"; 8];
        let g = genome(
            "G",
            f,
            [
                Some(100),
                Some(100),
                Some(25),
                Some(12),
                Some(6),
                Some(3),
                Some(1),
                Some(0),
            ],
        );
        let got: Vec<(usize, u64)> = pairs_of(&g).map(|(l, _, d)| (l, d)).collect();
        assert_eq!(got, vec![(1, 100), (4, 6), (5, 3), (7, 0)]);
        // Its own founder at a level: no pair.
        let own = genome("F", f, [Some(0); 8]);
        assert_eq!(pairs_of(&own).count(), 0);
        // A genome flagged mixed has no founder below its cut.
        let cut = genome(
            "G",
            ["F", "F", "", "", "", "", "", ""],
            [Some(900), Some(900), None, None, None, None, None, None],
        );
        assert_eq!(
            pairs_of(&cut).map(|(l, _, _)| l).collect::<Vec<_>>(),
            vec![0, 1]
        );
    }
}
