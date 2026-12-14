//! Naming under the leader rule: property tests for spec issue 57, rules 1, 2,
//! 3, 5, 6, 7 and 11 (ticket 59).
//!
//! Inputs: the 10 hand-built genomes of tests/test-files/m4/ plus 14 extra
//! genomes made here, in memory, from the base sequence of TEST_A (see
//! `extra_genomes`; no files are added). Proptest draws which genomes take
//! part, the number of snapshots (1 to 4), which snapshot each genome is in, its
//! first-public date (from a pool of 5, so that dates tie often) and the row
//! order of each snapshot list.
//!
//! The properties need no expected values:
//! - rule 1: shuffled snapshot rows give the same bytes;
//! - rule 2: adding a later snapshot leaves earlier records and rows unchanged;
//! - rule 3: building from the previous founder table (written to a file and
//!   read back) gives the same bytes as a full replay, at every split point;
//! - rule 5: founders nest from level to level;
//! - rule 6: the leader property, checked by a second, plain implementation of
//!   the candidate scan in this file (`check_leader`);
//! - rule 7: every `d` and `n` in a record equals `cast::filtered_distance` on
//!   the two profiles;
//! - rule 11: 1 and 8 threads give the same bytes;
//! - issue 71: a limit on the profiles in memory (from the smallest, 2, to more
//!   than the run holds) gives the same bytes, also from a previous table, and
//!   the build reads the number of profiles that SPEC 7.9 gives;
//! - the anchors are exactly the 3 nearest founders compared while naming, by
//!   filtered `d`, then by order key (SPEC 7.4);
//! - the genomes within `t` of each level (issue 64) are exactly those that a
//!   plain scan over all earlier genomes finds, in order, with their founders;
//! - the merged view (issue 64) equals the connected components of a plain
//!   second implementation, does not depend on the order of the records, and
//!   puts every pair within `t` that passes the 90% rule in one group;
//! - the chaining report counts every founder and every genome once per level;
//! - spec issue 81 rule 8 (issue 85): a genome flagged `mixed` founds nothing;
//!   the founder table, every other label and the merged view are those of
//!   the build without it; its record has founders at the levels before the
//!   one where it founds without the flag, none below, and its lists at all
//!   8 levels; every list entry of it carries the flag;
//! - spec issue 81 rule 9 (issue 85): flagging a genome that founds nothing
//!   and bridges nothing changes no label, no row and no group.
//!
//! Limits: 24 genomes of 60 kb with at most a few hundred differences. The test
//! checks the rules on small clusters; it says nothing about run time on a real
//! species.
//!
//! Rule 1 runs 1,000 shuffled orders in all, on small generated sets of 4 to 10
//! genomes per case.
//!
//! Each block sets `cases` explicitly, so PROPTEST_CASES is ignored. Shrinking
//! stops after 64 steps (`max_shrink_iters`), because each step is whole builds.
//! Proptest seeds each run at random. Set PROPTEST_RNG_SEED to repeat a run, and
//! turn any failure it finds into a named example test.
//!
//! Run: cargo test --release --test prop_name

use cast::name::PublicGenome;
use cast::name::{
    build, build_flagged, founder_table_text, read_founder_table, read_snapshot, record_json,
    write_founder_table, FounderTable, NameError, Record, Resources, Snapshot, SnapshotGenome,
    LADDER,
};
use cast::name_merged::{merge, read_record_links};
use cast::name_records::read_public_records;
use cast::{
    filtered_distance, profile_assembly, read_assembly, FilterParams, FilteredComparison, Profile,
    DEFAULT_K, SPEC_VERSION,
};
use proptest::prelude::*;
use std::collections::{BTreeMap, BTreeSet, HashMap};
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::{Mutex, OnceLock};

const ROOT: &str = env!("CARGO_MANIFEST_DIR");
const HAND_BUILT: [&str; 10] = ["A", "B", "C", "D", "E", "F", "G", "H", "I", "J"];
const SPECIES: &str = "TST";

/// Slot positions of the hand-built set: 100 + 40 i, so that no 31-base window
/// holds two substitutions (tests/test-files/m4/README.md).
const SLOTS: usize = 1198;

/// Extra genomes as unions of disjoint slot groups. Group sizes, in slots:
const GROUP_SIZES: [usize; 12] = [120, 20, 8, 3, 1, 1, 6, 15, 40, 2, 4, 150];

/// Extra genome name and the groups it carries. The distance between two extra
/// genomes is the total size of the groups that one has and the other lacks, so
/// the pairs spread over the ladder: for example X03-X05 = 1, X03-X07 = 2,
/// X04-X05 = 4, X02-X11 = 4, X01-X08 = 6, X03-X01 = 28, X01-X10 = 40,
/// X12-A = 150, X12-X01 = 270 (which also fails the 90% rule). X14 is a copy
/// of X04 (two isolates of one clone).
const EXTRA: [(&str, &[usize]); 14] = [
    ("X01", &[0]),
    ("X02", &[0, 1]),
    ("X03", &[0, 1, 2]),
    ("X04", &[0, 1, 2, 3]),
    ("X05", &[0, 1, 2, 4]),
    ("X06", &[0, 1, 2, 3, 5]),
    ("X07", &[0, 1, 2, 9]),
    ("X08", &[0, 6]),
    ("X09", &[0, 7]),
    ("X10", &[0, 8]),
    ("X11", &[0, 1, 10]),
    ("X12", &[11]),
    ("X13", &[11, 1]),
    ("X14", &[0, 1, 2, 3]),
];

/// One genome of the test population.
struct Genome {
    accession: String,
    profile: Profile,
    hash: String,
}

/// A small seeded generator (splitmix64), so that the extra genomes are the
/// same on every run and platform.
struct Rng(u64);

impl Rng {
    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }
    /// Fisher-Yates shuffle.
    fn shuffle<T>(&mut self, v: &mut [T]) {
        for i in (1..v.len()).rev() {
            let j = (self.next() % (i as u64 + 1)) as usize;
            v.swap(i, j);
        }
    }
}

fn m4(name: &str) -> PathBuf {
    Path::new(ROOT).join("tests/test-files/m4").join(name)
}

fn profile_of(contigs: &[Vec<u8>]) -> Profile {
    profile_assembly(contigs, DEFAULT_K).unwrap().0
}

fn contigs(path: &Path) -> Vec<Vec<u8>> {
    read_assembly(path)
        .unwrap()
        .into_iter()
        .map(|c| c.seq)
        .collect()
}

/// The extra genomes: TEST_A with the next base (A to C, C to G, G to T, T to
/// A) at each slot of its groups. The slots of each group come from one seeded
/// shuffle of all slots, so they are spread over the genome; the recombination
/// filter may still remove a few where they fall close together, which rule 7
/// covers like any other value.
fn extra_genomes() -> Vec<(String, Vec<Vec<u8>>)> {
    let base = contigs(&m4("TEST_A.fa.gz"));
    assert_eq!(base.len(), 1, "TEST_A is one contig");
    let mut order: Vec<usize> = (0..SLOTS).collect();
    Rng(20261209).shuffle(&mut order);
    let mut groups = Vec::new();
    let mut at = 0;
    for size in GROUP_SIZES {
        groups.push(&order[at..at + size]);
        at += size;
    }
    EXTRA
        .iter()
        .map(|(name, gs)| {
            let mut seq = base[0].clone();
            for &g in *gs {
                for &slot in groups[g] {
                    let p = 100 + 40 * slot;
                    seq[p] = match seq[p] {
                        b'A' => b'C',
                        b'C' => b'G',
                        b'G' => b'T',
                        b'T' => b'A',
                        other => panic!("base {other} at slot {slot}"),
                    };
                }
            }
            (format!("TEST_{name}.1"), vec![seq])
        })
        .collect()
}

/// All 24 genomes, profiled once. The hand-built hashes are checked against
/// the snapshot lists, so this file profiles them as `cast profile` does.
fn population() -> &'static [Genome] {
    static POP: OnceLock<Vec<Genome>> = OnceLock::new();
    POP.get_or_init(|| {
        let listed: HashMap<String, String> = [hand_s1(), hand_s2()]
            .iter()
            .flat_map(|s| s.genomes.iter())
            .map(|g| (g.accession.clone(), g.profile_hash.clone()))
            .collect();
        let mut out = Vec::new();
        for g in HAND_BUILT {
            let accession = format!("TEST_{g}.1");
            let profile = profile_of(&contigs(&m4(&format!("TEST_{g}.fa.gz"))));
            let hash = profile.hash();
            assert_eq!(
                hash, listed[&accession],
                "{accession}: hash differs from S1/S2"
            );
            out.push(Genome {
                accession,
                profile,
                hash,
            });
        }
        for (accession, seqs) in extra_genomes() {
            let profile = profile_of(&seqs);
            let hash = profile.hash();
            out.push(Genome {
                accession,
                profile,
                hash,
            });
        }
        out
    })
}

fn genome(acc: &str) -> &'static Genome {
    population()
        .iter()
        .find(|g| g.accession == acc)
        .unwrap_or_else(|| panic!("no genome {acc}"))
}

fn hand_s1() -> Snapshot {
    read_snapshot(&m4("S1.tsv")).unwrap()
}

fn hand_s2() -> Snapshot {
    read_snapshot(&m4("S2.tsv")).unwrap()
}

/// The `load` closure of `build`: profiles from memory, no files.
fn load(acc: &str) -> Result<Profile, NameError> {
    Ok(genome(acc).profile.clone())
}

/// `build` with no limit on the profiles in memory, then the founder table
/// and the records as text.
fn run(
    previous: Option<(FounderTable, Vec<PublicGenome>)>,
    snapshots: &[Snapshot],
    threads: usize,
) -> (FounderTable, Vec<Record>, String, Vec<String>) {
    let res = Resources {
        threads,
        max_profiles: None,
    };
    let (table, records, text, lines, _) = run_with(previous, snapshots, res);
    (table, records, text, lines)
}

/// `build` with `res`, then the founder table and the records as text, and
/// the number of profiles that the build read.
fn run_with(
    previous: Option<(FounderTable, Vec<PublicGenome>)>,
    snapshots: &[Snapshot],
    res: Resources,
) -> (FounderTable, Vec<Record>, String, Vec<String>, usize) {
    let reads = AtomicUsize::new(0);
    let counted = |acc: &str| {
        reads.fetch_add(1, Ordering::Relaxed);
        load(acc)
    };
    let (table, records) = build(SPECIES, previous, snapshots, &counted, res).unwrap();
    let text = founder_table_text(&table);
    let lines = records.iter().map(record_json).collect();
    (table, records, text, lines, reads.into_inner())
}

/// Profile reads of a build that names `m` genomes after `p` earlier ones with
/// at most `limit` profiles in memory (SPEC 7.9), written out again here:
/// blocks of `limit - 1` genomes (all `m` without a limit); each new genome
/// is read once for the hash check and once in its block, and each block
/// reads every genome before it once.
fn expected_reads(m: usize, p: usize, limit: Option<usize>) -> usize {
    let b = limit.map_or(m.max(1), |l| l - 1);
    let starts = (0..m).step_by(b);
    2 * m + starts.map(|start| p + start).sum::<usize>()
}

/// Rows of a founder table text: every line after the column line.
fn table_rows(text: &str) -> Vec<&str> {
    text.lines()
        .skip_while(|l| l.starts_with('#'))
        .skip(1)
        .collect()
}

/// A fresh file path under the cargo test temporary folder.
fn temp_path(name: &str) -> PathBuf {
    static N: AtomicUsize = AtomicUsize::new(0);
    let d = Path::new(env!("CARGO_TARGET_TMPDIR")).join("prop_name");
    std::fs::create_dir_all(&d).unwrap();
    d.join(format!(
        "{name}.{}.{}",
        std::process::id(),
        N.fetch_add(1, Ordering::Relaxed)
    ))
}

/// Write a founder table in its file layout and read it back.
fn through_file(t: &FounderTable) -> FounderTable {
    let p = temp_path("table.tsv");
    write_founder_table(&p, t).unwrap();
    let back = read_founder_table(&p).unwrap();
    std::fs::remove_file(&p).unwrap();
    back
}

/// The table and the records of a first run, written to files and read back
/// as `build --previous` and `--previous-records` read them.
fn previous_of(table: &FounderTable, lines: &[String]) -> (FounderTable, Vec<PublicGenome>) {
    let t = through_file(table);
    let p = temp_path("records.jsonl");
    let text: String = lines.iter().map(|l| format!("{l}\n")).collect();
    std::fs::write(&p, text).unwrap();
    let g = read_public_records(std::slice::from_ref(&p), &t).unwrap();
    std::fs::remove_file(&p).unwrap();
    (t, g)
}

/// Rule 3 for one split: build snapshots[..k], write the table and the
/// records, read them back, add snapshots[k..]; the table must equal the full
/// replay and the records of the two runs together must equal the records of
/// the full replay.
fn check_incremental(snapshots: &[Snapshot], k: usize, full: &(String, Vec<String>)) {
    let (first, _, _, first_records) = run(None, &snapshots[..k], 1);
    let prev = previous_of(&first, &first_records);
    let (_, _, text, rest_records) = run(Some(prev), &snapshots[k..], 1);
    assert_eq!(
        text, full.0,
        "split at {k}: founder table differs from replay"
    );
    let joined: Vec<String> = first_records.into_iter().chain(rest_records).collect();
    assert_eq!(joined, full.1, "split at {k}: records differ from replay");
}

// ---------------------------------------------------------------------------
// The hand-built set (first test of the ticket).

#[test]
fn rule3_incremental_equals_replay_on_hand_built_set() {
    let snaps = [hand_s1(), hand_s2()];
    let (_, _, text, records) = run(None, &snaps, 1);
    check_incremental(&snaps, 1, &(text, records));
}

/// The extra genomes spread over the ladder as the comment on `EXTRA` says:
/// unfiltered `d` is the total size of the groups that differ.
#[test]
fn extra_genome_distances() {
    let pairs = [
        ("X03", "X05", 1),
        ("X03", "X07", 2),
        ("X04", "X05", 4),
        ("X02", "X11", 4),
        ("X01", "X08", 6),
        ("X01", "X03", 28),
        ("X01", "X10", 40),
        ("X12", "A", 150),
        ("X12", "X01", 270),
        ("X04", "X14", 0),
    ];
    for (a, b, d) in pairs {
        let (a, b) = (format!("TEST_{a}.1"), format!("TEST_{b}.1"));
        assert_eq!(compare(&a, &b).unfiltered.d, d, "{a}-{b}");
    }
    assert!(
        !passes("TEST_X12.1", "TEST_X01.1", 250),
        "X12-X01 fails at 250"
    );
}

// ---------------------------------------------------------------------------
// Random scenarios.

/// Snapshot IDs, cut-off date and the date pool of the random scenarios.
const CUTOFF: &str = "2020-12-31";
const DATES: [&str; 5] = [
    "2020-01-01",
    "2020-01-02",
    "2020-01-03",
    "2020-02-01",
    "2020-03-01",
];

/// A scenario: some genomes of the population, each with its snapshot and
/// its date, and the number of snapshots.
#[derive(Debug, Clone)]
struct Scenario {
    snapshots: usize,
    /// (index into the population, snapshot, index into DATES).
    genomes: Vec<(usize, usize, usize)>,
}

/// Scenarios with `min` to `max` genomes of the population (at most 24), in 1
/// to 4 snapshots.
fn scenario(min: usize, max: usize) -> impl Strategy<Value = Scenario> {
    let all: Vec<usize> = (0..HAND_BUILT.len() + EXTRA.len()).collect();
    (1usize..=4, prop::sample::subsequence(all, min..=max)).prop_flat_map(|(n, chosen)| {
        let k = chosen.len();
        prop::collection::vec((0..n, 0..DATES.len()), k).prop_map(move |sd| Scenario {
            snapshots: n,
            genomes: chosen
                .iter()
                .zip(sd)
                .map(|(&g, (snap, date))| (g, snap, date))
                .collect(),
        })
    })
}

/// The snapshot lists of a scenario. Rows are in population order; `rows`
/// shuffles them when given a generator.
fn snapshots_of(s: &Scenario, mut rows: Option<&mut Rng>) -> Vec<Snapshot> {
    let pop = population();
    (0..s.snapshots)
        .map(|i| {
            let mut genomes: Vec<SnapshotGenome> = s
                .genomes
                .iter()
                .filter(|(_, snap, _)| *snap == i)
                .map(|&(g, _, date)| SnapshotGenome {
                    accession: pop[g].accession.clone(),
                    first_public_date: DATES[date].to_string(),
                    profile_hash: pop[g].hash.clone(),
                    read_platform: "illumina".to_string(),
                })
                .collect();
            if let Some(r) = rows.as_deref_mut() {
                r.shuffle(&mut genomes);
            }
            Snapshot {
                spec_version: SPEC_VERSION.to_string(),
                species: SPECIES.to_string(),
                snapshot_id: format!("P{}", i + 1),
                cutoff_date: CUTOFF.to_string(),
                genomes,
            }
        })
        .collect()
}

/// Filtered comparisons between two genomes, computed once per test run.
fn compare(a: &str, b: &str) -> FilteredComparison {
    static CACHE: OnceLock<Mutex<HashMap<(String, String), FilteredComparison>>> = OnceLock::new();
    let cache = CACHE.get_or_init(Default::default);
    let key = (a.to_string(), b.to_string());
    if let Some(c) = cache.lock().unwrap().get(&key) {
        return *c;
    }
    let c = filtered_distance(
        &genome(a).profile,
        &genome(b).profile,
        &FilterParams::default(),
    )
    .unwrap();
    cache.lock().unwrap().insert(key, c);
    c
}

/// The pass rule of SPEC 7.3 step 2, written out again here: filtered d <= t
/// and unfiltered n at least 90% of the smaller profile.
fn passes(g: &str, f: &str, t: u64) -> bool {
    let c = compare(g, f);
    let smaller = genome(g)
        .profile
        .sites()
        .len()
        .min(genome(f).profile.sites().len()) as u64;
    c.filtered.d <= t && 10 * c.unfiltered.n >= 9 * smaller
}

/// Rules 5, 6 and 7 on one finished build.
fn check_records(table: &FounderTable, records: &[Record]) {
    let snap_index = |id: &str| table.snapshots.iter().position(|s| s == id).unwrap();
    let key =
        |snap: &str, date: &str, acc: &str| (snap_index(snap), date.to_string(), acc.to_string());
    let rows: BTreeMap<&str, usize> = table
        .rows
        .iter()
        .enumerate()
        .map(|(i, r)| (r.accession.as_str(), i))
        .collect();
    for w in table.rows.windows(2) {
        let a = key(&w[0].snapshot_id, &w[0].first_public_date, &w[0].accession);
        let b = key(&w[1].snapshot_id, &w[1].first_public_date, &w[1].accession);
        assert!(a < b, "founder rows out of order-key order");
    }
    for r in records {
        let g = r.accession.as_str();
        let gkey = key(
            &r.snapshot_id,
            r.first_public_date.as_deref().expect("public record"),
            g,
        );
        assert_eq!(r.levels.len(), LADDER.len());
        let f: Vec<&str> = r.levels.iter().map(|l| l.founder.as_str()).collect();

        // Rule 5, nesting: the founder at level i + 1 has, at level i, the same
        // founder as the genome.
        for i in 0..LADDER.len() - 1 {
            let row = &table.rows[rows[f[i + 1]]];
            assert_eq!(
                row.founders[i],
                f[i],
                "{g}: level {} does not nest",
                LADDER[i + 1]
            );
        }
        // The founder columns of the genome's own row agree with its record.
        if let Some(&ri) = rows.get(g) {
            assert_eq!(
                table.rows[ri].founders.to_vec(),
                f,
                "{g}: row and record differ"
            );
        }

        // Rule 6, leader property. The candidates at level i are the founders of
        // that level, earlier in the order than the genome, whose founder at
        // level i - 1 is the genome's. Scan them in order.
        for (i, &t) in LADDER.iter().enumerate() {
            let candidates: Vec<&str> = table
                .rows
                .iter()
                .filter(|c| c.founds_at <= i)
                .filter(|c| key(&c.snapshot_id, &c.first_public_date, &c.accession) < gkey)
                .filter(|c| i == 0 || c.founders[i - 1] == f[i - 1])
                .map(|c| c.accession.as_str())
                .collect();
            if f[i] == g {
                // The genome founds here: every candidate fails.
                for c in &candidates {
                    assert!(!passes(g, c, t), "{g} founds at {t} but passes {c}");
                }
            } else {
                let chosen = candidates
                    .iter()
                    .position(|c| *c == f[i])
                    .unwrap_or_else(|| panic!("{g}: founder {} at {t} is not a candidate", f[i]));
                for c in &candidates[..chosen] {
                    assert!(!passes(g, c, t), "{g} at {t}: earlier candidate {c} passes");
                }
                assert!(passes(g, f[i], t), "{g} at {t}: founder {} fails", f[i]);
            }
        }

        // The anchors (SPEC 7.4): the 3 nearest founders compared while naming,
        // by filtered d, then by order key. Compared: the candidates up to and
        // including the chosen one at each level, or all candidates where the
        // genome founds. Written out again here from the candidate scan above.
        let mut compared: Vec<&str> = Vec::new();
        for i in 0..LADDER.len() {
            let candidates: Vec<&str> = table
                .rows
                .iter()
                .filter(|c| c.founds_at <= i)
                .filter(|c| key(&c.snapshot_id, &c.first_public_date, &c.accession) < gkey)
                .filter(|c| i == 0 || c.founders[i - 1] == f[i - 1])
                .map(|c| c.accession.as_str())
                .collect();
            let upto = match candidates.iter().position(|c| *c == f[i]) {
                Some(p) => p + 1,
                None => candidates.len(),
            };
            for c in &candidates[..upto] {
                if !compared.contains(c) {
                    compared.push(c);
                }
            }
        }
        let row_key = |a: &str| {
            let row = &table.rows[rows[a]];
            key(&row.snapshot_id, &row.first_public_date, &row.accession)
        };
        compared.sort_by_key(|c| (compare(g, c).filtered.d, row_key(c)));
        compared.truncate(3);
        let anchors: Vec<&str> = r.anchors.iter().map(|a| a.accession.as_str()).collect();
        assert_eq!(anchors, compared, "{g}: anchors");

        // Rule 7: every d and n equals filtered_distance on the two profiles.
        let same = |what: &str, c: &FilteredComparison, other: &str| {
            let want = compare(g, other);
            assert_eq!(
                (c.unfiltered, c.filtered),
                (want.unfiltered, want.filtered),
                "{g}: {what} {other}"
            );
        };
        for l in &r.levels {
            same("level", &l.comparison, &l.founder);
            assert_eq!(l.founder_profile_hash, genome(&l.founder).hash);
        }
        for a in &r.anchors {
            same("anchor", &a.comparison, &a.accession);
            assert_eq!(a.profile_hash, genome(&a.accession).hash);
        }

        // Genomes within t (issue 64): every genome earlier in the order
        // than this one, founder or not, that passes at t, in order-key order,
        // with its founder at the level. A plain scan over all the records,
        // sorted here by the order key.
        let mut earlier: Vec<&Record> = records
            .iter()
            .filter(|e| {
                key(
                    &e.snapshot_id,
                    e.first_public_date.as_deref().unwrap(),
                    &e.accession,
                ) < gkey
            })
            .collect();
        earlier.sort_by_key(|e| {
            key(
                &e.snapshot_id,
                e.first_public_date.as_deref().unwrap(),
                &e.accession,
            )
        });
        for (i, &t) in LADDER.iter().enumerate() {
            let want: Vec<(&str, &str)> = earlier
                .iter()
                .filter(|e| passes(g, &e.accession, t))
                .map(|e| (e.accession.as_str(), e.levels[i].founder.as_str()))
                .collect();
            let got: Vec<(&str, &str)> = r.levels[i]
                .within_t
                .iter()
                .map(|w| (w.accession.as_str(), w.founder.as_str()))
                .collect();
            assert_eq!(got, want, "{g}: within_t at {t}");
            for w in &r.levels[i].within_t {
                same("within_t", &w.comparison, &w.accession);
                assert_eq!(w.profile_hash, genome(&w.accession).hash);
            }
        }
    }
}

/// One join of the chaining report: (t, cluster a, cluster b, links, genomes
/// of a in the links, genomes of b, bridge).
type JoinKey = (u64, String, String, usize, usize, usize, bool);

/// The merged view (issue 64) from records written to a file in the given
/// order, as (t, founder, group) rows, and its joins.
fn merged_rows(
    table: &FounderTable,
    lines: &[&String],
) -> (Vec<(u64, String, String)>, Vec<JoinKey>) {
    let p = temp_path("records.jsonl");
    let text: String = lines.iter().map(|l| format!("{l}\n")).collect();
    std::fs::write(&p, text).unwrap();
    let links = read_record_links(&p).unwrap();
    std::fs::remove_file(&p).unwrap();
    let m = merge(table.clone(), &links).unwrap();
    // Chaining report: every founder of the level is in one group, every
    // record is counted once per level, and a join has at least one link.
    for &t in &LADDER {
        let groups: Vec<_> = m.groups.iter().filter(|g| g.t == t).collect();
        let founders = m.view.iter().filter(|r| r.t == t).count();
        assert_eq!(groups.iter().map(|g| g.clusters).sum::<usize>(), founders);
        assert_eq!(groups.iter().map(|g| g.genomes).sum::<usize>(), lines.len());
        for g in &groups {
            assert!(g.longest_chain < g.clusters, "chain longer than the group");
        }
    }
    assert!(m
        .joins
        .iter()
        .all(|j| j.links >= 1 && j.number_a < j.number_b));
    let joins = m
        .joins
        .iter()
        .map(|j| {
            (
                j.t,
                j.cluster_a.clone(),
                j.cluster_b.clone(),
                j.links,
                j.genomes_a,
                j.genomes_b,
                j.bridge(),
            )
        })
        .collect();
    let view = m
        .view
        .into_iter()
        .map(|r| (r.t, r.founder, r.group))
        .collect();
    (view, joins)
}

/// With every record given, no pair within t is in two groups (issue 64):
/// the later genome of a pair lists the earlier one.
fn check_no_split(view: &[(u64, String, String)], records: &[Record]) {
    for (i, &t) in LADDER.iter().enumerate() {
        let group = |f: &str| {
            view.iter()
                .find(|(vt, vf, _)| *vt == t && vf == f)
                .map(|(_, _, g)| g.clone())
                .unwrap()
        };
        for a in records {
            for b in records {
                if a.accession < b.accession && passes(&a.accession, &b.accession, t) {
                    assert_eq!(
                        group(&a.levels[i].founder),
                        group(&b.levels[i].founder),
                        "{} and {} within {t} are in two groups",
                        a.accession,
                        b.accession
                    );
                }
            }
        }
    }
}

/// The merged view written out again: at each level, the founders of the level
/// are nodes, each genome within t in a record is an edge from the record's
/// own founder to that genome's founder, and a group is a connected component
/// named by its earliest founder.
/// Components by repeated relaxation (slow, plain). The joins: for each pair
/// of two different clusters, the distinct pairs of genomes that a record
/// lists across them, and the distinct genomes on each side; a bridge when a
/// side has one genome. Clusters are ordered by their row in the table.
fn merged_plain(
    table: &FounderTable,
    records: &[Record],
) -> (Vec<(u64, String, String)>, Vec<JoinKey>) {
    let mut out = Vec::new();
    let mut joins_out = Vec::new();
    let row = |a: &str| table.rows.iter().position(|r| r.accession == a).unwrap();
    for (i, &t) in LADDER.iter().enumerate() {
        let nodes: Vec<&str> = table
            .rows
            .iter()
            .filter(|r| r.founds_at <= i)
            .map(|r| r.accession.as_str())
            .collect();
        let mut edges: Vec<(&str, &str)> = Vec::new();
        // (row a, row b) -> (genome pairs, genomes of a, genomes of b).
        type Sides<'a> = (Vec<(&'a str, &'a str)>, Vec<&'a str>, Vec<&'a str>);
        let mut joins: std::collections::BTreeMap<(usize, usize), Sides> = Default::default();
        for r in records {
            let l = &r.levels[i];
            for w in &l.within_t {
                edges.push((l.founder.as_str(), w.founder.as_str()));
                let (ra, rb) = (row(&l.founder), row(&w.founder));
                if ra == rb {
                    continue;
                }
                let j = joins.entry((ra.min(rb), ra.max(rb))).or_default();
                let (x, y) = (r.accession.as_str(), w.accession.as_str());
                if !j.0.contains(&(x.min(y), x.max(y))) {
                    j.0.push((x.min(y), x.max(y)));
                }
                let (own, other) = if ra < rb {
                    (&mut j.1, &mut j.2)
                } else {
                    (&mut j.2, &mut j.1)
                };
                if !own.contains(&x) {
                    own.push(x);
                }
                if !other.contains(&y) {
                    other.push(y);
                }
            }
        }
        for ((a, b), (pairs, ga, gb)) in joins {
            joins_out.push((
                t,
                table.rows[a].accession.clone(),
                table.rows[b].accession.clone(),
                pairs.len(),
                ga.len(),
                gb.len(),
                ga.len() == 1 || gb.len() == 1,
            ));
        }
        // group[k]: index in `nodes` of the earliest node known to be linked.
        let at = |a: &str| nodes.iter().position(|n| *n == a).unwrap();
        let mut group: Vec<usize> = (0..nodes.len()).collect();
        loop {
            let mut changed = false;
            for &(a, b) in &edges {
                let (x, y) = (at(a), at(b));
                let m = group[x].min(group[y]);
                for k in [x, y] {
                    if group[k] != m {
                        group[k] = m;
                        changed = true;
                    }
                }
                // Carry a lowered group to every node that held the old one.
                for k in 0..nodes.len() {
                    if group[group[k]] < group[k] {
                        group[k] = group[group[k]];
                        changed = true;
                    }
                }
            }
            if !changed {
                break;
            }
        }
        for (k, n) in nodes.iter().enumerate() {
            out.push((t, n.to_string(), nodes[group[k]].to_string()));
        }
    }
    (out, joins_out)
}

/// Rule 1 runs 25 cases x 4 workers x 10 orders = 1,000 shuffled orders. One
/// filtered `d` of two 60 kb test genomes takes a few ms, so each case uses 4
/// to 10 genomes and runs its orders on 4 threads, to stay near 60 s in
/// release. Each order is still one whole single-threaded `build`.
const ORDER_CASES: u32 = 25;
const ORDER_WORKERS: u64 = 4;
const ORDERS_PER_WORKER: usize = 10;

proptest! {
    #![proptest_config(ProptestConfig {
        cases: ORDER_CASES,
        failure_persistence: None,
        max_shrink_iters: 64,
        ..ProptestConfig::default()
    })]

    /// Rule 1: the row order of the snapshot lists never reaches the output.
    #[test]
    fn rule1_input_order(s in scenario(4, 10), seed in any::<u64>()) {
        let (_, _, text, records) = run(None, &snapshots_of(&s, None), 1);
        std::thread::scope(|scope| {
            for w in 0..ORDER_WORKERS {
                let (s, text, records) = (&s, &text, &records);
                scope.spawn(move || {
                    let mut rng = Rng(seed ^ w.wrapping_mul(0x0123_4567_89AB_CDEF));
                    for _ in 0..ORDERS_PER_WORKER {
                        let (_, _, t, r) = run(None, &snapshots_of(s, Some(&mut rng)), 1);
                        assert_eq!(&t, text, "founder table depends on row order: {s:?}");
                        assert_eq!(&r, records, "records depend on row order: {s:?}");
                    }
                });
            }
        });
    }
}

proptest! {
    #![proptest_config(ProptestConfig {
        cases: 12,
        failure_persistence: None,
        max_shrink_iters: 64,
        ..ProptestConfig::default()
    })]

    /// Rules 2 and 3 at every split point of the snapshot sequence.
    #[test]
    fn rules2_3_growth_and_incremental(s in scenario(8, 24)) {
        let snaps = snapshots_of(&s, None);
        let (_, _, text, records) = run(None, &snaps, 1);
        let full = (text, records);
        for k in 1..snaps.len() {
            // Rule 2: the earlier run's records and rows are a prefix of the
            // later run's, byte for byte.
            let (_, _, t, r) = run(None, &snaps[..k], 1);
            prop_assert_eq!(&full.1[..r.len()], &r[..]);
            let (early, late) = (table_rows(&t), table_rows(&full.0));
            prop_assert_eq!(&late[..early.len()], &early[..]);
            // Rule 3.
            check_incremental(&snaps, k, &full);
        }
    }

    /// Rules 5, 6, 7 on the full build, and rule 11: 8 threads give the bytes
    /// of 1 thread.
    #[test]
    fn rules5_6_7_11_records(s in scenario(12, 24), seed in any::<u64>()) {
        let snaps = snapshots_of(&s, None);
        let (table, records, text, lines) = run(None, &snaps, 1);
        check_records(&table, &records);
        // The merged view: equal to the plain components, and the same for the
        // records in reverse and in a seeded shuffle.
        let forward: Vec<&String> = lines.iter().collect();
        let view = merged_rows(&table, &forward);
        // The view, and every join with its links, genomes per side and
        // bridge flag, equal the plain second implementation.
        prop_assert_eq!(&view, &merged_plain(&table, &records));
        let view = view.0;
        check_no_split(&view, &records);
        let mut order = forward.clone();
        order.reverse();
        prop_assert_eq!(&merged_rows(&table, &order).0, &view);
        Rng(seed).shuffle(&mut order);
        prop_assert_eq!(&merged_rows(&table, &order).0, &view);
        let (_, _, t8, l8) = run(None, &snaps, 8);
        prop_assert_eq!(t8, text);
        prop_assert_eq!(l8, lines);
    }
}

proptest! {
    #![proptest_config(ProptestConfig {
        cases: 8,
        failure_persistence: None,
        max_shrink_iters: 64,
        ..ProptestConfig::default()
    })]

    /// Issue 71: a limit on the profiles in memory never changes the output.
    /// The smallest limit (2), a drawn limit, and a limit above the number of
    /// genomes, each with 1 and 8 threads, give the bytes of a build without a
    /// limit. A run from the previous table at a drawn split point, under a
    /// limit, gives the table of one run, and the records of the two runs
    /// together are the records of one run. Each build reads the number of
    /// profiles that SPEC 7.9 gives.
    #[test]
    fn issue71_memory_limit_keeps_bytes(
        s in scenario(4, 24),
        limit in 3usize..12,
        split in any::<prop::sample::Index>(),
    ) {
        let snaps = snapshots_of(&s, None);
        let m = s.genomes.len();
        let (_, _, text, lines) = run(None, &snaps, 1);
        for max_profiles in [Some(2), Some(limit), Some(m + 1), None] {
            for threads in [1, 8] {
                let res = Resources { threads, max_profiles };
                let (_, _, t, l, reads) = run_with(None, &snaps, res);
                prop_assert_eq!(&t, &text, "founder table, {:?}", res);
                prop_assert_eq!(&l, &lines, "records, {:?}", res);
                prop_assert_eq!(reads, expected_reads(m, 0, max_profiles), "reads, {:?}", res);
            }
        }
        if snaps.len() > 1 {
            let k = 1 + split.index(snaps.len() - 1);
            for max_profiles in [Some(2), Some(limit)] {
                let first_res = Resources { threads: 8, max_profiles };
                let (first, _, _, first_lines, _) = run_with(None, &snaps[..k], first_res);
                let prev = previous_of(&first, &first_lines);
                let p = prev.1.len();
                let res = Resources { threads: 1, max_profiles };
                let (_, _, t, rest, reads) = run_with(Some(prev), &snaps[k..], res);
                prop_assert_eq!(&t, &text, "table after a split at {}, {:?}", k, res);
                let joined: Vec<String> = first_lines.into_iter().chain(rest).collect();
                prop_assert_eq!(&joined, &lines, "records of two runs, split at {}", k);
                prop_assert_eq!(reads, expected_reads(m - p, p, max_profiles), "reads, {:?}", res);
            }
        }
    }
}

// ---------------------------------------------------------------------------
// Issue 85: the mixture flag (spec issue 81 rules 8 and 9).

/// A build with the genomes of `mixed` flagged; the table text and the records.
fn run_flagged(snapshots: &[Snapshot], mixed: &BTreeSet<String>) -> (FounderTable, Vec<Record>) {
    let res = Resources {
        threads: 1,
        max_profiles: None,
    };
    build_flagged(SPECIES, None, snapshots, mixed, &load, res).unwrap()
}

/// The merged view (t, founder, group) of records, through their text.
fn view_of(table: &FounderTable, records: &[Record]) -> Vec<(u64, String, String)> {
    let p = temp_path("records.jsonl");
    let text: String = records.iter().map(|r| record_json(r) + "\n").collect();
    std::fs::write(&p, text).unwrap();
    let links = read_record_links(&p).unwrap();
    std::fs::remove_file(&p).unwrap();
    merge(table.clone(), &links)
        .unwrap()
        .view
        .into_iter()
        .map(|r| (r.t, r.founder, r.group))
        .collect()
}

fn labels_of(records: &[Record]) -> Vec<(String, String)> {
    records
        .iter()
        .map(|r| (r.accession.clone(), r.label.clone()))
        .collect()
}

/// The scenario without the genome at `pick` (an index into `s.genomes`).
fn without(s: &Scenario, pick: usize) -> Scenario {
    let mut out = s.clone();
    out.genomes.remove(pick);
    out
}

/// The genome bridges nothing: every link with it at one end, in its own list
/// or in another's, is inside one cluster. (Called on a build without flags,
/// so every record has a founder at every level.)
fn bridges_nothing(acc: &str, records: &[Record]) -> bool {
    let founder_of = |a: &str, i: usize| {
        records
            .iter()
            .find(|r| r.accession == a)
            .map(|r| r.levels[i].founder.clone())
            .unwrap()
    };
    records.iter().all(|r| {
        r.levels.iter().enumerate().all(|(i, l)| {
            l.within_t.iter().all(|w| {
                (r.accession != acc && w.accession != acc)
                    || founder_of(&w.accession, i) == l.founder
            })
        })
    })
}

proptest! {
    #![proptest_config(ProptestConfig {
        cases: 12,
        failure_persistence: None,
        max_shrink_iters: 64,
        ..ProptestConfig::default()
    })]

    /// Rule 8: a flagged genome founds nothing, and every other label, the
    /// founder table and the merged view are those of the build without it.
    #[test]
    fn rule8_flagged_genome_never_founds_or_bridges(
        s in scenario(4, 16),
        pick in any::<prop::sample::Index>(),
    ) {
        let k = pick.index(s.genomes.len());
        let acc = population()[s.genomes[k].0].accession.clone();
        let mixed: BTreeSet<String> = [acc.clone()].into();
        let snaps = snapshots_of(&s, None);
        let (table, records) = run_flagged(&snaps, &mixed);
        let (table0, records0, text0, _) = run(None, &snapshots_of(&without(&s, k), None), 1);
        let (_, plain, _, _) = run(None, &snaps, 1);
        prop_assert_eq!(founder_table_text(&table), text0);
        prop_assert!(table.rows.iter().all(|r| r.accession != acc));
        let mut others = labels_of(&records);
        others.retain(|(a, _)| *a != acc);
        prop_assert_eq!(others, labels_of(&records0));
        // Its record: the flag; the founders of the build without the flag up
        // to the level where it founds there, none (empty) from that level on;
        // and the lists of that build at all 8 levels (Ant, 2026-12-14).
        let r = records.iter().find(|r| r.accession == acc).unwrap();
        let p = plain.iter().find(|r| r.accession == acc).unwrap();
        prop_assert!(r.mixed);
        prop_assert!(record_json(r).contains("\"flags\":[\"mixed\"],"));
        let joined = p
            .levels
            .iter()
            .position(|l| l.founder == acc)
            .unwrap_or(LADDER.len());
        prop_assert_eq!(r.levels.len(), LADDER.len());
        for (i, (a, b)) in r.levels.iter().zip(&p.levels).enumerate() {
            if i < joined {
                prop_assert_eq!(&a.founder, &b.founder);
            } else {
                prop_assert_eq!(a.founder.as_str(), "");
            }
            prop_assert_eq!(&a.within_t, &b.within_t);
        }
        // Every entry of the flagged genome in a list carries the flag.
        for x in &records {
            for l in &x.levels {
                for w in &l.within_t {
                    prop_assert_eq!(w.mixed, w.accession == acc);
                }
            }
        }
        if joined == LADDER.len() {
            prop_assert_eq!(&r.label, &p.label);
        } else {
            prop_assert!(p.label.starts_with(&r.label), "{} {}", r.label, p.label);
        }
        // No join through it: the view of the build without it.
        prop_assert_eq!(view_of(&table, &records), view_of(&table0, &records0));
    }

    /// Rule 9: flagging a genome that founds nothing and bridges nothing gives
    /// byte-identical labels for every genome, the same founder table and the
    /// same merged view.
    #[test]
    fn rule9_flag_changes_no_other_label(s in scenario(6, 16), seed in any::<u64>()) {
        let snaps = snapshots_of(&s, None);
        let (table, records, text, _) = run(None, &snaps, 1);
        let founders: BTreeSet<&str> = table.rows.iter().map(|r| r.accession.as_str()).collect();
        let mut quiet: Vec<&str> = records
            .iter()
            .map(|r| r.accession.as_str())
            .filter(|a| !founders.contains(a) && bridges_nothing(a, &records))
            .collect();
        prop_assume!(!quiet.is_empty());
        Rng(seed).shuffle(&mut quiet);
        let mixed: BTreeSet<String> = [quiet[0].to_string()].into();
        let (table1, records1) = run_flagged(&snaps, &mixed);
        prop_assert_eq!(founder_table_text(&table1), text);
        prop_assert_eq!(labels_of(&records1), labels_of(&records));
        prop_assert_eq!(view_of(&table1, &records1), view_of(&table, &records));
        // Only the flag differs in the records.
        for (a, b) in records1.iter().zip(&records) {
            let mut a = a.clone();
            prop_assert_eq!(a.mixed, a.accession == quiet[0]);
            a.mixed = false;
            for l in &mut a.levels {
                for w in &mut l.within_t {
                    prop_assert_eq!(w.mixed, w.accession == quiet[0]);
                    w.mixed = false;
                }
            }
            prop_assert_eq!(&a, b);
        }
    }
}
