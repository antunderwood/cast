//! Issue 71: `cast name build` and `cast name assign` with a fixed number of
//! profiles in memory (`--max-profiles-in-memory N`).
//!
//! Inputs: the 10 hand-built public genomes and the 7 private isolates of
//! tests/test-files/m4/. Checks:
//!
//! - build: for every limit from the smallest (2) to more than the run holds,
//!   with 1 and 8 threads, the founder table and the records are the bytes of
//!   tests/expected/m4/, and so is the merged view of those records. The same
//!   holds when S2 is added to the table of S1 with `--previous` under a limit.
//! - assign: the records of the 7 private isolates are the same bytes for every
//!   limit and thread count, and the counter moves in the same way.
//! - a limit under 2 is refused, by the command line and by the library.
//! - memory, counted in bytes by a counting allocator in this test binary: with
//!   a limit of N profiles and 1 thread, a build holds at most N profiles plus
//!   the working memory of one comparison. Without a limit it holds all 10. The
//!   number of profile reads is the count that SPEC 7.9 gives.
//!
//! Every test of this file takes one lock, so the tests run one at a time and
//! the allocator counts one build only.
//!
//! Run: cargo test --release --test name_memory

use cast::name::{build, read_snapshot, NameError, Resources, MIN_PROFILES_IN_MEMORY};
use cast::{filtered_distance, FilterParams, Profile, Site, SitePosition};
use std::alloc::{GlobalAlloc, Layout, System};
use std::collections::BTreeMap;
use std::fs;
use std::path::{Path, PathBuf};
use std::process::{Command, Output};
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::{Mutex, MutexGuard, OnceLock};

const ROOT: &str = env!("CARGO_MANIFEST_DIR");
const PUBLIC: [&str; 10] = ["A", "B", "C", "D", "E", "F", "G", "H", "I", "J"];
const PRIVATE: [&str; 7] = ["K", "L", "M", "N", "O", "Q", "R"];

// ---------------------------------------------------------------------------
// A counting allocator: the bytes in use now, and the most in use since the
// last reset.

struct Counting;

static LIVE: AtomicUsize = AtomicUsize::new(0);
static PEAK: AtomicUsize = AtomicUsize::new(0);

fn grow(by: usize) {
    let now = LIVE.fetch_add(by, Ordering::SeqCst) + by;
    PEAK.fetch_max(now, Ordering::SeqCst);
}

unsafe impl GlobalAlloc for Counting {
    unsafe fn alloc(&self, layout: Layout) -> *mut u8 {
        let p = System.alloc(layout);
        if !p.is_null() {
            grow(layout.size());
        }
        p
    }
    unsafe fn alloc_zeroed(&self, layout: Layout) -> *mut u8 {
        let p = System.alloc_zeroed(layout);
        if !p.is_null() {
            grow(layout.size());
        }
        p
    }
    unsafe fn dealloc(&self, ptr: *mut u8, layout: Layout) {
        System.dealloc(ptr, layout);
        LIVE.fetch_sub(layout.size(), Ordering::SeqCst);
    }
    unsafe fn realloc(&self, ptr: *mut u8, layout: Layout, new_size: usize) -> *mut u8 {
        let p = System.realloc(ptr, layout, new_size);
        if !p.is_null() {
            if new_size >= layout.size() {
                grow(new_size - layout.size());
            } else {
                LIVE.fetch_sub(layout.size() - new_size, Ordering::SeqCst);
            }
        }
        p
    }
}

#[global_allocator]
static ALLOCATOR: Counting = Counting;

/// Start a new peak count; returns the bytes in use now.
fn reset_peak() -> usize {
    let now = LIVE.load(Ordering::SeqCst);
    PEAK.store(now, Ordering::SeqCst);
    now
}

/// The most bytes in use since `reset_peak` returned `base`, above `base`.
fn peak_above(base: usize) -> usize {
    PEAK.load(Ordering::SeqCst).saturating_sub(base)
}

/// One test at a time (see the module comment).
fn one_at_a_time() -> MutexGuard<'static, ()> {
    static LOCK: Mutex<()> = Mutex::new(());
    LOCK.lock().unwrap_or_else(|e| e.into_inner())
}

// ---------------------------------------------------------------------------
// Files and the command line.

fn m4(name: &str) -> PathBuf {
    Path::new(ROOT).join("tests/test-files/m4").join(name)
}

fn expected(name: &str) -> String {
    read(&Path::new(ROOT).join("tests/expected/m4").join(name))
}

fn out_dir(test: &str) -> PathBuf {
    let d = Path::new(env!("CARGO_TARGET_TMPDIR"))
        .join("name_memory")
        .join(test);
    let _ = fs::remove_dir_all(&d);
    fs::create_dir_all(&d).unwrap();
    d
}

fn run(args: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_cast"))
        .args(args)
        .output()
        .expect("run cast")
}

fn cast(args: &[&str]) -> String {
    let out = run(args);
    assert!(
        out.status.success(),
        "cast {:?} failed: {}",
        args,
        String::from_utf8_lossy(&out.stderr)
    );
    String::from_utf8(out.stdout).unwrap()
}

fn refused(args: &[&str], why: &str) {
    let out = run(args);
    assert!(!out.status.success(), "cast {args:?} must fail: {why}");
    let err = String::from_utf8_lossy(&out.stderr);
    assert!(err.contains(why), "stderr must say {why:?}: {err}");
}

fn s(p: &Path) -> &str {
    p.to_str().unwrap()
}

fn read(p: &Path) -> String {
    fs::read_to_string(p).unwrap_or_else(|e| panic!("{}: {e}", p.display()))
}

fn acc(g: &str) -> String {
    format!("TEST_{g}.1")
}

/// Profiles of the 10 public genomes (`TEST_X.1.castp`) and the 7 private
/// isolates (`PRIV_X.castp`), made once with `cast profile`, in two folders.
fn profiles() -> &'static (PathBuf, PathBuf) {
    static DIRS: OnceLock<(PathBuf, PathBuf)> = OnceLock::new();
    DIRS.get_or_init(|| {
        let public = out_dir("public");
        for g in PUBLIC {
            let fa = m4(&format!("TEST_{g}.fa.gz"));
            let out = public.join(format!("{}.castp", acc(g)));
            cast(&["profile", s(&fa), "-o", s(&out)]);
        }
        let private = out_dir("private");
        for g in PRIVATE {
            let fa = m4(&format!("PRIV_{g}.fa.gz"));
            let out = private.join(format!("PRIV_{g}.castp"));
            cast(&["profile", s(&fa), "-o", s(&out)]);
        }
        (public, private)
    })
}

/// `cast name build` with `extra` options; returns (table, records).
fn build_cli(
    test: &str,
    snapshots: &[&str],
    previous: Option<(&Path, &Path)>,
    extra: &[&str],
) -> (PathBuf, PathBuf) {
    let d = out_dir(test);
    let (table, records) = (d.join("table.tsv"), d.join("records.jsonl"));
    let snaps: Vec<PathBuf> = snapshots.iter().map(|n| m4(n)).collect();
    let mut args = vec!["name", "build", "--species", "TST", "--snapshots"];
    args.extend(snaps.iter().map(|p| s(p)));
    args.extend(["--profiles", s(&profiles().0), "-o", s(&table)]);
    args.extend(["--records", s(&records)]);
    if let Some((t, r)) = previous {
        args.extend(["--previous", s(t), "--previous-records", s(r)]);
    }
    args.extend(extra);
    cast(&args);
    (table, records)
}

/// Limits from the smallest to more than any run here holds.
const LIMITS: [&str; 7] = ["2", "3", "4", "6", "10", "11", "1000"];

// ---------------------------------------------------------------------------
// Tests.

#[test]
fn build_limits_give_the_same_bytes() {
    let _one = one_at_a_time();
    let (want_table, want_records) = (expected("founder_table.tsv"), expected("records.jsonl"));
    for limit in LIMITS {
        for threads in ["1", "8"] {
            let (t, r) = build_cli(
                &format!("build_{limit}_{threads}"),
                &["S1.tsv", "S2.tsv"],
                None,
                &["--max-profiles-in-memory", limit, "--threads", threads],
            );
            let what = format!("--max-profiles-in-memory {limit} --threads {threads}");
            assert_eq!(read(&t), want_table, "founder table, {what}");
            assert_eq!(read(&r), want_records, "records, {what}");
        }
    }
    // The merged view of records made under the smallest limit.
    let (t, r) = build_cli(
        "build_merged",
        &["S1.tsv", "S2.tsv"],
        None,
        &["--max-profiles-in-memory", "2"],
    );
    let view = out_dir("build_merged_view").join("merged.tsv");
    cast(&[
        "name",
        "merged",
        "--table",
        s(&t),
        "--records",
        s(&r),
        "-o",
        s(&view),
    ]);
    assert_eq!(read(&view), expected("merged_view.tsv"), "merged view");

    // S1, then S2 on top of its table: the table of one run, and the records
    // of the two runs together are those of one run.
    for limit in ["2", "3", "6"] {
        let (t1, r1) = build_cli(
            &format!("prev_s1_{limit}"),
            &["S1.tsv"],
            None,
            &["--max-profiles-in-memory", limit],
        );
        let (t2, r2) = build_cli(
            &format!("prev_s2_{limit}"),
            &["S2.tsv"],
            Some((&t1, &r1)),
            &["--max-profiles-in-memory", limit, "--threads", "8"],
        );
        assert_eq!(
            read(&t2),
            want_table,
            "table after --previous, limit {limit}"
        );
        assert_eq!(
            read(&r1) + &read(&r2),
            want_records,
            "records of two runs, limit {limit}"
        );
    }
}

/// `cast name assign` of K to R against the expected table and records, with
/// `extra` options and a fresh counter that holds 1. Returns the records and
/// the counter after the run.
fn assign_cli(test: &str, extra: &[&str]) -> (String, String) {
    let d = out_dir(test);
    let (table, records) = (d.join("table.tsv"), d.join("records.jsonl"));
    fs::write(&table, expected("founder_table.tsv")).unwrap();
    fs::write(&records, expected("records.jsonl")).unwrap();
    let counter = d.join("counter.txt");
    fs::write(&counter, "1\n").unwrap();
    let out = d.join("private.jsonl");
    let ps: Vec<PathBuf> = PRIVATE
        .iter()
        .map(|g| profiles().1.join(format!("PRIV_{g}.castp")))
        .collect();
    let mut args = vec!["name", "assign", "--table", s(&table), "--founders"];
    args.extend([s(&profiles().0), "--records", s(&records), "-o", s(&out)]);
    args.extend(["--lab", "LABX", "--counter", s(&counter)]);
    args.extend(extra);
    args.extend(ps.iter().map(|p| s(p)));
    cast(&args);
    (read(&out), read(&counter))
}

#[test]
fn assign_limits_give_the_same_bytes() {
    let _one = one_at_a_time();
    let (want, counter) = assign_cli("assign_none", &[]);
    assert_eq!(want.lines().count(), PRIVATE.len());
    assert_eq!(counter, "7\n", "6 isolates take a provisional part");
    for limit in ["2", "3", "5", "8", "1000"] {
        for threads in ["1", "8"] {
            let (got, c) = assign_cli(
                &format!("assign_{limit}_{threads}"),
                &["--max-profiles-in-memory", limit, "--threads", threads],
            );
            let what = format!("--max-profiles-in-memory {limit} --threads {threads}");
            assert_eq!(got, want, "assign records, {what}");
            assert_eq!(c, counter, "counter, {what}");
        }
    }
    // The library gives the same records and counts its reads: K = 7
    // isolates, P = 10 public genomes, blocks of b = limit - 1 isolates (all 7
    // without a limit): 2 K + ceil(K / b) P (SPEC 7.9).
    let (k, p) = (PRIVATE.len(), PUBLIC.len());
    for limit in [Some(2), Some(3), Some(5), Some(8), None] {
        let d = out_dir(&format!("assign_lib_{limit:?}"));
        let (table, records) = (d.join("table.tsv"), d.join("records.jsonl"));
        fs::write(&table, expected("founder_table.tsv")).unwrap();
        fs::write(&records, expected("records.jsonl")).unwrap();
        let counter_file = d.join("counter.txt");
        fs::write(&counter_file, "1\n").unwrap();
        let out = d.join("private.jsonl");
        let ps: Vec<PathBuf> = PRIVATE
            .iter()
            .map(|g| profiles().1.join(format!("PRIV_{g}.castp")))
            .collect();
        let recs = [records];
        let summary = cast::name_assign::run(&cast::name_assign::Options {
            table: &table,
            founders: &profiles().0,
            records: &recs,
            profiles: &ps,
            provisional: Some(("LABX", &counter_file)),
            read_platform: None,
            ont_only: false,
            output: &out,
            threads: 8,
            max_profiles: limit,
            min_n_guard: false,
        })
        .unwrap();
        assert_eq!(read(&out), want, "library assign records, limit {limit:?}");
        let b = limit.map_or(k, |l| l - 1);
        assert_eq!(
            summary.profile_reads,
            (2 * k + k.div_ceil(b) * p) as u64,
            "assign reads, limit {limit:?}"
        );
    }
}

#[test]
fn a_limit_under_two_is_refused() {
    let _one = one_at_a_time();
    assert_eq!(MIN_PROFILES_IN_MEMORY, 2);
    let d = out_dir("refused");
    let (t, r) = (d.join("table.tsv"), d.join("records.jsonl"));
    for limit in ["0", "1"] {
        let (s1, s2) = (m4("S1.tsv"), m4("S2.tsv"));
        refused(
            &[
                "name",
                "build",
                "--species",
                "TST",
                "--snapshots",
                s(&s1),
                s(&s2),
                "--profiles",
                s(&profiles().0),
                "-o",
                s(&t),
                "--records",
                s(&r),
                "--max-profiles-in-memory",
                limit,
            ],
            "--max-profiles-in-memory",
        );
        let k = profiles().1.join("PRIV_K.castp");
        let (et, er) = (d.join("et.tsv"), d.join("er.jsonl"));
        fs::write(&et, expected("founder_table.tsv")).unwrap();
        fs::write(&er, expected("records.jsonl")).unwrap();
        refused(
            &[
                "name",
                "assign",
                "--table",
                s(&et),
                "--founders",
                s(&profiles().0),
                "--records",
                s(&er),
                "-o",
                s(&d.join("out.jsonl")),
                "--max-profiles-in-memory",
                limit,
                s(&k),
            ],
            "--max-profiles-in-memory",
        );
    }
    assert!(!t.exists() && !r.exists(), "a refused run wrote output");
    // The library refuses it too, before it reads any profile.
    let snaps = [read_snapshot(&m4("S1.tsv")).unwrap()];
    let load = |a: &str| -> Result<Profile, NameError> { panic!("{a} was read") };
    for limit in [0, 1] {
        let res = Resources {
            threads: 1,
            max_profiles: Some(limit),
        };
        let err = build("TST", None, &snaps, &load, res).unwrap_err();
        assert!(
            err.to_string().contains("2 or more"),
            "limit {limit}: {err}"
        );
    }
}

/// Profile reads of a build that names `m` genomes after `p` earlier ones,
/// with at most `limit` profiles in memory (SPEC 7.9): blocks of `b = limit -
/// 1` genomes (all `m` without a limit), `B = ceil(m / b)` blocks; each new
/// genome is read once for the hash check before any distance and once in its
/// block, and each block reads every genome before it once.
fn expected_reads(m: usize, p: usize, limit: Option<usize>) -> usize {
    if m == 0 {
        return 0;
    }
    let b = limit.map_or(m, |l| l - 1);
    let blocks = m.div_ceil(b);
    2 * m + blocks * p + b * blocks * (blocks - 1) / 2
}

#[test]
fn memory_and_reads_are_bounded() {
    let _one = one_at_a_time();
    let snaps = [
        read_snapshot(&m4("S1.tsv")).unwrap(),
        read_snapshot(&m4("S2.tsv")).unwrap(),
    ];
    let held: BTreeMap<String, Profile> = PUBLIC
        .iter()
        .map(|g| {
            let p = cast::read_profile(&profiles().0.join(format!("{}.castp", acc(g)))).unwrap();
            (acc(g), p)
        })
        .collect();
    // Bytes of one profile in memory: 32 bytes per site (SPEC 7.9): the site,
    // its position, and the position order that the filter keeps with the
    // profile once made (two u32 per site, and one per contig).
    let per_site = std::mem::size_of::<Site>()
        + std::mem::size_of::<SitePosition>()
        + 2 * std::mem::size_of::<u32>();
    assert_eq!(per_site, 32, "bytes per site of a profile in memory");
    let sites = held.values().map(|p| p.sites().len()).max().unwrap();
    let profile_bytes = per_site * sites;
    // Working memory of one comparison: the most that any pair takes.
    let params = FilterParams::default();
    let mut work = 0;
    for a in held.values() {
        for b in held.values() {
            let base = reset_peak();
            std::hint::black_box(filtered_distance(a, b, &params).unwrap());
            work = work.max(peak_above(base));
        }
    }
    // Bytes that are neither profiles nor comparisons: the distances of one
    // block, the records and the founder table of 10 genomes. The absolute
    // bound below is loose: `work` is the largest comparison of any pair, and
    // the comparison that runs at the peak can be smaller. So the absolute
    // bound alone cannot tell N profiles from N + 1. The slope test after it
    // can: from one limit to the next, the peak grows by at most one profile
    // for each place of the limit.
    const OTHER: usize = 512 * 1024;
    const SLACK: usize = 256 * 1024;

    let mut peaks: Vec<(Option<usize>, usize)> = Vec::new();
    for (limit, threads) in [
        (Some(2), 1),
        (Some(3), 1),
        (Some(5), 1),
        (Some(9), 1),
        (None, 1),
        (Some(3), 8),
        (Some(5), 8),
    ] {
        let reads = AtomicUsize::new(0);
        let load = |a: &str| -> Result<Profile, NameError> {
            reads.fetch_add(1, Ordering::SeqCst);
            Ok(held[a].clone())
        };
        let res = Resources {
            threads,
            max_profiles: limit,
        };
        let base = reset_peak();
        let (table, records) = build("TST", None, &snaps, &load, res).unwrap();
        let peak = peak_above(base);
        drop((table, records));
        eprintln!(
            "limit {limit:?}, {threads} threads: peak {peak} bytes; one profile \
             {profile_bytes} bytes, one comparison at most {work} bytes \
             ({:.2} profiles)",
            work as f64 / profile_bytes as f64
        );
        match limit {
            // With b = l - 1 genomes in a block, the comparisons that run at
            // once are at most the threads, and at most the pairs of one
            // step: b times the window of earlier genomes (b x 1 here), or the
            // b (b + 1) / 2 pairs inside the block. So 8 threads at limit 3
            // can run 3 comparisons at once, not 2.
            Some(l) => {
                let b = l - 1;
                let at_once = threads.min((b * (l - b)).max(b * (b + 1) / 2));
                assert!(
                    peak <= l * profile_bytes + at_once * work + OTHER,
                    "limit {l}, {threads} threads: peak {peak} bytes, more than {l} \
                     profiles of {profile_bytes} bytes and {at_once} comparisons of \
                     {work} bytes"
                );
            }
            None => assert!(
                peak >= 10 * profile_bytes,
                "no limit: peak {peak} bytes, less than 10 profiles"
            ),
        }
        assert_eq!(
            reads.load(Ordering::SeqCst),
            expected_reads(10, 0, limit),
            "profile reads, limit {limit:?}"
        );
        if threads == 1 {
            peaks.push((limit, peak));
        }
    }
    // The slope, 1 thread: limits 2, 3, 5, 9.
    for w in peaks[..4].windows(2) {
        let ((Some(l1), p1), (Some(l2), p2)) = (w[0], w[1]) else {
            unreachable!()
        };
        assert!(
            p2 <= p1 + (l2 - l1) * profile_bytes + SLACK,
            "peak grows by {} bytes from limit {l1} to {l2}, more than {} profiles",
            p2 - p1,
            l2 - l1
        );
    }
    // Without a limit, all 10 profiles: at least half a profile more than 9.
    let (p9, none) = (peaks[3].1, peaks[4].1);
    assert!(
        none >= p9 + profile_bytes / 2,
        "no limit: peak {none} bytes, limit 9: {p9} bytes"
    );

    // From the table of S1 (5 earlier genomes), S2 (5 new genomes).
    let (t1, r1) = build(
        "TST",
        None,
        &snaps[..1],
        &|a: &str| Ok(held[a].clone()),
        Resources::default(),
    )
    .unwrap();
    let d = out_dir("reads_previous");
    let (tp, rp) = (d.join("table.tsv"), d.join("records.jsonl"));
    cast::name::write_founder_table(&tp, &t1).unwrap();
    cast::name::write_records(&rp, &r1).unwrap();
    for limit in [Some(2), Some(3), Some(4), None] {
        let prev =
            cast::name_records::read_previous(&tp, std::slice::from_ref(&rp), "TST").unwrap();
        let reads = AtomicUsize::new(0);
        let load = |a: &str| -> Result<Profile, NameError> {
            reads.fetch_add(1, Ordering::SeqCst);
            Ok(held[a].clone())
        };
        let res = Resources {
            threads: 8,
            max_profiles: limit,
        };
        build("TST", Some(prev), &snaps[1..], &load, res).unwrap();
        assert_eq!(
            reads.load(Ordering::SeqCst),
            expected_reads(5, 5, limit),
            "profile reads after --previous, limit {limit:?}"
        );
    }
}
