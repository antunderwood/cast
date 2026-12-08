//! Site-keyed sketch: randomised tests of spec issue 48 rules 1 to 10 (issue 50).
//!
//! Profiles are built here as record 0010 bytes from a pool of site identifiers and
//! read back with `cast::read_profile`, so a case controls exactly which sites a
//! profile has. Most of the pool is identifiers that the keep rule keeps (found by
//! scanning 1, 2, 3, ... with `site_hash`); the rest are identifiers it drops. So a
//! profile of a few dozen sites still has a few dozen sketch entries. Rule 8 with
//! 1 and 8 threads uses random assemblies and `profile_assembly_threads` instead.
//!
//! Independent checks: rules 1 to 3 and 5 to 8 need no expected values (each
//! compares the sketch with its own profile or with itself). Rule 4 compares
//! `compare_sketches` with the existing `cast::distance` on the two profiles cut
//! down to their kept sites. The hash itself is pinned by hand-computed vectors in
//! the unit tests of src/sketch.rs, not here. Rules 1, 2 and 4 use the crate's own
//! `site_hash` and `keeps` to decide which sites should be kept, so the hash and
//! the keep edge are tested by the unit vectors in src/sketch.rs and by the Python
//! parity (tests/parity_sketch.rs), not here.
//!
//! Limits: the profiles are small (up to about 80 sites, of which up to 48 are
//! kept), and the identifiers are small numbers, not real flank pairs. Rule 7 is
//! tested with up to 12 other sketches per case, and once with 100 others in three
//! orders. Rule 9 comparison refusals for spec version and scale cannot be reached
//! from outside the crate: `read_sketch` refuses both before a comparison, so those
//! are tested as read refusals.
//!
//! Proptest seeds each run at random; set PROPTEST_RNG_SEED to repeat a run.
//!
//! Run: cargo test --test prop_sketch

use cast::sketch::{keeps, sketch_bytes};
use cast::{
    compare_sketches, distance, profile_assembly_threads, read_profile, read_sketch, site_hash,
    write_sketch, Profile, Sketch, SketchComparison, SketchMismatch, SKETCH_SCALE, SPEC_VERSION,
};
use proptest::prelude::*;
use std::collections::BTreeMap;
use std::fs;
use std::path::{Path, PathBuf};
use std::process::{Command, Output};
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::OnceLock;

/// Kept identifiers in the pool.
const KEPT: usize = 48;
/// Dropped identifiers in the pool.
const DROPPED: usize = 32;
const POOL: usize = KEPT + DROPPED;

/// The identifier pool, ascending: the first `KEPT` identifiers from 1 up that the
/// keep rule keeps, and the first `DROPPED` from 1 up that it drops. All are far
/// below 2^56, so they are valid for k = 29 and k = 31.
fn pool() -> &'static [u64] {
    static POOL_IDS: OnceLock<Vec<u64>> = OnceLock::new();
    POOL_IDS.get_or_init(|| {
        let kept = (1u64..).filter(|&i| keeps(site_hash(i), SKETCH_SCALE));
        let dropped = (1u64..).filter(|&i| !keeps(site_hash(i), SKETCH_SCALE));
        let mut ids: Vec<u64> = kept.take(KEPT).chain(dropped.take(DROPPED)).collect();
        ids.sort_unstable();
        assert!(ids.windows(2).all(|w| w[0] < w[1]));
        assert!(*ids.last().unwrap() < 1 << 56);
        ids
    })
}

fn is_kept(id: u64) -> bool {
    keeps(site_hash(id), SKETCH_SCALE)
}

// ---------------------------------------------------------------- profiles

/// A profile file (record 0010) with these sites, k and this build's spec version.
/// Positions are contig 0, offsets 0, 1, 2, ... (not part of the profile hash).
fn profile_file_bytes(k: u8, sites: &BTreeMap<u64, u8>) -> Vec<u8> {
    let v = SPEC_VERSION.as_bytes();
    let mut b = b"CASTPROF".to_vec();
    b.push(v.len() as u8);
    b.extend_from_slice(v);
    b.push(k);
    b.push(0);
    b.extend_from_slice(&(sites.len() as u64).to_le_bytes());
    for (&id, &allele) in sites {
        let code = b"ACGT".iter().position(|&x| x == allele).unwrap() as u64;
        b.extend_from_slice(&((id << 2) | code).to_le_bytes());
    }
    b.extend_from_slice(b"CASTPOS1");
    b.extend_from_slice(&(sites.len() as u64).to_le_bytes());
    for i in 0..sites.len() as u32 {
        b.extend_from_slice(&0u32.to_le_bytes());
        b.extend_from_slice(&i.to_le_bytes());
    }
    b
}

fn tmp_dir(test: &str) -> PathBuf {
    let d = Path::new(env!("CARGO_TARGET_TMPDIR"))
        .join("prop_sketch")
        .join(test);
    fs::create_dir_all(&d).unwrap();
    d
}

/// A path that no other call in this run uses.
fn fresh(test: &str, ext: &str) -> PathBuf {
    static N: AtomicUsize = AtomicUsize::new(0);
    tmp_dir(test).join(format!("{}.{ext}", N.fetch_add(1, Ordering::Relaxed)))
}

/// A profile with these sites, through a file and `cast::read_profile`.
fn make_profile(k: u8, sites: &BTreeMap<u64, u8>) -> Profile {
    let path = fresh("profiles", "castp");
    fs::write(&path, profile_file_bytes(k, sites)).unwrap();
    let p = read_profile(&path).unwrap();
    fs::remove_file(&path).unwrap();
    p
}

fn site_map(p: &Profile) -> BTreeMap<u64, u8> {
    p.sites().iter().map(|s| (s.id, s.allele)).collect()
}

/// The profile cut down to its kept sites.
fn kept_only(p: &Profile) -> Profile {
    let sites = site_map(p)
        .into_iter()
        .filter(|&(id, _)| is_kept(id))
        .collect();
    make_profile(p.k(), &sites)
}

/// For each pool identifier: in A, in B, allele in A, and whether and how B's
/// allele differs.
type PairSpec = Vec<(bool, bool, u8, bool, u8)>;

fn pair_spec() -> impl Strategy<Value = PairSpec> {
    prop::collection::vec(
        (
            prop::bool::weighted(0.7),
            prop::bool::weighted(0.7),
            0u8..4,
            prop::bool::weighted(0.3),
            1u8..4,
        ),
        POOL,
    )
}

fn pair_sites(spec: &PairSpec) -> (BTreeMap<u64, u8>, BTreeMap<u64, u8>) {
    let (mut a, mut b) = (BTreeMap::new(), BTreeMap::new());
    for (&id, &(in_a, in_b, allele, differs, delta)) in pool().iter().zip(spec) {
        if in_a {
            a.insert(id, b"ACGT"[allele as usize]);
        }
        if in_b {
            let x = if differs {
                (allele + delta) % 4
            } else {
                allele
            };
            b.insert(id, b"ACGT"[x as usize]);
        }
    }
    (a, b)
}

fn pair(spec: &PairSpec) -> (Profile, Profile) {
    let (a, b) = pair_sites(spec);
    (make_profile(31, &a), make_profile(31, &b))
}

/// splitmix64: a small fixed generator, so a seed always gives the same inputs.
struct Rng(u64);

impl Rng {
    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        z ^ (z >> 31)
    }
    fn below(&mut self, m: usize) -> usize {
        (self.next() % m as u64) as usize
    }
}

fn shuffle<T>(v: &mut [T], rng: &mut Rng) {
    for i in (1..v.len()).rev() {
        v.swap(i, rng.below(i + 1));
    }
}

/// A random profile over the pool: each identifier in it with chance 7 in 10.
fn random_sites(rng: &mut Rng) -> BTreeMap<u64, u8> {
    let mut sites = BTreeMap::new();
    for &id in pool() {
        if rng.below(10) < 7 {
            sites.insert(id, b"ACGT"[rng.below(4)]);
        }
    }
    sites
}

// ---------------------------------------------------------------- command line

fn run(args: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_cast"))
        .args(args)
        .output()
        .expect("run cast")
}

const HEADER: &str = "spec_version\ta_hash\tb_hash\tscale\ta_entries\tb_entries\t\
                      shared\tmismatches\tsite_jaccard\tmismatch_rate\test_substitutions";

/// `cast sketch-dist` on these files: the data rows, each split into fields.
fn sketch_dist(paths: &[&Path]) -> Vec<Vec<String>> {
    let args: Vec<&str> = std::iter::once("sketch-dist")
        .chain(paths.iter().map(|p| p.to_str().unwrap()))
        .collect();
    let out = run(&args);
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    let text = String::from_utf8(out.stdout).unwrap();
    let mut lines = text.lines();
    assert_eq!(lines.next(), Some(HEADER));
    let rows: Vec<Vec<String>> = lines
        .map(|l| l.split('\t').map(str::to_string).collect())
        .collect();
    assert_eq!(rows.len(), paths.len() * (paths.len() - 1) / 2);
    rows
}

/// The row for inputs `i` and `j` (i < j): rows are in the order (0, 1), (0, 2),
/// ..., (1, 2), ...
fn row_of(rows: &[Vec<String>], n: usize, i: usize, j: usize) -> &[String] {
    assert!(i < j && j < n);
    let before: usize = (0..i).map(|r| n - 1 - r).sum();
    &rows[before + j - i - 1]
}

/// The row for files `x` then `y` turned into the values for (x, y), whichever
/// came first in the input: if y came first, the a and b columns are swapped back.
fn pair_values(rows: &[Vec<String>], n: usize, x: usize, y: usize) -> Vec<String> {
    let (i, j) = (x.min(y), x.max(y));
    let mut r = row_of(rows, n, i, j).to_vec();
    if x > y {
        r.swap(1, 2);
        r.swap(4, 5);
    }
    r
}

/// The values of `compare_sketches` as `cast sketch-dist` writes them.
fn expected_row(a: &Sketch, b: &Sketch) -> Vec<String> {
    let c = compare_sketches(a, b).unwrap();
    let six = |x: Option<f64>| x.map_or_else(|| "NA".to_string(), |v| format!("{v:.6}"));
    vec![
        SPEC_VERSION.to_string(),
        a.profile_hash(),
        b.profile_hash(),
        c.scale.to_string(),
        c.a_entries.to_string(),
        c.b_entries.to_string(),
        c.shared.to_string(),
        c.mismatches.to_string(),
        six(c.site_jaccard()),
        six(c.mismatch_rate()),
        c.est_substitutions()
            .map_or_else(|| "NA".to_string(), |x| x.to_string()),
    ]
}

/// Rule 7 on the command line: A and B alone, then with `others` in a random
/// order, give the same row for (A, B). Returns the error text on a failure.
fn check_pairwise_intrinsic(seed: u64, others: usize, orders: usize) -> Result<(), String> {
    let mut rng = Rng(seed);
    let dir = tmp_dir(&format!("intrinsic_{seed:016x}_{others}"));
    let mut sketches = Vec::new();
    let mut paths = Vec::new();
    for i in 0..others + 2 {
        let s = Sketch::from_profile(&make_profile(31, &random_sites(&mut rng)));
        let p = dir.join(format!("{i}.casts"));
        write_sketch(&p, &s).unwrap();
        sketches.push(s);
        paths.push(p);
    }
    // A is input 0 and B is input 1.
    let alone = sketch_dist(&[&paths[0], &paths[1]]);
    let want = expected_row(&sketches[0], &sketches[1]);
    if alone[0] != want {
        return Err(format!("A, B alone: {:?} != {:?}", alone[0], want));
    }
    for _ in 0..orders {
        let mut order: Vec<usize> = (0..paths.len()).collect();
        shuffle(&mut order, &mut rng);
        let listed: Vec<&Path> = order.iter().map(|&i| paths[i].as_path()).collect();
        let rows = sketch_dist(&listed);
        let at = |f: usize| order.iter().position(|&i| i == f).unwrap();
        let got = pair_values(&rows, order.len(), at(0), at(1));
        if got != want {
            return Err(format!("order {order:?}: {got:?} != {want:?}"));
        }
    }
    fs::remove_dir_all(&dir).unwrap();
    Ok(())
}

// ---------------------------------------------------------------- rules 1 to 8

fn assert_symmetric(ab: SketchComparison, ba: SketchComparison) {
    assert_eq!(ab.a_entries, ba.b_entries);
    assert_eq!(ab.b_entries, ba.a_entries);
    assert_eq!(ab.shared, ba.shared);
    assert_eq!(ab.mismatches, ba.mismatches);
    assert_eq!(ab.scale, ba.scale);
    assert_eq!(ab.site_jaccard(), ba.site_jaccard());
    assert_eq!(ab.mismatch_rate(), ba.mismatch_rate());
    assert_eq!(ab.est_substitutions(), ba.est_substitutions());
}

proptest! {
    // No failure files are written into the repository; a failing case is printed.
    #![proptest_config(ProptestConfig {
        cases: 64,
        failure_persistence: None,
        ..ProptestConfig::default()
    })]

    /// Rule 4 (exact on shared sites): `shared` and `mismatches` equal `n` and `d`
    /// from `cast::distance` on the two profiles cut down to their kept sites.
    #[test]
    fn rule_4_exact_on_shared_sites(spec in pair_spec()) {
        let (a, b) = pair(&spec);
        let c = compare_sketches(&Sketch::from_profile(&a), &Sketch::from_profile(&b)).unwrap();
        let full = distance(&kept_only(&a), &kept_only(&b)).unwrap();
        prop_assert_eq!((c.mismatches, c.shared), (full.d, full.n));
    }

    /// Rules 1 and 2 (subset, complete): the sketch is exactly the profile's sites
    /// whose identifier hash passes the keep rule, with the same alleles, and the
    /// header copies the profile's version, k, input type and hash.
    #[test]
    fn rules_1_2_subset_and_complete(spec in pair_spec()) {
        let (a, _) = pair(&spec);
        let s = Sketch::from_profile(&a);
        let sites = site_map(&a);
        for e in s.entries() {
            prop_assert_eq!(sites.get(&e.id), Some(&e.allele), "entry {} not in profile", e.id);
        }
        let in_sketch: BTreeMap<u64, u8> = s.entries().iter().map(|e| (e.id, e.allele)).collect();
        prop_assert_eq!(in_sketch.len(), s.entries().len());
        for (id, allele) in &sites {
            if is_kept(*id) {
                prop_assert_eq!(in_sketch.get(id), Some(allele), "kept site {} missing", id);
            }
        }
        prop_assert_eq!(s.spec_version(), a.spec_version());
        prop_assert_eq!(s.k(), a.k());
        prop_assert_eq!(s.input_type(), a.input_type());
        prop_assert_eq!(s.scale(), SKETCH_SCALE);
        prop_assert_eq!(s.profile_hash(), a.hash());
    }

    /// Rule 3 (allele-blind): any change to the alleles leaves the set of sketch
    /// identifiers unchanged.
    #[test]
    fn rule_3_allele_blind(
        spec in pair_spec(),
        new in prop::collection::vec(0u8..4, POOL),
    ) {
        let (a, _) = pair(&spec);
        let changed: BTreeMap<u64, u8> = site_map(&a)
            .into_keys()
            .zip(&new)
            .map(|(id, &x)| (id, b"ACGT"[x as usize]))
            .collect();
        let ids = |p: &Profile| -> Vec<u64> {
            Sketch::from_profile(p).entries().iter().map(|e| e.id).collect()
        };
        prop_assert_eq!(ids(&a), ids(&make_profile(31, &changed)));
    }

    /// Rule 5 (self): shared = entries, mismatches = 0, site_jaccard = 1 if not empty.
    #[test]
    fn rule_5_self(spec in pair_spec()) {
        let (a, _) = pair(&spec);
        let s = Sketch::from_profile(&a);
        let c = compare_sketches(&s, &s).unwrap();
        let n = s.entries().len() as u64;
        prop_assert_eq!((c.a_entries, c.b_entries, c.shared, c.mismatches), (n, n, n, 0));
        if n > 0 {
            prop_assert_eq!(c.site_jaccard(), Some(1.0));
            prop_assert_eq!(c.mismatch_rate(), Some(0.0));
            prop_assert_eq!(c.est_substitutions(), Some(0));
        } else {
            prop_assert_eq!(c.site_jaccard(), None);
        }
    }

    /// Rule 6 (symmetry): values for (A, B) equal those for (B, A).
    #[test]
    fn rule_6_symmetry(spec in pair_spec()) {
        let (a, b) = pair(&spec);
        let (sa, sb) = (Sketch::from_profile(&a), Sketch::from_profile(&b));
        assert_symmetric(compare_sketches(&sa, &sb).unwrap(), compare_sketches(&sb, &sa).unwrap());
    }

    /// Rule 8 (determinism) and the file round trip: writing the same profile's
    /// sketch twice gives the same bytes, and read(write(s)) is s, whose bytes are
    /// the same again.
    #[test]
    fn rule_8_same_bytes_and_round_trip(spec in pair_spec()) {
        let (a, _) = pair(&spec);
        let s = Sketch::from_profile(&a);
        let (one, two) = (fresh("bytes", "casts"), fresh("bytes", "casts"));
        write_sketch(&one, &s).unwrap();
        write_sketch(&two, &Sketch::from_profile(&a)).unwrap();
        let bytes = fs::read(&one).unwrap();
        prop_assert_eq!(&bytes, &fs::read(&two).unwrap());
        prop_assert_eq!(&bytes, &sketch_bytes(&s));
        // Record 0012: header, then 8 bytes per entry.
        let header = 8 + 1 + SPEC_VERSION.len() + 1 + 1 + 8 + 32 + 8;
        prop_assert_eq!(bytes.len(), header + 8 * s.entries().len());
        let back = read_sketch(&one).unwrap();
        prop_assert_eq!(&back, &s);
        write_sketch(&two, &back).unwrap();
        prop_assert_eq!(&bytes, &fs::read(&two).unwrap());
        fs::remove_file(&one).unwrap();
        fs::remove_file(&two).unwrap();
    }

    /// Any one byte changed in a good sketch file: the reader never panics, and
    /// whatever it accepts still keeps the format's promises (ascending, kept,
    /// within 2(k - 1) bits) and writes back to the same bytes.
    #[test]
    fn a_changed_byte_is_refused_or_still_valid(
        spec in pair_spec(),
        at in any::<prop::sample::Index>(),
        byte in any::<u8>(),
    ) {
        let (a, _) = pair(&spec);
        let mut bytes = sketch_bytes(&Sketch::from_profile(&a));
        let i = at.index(bytes.len());
        bytes[i] = byte;
        let path = fresh("one_byte", "casts");
        fs::write(&path, &bytes).unwrap();
        if let Ok(s) = read_sketch(&path) {
            let limit = 1u64 << (2 * (s.k() as u32 - 1));
            prop_assert!(s.entries().windows(2).all(|w| w[0].id < w[1].id));
            prop_assert!(s.entries().iter().all(|e| e.id < limit && is_kept(e.id)));
            prop_assert_eq!(sketch_bytes(&s), bytes);
        }
        fs::remove_file(&path).unwrap();
    }
}

proptest! {
    #![proptest_config(ProptestConfig {
        cases: 8,
        failure_persistence: None,
        // The seed is the whole input: shrinking it gives unrelated inputs.
        max_shrink_iters: 0,
        ..ProptestConfig::default()
    })]

    /// Rule 7 (pairwise intrinsic) on the command line: the row for (A, B) from
    /// `cast sketch-dist` is the same with 0 to 12 other sketches, in random orders.
    #[test]
    fn rule_7_pairwise_intrinsic(seed in any::<u64>(), others in 0usize..=12) {
        prop_assert_eq!(check_pairwise_intrinsic(seed, others, 3), Ok(()), "seed {}", seed);
    }

    /// Rule 8 with threads: the same assembly profiled with 1 and with 8 threads
    /// gives byte-identical sketches. Random assemblies of 8 contigs of 1 to 3 kb.
    #[test]
    fn rule_8_same_bytes_with_1_and_8_threads(seed in any::<u64>()) {
        let mut rng = Rng(seed);
        let contigs: Vec<Vec<u8>> = (0..8)
            .map(|_| (0..1000 + rng.below(2000)).map(|_| b"ACGT"[rng.below(4)]).collect())
            .collect();
        let bytes = |t: usize| {
            sketch_bytes(&Sketch::from_profile(&profile_assembly_threads(&contigs, 31, t).unwrap().0))
        };
        prop_assert_eq!(bytes(1), bytes(8), "seed {}", seed);
    }
}

/// Rule 7 with 100 other sketches, in five random orders.
#[test]
fn rule_7_pairwise_intrinsic_with_100_others() {
    check_pairwise_intrinsic(0x5eed_0050, 100, 5).unwrap();
}

/// The pool gives the cases something to test: most pool sites are kept, and a
/// typical pair shares kept sites with and without mismatches.
#[test]
fn the_pool_gives_kept_sites_and_mismatches() {
    assert_eq!(pool().iter().filter(|&&id| is_kept(id)).count(), KEPT);
    let spec: PairSpec = (0..POOL)
        .map(|i| (true, true, (i % 4) as u8, i % 3 == 0, 1))
        .collect();
    let (a, b) = pair(&spec);
    let c = compare_sketches(&Sketch::from_profile(&a), &Sketch::from_profile(&b)).unwrap();
    assert_eq!(c.shared, KEPT as u64);
    assert!(c.mismatches > 0 && c.mismatches < c.shared, "{c:?}");
}

// ---------------------------------------------------------------- rule 9

/// A good k = 31 sketch with 6 kept sites (built from 6 kept and 4 dropped).
fn good_sketch() -> (Sketch, Vec<u8>) {
    let kept = pool().iter().filter(|&&id| is_kept(id)).take(6);
    let dropped = pool().iter().filter(|&&id| !is_kept(id)).take(4);
    let sites: BTreeMap<u64, u8> = kept
        .chain(dropped)
        .enumerate()
        .map(|(i, &id)| (id, b"ACGT"[i % 4]))
        .collect();
    let s = Sketch::from_profile(&make_profile(31, &sites));
    assert_eq!(s.entries().len(), 6);
    let bytes = sketch_bytes(&s);
    (s, bytes)
}

/// Offsets in a sketch file of this build's version (record 0012).
const L: usize = SPEC_VERSION.len();
const AT_VERSION: usize = 9;
const AT_K: usize = 9 + L;
const AT_INPUT: usize = 10 + L;
const AT_SCALE: usize = 11 + L;
const AT_COUNT: usize = 51 + L;
const AT_ENTRIES: usize = 59 + L;

fn entry_at(i: usize) -> std::ops::Range<usize> {
    AT_ENTRIES + 8 * i..AT_ENTRIES + 8 * (i + 1)
}

/// Writes `bytes` as a sketch file and returns the reader's error text.
fn refused(bytes: &[u8]) -> String {
    let path = fresh("refused", "casts");
    fs::write(&path, bytes).unwrap();
    let err = match read_sketch(&path) {
        Ok(s) => panic!("accepted a bad sketch: {s:?}"),
        Err(e) => e.to_string(),
    };
    fs::remove_file(&path).unwrap();
    err
}

fn assert_refused(bytes: &[u8], expected: &str) {
    let err = refused(bytes);
    assert!(
        err.contains(expected),
        "{err:?} does not contain {expected:?}"
    );
}

#[test]
fn the_good_sketch_is_read() {
    let (s, bytes) = good_sketch();
    let path = fresh("refused", "casts");
    fs::write(&path, &bytes).unwrap();
    assert_eq!(read_sketch(&path).unwrap(), s);
    assert_eq!(&bytes[AT_VERSION..AT_K], SPEC_VERSION.as_bytes());
    assert_eq!(bytes[AT_K], 31);
    assert_eq!(bytes[AT_INPUT], 0);
    assert_eq!(&bytes[AT_SCALE..AT_SCALE + 8], &1000u64.to_le_bytes());
    assert_eq!(&bytes[AT_COUNT..AT_ENTRIES], &6u64.to_le_bytes());
    assert_eq!(bytes.len(), entry_at(5).end);
}

#[test]
fn refuses_another_spec_version() {
    let (_, good) = good_sketch();
    // The same length, last character changed.
    let mut bytes = good.clone();
    let last = AT_K - 1;
    bytes[last] = if bytes[last] == b'9' {
        b'8'
    } else {
        bytes[last] + 1
    };
    let found = String::from_utf8(bytes[AT_VERSION..AT_K].to_vec()).unwrap();
    assert_ne!(found, SPEC_VERSION);
    let err = refused(&bytes);
    assert!(err.contains("is not supported by this build"), "{err}");
    assert!(err.contains(&format!("{found:?}")), "{err}");
    assert!(err.contains(&format!("supported: {SPEC_VERSION}")), "{err}");

    // A different length: "cast:2".
    let mut bytes = good[..8].to_vec();
    bytes.push(6);
    bytes.extend_from_slice(b"cast:2");
    bytes.extend_from_slice(&good[AT_K..]);
    let err = refused(&bytes);
    assert!(err.contains("\"cast:2\" is not supported"), "{err}");
}

#[test]
fn refuses_a_bad_k() {
    let (_, good) = good_sketch();
    for k in [0u8, 1, 2, 30, 32, 33, 255] {
        let mut bytes = good.clone();
        bytes[AT_K] = k;
        assert_refused(&bytes, &format!("k = {k}; k must be odd and from 3 to 31"));
    }
}

#[test]
fn refuses_a_scale_other_than_1000() {
    let (_, good) = good_sketch();
    for scale in [0u64, 1, 999, 1001, 1024, u64::MAX] {
        let mut bytes = good.clone();
        bytes[AT_SCALE..AT_SCALE + 8].copy_from_slice(&scale.to_le_bytes());
        assert_refused(
            &bytes,
            &format!("scale {scale}; spec version {SPEC_VERSION} pins the scale at 1000"),
        );
    }
}

#[test]
fn refuses_a_wrong_magic() {
    let (_, good) = good_sketch();
    let mut bytes = good.clone();
    bytes[..8].copy_from_slice(b"CASTPROF");
    assert_refused(&bytes, "first 8 bytes are not CASTSKCH");
    bytes[..8].copy_from_slice(b"castskch");
    assert_refused(&bytes, "first 8 bytes are not CASTSKCH");
}

#[test]
fn refuses_an_unknown_input_type() {
    let (_, good) = good_sketch();
    for t in [2u8, 255] {
        let mut bytes = good.clone();
        bytes[AT_INPUT] = t;
        assert_refused(&bytes, "unknown input type");
    }
}

#[test]
fn refuses_entries_out_of_order_or_repeated() {
    let (_, good) = good_sketch();
    let mut swapped = good.clone();
    let (e2, e3) = (good[entry_at(2)].to_vec(), good[entry_at(3)].to_vec());
    swapped[entry_at(2)].copy_from_slice(&e3);
    swapped[entry_at(3)].copy_from_slice(&e2);
    assert_refused(&swapped, "entries are not in strictly ascending order");

    // The same identifier twice, with the same and with another allele.
    for allele in [0u64, 1, 2, 3] {
        let mut repeated = good.clone();
        let x = u64::from_le_bytes(good[entry_at(2)].try_into().unwrap());
        repeated[entry_at(3)].copy_from_slice(&((x & !3) | allele).to_le_bytes());
        assert_refused(&repeated, "entries are not in strictly ascending order");
    }
}

/// An identifier wider than 2(k - 1) bits. The identifier is kept by the hash, so
/// only the width can be the reason (src/sketch.rs unit tests pin its hash).
#[test]
fn refuses_an_identifier_too_wide_for_k() {
    let (_, good) = good_sketch();
    let wide: u64 = 2515978590580126753;
    assert!((1 << 60..1 << 62).contains(&wide) && is_kept(wide));
    let mut bytes = good.clone();
    bytes[entry_at(5)].copy_from_slice(&(wide << 2).to_le_bytes());
    assert_refused(
        &bytes,
        &format!("site identifier {wide} is too large for k = 31"),
    );
    // The good file read as k = 3: identifiers must be below 2^4.
    let mut bytes = good.clone();
    bytes[AT_K] = 3;
    assert_refused(&bytes, "is too large for k = 3");
}

#[test]
fn refuses_an_entry_that_the_keep_rule_drops() {
    let (_, good) = good_sketch();
    let first = u64::from_le_bytes(good[entry_at(0)].try_into().unwrap()) >> 2;
    let second = u64::from_le_bytes(good[entry_at(1)].try_into().unwrap()) >> 2;
    let dropped = (first + 1..second)
        .find(|&id| !is_kept(id))
        .expect("a dropped identifier between the first two entries");
    // In place of the second entry, so the order still holds.
    let mut bytes = good.clone();
    bytes[entry_at(1)].copy_from_slice(&((dropped << 2) | 2).to_le_bytes());
    assert_refused(
        &bytes,
        &format!("site identifier {dropped} is not in a sketch of scale 1000"),
    );
}

#[test]
fn refuses_extra_bytes() {
    let (_, good) = good_sketch();
    for extra in [1usize, 7, 8, 9] {
        let mut bytes = good.clone();
        bytes.extend(std::iter::repeat_n(0u8, extra));
        assert_refused(
            &bytes,
            &format!(
                "entry count 6 does not fit the file size ({} bytes)",
                good.len() + extra
            ),
        );
    }
    // An entry count that does not match the entries.
    for count in [5u64, 7, u64::MAX] {
        let mut bytes = good.clone();
        bytes[AT_COUNT..AT_ENTRIES].copy_from_slice(&count.to_le_bytes());
        assert_refused(
            &bytes,
            &format!("entry count {count} does not fit the file size"),
        );
    }
}

#[test]
fn refuses_a_truncated_file() {
    let (_, good) = good_sketch();
    for cut in 0..good.len() {
        let err = refused(&good[..cut]);
        let expected = if cut < AT_ENTRIES {
            "file is too short"
        } else {
            "entry count 6 does not fit the file size"
        };
        assert!(err.contains(expected), "cut at {cut}: {err}");
    }
}

/// A k = 29 profile over the same identifiers as a k = 31 one.
fn sketches_k31_and_k29() -> (Sketch, Sketch) {
    let sites: BTreeMap<u64, u8> = pool().iter().map(|&id| (id, b'A')).collect();
    (
        Sketch::from_profile(&make_profile(31, &sites)),
        Sketch::from_profile(&make_profile(29, &sites)),
    )
}

#[test]
fn comparison_refuses_different_k_and_names_both() {
    let (s31, s29) = sketches_k31_and_k29();
    assert_eq!(s31.entries(), s29.entries());
    let err = compare_sketches(&s31, &s29).unwrap_err();
    assert_eq!(err, SketchMismatch::K { a: 31, b: 29 });
    assert_eq!(
        err.to_string(),
        "cannot compare sketches made with different k: 31 and 29"
    );
    assert_eq!(
        compare_sketches(&s29, &s31).unwrap_err().to_string(),
        "cannot compare sketches made with different k: 29 and 31"
    );
}

/// On the command line, mixed k is refused before any row is printed, whichever
/// input is the odd one.
#[test]
fn sketch_dist_refuses_mixed_k() {
    let (s31, s29) = sketches_k31_and_k29();
    let dir = tmp_dir("mixed_k");
    let (f31, f29) = (dir.join("k31.casts"), dir.join("k29.casts"));
    write_sketch(&f31, &s31).unwrap();
    write_sketch(&f29, &s29).unwrap();
    let (p31, p29) = (f31.to_str().unwrap(), f29.to_str().unwrap());
    for (args, a, b) in [
        (vec![p31, p29], 31, 29),
        (vec![p29, p31], 29, 31),
        (vec![p31, p31, p29], 31, 29),
    ] {
        let mut all = vec!["sketch-dist"];
        all.extend(&args);
        let out = run(&all);
        assert!(!out.status.success());
        assert!(out.stdout.is_empty(), "printed before refusing");
        let err = String::from_utf8_lossy(&out.stderr);
        assert!(err.contains(&format!("different k: {a} and {b}")), "{err}");
    }
}

// ---------------------------------------------------------------- rule 10

/// Rule 10 (no bare estimate): the header gives `shared` with `mismatches` and
/// `est_substitutions`, and every row fills `shared` in.
#[test]
fn rule_10_shared_is_always_given() {
    let fields: Vec<&str> = HEADER.split('\t').collect();
    let col = |name: &str| fields.iter().position(|&f| f == name).unwrap();
    let (shared, mismatches, est) = (col("shared"), col("mismatches"), col("est_substitutions"));
    let (s, _) = good_sketch();
    let empty = Sketch::from_profile(&make_profile(31, &BTreeMap::new()));
    let dir = tmp_dir("rule_10");
    let (fa, fe) = (dir.join("a.casts"), dir.join("empty.casts"));
    write_sketch(&fa, &s).unwrap();
    write_sketch(&fe, &empty).unwrap();
    // sketch_dist checks the header line is HEADER.
    for row in sketch_dist(&[&fa, &fe, &fa]) {
        assert!(row[shared].parse::<u64>().is_ok(), "{row:?}");
        assert!(
            !row[mismatches].is_empty() && !row[est].is_empty(),
            "{row:?}"
        );
    }
}
