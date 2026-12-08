//! Distance: self, symmetry, bounds, pairwise intrinsic, versions (ticket 4, #14).
//!
//! Spec issue #7 rules 1, 2, 3, 6, 10 and 11.
//!
//! Independent checks:
//! - `reference_pair` (in this file) computes `d` and `n` from two site sets with
//!   no code from `distance()`. It reads the sites from the crate's own profiles,
//!   so it checks the comparison, not the profiling.
//! - The a.fa and b.fa values signed off in ticket 1
//!   (tests/expected/m1/tiny_pairs.tsv) are read from that file.
//!
//! Limits, stated so that nobody reads more into these tests than they show:
//! - Rule 6 is checked on one seeded population of 102 profiles. A step that only
//!   fires on larger runs cannot be caught by a run of this size.
//! - The test genomes are a few hundred bases with up to about 3% divergence. They
//!   test the rules, not the 0 to 20 SNPs per Mb range of an outbreak.
//!
//! Proptest seeds each run at random. Set PROPTEST_RNG_SEED to repeat a run, and
//! turn any failure it finds into a named example test.
//!
//! Run: cargo test --test prop_distance

use cast::{distance, profile_assembly, Comparison, Profile, VersionError, SPEC_VERSION};
use proptest::prelude::*;
use std::collections::BTreeMap;
use std::fs;
use std::path::{Path, PathBuf};
use std::process::{Command, Output};
use std::sync::OnceLock;

const ROOT: &str = env!("CARGO_MANIFEST_DIR");
const KS: [usize; 3] = [11, 21, 31];

fn profile(contigs: &[Vec<u8>], k: usize) -> Profile {
    profile_assembly(contigs, k).unwrap().0
}

/// `d` and `n` from two (identifier, allele) sets, with no code from `distance()`.
fn reference_pair(a: &Profile, b: &Profile) -> (u64, u64) {
    let a: BTreeMap<u64, u8> = a.sites().iter().map(|s| (s.id, s.allele)).collect();
    let b: BTreeMap<u64, u8> = b.sites().iter().map(|s| (s.id, s.allele)).collect();
    let shared: Vec<u64> = a.keys().filter(|id| b.contains_key(id)).copied().collect();
    let d = shared.iter().filter(|id| a[id] != b[id]).count();
    (d as u64, shared.len() as u64)
}

fn rc(s: &[u8]) -> Vec<u8> {
    s.iter()
        .rev()
        .map(|b| match b {
            b'A' => b'T',
            b'C' => b'G',
            b'G' => b'C',
            _ => b'A',
        })
        .collect()
}

// ---------------------------------------------------------------- random isolates

/// Changes from the ancestor to one descendant: SNPs, perhaps a lost block, perhaps
/// a duplicated block (a new repeat, so some sites become multi-copy in this
/// isolate only), and perhaps one contig given as its reverse complement.
#[derive(Debug, Clone)]
struct Changes {
    snps: Vec<(prop::sample::Index, prop::sample::Index, u8)>,
    deletion: Option<(prop::sample::Index, prop::sample::Index, usize)>,
    duplication: Option<(prop::sample::Index, prop::sample::Index, usize)>,
    flip: Option<prop::sample::Index>,
}

fn changes() -> impl Strategy<Value = Changes> {
    let block = || {
        proptest::option::of((
            any::<prop::sample::Index>(),
            any::<prop::sample::Index>(),
            1usize..80,
        ))
    };
    (
        proptest::collection::vec(
            (
                any::<prop::sample::Index>(),
                any::<prop::sample::Index>(),
                prop::sample::select(b"ACGT".to_vec()),
            ),
            0..8,
        ),
        block(),
        block(),
        proptest::option::of(any::<prop::sample::Index>()),
    )
        .prop_map(|(snps, deletion, duplication, flip)| Changes {
            snps,
            deletion,
            duplication,
            flip,
        })
}

fn descend(anc: &[Vec<u8>], ch: &Changes) -> Vec<Vec<u8>> {
    let mut g = anc.to_vec();
    for (c, p, base) in &ch.snps {
        let c = c.index(g.len());
        let p = p.index(g[c].len());
        g[c][p] = *base;
    }
    if let Some((c, p, len)) = &ch.deletion {
        let c = c.index(g.len());
        let start = p.index(g[c].len());
        let end = (start + len).min(g[c].len());
        g[c].drain(start..end);
    }
    if let Some((c, p, len)) = &ch.duplication {
        let c = c.index(g.len());
        if !g[c].is_empty() {
            let start = p.index(g[c].len());
            let end = (start + len + 30).min(g[c].len());
            let copy = g[c][start..end].to_vec();
            g[c].extend_from_slice(&copy);
        }
    }
    if let Some(c) = &ch.flip {
        let c = c.index(g.len());
        g[c] = rc(&g[c]);
    }
    g
}

/// A random ancestor and two descendants that share most sites but not all.
fn related_pair() -> impl Strategy<Value = (Vec<Vec<u8>>, Vec<Vec<u8>>)> {
    let ancestor = proptest::collection::vec(
        proptest::collection::vec(prop::sample::select(b"ACGT".to_vec()), 40..600),
        1..3,
    );
    (ancestor, changes(), changes())
        .prop_map(|(anc, ca, cb)| (descend(&anc, &ca), descend(&anc, &cb)))
}

proptest! {
    // No failure files are written into the repository; a failing case is printed.
    #![proptest_config(ProptestConfig {
        cases: 300,
        failure_persistence: None,
        ..ProptestConfig::default()
    })]

    /// Rule 1: d(A, A) = 0 and n(A, A) = the site count of A.
    #[test]
    fn distance_to_self_is_zero((a, _) in related_pair(), k in prop::sample::select(KS.to_vec())) {
        let p = profile(&a, k);
        prop_assert_eq!(
            distance(&p, &p).unwrap(),
            Comparison { d: 0, n: p.sites().len() as u64 }
        );
    }

    /// Rules 2 and 3, and d and n against the plain set method.
    #[test]
    fn distance_is_symmetric_and_bounded(
        (a, b) in related_pair(),
        k in prop::sample::select(KS.to_vec()),
    ) {
        let (pa, pb) = (profile(&a, k), profile(&b, k));
        let ab = distance(&pa, &pb).unwrap();
        let ba = distance(&pb, &pa).unwrap();
        prop_assert_eq!(ab, ba);
        prop_assert!(ab.d <= ab.n);
        prop_assert!(ab.n <= pa.sites().len().min(pb.sites().len()) as u64);
        prop_assert_eq!((ab.d, ab.n), reference_pair(&pa, &pb));
    }
}

/// Rule 3 and rule 11 at n = 0: d = 0, and no per-Mb value is given.
#[test]
fn no_shared_site_gives_n_zero_and_no_rate() {
    let a = vec![b"ACGTTGCAAGGCTTACCGATAGGCATTCAGGATCCTAGG".to_vec()];
    let p = profile(&a, 11);
    let empty = profile(&[b"ACGT".to_vec()], 11);
    let c = distance(&p, &empty).unwrap();
    assert_eq!(c, Comparison { d: 0, n: 0 });
    assert_eq!(c.d_per_mb_shared(), None);
}

/// Rule 10 in the library: every pair of different k is refused, in both orders,
/// and the error names both values.
#[test]
fn different_k_is_refused() {
    let g = vec![read_fasta(&test_file("a.fa")).concat()];
    let ks = [3usize, 5, 11, 15, 21, 29, 31];
    let ps: Vec<Profile> = ks.iter().map(|&k| profile(&g, k)).collect();
    for (i, &ka) in ks.iter().enumerate() {
        for (j, &kb) in ks.iter().enumerate() {
            if i == j {
                continue;
            }
            let err = distance(&ps[i], &ps[j]).unwrap_err();
            assert_eq!(
                err,
                VersionError::K {
                    a: ka as u8,
                    b: kb as u8
                }
            );
            assert!(err.to_string().contains(&format!("{ka} and {kb}")), "{err}");
        }
    }
}

// ---------------------------------------------------------------- command line

fn test_file(name: &str) -> PathBuf {
    Path::new(ROOT).join("tests/test-files/m1").join(name)
}

fn out_dir(test: &str) -> PathBuf {
    let d = Path::new(env!("CARGO_TARGET_TMPDIR"))
        .join("prop_distance")
        .join(test);
    fs::create_dir_all(&d).unwrap();
    d
}

fn run(paths: &[&PathBuf]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_cast"))
        .arg("dist")
        .args(paths)
        .output()
        .expect("run cast")
}

fn read_fasta(path: &Path) -> Vec<Vec<u8>> {
    cast::read_assembly(path)
        .unwrap()
        .into_iter()
        .map(|c| c.seq)
        .collect()
}

fn write(dir: &Path, name: &str, p: &Profile) -> PathBuf {
    let path = dir.join(format!("{name}.castp"));
    cast::write_profile(&path, p).unwrap();
    path
}

/// One `cast dist` row: d, n and d_per_mb_shared as printed.
type Row = (u64, u64, String);

/// `cast dist` rows keyed by the unordered pair of input names (file stems).
/// Every row must be present: m inputs give m(m-1)/2 rows.
fn dist_rows(paths: &[&PathBuf]) -> BTreeMap<(String, String), Row> {
    let out = run(paths);
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    let stdout = String::from_utf8(out.stdout).unwrap();
    let mut lines = stdout.lines();
    assert_eq!(
        lines.next().unwrap(),
        "spec_version\ta_hash\tb_hash\td\tn\td_per_mb_shared\t\
         d_filtered\tn_filtered\tmasked_sites\tmasked_differences\tw\talpha"
    );
    let stem = |p: &PathBuf| p.file_stem().unwrap().to_str().unwrap().to_string();
    let mut rows = BTreeMap::new();
    let m = paths.len();
    let mut pairs = (0..m).flat_map(|i| (i + 1..m).map(move |j| (i, j)));
    for l in lines {
        let f: Vec<&str> = l.split('\t').collect();
        // Rule 11: every row carries n next to d, and the spec version.
        assert_eq!(f.len(), 12, "{l}");
        assert_eq!(f[0], SPEC_VERSION, "{l}");
        let (i, j) = pairs.next().expect("more rows than pairs");
        let (x, y) = (stem(paths[i]), stem(paths[j]));
        let key = if x <= y { (x, y) } else { (y, x) };
        let row = (
            f[3].parse().unwrap(),
            f[4].parse().unwrap(),
            f[5].to_string(),
        );
        assert!(rows.insert(key, row).is_none(), "an input name is repeated");
    }
    assert!(pairs.next().is_none(), "fewer rows than pairs");
    rows
}

/// d and n of a pair in tests/expected/m1/tiny_pairs.tsv (ticket 1, signed off).
fn ticket1_pair(a: &str, b: &str) -> (u64, u64) {
    let text =
        fs::read_to_string(Path::new(ROOT).join("tests/expected/m1/tiny_pairs.tsv")).unwrap();
    text.lines()
        .skip(1)
        .map(|l| l.split('\t').collect::<Vec<_>>())
        .find(|f| f[0] == a && f[1] == b)
        .map(|f| (f[2].parse().unwrap(), f[3].parse().unwrap()))
        .unwrap_or_else(|| panic!("{a} {b} not in tiny_pairs.tsv"))
}

/// The rule 6 population: a.fa, b.fa and 100 others, as profile files.
///
/// The others form a tree, not a star. Ten clades of ten; each clade starts from
/// a.fa or b.fa (alternately) with 2 shared SNPs, and one clade also carries a
/// dense block of 10 shared SNPs. Members add 1 to 3 private SNPs and may lose a
/// block. So the alleles that separate a from b are each carried by about half of
/// the population, as a recombination or homoplasy mask would look for.
struct Population {
    paths: Vec<PathBuf>,
    profiles: BTreeMap<String, Profile>,
}

fn population() -> &'static Population {
    static POP: OnceLock<Population> = OnceLock::new();
    POP.get_or_init(|| {
        let dir = out_dir("population");
        let a = read_fasta(&test_file("a.fa"));
        let b = read_fasta(&test_file("b.fa"));
        // A fixed simple generator (seed 14), so the population is the same every run.
        let mut x: u64 = 14;
        let mut next = |m: usize| {
            x = x
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            ((x >> 33) as usize) % m
        };
        let snp = |g: &mut Vec<Vec<u8>>, next: &mut dyn FnMut(usize) -> usize| {
            let c = next(g.len());
            let p = next(g[c].len());
            g[c][p] = b"ACGT"[next(4)];
        };
        let mut profiles = BTreeMap::new();
        let mut paths = Vec::new();
        for (name, g) in [("a", &a), ("b", &b)] {
            let p = profile(g, 31);
            paths.push(write(&dir, name, &p));
            profiles.insert(name.to_string(), p);
        }
        for clade in 0..10 {
            let mut root = if clade % 2 == 0 { a.clone() } else { b.clone() };
            for _ in 0..2 {
                snp(&mut root, &mut next);
            }
            if clade == 3 {
                // Dense shared block: 10 SNPs within 100 bases of contig 0.
                let start = next(root[0].len() - 100);
                for _ in 0..10 {
                    root[0][start + next(100)] = b"ACGT"[next(4)];
                }
            }
            for member in 0..10 {
                let mut g = root.clone();
                for _ in 0..1 + next(3) {
                    snp(&mut g, &mut next);
                }
                if next(3) == 0 {
                    let c = next(g.len());
                    let start = next(g[c].len());
                    let end = (start + 1 + next(60)).min(g[c].len());
                    g[c].drain(start..end);
                }
                let name = format!("o{clade}{member}");
                let p = profile(&g, 31);
                paths.push(write(&dir, &name, &p));
                profiles.insert(name, p);
            }
        }
        Population { paths, profiles }
    })
}

/// Rule 6, fixed orders: a with b gives the ticket 1 values alone, and with the
/// 100 others first, last, between, and reversed. Every pair of the full run
/// equals the plain set method on those two profiles alone.
#[test]
fn other_profiles_change_no_pair() {
    let pop = population();
    let (fa, fb) = (&pop.paths[0], &pop.paths[1]);
    let others: Vec<&PathBuf> = pop.paths[2..].iter().collect();
    let (d, n) = ticket1_pair("a.fa", "b.fa");
    let ab = ("a".to_string(), "b".to_string());
    let rate = format!("{:.3}", d as f64 / n as f64 * 1e6);
    assert_eq!(dist_rows(&[fa, fb])[&ab], (d, n, rate.clone()));

    let mut between = vec![fa];
    between.extend(&others[..50]);
    between.push(fb);
    between.extend(&others[50..]);
    let mut last = others.clone();
    last.extend([fb, fa]);
    let mut reversed = between.clone();
    reversed.reverse();
    let full = dist_rows(&between);
    assert_eq!(full.len(), 102 * 101 / 2);
    assert_eq!(full[&ab], (d, n, rate));
    assert_eq!(dist_rows(&last), full, "input order changed a pair");
    assert_eq!(dist_rows(&reversed), full, "input order changed a pair");
    for ((x, y), (d, n, _)) in &full {
        let want = reference_pair(&pop.profiles[x], &pop.profiles[y]);
        assert_eq!((*d, *n), want, "{x} with {y}");
    }
    // Rule 1 on the ticket 1 values: a with itself is d = 0, n = 201.
    let (d0, n0) = ticket1_pair("a.fa", "a.fa");
    assert_eq!(
        dist_rows(&[fa, fa])[&("a".to_string(), "a".to_string())],
        (d0, n0, "0.000".to_string())
    );
}

proptest! {
    #![proptest_config(ProptestConfig {
        cases: 40,
        failure_persistence: None,
        ..ProptestConfig::default()
    })]

    /// Rule 6, any order: a random subset of the population in a random order
    /// gives, for every pair, the same row as the full run.
    #[test]
    fn any_subset_in_any_order_gives_the_same_pairs(
        picked in prop::sample::subsequence((0..102usize).collect::<Vec<_>>(), 2..30)
            .prop_shuffle(),
    ) {
        let pop = population();
        static FULL: OnceLock<BTreeMap<(String, String), Row>> = OnceLock::new();
        let full = FULL.get_or_init(|| dist_rows(&pop.paths.iter().collect::<Vec<_>>()));
        let paths: Vec<&PathBuf> = picked.iter().map(|&i| &pop.paths[i]).collect();
        for (key, row) in dist_rows(&paths) {
            prop_assert_eq!(&row, &full[&key], "{:?}", key);
        }
    }
}

/// Copies a profile file with only its spec version string replaced. Record 0010
/// puts an 8-byte magic, a 1-byte length and then the version string at the start
/// of the file. Checks that the source carries this build's version.
fn with_version(src: &Path, dst: &Path, version: &str) -> PathBuf {
    let bytes = fs::read(src).unwrap();
    let vlen = bytes[8] as usize;
    assert_eq!(&bytes[9..9 + vlen], SPEC_VERSION.as_bytes());
    let mut changed = bytes[..8].to_vec();
    changed.push(version.len() as u8);
    changed.extend_from_slice(version.as_bytes());
    changed.extend_from_slice(&bytes[9 + vlen..]);
    fs::write(dst, changed).unwrap();
    dst.to_path_buf()
}

/// Rule 10 on the command line: a different k or spec version is refused before
/// anything is printed, whichever input is the odd one. For k, both values are
/// named. Since issue 27, a profile of a spec version that this build does not know
/// is refused when it is read, so that refusal names the version found and the
/// version this build supports. Two profiles that both carry the unknown version
/// are refused too (before issue 27 they were compared).
#[test]
fn dist_refuses_mixed_k_or_version() {
    let dir = out_dir("refuse");
    let a = read_fasta(&test_file("a.fa"));
    let p31 = profile(&a, 31);
    let f31 = write(&dir, "a31", &p31);
    let f31b = write(&dir, "b31", &profile(&read_fasta(&test_file("b.fa")), 31));
    let f21 = write(&dir, "a21", &profile(&a, 21));

    // The same profile under another version. "cast:2" does not occur in
    // SPEC_VERSION, so the checks below cannot pass by a substring match.
    let other = "cast:2".to_string();
    assert!(!other.contains(SPEC_VERSION));
    let fv = with_version(&f31, &dir.join("a_other_version.castp"), &other);
    match cast::read_profile(&fv) {
        Err(cast::CastIoError::UnsupportedSpecVersion {
            found, supported, ..
        }) => {
            assert_eq!(found, other);
            assert_eq!(supported, SPEC_VERSION);
        }
        x => panic!("profile of version {other} was not refused on read: {x:?}"),
    }

    // Both inputs carry the unknown version: still refused.
    let out = run(&[&fv, &fv]);
    assert!(!out.status.success());
    assert!(out.stdout.is_empty());
    let err = String::from_utf8_lossy(&out.stderr);
    let named = [
        format!("spec version \"{other}\" is not supported"),
        format!("(supported: {SPEC_VERSION})"),
    ];
    assert!(named.iter().all(|s| err.contains(s.as_str())), "{err}");

    let cases: [(&PathBuf, [String; 2]); 2] = [
        (&f21, ["31 and 21".to_string(), "21 and 31".to_string()]),
        (
            &fv,
            [
                format!("spec version \"{other}\" is not supported"),
                format!("(supported: {SPEC_VERSION})"),
            ],
        ),
    ];
    for (odd, names) in &cases {
        for order in [
            vec![*odd, &f31],
            vec![&f31, *odd],
            vec![&f31, &f31b, *odd],
            vec![&f31, *odd, &f31b],
        ] {
            let out = run(&order);
            assert!(!out.status.success(), "{order:?}");
            assert!(
                out.stdout.is_empty(),
                "printed before the refusal: {order:?}"
            );
            let err = String::from_utf8_lossy(&out.stderr);
            // k: both values in either order. Version: the found and the supported
            // version, both.
            let ok = if *odd == &fv {
                names.iter().all(|s| err.contains(s.as_str()))
            } else {
                names.iter().any(|s| err.contains(s.as_str()))
            };
            assert!(ok, "{err}");
        }
    }
}

/// Issue 31: until the first release the version is `cast:1-dev.N`, and N goes up
/// with every change that can change a profile. A build reads only its own N, so
/// two pre-release builds cannot compare profiles that may differ in meaning. The
/// plain release string and the neighbouring dev versions are all refused on read,
/// with the version found and the version supported named.
#[test]
fn read_refuses_other_pre_release_versions() {
    // A literal on purpose: a bump of N must be noticed here too.
    assert_eq!(SPEC_VERSION, "cast:1-dev.1");
    let dir = out_dir("dev_versions");
    let f = write(&dir, "a", &profile(&read_fasta(&test_file("a.fa")), 31));
    for other in ["cast:1", "cast:1-dev.0", "cast:1-dev.2", "cast:1-dev.10"] {
        let fv = with_version(
            &f,
            &dir.join(format!("{}.castp", other.replace(':', "_"))),
            other,
        );
        match cast::read_profile(&fv) {
            Err(cast::CastIoError::UnsupportedSpecVersion {
                found, supported, ..
            }) => {
                assert_eq!(found, other);
                assert_eq!(supported, SPEC_VERSION);
            }
            x => panic!("profile of version {other} was not refused on read: {x:?}"),
        }
    }
    // The file as written is read back.
    assert_eq!(cast::read_profile(&f).unwrap().spec_version(), SPEC_VERSION);
}
