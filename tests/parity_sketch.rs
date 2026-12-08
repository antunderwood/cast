//! Site-keyed sketch on the simulated set (issue 51; spec issue 48, independent
//! checks 1 and 3).
//!
//! On the 60 lab A profiles of `poc/sim.py` (seed 20261204), sketched by
//! `cast sketch` into CAST_SIM_DIR/casts:
//!
//! 1. Second implementation, tolerance 0. scripts/sketch_reference.py, written
//!    from SPEC 5, record 0012 and spec issue 48 without reading src/sketch.rs,
//!    gives for every profile the entries and the bytes of the sketch file, and for
//!    every one of the 1,770 pairs the `cast sketch-dist` row. The Rust sketch
//!    files and `cast sketch-dist` output must equal them byte for byte. The
//!    Python entry table must also equal tests/expected/m3/sim_sketch_entries.tsv,
//!    so a change on both sides at once is seen.
//! 2. Gates on the simulation truth and on sampling:
//!    - recall: for every outbreak (OB) isolate, every other lab A isolate within
//!      25 true SNPs (`pan` in truth.json) is in its candidate set, the isolates
//!      with `mismatches <= 2` (the PoC rule, spec issue 48), and every outbreak
//!      isolate has at least 1 such neighbour, so the gate cannot pass empty;
//!    - every pair more than 10,000 true SNPs apart has at least 1 mismatch, so an
//!      empty sketch or a bug that hides allele differences fails;
//!    - the number of distinct site identifiers kept, over the union of the 60
//!      profiles, is inside the 99.9% interval of a binomial with the union size
//!      and p = 1/1000 (see `binomial_interval`). Per-isolate counts are a report:
//!      the isolates share most sites, so they are one correlated draw;
//!    - each sketch file is header + 8 bytes per entry (record 0012).
//! 3. A report, not a gate: candidate set size per outbreak isolate, and
//!    `est_substitutions` against the truth for all pairs.
//!
//! The truth is written by the simulator, not by the profile or sketch code. The
//! simulated set has uniform clonal mutation and 2 imports, so recall here says
//! nothing about a real dominant clone (spec issue 48, check 5).
//!
//! The simulated set is not in the repository. Run:
//!
//!     scripts/run_parity.sh
//!
//! Plain `cargo test` lists these tests as ignored; `--ignored` without
//! CAST_SIM_DIR fails.

use cast::{distance, read_profile, Profile};
use sha2::{Digest, Sha256};
use std::collections::BTreeMap;
use std::collections::BTreeSet;
use std::fs;
use std::path::{Path, PathBuf};
use std::process::Command;
use std::sync::OnceLock;

const ROOT: &str = env!("CARGO_MANIFEST_DIR");
const DIST_HEADER: &str = "spec_version\ta_hash\tb_hash\tscale\ta_entries\tb_entries\tshared\t\
                           mismatches\tsite_jaccard\tmismatch_rate\test_substitutions";
const ENTRY_HEADER: &str = "name\tprofile_hash\tsites\tentries\tentries_sha256\tsketch_sha256";

/// Spec issue 48: candidate rule of the recall check, and the neighbour radius.
const MAX_MISMATCHES: u64 = 2;
const NEIGHBOUR_SNPS: i64 = 25;
/// Pairs above this many true SNPs must have at least 1 sketch mismatch (expected
/// mismatches about d / 1000, with d about half the truth between lineages).
const FAR_SNPS: i64 = 10_000;
/// SPEC 1 pins the scale.
const SCALE: u64 = 1000;
/// Two-sided 99.9% standard normal quantile, Phi^-1(0.9995) = 3.2905 (to 4 decimals).
const Z_999: f64 = 3.2905;

fn sim_dir() -> PathBuf {
    PathBuf::from(std::env::var("CAST_SIM_DIR").expect("set CAST_SIM_DIR (scripts/run_parity.sh)"))
}

fn read(path: &Path) -> String {
    fs::read_to_string(path).unwrap_or_else(|e| panic!("{}: {e}", path.display()))
}

/// Rows of a TSV file after its header, which must be `header`.
fn tsv(path: &Path, header: &str) -> Vec<Vec<String>> {
    let text = read(path);
    let mut lines = text.lines();
    assert_eq!(lines.next(), Some(header), "{}: header", path.display());
    lines
        .map(|l| l.split('\t').map(str::to_string).collect())
        .collect()
}

fn hex(bytes: &[u8]) -> String {
    bytes.iter().map(|b| format!("{b:02x}")).collect()
}

fn sha256_hex(bytes: &[u8]) -> String {
    hex(&Sha256::digest(bytes))
}

/// The 60 lab A names, from tests/expected/m1/sim_profiles.tsv, in name order (the
/// order of scripts/sketch_reference.py and of the files given to sketch-dist).
fn lab_a_names() -> &'static Vec<String> {
    static N: OnceLock<Vec<String>> = OnceLock::new();
    N.get_or_init(|| {
        let mut n: Vec<String> = tsv(
            &Path::new(ROOT).join("tests/expected/m1/sim_profiles.tsv"),
            "assembly\tinput_sha256\tsites\tpoc_profile_digest",
        )
        .into_iter()
        .map(|r| r[0].clone())
        .filter(|a| a.ends_with("@labA"))
        .collect();
        n.sort();
        assert_eq!(n.len(), 60);
        n
    })
}

fn sketch_path(name: &str) -> PathBuf {
    sim_dir().join("casts").join(format!("{name}.casts"))
}

/// The fields of a sketch file that these tests need, read by the record 0012
/// layout here rather than by the library reader.
struct SketchFile {
    bytes: Vec<u8>,
    version: String,
    profile_hash: String,
    entries: u64,
    header_len: usize,
}

fn sketch_file(name: &str) -> SketchFile {
    let path = sketch_path(name);
    let bytes = fs::read(&path).unwrap_or_else(|e| panic!("{}: {e}", path.display()));
    assert_eq!(&bytes[..8], b"CASTSKCH", "{name}: magic");
    let l = bytes[8] as usize;
    let version = String::from_utf8(bytes[9..9 + l].to_vec()).unwrap();
    let mut pos = 9 + l + 2; // k, input type
    let scale = u64::from_le_bytes(bytes[pos..pos + 8].try_into().unwrap());
    assert_eq!(scale, SCALE, "{name}: scale");
    pos += 8;
    let profile_hash = hex(&bytes[pos..pos + 32]);
    pos += 32;
    let entries = u64::from_le_bytes(bytes[pos..pos + 8].try_into().unwrap());
    pos += 8;
    SketchFile {
        bytes,
        version,
        profile_hash,
        entries,
        header_len: pos,
    }
}

/// `cast sketch-dist` on the 60 lab A sketches, in name order.
fn rust_dist() -> &'static String {
    static D: OnceLock<String> = OnceLock::new();
    D.get_or_init(|| {
        let out = Command::new(env!("CARGO_BIN_EXE_cast"))
            .arg("sketch-dist")
            .args(lab_a_names().iter().map(|n| sketch_path(n)))
            .output()
            .expect("run cast sketch-dist");
        assert!(
            out.status.success(),
            "cast sketch-dist failed: {}",
            String::from_utf8_lossy(&out.stderr)
        );
        String::from_utf8(out.stdout).unwrap()
    })
}

/// Python per-isolate rows, keyed by name.
fn python_entries() -> BTreeMap<String, Vec<String>> {
    tsv(
        &sim_dir().join("sketch_reference_entries.tsv"),
        ENTRY_HEADER,
    )
    .into_iter()
    .map(|r| (r[0].clone(), r))
    .collect()
}

/// Check 1a: every sketch file equals the one the Python reference builds, so the
/// entries (sites and alleles) are identical; the entry counts are equal; and the
/// Python table equals the recorded one.
#[test]
#[ignore = "needs the simulated set: scripts/run_parity.sh"]
fn sketch_entries_match_the_python_reference() {
    let python = python_entries();
    let names = lab_a_names();
    assert_eq!(
        python.keys().collect::<Vec<_>>(),
        names.iter().collect::<Vec<_>>(),
        "Python entry table does not cover the 60 lab A profiles"
    );
    for name in names {
        let p = &python[name];
        let f = sketch_file(name);
        assert_eq!(f.profile_hash, p[1], "{name}: source profile hash");
        assert_eq!(f.entries.to_string(), p[3], "{name}: entry count");
        assert_eq!(
            sha256_hex(&f.bytes[f.header_len..]),
            p[4],
            "{name}: entries differ from the Python reference"
        );
        assert_eq!(
            sha256_hex(&f.bytes),
            p[5],
            "{name}: sketch file differs from record 0012 as built by the Python reference"
        );
    }
    eprintln!(
        "sketch parity: {} lab A sketch files equal to scripts/sketch_reference.py, byte for byte",
        names.len()
    );
    let live = read(&sim_dir().join("sketch_reference_entries.tsv"));
    let recorded = read(&Path::new(ROOT).join("tests/expected/m3/sim_sketch_entries.tsv"));
    assert!(
        live == recorded,
        "scripts/sketch_reference.py entry table differs from tests/expected/m3/sim_sketch_entries.tsv"
    );
}

/// Check 1b: `cast sketch-dist` equals the Python rows for all 1,770 pairs, byte
/// for byte (tolerance 0, rates included).
#[test]
#[ignore = "needs the simulated set: scripts/run_parity.sh"]
fn sketch_dist_matches_the_python_reference() {
    let python = read(&sim_dir().join("sketch_reference.tsv"));
    let rust = rust_dist();
    assert_eq!(
        rust.lines().next(),
        Some(DIST_HEADER),
        "cast sketch-dist header"
    );
    assert_eq!(python.lines().count(), 1 + 60 * 59 / 2);
    if let Some((i, (r, p))) = rust
        .lines()
        .zip(python.lines())
        .enumerate()
        .find(|(_, (r, p))| r != p)
    {
        panic!(
            "cast sketch-dist differs from scripts/sketch_reference.py at line {}:\n  \
             rust:   {r}\n  python: {p}",
            i + 1
        );
    }
    assert_eq!(rust.lines().count(), python.lines().count(), "row count");
    assert_eq!(rust, &python, "line endings or trailing text differ");
    eprintln!(
        "sketch-dist parity: {} lab A pairs equal to scripts/sketch_reference.py, tolerance 0",
        python.lines().count() - 1
    );
}

/// The 99.9% interval (inclusive whole-number bounds) for a Binomial(n, p) count.
///
/// Normal approximation: mean n p plus or minus 3.2905 standard deviations,
/// sqrt(n p (1 - p)). It is used on the union of the lab A site identifiers
/// (about 2.5 million sites, n p about 2,500), where the binomial is very close to
/// normal (skewness (1 - 2p) / sqrt(n p (1 - p)), about 0.02), so the
/// approximation moves the bounds by well under one entry. The binomial model
/// holds if H behaves as a uniform hash of distinct identifiers, which is what
/// the gate tests. The set and the hash are fixed, so the result does not change
/// from run to run.
fn binomial_interval(n: u64, p: f64) -> (u64, u64) {
    let mean = n as f64 * p;
    let sd = (n as f64 * p * (1.0 - p)).sqrt();
    let lo = (mean - Z_999 * sd).ceil().max(0.0) as u64;
    let hi = (mean + Z_999 * sd).floor() as u64;
    (lo, hi)
}

/// Standard score of a Binomial(n, p) count.
fn binomial_z(count: u64, n: u64, p: f64) -> f64 {
    (count as f64 - n as f64 * p) / (n as f64 * p * (1.0 - p)).sqrt()
}

/// The 60 lab A profiles that scripts/run_parity.sh wrote with `cast profile`.
fn lab_a_profiles() -> &'static BTreeMap<String, Profile> {
    static P: OnceLock<BTreeMap<String, Profile>> = OnceLock::new();
    P.get_or_init(|| {
        lab_a_names()
            .iter()
            .map(|n| {
                let path = sim_dir().join("castp").join(format!("{n}.castp"));
                let p = read_profile(&path).unwrap_or_else(|e| panic!("{}: {e}", path.display()));
                (n.clone(), p)
            })
            .collect()
    })
}

/// Site identifiers of the entries of a sketch file (entry >> 2).
fn sketch_ids(f: &SketchFile) -> Vec<u64> {
    f.bytes[f.header_len..]
        .chunks_exact(8)
        .map(|c| u64::from_le_bytes(c.try_into().unwrap()) >> 2)
        .collect()
}

fn median(v: &mut [u64]) -> f64 {
    v.sort_unstable();
    let m = v.len() / 2;
    if v.len() % 2 == 1 {
        v[m] as f64
    } else {
        (v[m - 1] + v[m]) as f64 / 2.0
    }
}

/// One lab A pair: truth and the Rust sketch values.
struct Pair {
    a: String,
    b: String,
    truth: i64,
    /// An isolate of the pair carries a simulated import (truth_pairs.tsv).
    recomb: bool,
    shared: u64,
    mismatches: u64,
    /// `cast::distance` d on the two full profiles.
    d: u64,
}

/// Every lab A pair with its truth, from `cast sketch-dist`, truth_pairs.tsv and
/// `cast::distance` on the full profiles.
fn pairs() -> Vec<Pair> {
    let profiles = lab_a_profiles();
    let by_hash: BTreeMap<String, String> = lab_a_names()
        .iter()
        .map(|n| (sketch_file(n).profile_hash, n.clone()))
        .collect();
    let mut rust: BTreeMap<(String, String), (u64, u64)> = BTreeMap::new();
    for line in rust_dist().lines().skip(1) {
        let r: Vec<&str> = line.split('\t').collect();
        let (a, b) = (by_hash[r[1]].clone(), by_hash[r[2]].clone());
        let v = (r[6].parse().unwrap(), r[7].parse().unwrap());
        rust.insert((b.clone(), a.clone()), v);
        rust.insert((a, b), v);
    }
    let mut out = Vec::new();
    for r in tsv(&sim_dir().join("truth_pairs.tsv"), "a\tb\tpan\trecomb") {
        let key = (format!("{}@labA", r[0]), format!("{}@labA", r[1]));
        let Some(&(shared, mismatches)) = rust.get(&key) else {
            continue; // a lab B assembly: not sketched
        };
        let d = distance(&profiles[&key.0], &profiles[&key.1]).unwrap().d;
        out.push(Pair {
            a: r[0].clone(),
            b: r[1].clone(),
            truth: r[2].parse().unwrap(),
            recomb: r[3] == "1",
            shared,
            mismatches,
            d,
        });
    }
    assert_eq!(out.len(), 60 * 59 / 2, "lab A pairs with truth");
    out
}

/// Check 2 (gates) and check 3 (report). The report is printed first, so a gate
/// failure still prints it.
#[test]
#[ignore = "needs the simulated set: scripts/run_parity.sh"]
fn sketch_gates_against_the_simulated_truth() {
    let names = lab_a_names();
    let python = python_entries();
    let p = 1.0 / SCALE as f64;

    // Sizes (gate) and per-isolate entry counts (report).
    let mut size_fail = Vec::new();
    let (mut counts, mut sizes, mut zs) = (Vec::new(), Vec::new(), Vec::new());
    let mut header = 0;
    let mut kept_union: BTreeSet<u64> = BTreeSet::new();
    for name in names {
        let f = sketch_file(name);
        // Record 0012: magic 8, length 1, version L, k 1, input type 1, scale 8,
        // profile hash 32, entry count 8; 71 bytes for `cast:1-dev.1`.
        header = 8 + 1 + f.version.len() + 1 + 1 + 8 + 32 + 8;
        let want = header as u64 + 8 * f.entries;
        if f.bytes.len() as u64 != want {
            size_fail.push(format!("{name}: {} bytes, want {want}", f.bytes.len()));
        }
        kept_union.extend(sketch_ids(&f));
        let sites: u64 = python[name][2].parse().unwrap();
        zs.push(binomial_z(f.entries, sites, p));
        counts.push(f.entries);
        sizes.push(f.bytes.len() as u64);
    }
    let (cmin, cmax) = (*counts.iter().min().unwrap(), *counts.iter().max().unwrap());
    eprintln!(
        "\nentries per sketch: median {}, min {cmin}, max {cmax}; file bytes: median {}, \
         header {header}",
        median(&mut counts),
        median(&mut sizes)
    );
    // Report only. The 60 isolates share most of their sites, so their counts are
    // one correlated draw, not 60 independent ones: a shift of all z in one
    // direction is what one draw looks like. The gate is on the union below.
    zs.sort_by(f64::total_cmp);
    eprintln!(
        "per-isolate entry count z = (entries - sites p) / sqrt(sites p (1 - p)), report: \
         min {:.2}, median {:.2}, max {:.2}",
        zs[0],
        (zs[29] + zs[30]) / 2.0,
        zs[zs.len() - 1]
    );
    // Gate: the distinct site identifiers of the 60 profiles, each counted once,
    // against the distinct identifiers in the 60 sketches.
    let site_union: BTreeSet<u64> = lab_a_profiles()
        .values()
        .flat_map(|pr| pr.sites().iter().map(|s| s.id))
        .collect();
    let (n_union, k_union) = (site_union.len() as u64, kept_union.len() as u64);
    let (lo, hi) = binomial_interval(n_union, p);
    let union_ok = (lo..=hi).contains(&k_union) && kept_union.is_subset(&site_union);
    eprintln!(
        "union of lab A sites: {n_union}, kept {k_union}, z {:.2}; gate: 99.9% interval \
         {lo} to {hi} (|z| <= {Z_999})",
        binomial_z(k_union, n_union, p)
    );

    // Recall and candidate sets per outbreak isolate.
    let all = pairs();
    let mut lab: BTreeMap<&str, Vec<&Pair>> = BTreeMap::new();
    for pr in &all {
        lab.entry(&pr.a).or_default().push(pr);
        lab.entry(&pr.b).or_default().push(pr);
    }
    let mut missed = Vec::new();
    let mut no_neighbour = Vec::new();
    let (mut cand_sizes, mut cand_ob, mut recalls) = (Vec::new(), Vec::new(), Vec::new());
    let mut cand_other: BTreeSet<String> = BTreeSet::new();
    for (isolate, prs) in lab.iter().filter(|(n, _)| n.starts_with("OB")) {
        let other = |pr: &Pair| {
            if pr.a == *isolate {
                pr.b.clone()
            } else {
                pr.a.clone()
            }
        };
        let true_n: Vec<&&Pair> = prs.iter().filter(|pr| pr.truth <= NEIGHBOUR_SNPS).collect();
        if true_n.is_empty() {
            no_neighbour.push(isolate.to_string());
        }
        let cand: Vec<String> = prs
            .iter()
            .filter(|pr| pr.mismatches <= MAX_MISMATCHES)
            .map(|pr| other(pr))
            .collect();
        let found = true_n
            .iter()
            .filter(|pr| pr.mismatches <= MAX_MISMATCHES)
            .count();
        for pr in true_n.iter().filter(|pr| pr.mismatches > MAX_MISMATCHES) {
            missed.push(format!(
                "{isolate} misses {}: truth {}, shared {}, mismatches {}",
                other(pr),
                pr.truth,
                pr.shared,
                pr.mismatches
            ));
        }
        recalls.push(found as f64 / true_n.len().max(1) as f64);
        cand_sizes.push(cand.len() as u64);
        cand_ob.push(cand.iter().filter(|c| c.starts_with("OB")).count() as u64);
        cand_other.extend(cand.into_iter().filter(|c| !c.starts_with("OB")));
    }
    let n_ob = cand_sizes.len();
    eprintln!(
        "outbreak isolates: {n_ob}, each with at least 1 true neighbour: {}; recall of \
         neighbours within {NEIGHBOUR_SNPS} SNPs at mismatches <= {MAX_MISMATCHES}: mean {:.4}, \
         min {:.4}",
        no_neighbour.is_empty(),
        recalls.iter().sum::<f64>() / n_ob as f64,
        recalls.iter().cloned().fold(f64::INFINITY, f64::min)
    );
    eprintln!(
        "candidate set size per outbreak isolate (report): mean {:.1}, min {}, max {} \
         (of 59 others; PoC mean 49.0); outbreak candidates per isolate: min {}, max {}; \
         other candidates (any outbreak isolate): {}",
        cand_sizes.iter().sum::<u64>() as f64 / n_ob as f64,
        cand_sizes.iter().min().unwrap(),
        cand_sizes.iter().max().unwrap(),
        cand_ob.iter().min().unwrap(),
        cand_ob.iter().max().unwrap(),
        cand_other.into_iter().collect::<Vec<_>>().join(" ")
    );
    let ob_pairs: Vec<&Pair> = all
        .iter()
        .filter(|pr| pr.a.starts_with("OB") && pr.b.starts_with("OB"))
        .collect();
    eprintln!(
        "outbreak pairs: {}, max truth {}, max mismatches {}; pairs with shared = 0: {}",
        ob_pairs.len(),
        ob_pairs.iter().map(|pr| pr.truth).max().unwrap(),
        ob_pairs.iter().map(|pr| pr.mismatches).max().unwrap(),
        all.iter().filter(|pr| pr.shared == 0).count()
    );
    let recomb_ob: Vec<&&Pair> = ob_pairs.iter().filter(|pr| pr.recomb).collect();
    eprintln!(
        "outbreak pairs with an import: {}, mean truth {:.1}, mean profile d {:.1}, \
         max mismatches {} (truth excludes the import)",
        recomb_ob.len(),
        recomb_ob.iter().map(|pr| pr.truth as f64).sum::<f64>() / recomb_ob.len() as f64,
        recomb_ob.iter().map(|pr| pr.d as f64).sum::<f64>() / recomb_ob.len() as f64,
        recomb_ob.iter().map(|pr| pr.mismatches).max().unwrap()
    );
    for (a, b) in [("OB05", "OB06"), ("OB17", "OB27")] {
        if let Some(pr) = all.iter().find(|pr| pr.a == a && pr.b == b) {
            eprintln!(
                "  {a} {b}: truth {}, profile d {}, shared {}, mismatches {}",
                pr.truth, pr.d, pr.shared, pr.mismatches
            );
        }
    }

    // est_substitutions = mismatches * scale against the truth and the full
    // profile d (report).
    eprintln!("\nest_substitutions against truth (pan) and profile d, all lab A pairs (report):");
    eprintln!(
        "truth\tpairs\tmean_truth\tmean_profile_d\tmean_est\tmean_shared\tshare_est_0\t\
         max_mismatches"
    );
    let bins: [(i64, i64); 6] = [
        (0, 25),
        (26, 100),
        (101, 1000),
        (1001, 10_000),
        (10_001, 100_000),
        (100_001, i64::MAX),
    ];
    for (lo, hi) in bins {
        let b: Vec<&Pair> = all
            .iter()
            .filter(|pr| pr.truth >= lo && pr.truth <= hi)
            .collect();
        if b.is_empty() {
            continue;
        }
        let n = b.len() as f64;
        let mean = |f: &dyn Fn(&Pair) -> f64| b.iter().map(|pr| f(pr)).sum::<f64>() / n;
        let label = if hi == i64::MAX {
            format!("{lo}+")
        } else {
            format!("{lo}-{hi}")
        };
        eprintln!(
            "{label}\t{}\t{:.1}\t{:.1}\t{:.1}\t{:.1}\t{:.3}\t{}",
            b.len(),
            mean(&|pr| pr.truth as f64),
            mean(&|pr| pr.d as f64),
            mean(&|pr| (pr.mismatches * SCALE) as f64),
            mean(&|pr| pr.shared as f64),
            b.iter().filter(|pr| pr.mismatches == 0).count() as f64 / n,
            b.iter().map(|pr| pr.mismatches).max().unwrap()
        );
    }

    // A gate that an empty sketch, or a bug that hides allele differences, fails:
    // every pair more than 10,000 true SNPs apart has at least 1 mismatch.
    let far: Vec<&Pair> = all.iter().filter(|pr| pr.truth > FAR_SNPS).collect();
    let far_zero: Vec<String> = far
        .iter()
        .filter(|pr| pr.mismatches == 0)
        .map(|pr| {
            format!(
                "{} {}: truth {}, profile d {}, shared {}",
                pr.a, pr.b, pr.truth, pr.d, pr.shared
            )
        })
        .collect();
    eprintln!(
        "\npairs with truth above {FAR_SNPS}: {}, with 0 mismatches: {} (gate: 0); min \
         mismatches {}",
        far.len(),
        far_zero.len(),
        far.iter().map(|pr| pr.mismatches).min().unwrap_or(0)
    );

    assert!(
        missed.is_empty()
            && no_neighbour.is_empty()
            && !far.is_empty()
            && far_zero.is_empty()
            && size_fail.is_empty()
            && union_ok,
        "sketch gate failed (issue 51).\n\
         outbreak isolates with no true neighbour (recall gate would be empty): {}\n\
         true neighbours (within {NEIGHBOUR_SNPS} SNPs) not shortlisted: {}\n{}\n\
         pairs above {FAR_SNPS} true SNPs: {}, with 0 mismatches: {}\n{}\n\
         file size not header + 8 x entries: {}\n{}\n\
         union kept count {k_union} of {n_union} sites inside {lo} to {hi} and a subset: \
         {union_ok}",
        no_neighbour.join(" "),
        missed.len(),
        missed.join("\n"),
        far.len(),
        far_zero.len(),
        far_zero.join("\n"),
        size_fail.len(),
        size_fail.join("\n"),
    );
}
