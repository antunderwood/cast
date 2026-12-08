//! Recombination filter on the simulated set (issue 42; spec issue 39, independent
//! checks 1 and 2, and rule 9).
//!
//! Three checks on the 60 lab A profiles of `poc/sim.py` (seed 20261204):
//!
//! 1. Second implementation, tolerance 0: for every one of the 1,770 lab A pairs,
//!    `filtered_distance` gives the same d, n, filtered d, filtered n and masked
//!    counts as `recomb_filter_free` in analysis/flank_rescue/rescue.py, run by
//!    scripts/recomb_reference.py on the same profile files. The Python output must
//!    also equal tests/expected/m2/sim_filtered.tsv, so a change on either side is
//!    seen.
//! 2. Simulation truth, gated: on the recombinant pairs (OB05 or OB17 in the pair)
//!    with at most 50 true SNPs, the mean absolute error of filtered d is under 2,
//!    and no pair is more than 1 above or 1 below the truth.
//! 3. No masking under uniform clonal mutation: on the 703 clonal pairs (no
//!    recombinant, at most 50 true SNPs), filtered d equals unfiltered d. The
//!    simulator places clonal SNPs uniformly, so this does not show that real
//!    clusters of clonal SNPs are kept (see the unit test
//!    `three_clustered_clonal_snps_are_masked` in src/recomb.rs).
//!
//! These are regression checks on 2 simulated 15 kb imports from one lineage about
//! 1.7% divergent, not a validation of the filter on short or near-relative imports.
//!
//! The truth is `pan` in truth.json, written by the simulator, not by the profile
//! or filter code. Imports are not counted in it, but clonal SNPs inside an
//! imported segment are, and no import filter can recover those.
//!
//! The simulated set is not in the repository. Run:
//!
//!     scripts/run_parity.sh
//!
//! It writes the assemblies, profiles the 60 lab A ones with `cast profile` into
//! CAST_SIM_DIR/castp, runs scripts/recomb_reference.py into
//! CAST_SIM_DIR/recomb_reference.tsv, and runs the ignored tests here. Plain
//! `cargo test` lists them as ignored; `--ignored` without CAST_SIM_DIR fails.

use cast::{filtered_distance, read_profile, FilterParams, FilteredComparison, Profile};
use sha2::{Digest, Sha256};
use std::collections::BTreeMap;
use std::fmt::Write as _;
use std::fs;
use std::path::{Path, PathBuf};
use std::sync::OnceLock;

/// Gate on the recombinant pairs (spec issue 39, independent check 1).
const MAX_MAE: f64 = 2.0;
const MAX_OVER: i64 = 1;
const MAX_UNDER: i64 = 1;

const ROOT: &str = env!("CARGO_MANIFEST_DIR");
const HEADER: &str = "a\tb\td\tn\td_filtered\tn_filtered\tmasked_sites\tmasked_differences";

fn sim_dir() -> PathBuf {
    PathBuf::from(std::env::var("CAST_SIM_DIR").expect("set CAST_SIM_DIR (scripts/run_parity.sh)"))
}

/// Rows of a TSV file after its header, which must be `header`.
fn tsv(path: &Path, header: &str) -> Vec<Vec<String>> {
    let text = fs::read_to_string(path).unwrap_or_else(|e| panic!("{}: {e}", path.display()));
    let mut lines = text.lines();
    assert_eq!(lines.next(), Some(header), "{}: header", path.display());
    lines
        .map(|l| l.split('\t').map(str::to_string).collect())
        .collect()
}

fn hex(bytes: &[u8]) -> String {
    bytes.iter().map(|b| format!("{b:02x}")).collect()
}

/// The PoC digest of tests/expected/m1/provenance.json (as in tests/parity_poc.rs).
fn poc_digest(p: &Profile) -> String {
    let mut h = Sha256::new();
    let mut line = String::new();
    for s in p.sites() {
        line.clear();
        writeln!(line, "{}\t{}", s.id, s.allele as char).unwrap();
        h.update(line.as_bytes());
    }
    hex(&h.finalize())
}

/// The 60 lab A profiles that scripts/run_parity.sh wrote with `cast profile`.
/// Each must hold the sites the PoC recorded (tests/expected/m1/sim_profiles.tsv),
/// so the files are those of the simulated set and not left from another run.
fn lab_a_profiles() -> &'static BTreeMap<String, Profile> {
    static P: OnceLock<BTreeMap<String, Profile>> = OnceLock::new();
    P.get_or_init(|| {
        let dir = sim_dir().join("castp");
        let rows = tsv(
            &Path::new(ROOT).join("tests/expected/m1/sim_profiles.tsv"),
            "assembly\tinput_sha256\tsites\tpoc_profile_digest",
        );
        let out: BTreeMap<String, Profile> = rows
            .iter()
            .filter(|r| r[0].ends_with("@labA"))
            .map(|r| {
                let path = dir.join(format!("{}.castp", r[0]));
                let p = read_profile(&path).unwrap_or_else(|e| panic!("{}: {e}", path.display()));
                assert_eq!(
                    poc_digest(&p),
                    r[3],
                    "{}: profile differs from the PoC one",
                    r[0]
                );
                (r[0].clone(), p)
            })
            .collect();
        assert_eq!(out.len(), 60);
        out
    })
}

/// Rust filtered values for every lab A pair (a before b in name order), at the
/// SPEC 4 defaults. The pairs are shared out over threads; the map is keyed by
/// pair, so the result does not depend on the thread count.
fn rust_pairs() -> &'static BTreeMap<(String, String), FilteredComparison> {
    static P: OnceLock<BTreeMap<(String, String), FilteredComparison>> = OnceLock::new();
    P.get_or_init(|| {
        let profiles = lab_a_profiles();
        let names: Vec<&String> = profiles.keys().collect();
        let mut pairs = Vec::new();
        for (i, a) in names.iter().enumerate() {
            for b in &names[i + 1..] {
                pairs.push(((*a).clone(), (*b).clone()));
            }
        }
        let threads = std::thread::available_parallelism().map_or(1, |n| n.get());
        let chunk = pairs.len().div_ceil(threads);
        let params = FilterParams::default();
        std::thread::scope(|s| {
            let handles: Vec<_> = pairs
                .chunks(chunk)
                .map(|part| {
                    s.spawn(move || {
                        part.iter()
                            .map(|(a, b)| {
                                let c =
                                    filtered_distance(&profiles[a], &profiles[b], &params).unwrap();
                                ((a.clone(), b.clone()), c)
                            })
                            .collect::<Vec<_>>()
                    })
                })
                .collect();
            handles
                .into_iter()
                .flat_map(|h| h.join().unwrap())
                .collect()
        })
    })
}

fn row(a: &str, b: &str, c: &FilteredComparison) -> Vec<String> {
    vec![
        a.to_string(),
        b.to_string(),
        c.unfiltered.d.to_string(),
        c.unfiltered.n.to_string(),
        c.filtered.d.to_string(),
        c.filtered.n.to_string(),
        c.masked_sites.to_string(),
        c.masked_differences.to_string(),
    ]
}

/// Check 1: Rust equals the Python F1 on every lab A pair, tolerance 0, and the
/// Python output equals the recorded expected values.
#[test]
#[ignore = "needs the simulated set: scripts/run_parity.sh"]
fn filtered_values_match_the_python_reference() {
    let python_path = sim_dir().join("recomb_reference.tsv");
    let expected_path = Path::new(ROOT).join("tests/expected/m2/sim_filtered.tsv");
    let python = tsv(&python_path, HEADER);
    let rust = rust_pairs();
    assert_eq!(python.len(), 60 * 59 / 2);
    assert_eq!(rust.len(), python.len());
    let mut changed = 0;
    for p in &python {
        let c = rust
            .get(&(p[0].clone(), p[1].clone()))
            .unwrap_or_else(|| panic!("pair {} {} not in the Rust set", p[0], p[1]));
        assert_eq!(
            &row(&p[0], &p[1], c),
            p,
            "first differing pair (Rust left, Python right; columns {HEADER})"
        );
        changed += (c.masked_sites > 0) as usize;
    }
    eprintln!(
        "recomb parity: {} lab A pairs equal to recomb_filter_free, tolerance 0 \
         ({changed} with masked sites)",
        python.len()
    );
    // After the Rust check, so that a Rust difference is named first.
    let read = |p: &Path| fs::read_to_string(p).unwrap_or_else(|e| panic!("{}: {e}", p.display()));
    let (live, recorded) = (read(&python_path), read(&expected_path));
    if live != recorded {
        let first = live
            .lines()
            .zip(recorded.lines())
            .position(|(a, b)| a != b)
            .unwrap_or_else(|| live.lines().count().min(recorded.lines().count()));
        panic!(
            "scripts/recomb_reference.py output differs from tests/expected/m2/sim_filtered.tsv \
             at line {}:\n  live:     {:?}\n  recorded: {:?}",
            first + 1,
            live.lines().nth(first),
            recorded.lines().nth(first)
        );
    }
}

/// One pair with its truth and Rust values.
struct Scored {
    a: String,
    b: String,
    truth: i64,
    d: i64,
    d_filtered: i64,
    n: u64,
    n_filtered: u64,
}

/// The lab A pairs with at most 50 true SNPs: (recombinant, clonal).
fn scored() -> (Vec<Scored>, Vec<Scored>) {
    let rust = rust_pairs();
    let (mut recomb, mut clonal) = (Vec::new(), Vec::new());
    for r in tsv(&sim_dir().join("truth_pairs.tsv"), "a\tb\tpan\trecomb") {
        let t: i64 = r[2].parse().unwrap();
        if t > 50 {
            continue;
        }
        let (x, y) = (format!("{}@labA", r[0]), format!("{}@labA", r[1]));
        let key = if x < y { (x, y) } else { (y, x) };
        let c = &rust[&key];
        let s = Scored {
            a: r[0].clone(),
            b: r[1].clone(),
            truth: t,
            d: c.unfiltered.d as i64,
            d_filtered: c.filtered.d as i64,
            n: c.unfiltered.n,
            n_filtered: c.filtered.n,
        };
        if r[3] == "1" {
            recomb.push(s);
        } else {
            clonal.push(s);
        }
    }
    (recomb, clonal)
}

/// exact share, mean absolute error, max over, max under of `d - truth`.
fn accuracy(err: &[i64]) -> (f64, f64, i64, i64) {
    let n = err.len() as f64;
    (
        err.iter().filter(|&&e| e == 0).count() as f64 / n,
        err.iter().map(|e| e.abs()).sum::<i64>() as f64 / n,
        err.iter().copied().max().unwrap_or(0).max(0),
        err.iter().map(|e| -e).max().unwrap_or(0).max(0),
    )
}

/// Checks 2 and 3, with the accuracy table. The gates are checked after the table
/// is printed, so a failure still prints it.
#[test]
#[ignore = "needs the simulated set: scripts/run_parity.sh"]
fn filter_accuracy_gate_against_the_simulated_truth() {
    let (recomb, clonal) = scored();
    assert_eq!(
        clonal.len(),
        703,
        "clonal pair selection differs from tests/parity_poc.rs"
    );
    // Spec issue 39: 77 recombinant pairs (OB05 or OB17 with an outbreak isolate).
    assert_eq!(
        recomb.len(),
        77,
        "recombinant pair selection differs from spec issue 39"
    );
    eprintln!("\nLab A pairs with at most 50 true SNPs. Error = d minus truth (pan).");
    eprintln!("Gated: recombinant filtered mae < {MAX_MAE}, max_over <= {MAX_OVER}, max_under <= {MAX_UNDER};");
    eprintln!("clonal filtered d equal to unfiltered d. The rest is a report.");
    eprintln!("pairs\tcount\td\texact\tmae\tmax_over\tmax_under");
    for (label, set) in [("recombinant", &recomb), ("clonal", &clonal)] {
        for (which, err) in [
            (
                "unfiltered",
                set.iter().map(|s| s.d - s.truth).collect::<Vec<_>>(),
            ),
            (
                "filtered",
                set.iter().map(|s| s.d_filtered - s.truth).collect(),
            ),
        ] {
            let (exact, mae, over, under) = accuracy(&err);
            eprintln!(
                "{label}\t{}\t{which}\t{exact:.4}\t{mae:.4}\t{over}\t{under}",
                set.len()
            );
        }
    }
    let masked: u64 = recomb.iter().map(|s| s.n - s.n_filtered).sum();
    eprintln!(
        "recombinant pairs: {masked} shared sites masked in total, {} pairs with sites masked",
        recomb.iter().filter(|s| s.n_filtered < s.n).count()
    );

    let off: Vec<String> = recomb
        .iter()
        .filter(|s| s.d_filtered - s.truth > MAX_OVER || s.truth - s.d_filtered > MAX_UNDER)
        .map(|s| {
            format!(
                "{} {}: truth {}, d {}, filtered d {} (n {}, filtered n {})",
                s.a, s.b, s.truth, s.d, s.d_filtered, s.n, s.n_filtered
            )
        })
        .collect();
    let (_, mae, _, _) = accuracy(
        &recomb
            .iter()
            .map(|s| s.d_filtered - s.truth)
            .collect::<Vec<_>>(),
    );
    let clonal_changed: Vec<String> = clonal
        .iter()
        .filter(|s| s.d_filtered != s.d)
        .map(|s| {
            format!(
                "{} {}: truth {}, d {}, filtered d {}",
                s.a, s.b, s.truth, s.d, s.d_filtered
            )
        })
        .collect();
    assert!(
        !recomb.is_empty() && mae < MAX_MAE && off.is_empty() && clonal_changed.is_empty(),
        "recombination filter gate failed (issue 42).\n\
         recombinant pairs: {}, filtered mae {mae:.4} (must be under {MAX_MAE})\n\
         recombinant pairs more than {MAX_OVER} over or {MAX_UNDER} under the truth: {}\n{}\n\
         clonal pairs whose d the filter changed: {}\n{}",
        recomb.len(),
        off.len(),
        off.join("\n"),
        clonal_changed.len(),
        clonal_changed.join("\n")
    );
}
