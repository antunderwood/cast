//! Parity with the Python PoC on the simulated set (ticket 5, #15).
//!
//! Spec issue #7, independent check 2 (tolerance 0) and check 3 (three bounds gated,
//! issue 32; the rest reported), and rule 5 (contig order and strand do not change
//! the profile hash).
//!
//! Expected values: tests/expected/m1/sim_profiles.tsv and sim_pairs.tsv, recorded
//! from `poc/cast.py` in ticket 1 and signed off by Ant on issue 11. The accuracy
//! table is compared with `poc/results.json` (`cast_close_clonal_raw`).
//!
//! What parity shows: the Rust port gives the PoC's answers. It does not show that
//! the method is right where both share an assumption. The simulated set has no
//! ambiguous base (so records 0007 and 0011 are not tested here; see c.fa), no
//! assembly error in lab A, and no diverged repeat copies, so an overcount cannot
//! happen in it.
//!
//! The 70 simulated assemblies are not in the repository (about 90 MB). Run:
//!
//!     scripts/run_parity.sh
//!
//! It writes them with `python3 poc/sim.py <dir>` (seed 20261204) and runs the
//! ignored tests in this file with CAST_SIM_DIR set. Plain `cargo test` lists them
//! as ignored; `--ignored` without CAST_SIM_DIR fails. They never pass in silence.

use cast::{distance, profile_assembly, read_assembly, Profile};
use sha2::{Digest, Sha256};
use std::collections::{BTreeMap, BTreeSet};
use std::fmt::Write as _;
use std::fs;
use std::path::{Path, PathBuf};
use std::sync::OnceLock;

/// Accuracy gate on the clonal pairs (issue 32): the largest d above the truth,
/// and the largest d below it, that are allowed. Today both are 0 and 1: for the
/// PoC in poc/results.json (`cast_close_clonal_raw`), for this tool in the table
/// that scripts/run_parity.sh prints.
const MAX_OVER: i64 = 0;
const MAX_UNDER: i64 = 1;
/// Accuracy gate (issue 32, Ant 2026-12-07): the largest total of lost SNPs,
/// sum over the clonal pairs of (truth minus d) where d is below the truth.
/// Today 39: 39 pairs each 1 below. It is a ratchet on today's value, not a
/// biological tolerance. The run is deterministic, so a margin hides only real
/// loss. The unit is pair losses, not SNP sites: the 39 come from 3 true SNPs.
const MAX_UNDER_TOTAL: i64 = 39;

const ROOT: &str = env!("CARGO_MANIFEST_DIR");
const K: usize = 31;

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

fn expected(name: &str, header: &str) -> Vec<Vec<String>> {
    tsv(
        &Path::new(ROOT).join("tests/expected/m1").join(name),
        header,
    )
}

fn hex(bytes: &[u8]) -> String {
    bytes.iter().map(|b| format!("{b:02x}")).collect()
}

/// The PoC digest: SHA-256 of lines "<site_id decimal>\t<allele>\n" in ascending
/// site_id (tests/expected/m1/provenance.json). Not the SPEC 2.4 profile hash.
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

fn contigs(path: &Path) -> Vec<Vec<u8>> {
    read_assembly(path)
        .unwrap_or_else(|e| panic!("{}: {e}", path.display()))
        .into_iter()
        .map(|c| c.seq)
        .collect()
}

/// All 70 simulated profiles, made once and shared by the tests. Each input file
/// must be the one the PoC profiled (SHA-256 in sim_profiles.tsv).
fn sim_profiles() -> &'static BTreeMap<String, Profile> {
    static P: OnceLock<BTreeMap<String, Profile>> = OnceLock::new();
    P.get_or_init(|| {
        let dir = sim_dir();
        let rows = expected(
            "sim_profiles.tsv",
            "assembly\tinput_sha256\tsites\tpoc_profile_digest",
        );
        assert_eq!(rows.len(), 70);
        rows.iter()
            .map(|r| {
                let path = dir.join(format!("{}.fa", r[0]));
                let bytes = fs::read(&path).unwrap_or_else(|e| panic!("{}: {e}", path.display()));
                assert_eq!(
                    hex(&Sha256::digest(&bytes)),
                    r[1],
                    "{}: input file differs from the one the PoC profiled",
                    r[0]
                );
                (
                    r[0].clone(),
                    profile_assembly(&contigs(&path), K).unwrap().0,
                )
            })
            .collect()
    })
}

/// Every simulated profile matches the PoC (identifier, allele) set, and every
/// pair matches the PoC d and n with tolerance 0. A failure names the first
/// assembly or pair that differs. The sets are compared through the PoC digest,
/// so a failure names the assembly, not the site.
#[test]
#[ignore = "needs the simulated set: scripts/run_parity.sh"]
fn simulated_profiles_and_pairs_match_the_poc() {
    let profiles = sim_profiles();
    for r in expected(
        "sim_profiles.tsv",
        "assembly\tinput_sha256\tsites\tpoc_profile_digest",
    ) {
        let p = &profiles[&r[0]];
        assert_eq!(
            p.sites().len().to_string(),
            r[2],
            "first differing profile: {}",
            r[0]
        );
        assert_eq!(poc_digest(p), r[3], "first differing profile: {}", r[0]);
    }
    let pairs = expected("sim_pairs.tsv", "a\tb\td\tn");
    assert_eq!(pairs.len(), 70 * 69 / 2);
    let mut lab_a = 0;
    for r in &pairs {
        let c = distance(&profiles[&r[0]], &profiles[&r[1]]).unwrap();
        assert_eq!(
            (c.d.to_string(), c.n.to_string()),
            (r[2].clone(), r[3].clone()),
            "first differing pair: {} with {} (Rust d, n left; PoC right)",
            r[0],
            r[1]
        );
        lab_a += (r[0].ends_with("@labA") && r[1].ends_with("@labA")) as usize;
    }
    assert_eq!(lab_a, 60 * 59 / 2);
    eprintln!(
        "parity: 70 profiles and {} pairs match the PoC ({lab_a} lab A pairs, the spec \
         gate, and {} pairs with a lab B assembly)",
        pairs.len(),
        pairs.len() - lab_a
    );
}

fn revcomp(s: &[u8]) -> Vec<u8> {
    s.iter()
        .rev()
        .map(|b| match b.to_ascii_uppercase() {
            b'A' => b'T',
            b'C' => b'G',
            b'G' => b'C',
            b'T' => b'A',
            b'R' => b'Y',
            b'Y' => b'R',
            b'K' => b'M',
            b'M' => b'K',
            b'B' => b'V',
            b'V' => b'B',
            b'D' => b'H',
            b'H' => b'D',
            x => x, // N, S, W and others are their own complement
        })
        .collect()
}

/// Rule 5: contigs in another order, or reverse-complemented, give the same hash.
fn check_rule_5(name: &str, c: &[Vec<u8>]) {
    assert!(c.len() > 1, "{name}: needs several contigs");
    let hash = |x: &[Vec<u8>]| profile_assembly(x, K).unwrap().0.hash();
    let original = hash(c);
    let reordered: Vec<Vec<u8>> = c.iter().rev().cloned().collect();
    let all_rc: Vec<Vec<u8>> = c.iter().map(|s| revcomp(s)).collect();
    let mixed: Vec<Vec<u8>> = c
        .iter()
        .rev()
        .enumerate()
        .map(|(i, s)| if i % 2 == 0 { revcomp(s) } else { s.clone() })
        .collect();
    assert_eq!(hash(&reordered), original, "{name}: order");
    assert_eq!(hash(&all_rc), original, "{name}: strand");
    assert_eq!(hash(&mixed), original, "{name}: order and strand");
}

/// Rule 5 on the hand-written files, which hold N, IUPAC codes and lowercase.
/// c.fa is one contig, so it is split into three pieces first.
#[test]
fn rule_5_on_the_hand_written_files() {
    for name in ["a.fa", "b.fa"] {
        check_rule_5(
            name,
            &contigs(&Path::new(ROOT).join("tests/test-files/m1").join(name)),
        );
    }
    let c = contigs(&Path::new(ROOT).join("tests/test-files/m1/c.fa")).concat();
    let pieces = vec![c[..70].to_vec(), c[70..150].to_vec(), c[150..].to_vec()];
    check_rule_5("c.fa in 3 pieces", &pieces);
}

/// Rule 5 on simulated assemblies of 34 to 122 contigs.
#[test]
#[ignore = "needs the simulated set: scripts/run_parity.sh"]
fn rule_5_on_simulated_assemblies() {
    let dir = sim_dir();
    for name in ["L1_bg0@labA", "OB00@labA", "OB00@labB"] {
        check_rule_5(name, &contigs(&dir.join(format!("{name}.fa"))));
    }
}

/// Spec check 3: CAST d against the simulated truth. Gated on three bounds (Ant,
/// 2026-12-07, issue 32); everything else is a report.
///
/// Main table: clonal pairs with at most 50 true SNPs and no recombinant isolate,
/// lab A assemblies, as in poc/analyse.py, printed next to poc/results.json. The
/// truth is `pan` in truth.json: substitutions in the sequence both isolates
/// carry, written by the simulator (poc/sim.py), not by the profile or distance
/// code. The gate, checked after all tables are printed, on these pairs:
/// - no pair has d above the true distance (`MAX_OVER`). A higher d is a false
///   SNP, which can split a true outbreak case off. Lab A has no assembly errors
///   and identical IS copies, so on this set the bound catches code faults only,
///   not real-data overcount (assembly errors, diverged repeats).
/// - no pair has d more than `MAX_UNDER` below the truth. A lower d is lost real
///   SNPs, which can link isolates that are not close. Today 39 pairs are 1 below
///   (set `MAX_UNDER` to 0 to list them). The review of issue 32 traced them to 3
///   SNPs within 15 bp of a contig end, whose flanks the assembly does not hold.
/// - the total undercount, sum of (truth minus d) over pairs below the truth, is
///   at most `MAX_UNDER_TOTAL`. This catches a change that loses a SNP in many
///   pairs while each pair stays only 1 below, which the bound above passes.
///
/// A change to the code and to the expected values in one PR is still caught. A
/// change that improves accuracy passes. Also reported: threshold calls on those
/// pairs, recombinant pairs (milestone 1 has no recombination filter), and lab B
/// assemblies against lab A (not gated).
///
/// scripts/run_parity.sh flattens truth.json and results.json into two TSV files
/// in CAST_SIM_DIR (Python standard library only), so no JSON reader is needed.
#[test]
#[ignore = "needs the simulated set: scripts/run_parity.sh"]
fn accuracy_gate_against_the_simulated_truth() {
    let dir = sim_dir();
    let profiles = sim_profiles();
    let d = |a: &str, b: &str| distance(&profiles[a], &profiles[b]).unwrap().d as i64;
    let truth = tsv(&dir.join("truth_pairs.tsv"), "a\tb\tpan\trecomb");
    let mut clonal: Vec<(String, String, i64, i64)> = Vec::new();
    let mut recomb: Vec<i64> = Vec::new();
    for r in &truth {
        let t: i64 = r[2].parse().unwrap();
        if t > 50 {
            continue;
        }
        let (a, b) = (format!("{}@labA", r[0]), format!("{}@labA", r[1]));
        let x = d(&a, &b);
        if r[3] == "1" {
            recomb.push(x - t);
        } else {
            clonal.push((r[0].clone(), r[1].clone(), t, x));
        }
    }
    // Pair selection is not the accuracy gate, but it must match the PoC.
    assert_eq!(
        clonal.len(),
        703,
        "clonal pair selection differs from the PoC"
    );

    let n = clonal.len() as f64;
    let err: Vec<i64> = clonal.iter().map(|c| c.3 - c.2).collect();
    let sum_t: i64 = clonal.iter().map(|c| c.2).sum();
    let sum_d: i64 = clonal.iter().map(|c| c.3).sum();
    let rust = [
        ("n", clonal.len().to_string()),
        (
            "exact",
            format!("{:.4}", err.iter().filter(|&&e| e == 0).count() as f64 / n),
        ),
        (
            "within1",
            format!(
                "{:.4}",
                err.iter().filter(|e| e.abs() <= 1).count() as f64 / n
            ),
        ),
        (
            "mae",
            format!("{:.4}", err.iter().map(|e| e.abs()).sum::<i64>() as f64 / n),
        ),
        (
            "recall",
            format!("{:.4}", sum_d as f64 / sum_t.max(1) as f64),
        ),
        ("max_over", err.iter().max().unwrap().to_string()),
        (
            "max_under",
            err.iter().map(|e| -e).max().unwrap().to_string(),
        ),
    ];
    let poc: BTreeMap<String, String> = tsv(&dir.join("poc_close_clonal.tsv"), "measure\tpoc")
        .into_iter()
        .map(|r| (r[0].clone(), r[1].clone()))
        .collect();
    eprintln!(
        "\nLab A pairs with at most 50 true SNPs, no recombinant. Gated: max_over <= {MAX_OVER},"
    );
    eprintln!(
        "max_under <= {MAX_UNDER}, total undercount <= {MAX_UNDER_TOTAL}. The rest of this\n\
         table and the tables below are a report."
    );
    eprintln!("This set has no assembly errors in lab A and no diverged repeats, so an");
    eprintln!("overcount cannot happen here; the table inherits the PoC's answers.");
    eprintln!("measure\trust\tpoc");
    for (m, v) in &rust {
        let p = poc
            .get(*m)
            .map_or("NA".to_string(), |x| match x.parse::<f64>() {
                Ok(f) if x.contains('.') => format!("{f:.4}"),
                _ => x.clone(),
            });
        eprintln!("{m}\t{v}\t{p}");
    }

    eprintln!("\nThreshold calls on the same pairs: linked when d <= t.");
    eprintln!("t\tlinked_in_truth\tfalse_links\tfalse_splits");
    for t in [0i64, 2, 5, 10, 20] {
        let truly = clonal.iter().filter(|c| c.2 <= t).count();
        let false_link = clonal.iter().filter(|c| c.3 <= t && c.2 > t).count();
        let false_split = clonal.iter().filter(|c| c.3 > t && c.2 <= t).count();
        eprintln!("{t}\t{truly}\t{false_link}\t{false_split}");
    }

    eprintln!(
        "\nRecombinant pairs, at most 50 true SNPs (milestone 1 has no recombination filter):"
    );
    eprintln!(
        "pairs {}\td minus truth: min {} max {}",
        recomb.len(),
        recomb.iter().min().unwrap_or(&0),
        recomb.iter().max().unwrap_or(&0)
    );

    // Lab B: the same 10 isolates assembled again, with 2 base errors each.
    eprintln!("\nLab B against lab A (same isolate, 2 simulated assembly errors):");
    let clonal_set: BTreeMap<(String, String), i64> = clonal
        .iter()
        .flat_map(|c| {
            [
                ((c.0.clone(), c.1.clone()), c.2),
                ((c.1.clone(), c.0.clone()), c.2),
            ]
        })
        .collect();
    let names: BTreeSet<&str> = profiles
        .keys()
        .filter_map(|k| k.strip_suffix("@labB"))
        .collect();
    let mut shift: BTreeMap<i64, usize> = BTreeMap::new();
    for ob in &names {
        let (a, b) = (format!("{ob}@labA"), format!("{ob}@labB"));
        eprintln!("{ob}\td(labA, labB) = {}", d(&a, &b));
        for ((x, y), _) in clonal_set.range((ob.to_string(), String::new())..) {
            if x != ob {
                break;
            }
            let other = format!("{y}@labA");
            *shift.entry(d(&b, &other) - d(&a, &other)).or_default() += 1;
        }
    }
    eprintln!("change in d to clonal neighbours (lab B minus lab A): {shift:?}");

    // The gate (issue 32), after the report so that a failure still prints it.
    let over: Vec<String> = clonal
        .iter()
        .filter(|c| c.3 - c.2 > MAX_OVER)
        .map(|c| format!("{} {}: truth {}, d {}", c.0, c.1, c.2, c.3))
        .collect();
    let under: Vec<String> = clonal
        .iter()
        .filter(|c| c.2 - c.3 > MAX_UNDER)
        .map(|c| format!("{} {}: truth {}, d {}", c.0, c.1, c.2, c.3))
        .collect();
    let under_total: i64 = clonal.iter().map(|c| (c.2 - c.3).max(0)).sum();
    eprintln!("total undercount on these pairs: {under_total} (gate: <= {MAX_UNDER_TOTAL})");
    // At most 20 pairs per bound in the message; the counts are exact.
    let first = |v: &[String]| v.iter().take(20).cloned().collect::<Vec<_>>().join("\n");
    assert!(
        over.is_empty() && under.is_empty() && under_total <= MAX_UNDER_TOTAL,
        "accuracy gate failed on clonal pairs (issue 32).\n\
         d above truth by more than {MAX_OVER} (false SNPs, risk of a false split): {}\n{}\n\
         d below truth by more than {MAX_UNDER} (lost SNPs, risk of a false link): {}\n{}\n\
         total undercount {under_total}, allowed {MAX_UNDER_TOTAL} (lost SNPs over many pairs, \
         risk of false links)",
        over.len(),
        first(&over),
        under.len(),
        first(&under)
    );
}
