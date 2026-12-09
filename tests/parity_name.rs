//! Naming under the leader rule on the simulated set (issue 62; spec issue 57,
//! independent checks 1 and 3).
//!
//! scripts/run_parity.sh writes into CAST_SIM_DIR/name the snapshot lists S1, S2
//! and S3 (the 60 lab A isolates of `poc/sim.py`, seed 20261204, 20 per snapshot
//! in publication order; dates and split in scripts/run_parity.sh), `cast dist` on
//! all 1,770 pairs, and the outputs of `cast name build` and of
//! scripts/name_reference.py, a second implementation of SPEC 7.3 written without
//! reading src/name.rs. Checks, tolerance 0:
//!
//! 1. The two founder tables are byte-identical, and equal to
//!    tests/expected/m4/sim_founder_table.tsv, so a change on both sides at once
//!    is seen.
//! 2. For every genome, the Rust record has the label and the founder at each
//!    level that the Python labels give, in the same order.
//! 3. A report, not a gate: boundary splits (over all pairs within t, and over
//!    those that also pass the 90% n rule) and the largest filtered d inside one
//!    cluster, per level, for the leader rule, for single linkage (`poc/cast.py`
//!    `priority_names`) and for single linkage whose links also need the n rule,
//!    on the same distances. The Python report must equal
//!    tests/expected/m4/sim_name_report.tsv.
//!
//! The simulated set is not in the repository. Run:
//!
//!     scripts/run_parity.sh
//!
//! Plain `cargo test` lists these tests as ignored; `--ignored` without
//! CAST_SIM_DIR fails.

use std::fs;
use std::path::{Path, PathBuf};

const ROOT: &str = env!("CARGO_MANIFEST_DIR");
const LADDER: [u32; 8] = [250, 100, 50, 25, 10, 5, 2, 0];
const LABEL_HEADER: &str = "accession\tprofile_hash\tf250\tf100\tf50\tf25\tf10\tf5\tf2\tf0\tlabel";

fn name_dir() -> PathBuf {
    PathBuf::from(std::env::var("CAST_SIM_DIR").expect("set CAST_SIM_DIR (scripts/run_parity.sh)"))
        .join("name")
}

fn read(path: &Path) -> String {
    fs::read_to_string(path).unwrap_or_else(|e| panic!("{}: {e}", path.display()))
}

/// Panics with the first line where two texts differ, then on any other byte.
fn assert_same_text(a: &str, b: &str, what: &str) {
    if let Some((i, (x, y))) = a
        .lines()
        .zip(b.lines())
        .enumerate()
        .find(|(_, (x, y))| x != y)
    {
        panic!("{what}: line {} differs\n  left:  {x}\n  right: {y}", i + 1);
    }
    assert_eq!(a.lines().count(), b.lines().count(), "{what}: line count");
    assert!(a == b, "{what}: line endings or trailing text differ");
}

/// The string value of `"key":"..."` at or after `from` in a JSON line, and the
/// position after it. The record layout (record 0013) has no escaped quotes in
/// accessions or labels.
fn json_str(line: &str, key: &str, from: usize) -> (String, usize) {
    let pat = format!("\"{key}\":\"");
    let start = line[from..]
        .find(&pat)
        .unwrap_or_else(|| panic!("no {key} in record: {line}"))
        + from
        + pat.len();
    let end = start + line[start..].find('"').unwrap();
    (line[start..end].to_string(), end)
}

#[test]
#[ignore = "needs the simulated set: scripts/run_parity.sh"]
fn snapshots_hold_three_times_twenty() {
    for s in ["S1", "S2", "S3"] {
        let text = read(&name_dir().join(format!("{s}.tsv")));
        assert_eq!(text.lines().count(), 6 + 20, "{s}: rows");
        assert!(text.contains(&format!("#snapshot_id\t{s}\n")), "{s}: id");
    }
}

#[test]
#[ignore = "needs the simulated set: scripts/run_parity.sh"]
fn founder_table_matches_the_python_reference() {
    let rust = read(&name_dir().join("rust_table.tsv"));
    let python = read(&name_dir().join("python_table.tsv"));
    assert_same_text(
        &rust,
        &python,
        "cast name build vs scripts/name_reference.py founder table",
    );
    let recorded = read(&Path::new(ROOT).join("tests/expected/m4/sim_founder_table.tsv"));
    assert_same_text(
        &python,
        &recorded,
        "python vs tests/expected/m4/sim_founder_table.tsv",
    );
    eprintln!(
        "name parity: founder table of {} founders identical, tolerance 0",
        rust.lines().filter(|l| !l.starts_with('#')).count() - 1
    );
}

#[test]
#[ignore = "needs the simulated set: scripts/run_parity.sh"]
fn labels_and_founders_match_the_python_reference() {
    let records = read(&name_dir().join("rust_records.jsonl"));
    let labels = read(&name_dir().join("python_labels.tsv"));
    let mut lines = labels.lines();
    assert_eq!(lines.next(), Some(LABEL_HEADER), "python_labels.tsv header");
    let python: Vec<Vec<&str>> = lines.map(|l| l.split('\t').collect()).collect();
    assert_eq!(python.len(), 60, "python labels: genomes");
    assert_eq!(records.lines().count(), 60, "rust records: genomes");
    for (rec, py) in records.lines().zip(&python) {
        let (label, _) = json_str(rec, "label", 0);
        let (acc, mut pos) = json_str(rec, "accession", 0);
        assert_eq!(acc, py[0], "genome order differs");
        assert_eq!(label, py[10], "{acc}: label");
        for (i, t) in LADDER.iter().enumerate() {
            let tag = format!("{{\"t\":{t},");
            pos = rec[pos..]
                .find(&tag)
                .unwrap_or_else(|| panic!("{acc}: no level {t}"))
                + pos;
            let (founder, end) = json_str(rec, "founder", pos);
            assert_eq!(founder, py[2 + i], "{acc}: founder at t{t}");
            pos = end;
        }
    }
    eprintln!("name parity: labels and founders at 8 levels identical for 60 genomes");
}

#[test]
#[ignore = "needs the simulated set: scripts/run_parity.sh"]
fn boundary_split_and_chaining_report() {
    let report = read(&name_dir().join("python_report.tsv"));
    eprintln!("boundary splits and chaining (report, not a gate):\n{report}");
    let recorded = read(&Path::new(ROOT).join("tests/expected/m4/sim_name_report.tsv"));
    assert_same_text(
        &report,
        &recorded,
        "python report vs tests/expected/m4/sim_name_report.tsv",
    );
}
