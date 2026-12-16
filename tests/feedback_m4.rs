//! Milestone 4 feedback test: `cast name build` end to end on the 10 hand-built
//! genomes of tests/test-files/m4/ in 2 snapshots (issue 58).
//!
//! The expected labels, founders and anchors are copied from the hand derivation
//! in tests/test-files/m4/README.md. The distances they rest on follow from the
//! construction (slot sets), and `distances_match_construction` checks them with
//! `cast dist`. tests/expected/m4/ pins the bytes of the founder table and the
//! records (record 0013).
//!
//! Run: cargo test --test feedback_m4

use std::fs;
use std::path::{Path, PathBuf};
use std::process::{Command, Output};
use std::sync::OnceLock;

const ROOT: &str = env!("CARGO_MANIFEST_DIR");
const GENOMES: [&str; 10] = ["A", "B", "C", "D", "E", "F", "G", "H", "I", "J"];

/// Hand derivation, tests/test-files/m4/README.md: genome, label, founds_at
/// (None: founds nowhere, so no row in the founder table), founders at 250, 100,
/// 50, 25, 10, 5, 2, 0. In processing order.
const HAND: [(&str, &str, Option<u32>, [&str; 8]); 10] = [
    (
        "A",
        "TST1-L1:1.1.1.1.1",
        Some(250),
        ["A", "A", "A", "A", "A", "A", "A", "A"],
    ),
    (
        "B",
        "TST1-L2:2.2.2.2.2",
        Some(250),
        ["B", "B", "B", "B", "B", "B", "B", "B"],
    ),
    (
        "C",
        "TST1-L1:3.3.3.3.3",
        Some(25),
        ["A", "A", "A", "C", "C", "C", "C", "C"],
    ),
    (
        "D",
        "TST1-L1:3.3.3.4.4",
        Some(2),
        ["A", "A", "A", "C", "C", "C", "D", "D"],
    ),
    (
        "E",
        "TST1-L3:4.4.4.5.5",
        Some(250),
        ["E", "E", "E", "E", "E", "E", "E", "E"],
    ),
    (
        "F",
        "TST1-L4:5.5.5.6.6",
        Some(50),
        ["A", "A", "F", "F", "F", "F", "F", "F"],
    ),
    (
        "G",
        "TST1-L1:6.6.6.7.7",
        Some(25),
        ["A", "A", "A", "G", "G", "G", "G", "G"],
    ),
    (
        "H",
        "TST1-L1:3.3.3.3.8",
        Some(0),
        ["A", "A", "A", "C", "C", "C", "C", "H"],
    ),
    (
        "I",
        "TST1-L1:3.3.3.3.8",
        None,
        ["A", "A", "A", "C", "C", "C", "C", "H"],
    ),
    // Filtered d to A is 3, so J founds at 2. Unfiltered d (23) would found at 10.
    (
        "J",
        "TST1-L1:1.1.1.8.9",
        Some(2),
        ["A", "A", "A", "A", "A", "A", "J", "J"],
    ),
];

/// Hand derivation: the 3 nearest founders compared, (genome, d), nearest first.
const ANCHORS: [(&str, &[(&str, u64)]); 10] = [
    ("A", &[]),
    ("B", &[("A", 400)]),
    ("C", &[("A", 30)]),
    ("D", &[("C", 4), ("A", 34)]),
    ("E", &[("A", 0), ("B", 400)]),
    ("F", &[("A", 60)]),
    ("G", &[("A", 45), ("C", 75)]),
    ("H", &[("C", 1), ("A", 31)]),
    ("I", &[("H", 0), ("C", 1), ("A", 31)]),
    ("J", &[("A", 3)]),
];

/// Hand derivation, README "Genomes within t and the merged view": at each
/// level t250 to t0, every earlier genome (founder or not) within t (filtered
/// d, 90% rule), in order-key order: (genome, filtered d, its founder at that
/// level). Searched over all earlier genomes of the species (issue 64).
type Within = [&'static [(&'static str, u64, &'static str)]; 8];
const WITHIN_T: [(&str, Within); 10] = [
    ("A", [&[], &[], &[], &[], &[], &[], &[], &[]]),
    ("B", [&[], &[], &[], &[], &[], &[], &[], &[]]),
    (
        "C",
        [
            &[("A", 30, "A")],
            &[("A", 30, "A")],
            &[("A", 30, "A")],
            &[],
            &[],
            &[],
            &[],
            &[],
        ],
    ),
    (
        "D",
        [
            &[("A", 34, "A"), ("C", 4, "A")],
            &[("A", 34, "A"), ("C", 4, "A")],
            &[("A", 34, "A"), ("C", 4, "A")],
            &[("C", 4, "C")],
            &[("C", 4, "C")],
            &[("C", 4, "C")],
            &[],
            &[],
        ],
    ),
    ("E", [&[], &[], &[], &[], &[], &[], &[], &[]]),
    (
        "F",
        [
            &[("A", 60, "A"), ("C", 90, "A"), ("D", 94, "A")],
            &[("A", 60, "A"), ("C", 90, "A"), ("D", 94, "A")],
            &[],
            &[],
            &[],
            &[],
            &[],
            &[],
        ],
    ),
    (
        "G",
        [
            &[
                ("A", 45, "A"),
                ("C", 75, "A"),
                ("D", 79, "A"),
                ("F", 15, "A"),
            ],
            &[
                ("A", 45, "A"),
                ("C", 75, "A"),
                ("D", 79, "A"),
                ("F", 15, "A"),
            ],
            &[("A", 45, "A"), ("F", 15, "F")],
            &[("F", 15, "F")],
            &[],
            &[],
            &[],
            &[],
        ],
    ),
    (
        "H",
        [
            &[
                ("A", 31, "A"),
                ("C", 1, "A"),
                ("D", 5, "A"),
                ("F", 91, "A"),
                ("G", 76, "A"),
            ],
            &[
                ("A", 31, "A"),
                ("C", 1, "A"),
                ("D", 5, "A"),
                ("F", 91, "A"),
                ("G", 76, "A"),
            ],
            &[("A", 31, "A"), ("C", 1, "A"), ("D", 5, "A")],
            &[("C", 1, "C"), ("D", 5, "C")],
            &[("C", 1, "C"), ("D", 5, "C")],
            &[("C", 1, "C"), ("D", 5, "C")],
            &[("C", 1, "C")],
            &[],
        ],
    ),
    (
        "I",
        [
            &[
                ("A", 31, "A"),
                ("C", 1, "A"),
                ("D", 5, "A"),
                ("F", 91, "A"),
                ("G", 76, "A"),
                ("H", 0, "A"),
            ],
            &[
                ("A", 31, "A"),
                ("C", 1, "A"),
                ("D", 5, "A"),
                ("F", 91, "A"),
                ("G", 76, "A"),
                ("H", 0, "A"),
            ],
            &[("A", 31, "A"), ("C", 1, "A"), ("D", 5, "A"), ("H", 0, "A")],
            &[("C", 1, "C"), ("D", 5, "C"), ("H", 0, "C")],
            &[("C", 1, "C"), ("D", 5, "C"), ("H", 0, "C")],
            &[("C", 1, "C"), ("D", 5, "C"), ("H", 0, "C")],
            &[("C", 1, "C"), ("H", 0, "C")],
            &[("H", 0, "H")],
        ],
    ),
    (
        "J",
        [
            &[
                ("A", 3, "A"),
                ("C", 33, "A"),
                ("D", 37, "A"),
                ("F", 62, "A"),
                ("G", 48, "A"),
                ("H", 34, "A"),
                ("I", 34, "A"),
            ],
            &[
                ("A", 3, "A"),
                ("C", 33, "A"),
                ("D", 37, "A"),
                ("F", 62, "A"),
                ("G", 48, "A"),
                ("H", 34, "A"),
                ("I", 34, "A"),
            ],
            &[
                ("A", 3, "A"),
                ("C", 33, "A"),
                ("D", 37, "A"),
                ("G", 48, "A"),
                ("H", 34, "A"),
                ("I", 34, "A"),
            ],
            &[("A", 3, "A")],
            &[("A", 3, "A")],
            &[("A", 3, "A")],
            &[],
            &[],
        ],
    ),
];

/// Hand derivation of the merged view: the founders whose group is not
/// themselves, (t, founder, number, group, group number). Every other founder
/// of every level is its own group.
const MERGED: [(u64, &str, u32, &str, u32); 2] = [(50, "F", 4, "A", 1), (25, "G", 6, "F", 5)];

/// Ladder, coarse to fine.
const LADDER: [u64; 8] = [250, 100, 50, 25, 10, 5, 2, 0];

/// Hand derivation of the chaining report (README "Chaining report"): the
/// groups of more than one cluster, (t, group, number, clusters, genomes,
/// longest chain).
const GROUPS_MULTI: [(u64, &str, u32, u32, u32, u32); 2] =
    [(50, "A", 1, 2, 8, 1), (25, "F", 5, 2, 2, 1)];

/// Hand derivation of the joins: (t, cluster a, number, cluster b, number,
/// links, genomes of a in the links, genomes of b, bridge, group, number).
/// Each is held by the one link G-F: at t50, G is in cluster A and F in
/// cluster F; at t25, F is in cluster F and G in cluster G. One genome on a
/// side makes a bridge.
#[allow(clippy::type_complexity)]
const JOINS: [(u64, &str, u32, &str, u32, u32, u32, u32, &str, &str, u32); 2] = [
    (50, "A", 1, "F", 4, 1, 1, 1, "bridge", "A", 1),
    (25, "F", 5, "G", 6, 1, 1, 1, "bridge", "F", 5),
];

/// Distances fixed by the slot sets (README "Construction"); n = 59,970 - 30 d
/// for every pair without E. The E pairs: n from `cast dist`, d by construction.
const DIST: [(&str, &str, u64, u64); 16] = [
    ("A", "B", 400, 47_970),
    ("A", "C", 30, 59_070),
    ("A", "D", 34, 58_950),
    ("A", "F", 60, 58_170),
    ("A", "G", 45, 58_620),
    ("A", "H", 31, 59_040),
    ("C", "D", 4, 59_850),
    ("C", "H", 1, 59_940),
    ("D", "H", 5, 59_820),
    ("F", "G", 15, 59_520),
    ("C", "G", 75, 57_720),
    ("D", "G", 79, 57_600),
    ("C", "F", 90, 57_270),
    ("A", "E", 0, 50_941),
    ("B", "E", 400, 38_941),
    ("H", "I", 0, 59_970),
];

/// The one pair where the filter matters (README "Construction"): A-J, d, n,
/// filtered d, filtered n. The 20 block differences are removed; the 3 slots stay.
const DIST_J: [u64; 4] = [23, 59_489, 3, 57_481];

/// Changing a profile on purpose: see tests/feedback_m1.rs (issue 31). The
/// hashes in tests/test-files/m4/S1.tsv and S2.tsv must then be made again.
const BUMP: &str = "If profiles changed on purpose, raise N in SPEC_VERSION and \
                    write new profile hashes into tests/test-files/m4/S1.tsv and \
                    S2.tsv and new files into tests/expected/m4/.";

fn m4(name: &str) -> PathBuf {
    Path::new(ROOT).join("tests/test-files/m4").join(name)
}

fn out_dir(test: &str) -> PathBuf {
    let d = Path::new(env!("CARGO_TARGET_TMPDIR"))
        .join("feedback_m4")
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

fn s(p: &Path) -> &str {
    p.to_str().unwrap()
}

/// The 8 profiles, made once, named `<accession>.castp`.
fn profiles() -> &'static Path {
    static DIR: OnceLock<PathBuf> = OnceLock::new();
    DIR.get_or_init(|| {
        let d = out_dir("profiles");
        for g in GENOMES {
            let fa = m4(&format!("TEST_{g}.fa.gz"));
            let out = d.join(format!("TEST_{g}.1.castp"));
            cast(&["profile", s(&fa), "-o", s(&out)]);
        }
        d
    })
}

/// `cast name build`; returns (table path, records path).
fn build(test: &str, extra: &[&str], snapshots: &[&str]) -> (PathBuf, PathBuf) {
    let d = out_dir(test);
    let (table, records) = (d.join("table.tsv"), d.join("records.jsonl"));
    let snaps: Vec<PathBuf> = snapshots.iter().map(|n| m4(n)).collect();
    let mut args = vec!["name", "build", "--species", "TST", "--snapshots"];
    args.extend(snaps.iter().map(|p| s(p)));
    args.extend(["--profiles", s(profiles()), "-o", s(&table)]);
    args.extend(["--records", s(&records)]);
    args.extend(extra);
    cast(&args);
    (table, records)
}

fn acc(g: &str) -> String {
    format!("TEST_{g}.1")
}

fn read(p: &Path) -> String {
    fs::read_to_string(p).unwrap()
}

#[test]
fn distances_match_construction() {
    let p = |g: &str| profiles().join(format!("{}.castp", acc(g)));
    for (a, b, d, n) in DIST {
        let out = cast(&["dist", s(&p(a)), s(&p(b))]);
        let row: Vec<&str> = out.lines().nth(1).unwrap().split('\t').collect();
        // spec_version a_hash b_hash d n d_per_mb_shared d_filtered n_filtered ...
        assert_eq!(row[3], d.to_string(), "{a}-{b} d");
        assert_eq!(row[4], n.to_string(), "{a}-{b} n");
        assert_eq!(row[6], row[3], "{a}-{b}: the filter removed a difference");
        assert_eq!(row[7], row[4], "{a}-{b}: the filter removed a site");
    }
    let out = cast(&["dist", s(&p("A")), s(&p("J"))]);
    let row: Vec<&str> = out.lines().nth(1).unwrap().split('\t').collect();
    let got = [row[3], row[4], row[6], row[7]].map(|v| v.parse::<u64>().unwrap());
    assert_eq!(got, DIST_J, "A-J d, n, filtered d, filtered n");
    // The 90% rule compares with 0.9 x 59,970: every genome, E too, has 59,970 sites.
    for g in GENOMES {
        let prof = cast::read_profile(&p(g)).unwrap();
        assert_eq!(prof.sites().len(), 59_970, "{g} site count");
    }
}

#[test]
fn founder_table_matches_hand_derivation() {
    let (table, _) = build("full", &[], &["S1.tsv", "S2.tsv"]);
    let text = read(&table);
    let rows: Vec<Vec<&str>> = text
        .lines()
        .filter(|l| !l.starts_with('#') && !l.starts_with("accession\t"))
        .map(|l| l.split('\t').collect())
        .collect();
    let founders_only: Vec<_> = HAND.iter().filter(|h| h.2.is_some()).collect();
    assert_eq!(rows.len(), founders_only.len(), "one row per founder");
    for (row, &(g, label, founds_at, founders)) in rows.iter().zip(founders_only) {
        assert_eq!(row[0], acc(g), "order (snapshot, date, hash, accession)");
        assert_eq!(row[4], founds_at.unwrap().to_string(), "{g} founds_at");
        let got: Vec<&str> = row[5..13].to_vec();
        let want: Vec<String> = founders.iter().map(|f| acc(f)).collect();
        assert_eq!(got, want, "{g} founders at 250..0");
        assert_eq!(row[13], label, "{g} label");
    }
    assert_eq!(
        text,
        read(&Path::new(ROOT).join("tests/expected/m4/founder_table.tsv")),
        "founder table bytes. {BUMP}"
    );
}

/// The value of `"key":` in a JSON object text, up to the next `,` or `}`.
fn field<'a>(obj: &'a str, key: &str) -> &'a str {
    let pat = format!("\"{key}\":");
    let i = obj.find(&pat).unwrap_or_else(|| panic!("no {key}")) + pat.len();
    let rest = &obj[i..];
    let end = rest.find([',', '}']).unwrap();
    rest[..end].trim_matches('"')
}

#[test]
fn records_match_hand_derivation() {
    let (_, records) = build("records", &[], &["S1.tsv", "S2.tsv"]);
    let text = read(&records);
    let lines: Vec<&str> = text.lines().collect();
    assert_eq!(lines.len(), 10, "one record per genome");
    for ((line, (g, label, _, founders)), (ga, anchors)) in lines.iter().zip(HAND).zip(ANCHORS) {
        assert_eq!(g, ga);
        assert!(line.starts_with("{\"spec_version\":\"cast:1-dev.1\",\"species\":\"TST\""));
        assert_eq!(field(line, "accession"), acc(g));
        assert_eq!(field(line, "label"), label);
        let (levels, anchor_text) = line.split_once("\"anchors\":").unwrap();
        // Founder per level, in ladder order.
        let got: Vec<&str> = levels
            .split("{\"t\":")
            .skip(1)
            .map(|l| field(l, "founder"))
            .collect();
        let want: Vec<String> = founders.iter().map(|f| acc(f)).collect();
        assert_eq!(got, want, "{g} record founders");
        let got: Vec<(String, u64)> = anchor_text
            .split("{\"accession\":")
            .skip(1)
            .map(|a| {
                let a = format!("{{\"accession\":{a}");
                (
                    field(&a, "accession").to_string(),
                    field(&a, "d_filtered").parse().unwrap(),
                )
            })
            .collect();
        let want: Vec<(String, u64)> = anchors.iter().map(|(f, d)| (acc(f), *d)).collect();
        assert_eq!(got, want, "{g} anchors");
    }
    for (line, (g, want)) in lines.iter().zip(WITHIN_T) {
        assert_eq!(within_t_of(line), within_want(&want), "{g} within_t");
    }
    assert_eq!(
        text,
        read(&Path::new(ROOT).join("tests/expected/m4/records.jsonl")),
        "record bytes. {BUMP}"
    );
}

/// The genomes within t at each level of one record: (accession, filtered d,
/// founder of that genome at the level).
fn within_t_of(line: &str) -> Vec<Vec<(String, u64, String)>> {
    let levels = line.split_once("\"anchors\":").unwrap().0;
    levels
        .split("{\"t\":")
        .skip(1)
        .map(|l| {
            let list = l.split_once("\"within_t\":[").expect("within_t").1;
            list.split("{\"accession\":")
                .skip(1)
                .map(|a| {
                    let a = format!("{{\"accession\":{a}");
                    (
                        field(&a, "accession").to_string(),
                        field(&a, "d_filtered").parse().unwrap(),
                        field(&a, "founder").to_string(),
                    )
                })
                .collect()
        })
        .collect()
}

fn within_want(w: &[&[(&str, u64, &str)]]) -> Vec<Vec<(String, u64, String)>> {
    w.iter()
        .map(|l| l.iter().map(|(g, d, f)| (acc(g), *d, acc(f))).collect())
        .collect()
}

/// `cast name merged`; returns the view text.
fn merged(test: &str, table: &Path, records: &[&Path]) -> String {
    merged_all(test, table, records).0
}

/// `cast name merged` with the chaining report; returns the view, the
/// groups and the joins as text.
fn merged_all(test: &str, table: &Path, records: &[&Path]) -> (String, String, String) {
    let d = out_dir(test);
    let (out, groups, joins) = (
        d.join("merged.tsv"),
        d.join("groups.tsv"),
        d.join("joins.tsv"),
    );
    let mut args = vec!["name", "merged", "--table", s(table), "--records"];
    args.extend(records.iter().map(|p| s(p)));
    args.extend(["-o", s(&out), "--groups", s(&groups), "--joins", s(&joins)]);
    cast(&args);
    (read(&out), read(&groups), read(&joins))
}

/// Data rows of a TSV with header lines, split on tabs.
fn tsv_rows(text: &str) -> Vec<Vec<String>> {
    text.lines()
        .skip_while(|l| l.starts_with('#'))
        .skip(1)
        .map(|l| l.split('\t').map(str::to_string).collect())
        .collect()
}

#[test]
fn merged_view_matches_hand_derivation() {
    let (table, records) = build("merged", &[], &["S1.tsv", "S2.tsv"]);
    let (text, groups, joins) = merged_all("merged_out", &table, &[&records]);
    let rows: Vec<Vec<&str>> = text
        .lines()
        .filter(|l| !l.starts_with('#') && !l.starts_with("t\t"))
        .map(|l| l.split('\t').collect())
        .collect();
    // One row per founder per level: 3 + 3 + 4 + 6 + 6 + 6 + 8 + 9.
    assert_eq!(rows.len(), 45, "rows");
    let moved: Vec<(u64, String, u32, String, u32)> = rows
        .iter()
        .filter(|r| r[1] != r[3])
        .map(|r| {
            (
                r[0].parse().unwrap(),
                r[1].to_string(),
                r[2].parse().unwrap(),
                r[3].to_string(),
                r[4].parse().unwrap(),
            )
        })
        .collect();
    let want: Vec<(u64, String, u32, String, u32)> = MERGED
        .iter()
        .map(|&(t, f, n, g, gn)| (t, acc(f), n, acc(g), gn))
        .collect();
    assert_eq!(moved, want, "merged groups");
    // Issue 102, by hand: each of the 4 joins that makes a bridge (t50: A and
    // F; t25: F and G) gives 1 to each of its two clusters; every other row
    // has 0.
    let marked: Vec<(String, String, String)> = rows
        .iter()
        .filter(|r| r[5] != "0")
        .map(|r| (r[0].to_string(), r[1].to_string(), r[5].to_string()))
        .collect();
    let want: Vec<(String, String, String)> = [(50, "A"), (50, "F"), (25, "F"), (25, "G")]
        .iter()
        .map(|&(t, g)| (t.to_string(), acc(g), "1".to_string()))
        .collect();
    assert_eq!(marked, want, "bridge_joins");
    assert_eq!(
        text,
        read(&Path::new(ROOT).join("tests/expected/m4/merged_view.tsv")),
        "merged view bytes"
    );

    // Chaining report, by hand (README "Chaining report"): the groups of more
    // than one cluster, (t, group, number, clusters, genomes, longest chain).
    let multi: Vec<Vec<String>> = tsv_rows(&groups)
        .into_iter()
        .filter(|r| r[3] != "1")
        .collect();
    let want: Vec<Vec<String>> = GROUPS_MULTI
        .iter()
        .map(|&(t, g, n, c, gs, l)| {
            vec![
                t.to_string(),
                acc(g),
                n.to_string(),
                c.to_string(),
                gs.to_string(),
                l.to_string(),
            ]
        })
        .collect();
    assert_eq!(multi, want, "groups of more than one cluster");
    // Every genome is counted once at each level; a group of one cluster has
    // chain 0.
    for t in LADDER {
        let rows: Vec<Vec<String>> = tsv_rows(&groups)
            .into_iter()
            .filter(|r| r[0] == t.to_string())
            .collect();
        let total: usize = rows.iter().map(|r| r[4].parse::<usize>().unwrap()).sum();
        assert_eq!(total, GENOMES.len(), "genomes at t{t}");
        assert!(rows.iter().all(|r| r[3] != "1" || r[5] == "0"));
    }
    let want: Vec<Vec<String>> = JOINS
        .iter()
        .map(|&(t, a, na, b, nb, links, ga, gb, bridge, g, ng)| {
            vec![
                t.to_string(),
                acc(a),
                na.to_string(),
                acc(b),
                nb.to_string(),
                links.to_string(),
                ga.to_string(),
                gb.to_string(),
                bridge.to_string(),
                acc(g),
                ng.to_string(),
                // Issue 102: both sides of each join hold one genome (G and
                // F), so both are bridge genomes, sorted.
                "TEST_F.1,TEST_G.1".to_string(),
            ]
        })
        .collect();
    assert_eq!(tsv_rows(&joins), want, "joins");
    let expected = |f: &str| read(&Path::new(ROOT).join("tests/expected/m4").join(f));
    assert_eq!(groups, expected("merged_groups.tsv"), "groups bytes");
    assert_eq!(joins, expected("merged_joins.tsv"), "joins bytes");

    // The order of the records does not matter: reversed, and split over two
    // files given in either order.
    let d = out_dir("merged_order");
    let recs = read(&records);
    let lines: Vec<&str> = recs.lines().collect();
    let rev = d.join("rev.jsonl");
    fs::write(
        &rev,
        lines
            .iter()
            .rev()
            .map(|l| format!("{l}\n"))
            .collect::<String>(),
    )
    .unwrap();
    let (a, b) = (d.join("a.jsonl"), d.join("b.jsonl"));
    fs::write(
        &a,
        lines[..6]
            .iter()
            .map(|l| format!("{l}\n"))
            .collect::<String>(),
    )
    .unwrap();
    fs::write(
        &b,
        lines[6..]
            .iter()
            .map(|l| format!("{l}\n"))
            .collect::<String>(),
    )
    .unwrap();
    assert_eq!(merged("m_rev", &table, &[&rev]), text, "reversed records");
    assert_eq!(
        merged("m_ba", &table, &[&b, &a]),
        text,
        "two files, b then a"
    );
    // Blank lines are skipped (one rule for every reader of records).
    let blank = d.join("blank.jsonl");
    fs::write(&blank, format!("\n{}\n  \n", recs.trim_end())).unwrap();
    assert_eq!(merged("m_blank", &table, &[&blank]), text, "blank lines");

    // Without G's record, no cluster merges: G is the only bridge.
    let no_g = d.join("no_g.jsonl");
    let kept: String = lines
        .iter()
        .filter(|l| !l.contains("\"accession\":\"TEST_G.1\""))
        .map(|l| format!("{l}\n"))
        .collect();
    fs::write(&no_g, kept).unwrap();
    let v = merged("m_no_g", &table, &[&no_g]);
    let moved = v
        .lines()
        .filter(|l| !l.starts_with('#') && !l.starts_with("t\t"))
        .filter(|l| {
            let f: Vec<&str> = l.split('\t').collect();
            f[1] != f[3]
        })
        .count();
    assert_eq!(moved, 0, "without G no group has two clusters");
}

#[test]
fn merged_view_refusals() {
    let (table, records) = build("merged_refusals", &[], &["S1.tsv", "S2.tsv"]);
    let d = out_dir("merged_refusals_in");
    let out = d.join("merged.tsv");
    let go = |table: &Path, recs: &Path, why: &str| {
        refused(
            &[
                "name",
                "merged",
                "--table",
                s(table),
                "--records",
                s(recs),
                "-o",
                s(&out),
            ],
            why,
        );
    };
    let text = read(&records);
    let edit = |name: &str, from: &str, to: &str| {
        assert!(text.contains(from), "{from} not in records");
        let p = d.join(name);
        fs::write(&p, text.replacen(from, to, 1)).unwrap();
        p
    };
    // A record made before issue 64 has no within_t.
    let old = d.join("old.jsonl");
    let first = text.lines().next().unwrap().replace(",\"within_t\":[]", "");
    fs::write(&old, first + "\n").unwrap();
    go(&table, &old, "has no within_t");
    // An entry without its founder (the first layout of issue 64).
    let a_hash = "3f7bad75e33d7d8d2d0de65efa8ff46f1f0d024e9a3f48a07189aa26ef280bd6";
    let bad = edit(
        "nofounder.jsonl",
        &format!("\"profile_hash\":\"{a_hash}\",\"founder\":\"TEST_A.1\","),
        &format!("\"profile_hash\":\"{a_hash}\","),
    );
    go(&table, &bad, "has no founder");
    // A record of another spec version.
    let bad = edit("version.jsonl", "cast:1-dev.1", "cast:1-dev.9");
    go(
        &table,
        &bad,
        "version.jsonl, line 1: record of TEST_A.1: spec version cast:1-dev.9 differs from \
         cast:1-dev.1",
    );
    // A record cut short: A's record without its t0 level (line 1).
    let lines: Vec<&str> = text.lines().collect();
    let a_line = lines[0];
    let cut_at = a_line.find(",{\"t\":0,").unwrap();
    let end = a_line.find("],\"anchors_snapshot_id\"").unwrap();
    let short = d.join("short.jsonl");
    let mut short_text = format!("{}{}\n", &a_line[..cut_at], &a_line[end..]);
    for l in &lines[1..] {
        short_text.push_str(l);
        short_text.push('\n');
    }
    fs::write(&short, short_text).unwrap();
    go(&table, &short, "short.jsonl, line 1: 7 levels, expected 8");
    // A level whose t is not the ladder's.
    let bad = edit("t99.jsonl", "{\"t\":100,", "{\"t\":99,");
    go(&table, &bad, "t99.jsonl, line 1: level 2 must have t 100");
    // A record given twice: refused, with both lines.
    let twice = d.join("twice.jsonl");
    fs::write(&twice, format!("{a_line}\n{text}")).unwrap();
    go(
        &table,
        &twice,
        "twice.jsonl, line 2: merged view: TEST_A.1 has a record here and in",
    );
    go(&table, &twice, "twice.jsonl, line 1");
    // A genome that founds nowhere (I), named with two hashes: in its own
    // record (line 9, edited) and in J's list (line 10).
    let bad = edit(
        "ihash.jsonl",
        "\"accession\":\"TEST_I.1\",\"profile_hash\":\"395e",
        "\"accession\":\"TEST_I.1\",\"profile_hash\":\"495e",
    );
    go(
        &table,
        &bad,
        "ihash.jsonl, line 10: TEST_I.1: profile hash is 395e",
    );
    go(&table, &bad, "ihash.jsonl, line 9)");
    // A founder within t with a hash other than the table's.
    let bad = edit(
        "hash.jsonl",
        "\"within_t\":[{\"accession\":\"TEST_A.1\",\"profile_hash\":\"3f7b",
        "\"within_t\":[{\"accession\":\"TEST_A.1\",\"profile_hash\":\"4f7b",
    );
    go(
        &table,
        &bad,
        "hash.jsonl, line 3: TEST_A.1: profile hash is 4f7b",
    );
    go(&table, &bad, "(the founder table)");
    // A table that lacks founders the records name (the table of S1 only).
    let (t1, _) = build("merged_refusals_s1", &[], &["S1.tsv"]);
    go(&t1, &records, "is not in the founder table");
    // A genome within t whose founder is not a founder at that level.
    let bad = edit(
        "level.jsonl",
        &format!("\"profile_hash\":\"{a_hash}\",\"founder\":\"TEST_A.1\","),
        &format!("\"profile_hash\":\"{a_hash}\",\"founder\":\"TEST_D.1\","),
    );
    go(&table, &bad, "TEST_D.1 is not a founder at t250");
    // A genome named in two clusters at one level: C's record says C is in A's
    // t250 cluster; D's list says it is in B's.
    let bad = edit(
        "two.jsonl",
        "\"accession\":\"TEST_C.1\",\"profile_hash\":\"f196fca370f01cf65df2f53c86130198bb70465fc95ef1b3899fa772a524ec1a\",\"founder\":\"TEST_A.1\"",
        "\"accession\":\"TEST_C.1\",\"profile_hash\":\"f196fca370f01cf65df2f53c86130198bb70465fc95ef1b3899fa772a524ec1a\",\"founder\":\"TEST_B.1\"",
    );
    go(
        &table,
        &bad,
        "two.jsonl, line 4: merged view: TEST_C.1 is in two clusters at t250: TEST_B.1 here \
         and TEST_A.1 in",
    );
    assert!(!out.exists(), "a refused run must not write the view");
}

#[test]
fn thread_count_and_second_run_do_not_change_output() {
    let (t1, r1) = build("t1", &["--threads", "1"], &["S1.tsv", "S2.tsv"]);
    let (t8, r8) = build("t8", &["--threads", "8"], &["S1.tsv", "S2.tsv"]);
    assert_eq!(read(&t1), read(&t8), "table, threads 1 against 8");
    assert_eq!(read(&r1), read(&r8), "records, threads 1 against 8");

    // S1 first, then S2 on top of that table: the same table, and the records
    // of the two runs together are the records of the single run.
    let (ts1, rs1) = build("s1", &[], &["S1.tsv"]);
    let (ts2, rs2) = build(
        "s2",
        &["--previous", s(&ts1), "--previous-records", s(&rs1)],
        &["S2.tsv"],
    );
    assert_eq!(read(&ts2), read(&t1), "table after a second run");
    assert_eq!(read(&rs1) + &read(&rs2), read(&r1), "records of two runs");
    // A label given in S1 stays the same after S2.
    for (a, b) in read(&ts1).lines().zip(read(&ts2).lines()) {
        if !a.starts_with('#') {
            assert_eq!(a, b, "a row of S1 changed");
        }
    }
}

#[test]
fn input_order_does_not_change_output() {
    // The genome rows of each snapshot list in reverse: I now comes before H,
    // and D before C. The order key, not the input order, decides.
    let d = out_dir("reversed");
    let mut snaps = Vec::new();
    for name in ["S1.tsv", "S2.tsv"] {
        let text = read(&m4(name));
        let (head, rows): (Vec<&str>, Vec<&str>) = text
            .lines()
            .partition(|l| l.starts_with('#') || l.starts_with("accession\t"));
        let mut out: Vec<&str> = head;
        out.extend(rows.iter().rev());
        let p = d.join(name);
        fs::write(&p, out.join("\n") + "\n").unwrap();
        snaps.push(p);
    }
    let (t, r) = (d.join("table.tsv"), d.join("records.jsonl"));
    let mut args = vec!["name", "build", "--species", "TST", "--snapshots"];
    args.extend(snaps.iter().map(|p| s(p)));
    args.extend(["--profiles", s(profiles()), "-o", s(&t), "--records", s(&r)]);
    cast(&args);
    let (t1, r1) = build("forward", &[], &["S1.tsv", "S2.tsv"]);
    assert_eq!(read(&t), read(&t1), "table, reversed input");
    assert_eq!(read(&r), read(&r1), "records, reversed input");
}

/// A copy of a snapshot file with one line replaced.
fn edited(test: &str, name: &str, from: &str, to: &str) -> PathBuf {
    let text = read(&m4(name));
    assert!(text.contains(from), "{from} not in {name}");
    let p = out_dir(test).join(name);
    fs::write(&p, text.replacen(from, to, 1)).unwrap();
    p
}

fn refused(args: &[&str], why: &str) {
    let out = run(args);
    assert!(!out.status.success(), "cast {args:?} must fail: {why}");
    let err = String::from_utf8_lossy(&out.stderr);
    assert!(err.contains(why), "stderr must say {why:?}: {err}");
}

/// Arguments of `cast name build` that write the table to `out` and the
/// records beside it.
fn name_args<'a>(
    snaps: &[&'a str],
    out: &'a Path,
    recs: &'a Path,
    extra: &[&'a str],
) -> Vec<&'a str> {
    let mut a = vec!["name", "build", "--snapshots"];
    a.extend(snaps);
    a.extend([
        "--profiles",
        s(profiles()),
        "-o",
        s(out),
        "--records",
        s(recs),
    ]);
    a.extend(extra);
    a
}

/// A copy of a founder table with one text replaced.
fn edited_table(test: &str, table: &Path, from: &str, to: &str) -> PathBuf {
    let text = read(table);
    assert!(text.contains(from), "{from} not in the table");
    let p = out_dir(test).join("table.tsv");
    fs::write(&p, text.replacen(from, to, 1)).unwrap();
    p
}

#[test]
fn refusals() {
    let d = out_dir("refusals");
    let (out, recs) = (d.join("table.tsv"), d.join("records.jsonl"));
    let (s1, s2) = (m4("S1.tsv"), m4("S2.tsv"));
    let (s1, s2) = (s(&s1), s(&s2));
    let tst = ["--species", "TST"];
    let go = |snaps: &[&str], extra: &[&str], why: &str| {
        let mut e = tst.to_vec();
        e.extend(extra);
        refused(&name_args(snaps, &out, &recs, &e), why);
    };

    // Species of the run differs from the snapshot.
    refused(
        &name_args(&[s1], &out, &recs, &["--species", "SAL"]),
        "species TST differs from SAL",
    );
    // Species not in the table of SPEC 7.5.
    refused(
        &name_args(&[s1], &out, &recs, &["--species", "XYZ"]),
        "unknown species code XYZ",
    );
    // The same snapshot twice.
    go(&[s1, s1], &[], "snapshot S1 is given twice");
    // A profile hash in the list that the profile does not have.
    let bad = edited("hash", "S1.tsv", "3f7bad75", "4f7bad75");
    go(&[s(&bad)], &[], "TEST_A.1: profile hash is");
    // A snapshot of another spec version.
    let bad = edited("version", "S2.tsv", "cast:1-dev.1", "cast:1-dev.9");
    go(
        &[s1, s(&bad)],
        &[],
        "spec version cast:1-dev.9 differs from cast:1-dev.1",
    );
    // One accession in two snapshots.
    let bad = edited("dup", "S2.tsv", "TEST_F.1\t", "TEST_A.1\t");
    go(&[s1, s(&bad)], &[], "accession TEST_A.1 is given twice");
    // An accession that would read a file outside the profile folder.
    let bad = edited("path", "S1.tsv", "TEST_A.1\t", "../TEST_A.1\t");
    go(&[s(&bad)], &[], "no leading dot");
    // A genome with no profile file: refused before any profile is read.
    let bad = edited("missing", "S1.tsv", "TEST_A.1\t", "TEST_Z.1\t");
    go(&[s(&bad)], &[], "TEST_Z.1: no profile file");
    // A profile of another spec version.
    let pd = out_dir("old_profile");
    for g in GENOMES {
        let f = format!("{}.castp", acc(g));
        fs::copy(profiles().join(&f), pd.join(&f)).unwrap();
    }
    let f = pd.join("TEST_A.1.castp");
    let mut bytes = fs::read(&f).unwrap();
    let at = bytes
        .windows(12)
        .position(|w| w == b"cast:1-dev.1")
        .unwrap();
    bytes[at + 11] = b'9';
    fs::write(&f, bytes).unwrap();
    let mut a = vec!["name", "build", "--snapshots", s1, "--profiles", s(&pd)];
    a.extend(["-o", s(&out), "--records", s(&recs), "--species", "TST"]);
    refused(&a, "cast:1-dev.9");

    // Previous founder tables.
    let (t1, r1) = build("prev", &[], &["S1.tsv"]);
    let (t1s, r1s) = (s(&t1), s(&r1));
    go(
        &[s1],
        &["--previous", t1s, "--previous-records", r1s],
        "snapshot S1 is given twice",
    );
    // --previous needs the records of the earlier runs (issue 64).
    go(&[s2], &["--previous", t1s], "--previous-records");
    // A founder of the table without a record.
    let rd = out_dir("prev_records");
    let no_a: String = read(&r1)
        .lines()
        .filter(|l| !l.contains("\"accession\":\"TEST_A.1\""))
        .map(|l| format!("{l}\n"))
        .collect();
    let no_a_path = rd.join("no_a.jsonl");
    fs::write(&no_a_path, no_a).unwrap();
    go(
        &[s2],
        &["--previous", t1s, "--previous-records", s(&no_a_path)],
        "founder TEST_A.1 of the table has no record",
    );
    let bad = edited_table("ladder", &t1, "250,100,50", "200,100,50");
    go(
        &[s2],
        &["--previous", s(&bad), "--previous-records", r1s],
        "ladder 200,100,50,25,10,5,2,0 differs",
    );
    let bad = edited_table("tversion", &t1, "cast:1-dev.1", "cast:1-dev.9");
    go(
        &[s2],
        &["--previous", s(&bad), "--previous-records", r1s],
        "founder table: spec version cast:1-dev.9 differs",
    );
    let bad = edited_table("tspecies", &t1, "#species\tTST", "#species\tSAL");
    go(
        &[s2],
        &["--previous", s(&bad), "--previous-records", r1s],
        "founder table: species SAL differs from TST",
    );
    // A label that the founder columns do not give.
    let bad = edited_table("label", &t1, "TST1-L1:3.3.3.4.4", "TST1-L1:3.3.3.5.4");
    go(
        &[s2],
        &["--previous", s(&bad), "--previous-records", r1s],
        "founder columns give TST1-L1:3.3.3.4.4",
    );
    // A founder column that names a genome that is not a founder there.
    let bad = edited_table(
        "founder",
        &t1,
        "TEST_A.1\tTEST_A.1\tTEST_A.1\tTEST_C.1",
        "TEST_A.1\tTEST_A.1\tTEST_B.1\tTEST_C.1",
    );
    go(
        &[s2],
        &["--previous", s(&bad), "--previous-records", r1s],
        "founder TEST_B.1 at level 50",
    );

    assert!(!out.exists(), "a refused run must not write the table");
    assert!(!recs.exists(), "a refused run must not write records");
}

/// Issue 65: `cast name build --spoken` prints the spoken form of each level of each
/// label, and `cast name spoken` reads one back and refuses a wrong check digit.
/// Check digits worked out by hand with the published Damm table over the
/// place of the level (t50 = 0 to t0 = 5) then the number: 01 gives 3, 11 gives
/// 7, 21 gives 0, 31 gives 9, 41 gives 6, 51 gives 5, 02 gives 1.
#[test]
fn spoken_forms_printed_and_checked() {
    let d = out_dir("spoken");
    let (table, records) = (d.join("table.tsv"), d.join("records.jsonl"));
    let snaps = [m4("S1.tsv"), m4("S2.tsv")];
    let stdout = cast(&[
        "name",
        "build",
        "--species",
        "TST",
        "--snapshots",
        s(&snaps[0]),
        s(&snaps[1]),
        "--profiles",
        s(profiles()),
        "-o",
        s(&table),
        "--records",
        s(&records),
        "--spoken",
    ]);
    let spoken: Vec<&str> = stdout
        .lines()
        .filter(|l| l.starts_with("spoken\t"))
        .collect();
    // Every hand label numbers all 6 levels t50 to t0.
    assert_eq!(spoken.len(), 6 * GENOMES.len());
    let a: Vec<&str> = spoken
        .iter()
        .take(6)
        .map(|l| l.split('\t').nth(2).unwrap())
        .collect();
    // A: TST1-L1:1.1.1.1.1
    assert_eq!(
        a,
        [
            "TST1 t50 1-3",
            "TST1 t25 1-7",
            "TST1 t10 1-0",
            "TST1 t5 1-9",
            "TST1 t2 1-6",
            "TST1 t0 1-5"
        ]
    );
    assert!(spoken[0].starts_with("spoken\tTEST_A.1\t"));
    // B: TST1-L2:2.2.2.2.2
    assert_eq!(spoken[6], "spoken\tTEST_B.1\tTST1 t50 2-1");
    // Without --spoken, build prints the counts only.
    let quiet = d.join("quiet");
    fs::create_dir_all(&quiet).unwrap();
    let stdout = cast(&[
        "name",
        "build",
        "--species",
        "TST",
        "--snapshots",
        s(&snaps[0]),
        s(&snaps[1]),
        "--profiles",
        s(profiles()),
        "-o",
        s(&quiet.join("table.tsv")),
        "--records",
        s(&quiet.join("records.jsonl")),
    ]);
    assert_eq!(stdout, "genomes\t10\nfounders\t9\n");

    assert_eq!(
        cast(&["name", "spoken", "TST1 t50 2-1", "SAL1 t5 140022-4"]),
        "TST1 t50 2-1\tTST\t1\t50\t2\nSAL1 t5 140022-4\tSAL\t1\t5\t140022\n"
    );
    let out = run(&["name", "spoken", "SAL1 t2 140022-4"]);
    assert!(!out.status.success(), "a misheard level is refused");
    let err = String::from_utf8_lossy(&out.stderr);
    assert!(err.contains("wrong check digit"), "{err}");
}

/// Issue 102, tests/test-files/m4-bridge/README.md: four genomes X, Y, Z, W
/// with d(X,Y) 10, d(X,Z) 5, d(Y,Z) 5, d(Y,W) 1, d(Z,W) 4, d(X,W) 9. At t5 Z
/// (in X's cluster) is 5 from Y (founder of the other cluster) and W (in Y's
/// cluster) is 4 from Z: 2 links, one genome on the X side (Z), two on the Y
/// side (Y and W). A bridge held by Z alone, at t5 only.
#[test]
fn bridge_at_t5_is_marked_with_its_genome() {
    let d = out_dir("bridge_t5");
    let bdir = Path::new(ROOT).join("tests/test-files/m4-bridge");
    let profs = d.join("profiles");
    fs::create_dir_all(&profs).unwrap();
    for g in ["X", "Y", "Z", "W"] {
        let fa = bdir.join(format!("BR_{g}.fa.gz"));
        let out = profs.join(format!("BR_{g}.1.castp"));
        cast(&["profile", s(&fa), "-o", s(&out)]);
    }
    let (table, records) = (d.join("table.tsv"), d.join("records.jsonl"));
    cast(&[
        "name",
        "build",
        "--species",
        "TST",
        "--snapshots",
        s(&bdir.join("S1.tsv")),
        "--profiles",
        s(&profs),
        "-o",
        s(&table),
        "--records",
        s(&records),
    ]);
    let (view, _, joins) = merged_all("bridge_t5_merged", &table, &[&records]);
    // One join, at t5: X (cluster) and Y, 2 links, 1 and 2 genomes, a bridge
    // held by Z. No join at any other level, so no bridge at t2.
    let rows = tsv_rows(&joins);
    assert_eq!(rows.len(), 1, "{joins}");
    let r = &rows[0];
    assert_eq!(r[0], "5");
    assert_eq!((r[1].as_str(), r[3].as_str()), ("BR_X.1", "BR_Y.1"));
    assert_eq!(&r[5..9], ["2", "1", "2", "bridge"]);
    assert_eq!(r[11], "BR_Z.1", "bridge_genomes");
    // bridge_joins: 1 for X and for Y at t5, 0 for every other row.
    let marked: Vec<(String, String, String)> = tsv_rows(&view)
        .into_iter()
        .filter(|r| r[5] != "0")
        .map(|r| (r[0].clone(), r[1].clone(), r[5].clone()))
        .collect();
    let want = ["BR_X.1", "BR_Y.1"].map(|g| ("5".to_string(), g.to_string(), "1".to_string()));
    assert_eq!(marked, want, "bridge_joins");
    assert!(view.contains("a bridge hangs on one genome"), "header note");
    assert!(view.starts_with("#cast_merged_view\t2\n"));
    assert!(joins.starts_with("#cast_merged_joins\t2\n"));
}
