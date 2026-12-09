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
    assert_eq!(
        text,
        read(&Path::new(ROOT).join("tests/expected/m4/records.jsonl")),
        "record bytes. {BUMP}"
    );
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
    let (ts2, rs2) = build("s2", &["--previous", s(&ts1)], &["S2.tsv"]);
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
    let (t1, _) = build("prev", &[], &["S1.tsv"]);
    let t1s = s(&t1);
    go(&[s1], &["--previous", t1s], "snapshot S1 is given twice");
    let bad = edited_table("ladder", &t1, "250,100,50", "200,100,50");
    go(
        &[s2],
        &["--previous", s(&bad)],
        "ladder 200,100,50,25,10,5,2,0 differs",
    );
    let bad = edited_table("tversion", &t1, "cast:1-dev.1", "cast:1-dev.9");
    go(
        &[s2],
        &["--previous", s(&bad)],
        "founder table: spec version cast:1-dev.9 differs",
    );
    let bad = edited_table("tspecies", &t1, "#species\tTST", "#species\tSAL");
    go(
        &[s2],
        &["--previous", s(&bad)],
        "founder table: species SAL differs from TST",
    );
    // A label that the founder columns do not give.
    let bad = edited_table("label", &t1, "TST1-L1:3.3.3.4.4", "TST1-L1:3.3.3.5.4");
    go(
        &[s2],
        &["--previous", s(&bad)],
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
        &["--previous", s(&bad)],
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
