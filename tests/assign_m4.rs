//! Issue 60 feedback test: `cast name assign` on the 7 hand-built private
//! isolates of tests/test-files/m4/ (PRIV_K to PRIV_R) against the founder
//! table of the 10 public genomes in 2 snapshots.
//!
//! The expected labels, founders and anchors are copied from the section
//! "Private isolates" of tests/test-files/m4/README.md, worked out by hand from
//! the slot sets before the code was run. `distances_match_construction` checks
//! the distances they rest on with `cast dist`.
//!
//! Run: cargo test --test assign_m4

use std::fs;
use std::path::{Path, PathBuf};
use std::process::{Command, Output};
use std::sync::OnceLock;

const ROOT: &str = env!("CARGO_MANIFEST_DIR");
const PUBLIC: [&str; 10] = ["A", "B", "C", "D", "E", "F", "G", "H", "I", "J"];
/// Ladder, coarse to fine.
const LADDER: [u64; 8] = [250, 100, 50, 25, 10, 5, 2, 0];
const PRIVATE: [&str; 7] = ["K", "L", "M", "N", "O", "Q", "R"];

/// Hand derivation, README "Private isolates": isolate, label, provisional_at
/// (None: joins at every level), (founder, filtered d) at each level it joins,
/// coarse to fine, and anchors (founder, filtered d), nearest first. Given in
/// this order with --lab LABX and a counter file holding 1. The 4 hex digits
/// at the end of a provisional part are the start of the profile hash, from
/// `cast profile` (the one value not worked out by hand).
#[allow(clippy::type_complexity)]
const HAND: [(&str, &str, Option<u64>, &[(&str, u64)], &[(&str, u64)]); 7] = [
    (
        "K",
        "TST1-L1:3.3.3.4.4",
        None,
        &[
            ("A", 34),
            ("A", 34),
            ("A", 34),
            ("C", 4),
            ("C", 4),
            ("C", 4),
            ("D", 0),
            ("D", 0),
        ],
        &[("D", 0), ("C", 4), ("A", 34)],
    ),
    (
        "L",
        "TST1-L1:3.3.P-LABX-1-78e7",
        Some(5),
        &[("A", 38), ("A", 38), ("A", 38), ("C", 8), ("C", 8)],
        &[("C", 8), ("A", 38)],
    ),
    (
        "M",
        "TST1-P-LABX-2-6e4c",
        Some(50),
        &[("A", 55), ("A", 55)],
        &[("A", 55), ("F", 115)],
    ),
    (
        "N",
        "TST1-L1:P-LABX-3-f934",
        Some(25),
        &[("A", 40), ("A", 40), ("A", 40)],
        &[("A", 40), ("C", 70), ("G", 85)],
    ),
    (
        "O",
        "TST1-L1:3.3.3.3.P-LABX-4-7f79",
        Some(0),
        &[
            ("A", 31),
            ("A", 31),
            ("A", 31),
            ("C", 1),
            ("C", 1),
            ("C", 1),
            ("C", 1),
        ],
        &[("C", 1), ("H", 2), ("A", 31)],
    ),
    (
        "Q",
        "TST1-L1:3.3.3.P-LABX-5-f8f1",
        Some(2),
        &[
            ("A", 33),
            ("A", 33),
            ("A", 33),
            ("C", 3),
            ("C", 3),
            ("C", 3),
        ],
        &[("C", 3), ("D", 7), ("A", 33)],
    ),
    (
        "R",
        "TST1-P-LABX-6-7831",
        Some(250),
        &[],
        &[("A", 0), ("E", 0), ("B", 400)],
    ),
];

/// Hand derivation, README "Genomes within t and the merged view" (private
/// isolates): filtered d to each public genome that passes the 90% rule (B and
/// E fail it; R fails it against every genome). The list at a level joined is
/// every one of them within t, in order-key order.
const PRIVATE_D: [(&str, &[(&str, u64)]); 7] = [
    (
        "K",
        &[
            ("A", 34),
            ("C", 4),
            ("D", 0),
            ("F", 94),
            ("G", 79),
            ("H", 5),
            ("I", 5),
            ("J", 37),
        ],
    ),
    (
        "L",
        &[
            ("A", 38),
            ("C", 8),
            ("D", 12),
            ("F", 98),
            ("G", 83),
            ("H", 9),
            ("I", 9),
            ("J", 41),
        ],
    ),
    (
        "M",
        &[
            ("A", 55),
            ("C", 85),
            ("D", 89),
            ("F", 115),
            ("G", 100),
            ("H", 86),
            ("I", 86),
            ("J", 58),
        ],
    ),
    (
        "N",
        &[
            ("A", 40),
            ("C", 70),
            ("D", 74),
            ("F", 100),
            ("G", 85),
            ("H", 71),
            ("I", 71),
            ("J", 43),
        ],
    ),
    (
        "O",
        &[
            ("A", 31),
            ("C", 1),
            ("D", 5),
            ("F", 91),
            ("G", 76),
            ("H", 2),
            ("I", 2),
            ("J", 34),
        ],
    ),
    (
        "Q",
        &[
            ("A", 33),
            ("C", 3),
            ("D", 7),
            ("F", 92),
            ("G", 78),
            ("H", 4),
            ("I", 4),
            ("J", 30),
        ],
    ),
    ("R", &[]),
];

/// Distances fixed by the slot sets (README "Private isolates"):
/// n = 59,970 - 30 d, and filtered d = d.
const DIST: [(&str, &str, u64); 13] = [
    ("K", "A", 34),
    ("K", "C", 4),
    ("K", "D", 0),
    ("L", "A", 38),
    ("L", "C", 8),
    ("M", "A", 55),
    ("M", "F", 115),
    ("N", "A", 40),
    ("N", "C", 70),
    ("N", "G", 85),
    ("O", "A", 31),
    ("O", "C", 1),
    ("O", "H", 2),
];

/// Q and R (README "Private isolates"): pair, filtered d, d, and whether n
/// passes the 90% rule (n >= 53,973 for two profiles of 59,970 sites).
const DIST_OTHER: [(&str, &str, u64, u64, bool); 6] = [
    ("Q", "A", 33, 53, true),
    ("Q", "C", 3, 23, true),
    ("Q", "D", 7, 27, true),
    ("R", "A", 0, 0, false),
    ("R", "B", 400, 400, false),
    ("R", "E", 0, 0, false),
];

fn m4(name: &str) -> PathBuf {
    Path::new(ROOT).join("tests/test-files/m4").join(name)
}

fn out_dir(test: &str) -> PathBuf {
    let d = Path::new(env!("CARGO_TARGET_TMPDIR"))
        .join("assign_m4")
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
    fs::read_to_string(p).unwrap()
}

fn acc(g: &str) -> String {
    format!("TEST_{g}.1")
}

/// Profiles of the 10 public genomes (`TEST_X.1.castp`) and the 7 private
/// isolates (`PRIV_X.castp`), made once, in two folders.
fn profiles() -> &'static (PathBuf, PathBuf) {
    static DIRS: OnceLock<(PathBuf, PathBuf)> = OnceLock::new();
    DIRS.get_or_init(|| {
        let public = out_dir("public");
        for g in PUBLIC {
            let fa = m4(&format!("TEST_{g}.fa.gz"));
            cast(&[
                "profile",
                s(&fa),
                "-o",
                s(&public.join(format!("{}.castp", acc(g)))),
            ]);
        }
        let private = out_dir("private");
        for g in PRIVATE {
            let fa = m4(&format!("PRIV_{g}.fa.gz"));
            cast(&[
                "profile",
                s(&fa),
                "-o",
                s(&private.join(format!("PRIV_{g}.castp"))),
            ]);
        }
        (public, private)
    })
}

fn public() -> &'static Path {
    &profiles().0
}

fn private(g: &str) -> PathBuf {
    profiles().1.join(format!("PRIV_{g}.castp"))
}

/// `cast name build` over `snapshots` (with optional --previous); the table.
fn build(test: &str, snapshots: &[&str], previous: Option<&Path>) -> PathBuf {
    let d = out_dir(test);
    let (table, records) = (d.join("table.tsv"), d.join("records.jsonl"));
    let snaps: Vec<PathBuf> = snapshots.iter().map(|n| m4(n)).collect();
    let mut args = vec!["name", "build", "--species", "TST", "--snapshots"];
    args.extend(snaps.iter().map(|p| s(p)));
    args.extend(["--profiles", s(public()), "-o", s(&table)]);
    args.extend(["--records", s(&records)]);
    let prev_records = previous.map(records_of);
    if let (Some(p), Some(r)) = (previous, &prev_records) {
        args.extend(["--previous", s(p), "--previous-records", s(r)]);
    }
    cast(&args);
    table
}

/// The records file that `build` wrote beside a table.
fn records_of(table: &Path) -> PathBuf {
    table.with_file_name("records.jsonl")
}

/// The founder table of S1 and S2 in one run, made once.
fn full_table() -> &'static Path {
    static T: OnceLock<PathBuf> = OnceLock::new();
    T.get_or_init(|| build("full", &["S1.tsv", "S2.tsv"], None))
}

/// The lock file of a counter file.
fn lock_of(counter: &Path) -> PathBuf {
    let mut name = counter.file_name().unwrap().to_os_string();
    name.push(".lock");
    counter.with_file_name(name)
}

/// A counter file holding `text`.
fn counter(dir: &Path, text: &str) -> PathBuf {
    let c = dir.join("counter.txt");
    fs::write(&c, text).unwrap();
    c
}

/// The value of `"key":` in a JSON object text, up to the next `,` or `}`.
fn field<'a>(obj: &'a str, key: &str) -> &'a str {
    let pat = format!("\"{key}\":");
    let i = obj.find(&pat).unwrap_or_else(|| panic!("no {key}")) + pat.len();
    let rest = &obj[i..];
    let end = rest.find([',', '}']).unwrap();
    rest[..end].trim_matches('"')
}

/// (accession, d_filtered) of each object of a list in `text`, split on `key`.
fn pairs(text: &str, split: &str, name: &str) -> Vec<(String, u64)> {
    text.split(split)
        .skip(1)
        .map(|a| {
            let a = format!("{split}{a}");
            (
                field(&a, name).to_string(),
                field(&a, "d_filtered").parse().unwrap(),
            )
        })
        .collect()
}

#[test]
fn distances_match_construction() {
    let p = |g: &str| {
        if PRIVATE.contains(&g) {
            private(g)
        } else {
            public().join(format!("{}.castp", acc(g)))
        }
    };
    for (a, b, d) in DIST {
        let out = cast(&["dist", s(&p(a)), s(&p(b))]);
        let row: Vec<&str> = out.lines().nth(1).unwrap().split('\t').collect();
        // spec_version a_hash b_hash d n d_per_mb_shared d_filtered n_filtered ...
        assert_eq!(row[3], d.to_string(), "{a}-{b} d");
        assert_eq!(row[4], (59_970 - 30 * d).to_string(), "{a}-{b} n");
        assert_eq!(row[6], row[3], "{a}-{b}: the filter removed a difference");
        assert_eq!(row[7], row[4], "{a}-{b}: the filter removed a site");
    }
    for (a, b, df, d, n_passes) in DIST_OTHER {
        let out = cast(&["dist", s(&p(a)), s(&p(b))]);
        let row: Vec<&str> = out.lines().nth(1).unwrap().split('\t').collect();
        assert_eq!(row[3], d.to_string(), "{a}-{b} d");
        assert_eq!(row[6], df.to_string(), "{a}-{b} filtered d");
        let n: u64 = row[4].parse().unwrap();
        assert_eq!(10 * n >= 9 * 59_970, n_passes, "{a}-{b} 90% rule, n = {n}");
    }
    for g in PRIVATE {
        let prof = cast::read_profile(&private(g)).unwrap();
        assert_eq!(prof.sites().len(), 59_970, "{g} site count");
    }
}

/// `cast name assign` of K to R against `table` with founders from `founders`.
fn assign(test: &str, table: &Path, founders: &Path, extra: &[&str]) -> (PathBuf, String) {
    let d = out_dir(test);
    let out = d.join("records.jsonl");
    let ps: Vec<PathBuf> = PRIVATE.iter().map(|g| private(g)).collect();
    let recs = records_of(table);
    let mut args = vec!["name", "assign", "--table", s(table), "--founders"];
    args.extend([s(founders), "--records", s(&recs), "-o", s(&out)]);
    args.extend(extra);
    args.extend(ps.iter().map(|p| s(p)));
    let stdout = cast(&args);
    (out, stdout)
}

#[test]
fn labels_match_hand_derivation() {
    let table_before = read(full_table());
    let d = out_dir("hand_counter");
    let c = counter(&d, "1\n");
    let (out, stdout) = assign(
        "hand",
        full_table(),
        public(),
        &["--lab", "LABX", "--counter", s(&c)],
    );
    let text = read(&out);
    let lines: Vec<&str> = text.lines().collect();
    assert_eq!(lines.len(), PRIVATE.len(), "one record per isolate");
    for (line, (g, label, prov, levels, anchors)) in lines.iter().zip(HAND) {
        assert!(line.starts_with(
            "{\"spec_version\":\"cast:1-dev.1\",\"species\":\"TST\",\"snapshot_id\":\"S2\","
        ));
        assert_eq!(field(line, "label"), label, "{g} label");
        assert_eq!(field(line, "accession"), format!("PRIV_{g}"));
        assert_eq!(field(line, "private"), "true");
        let want = prov.map_or("null".to_string(), |t| t.to_string());
        assert_eq!(field(line, "provisional_at"), want, "{g} provisional_at");
        assert_eq!(field(line, "first_public_date"), "null");
        assert!(
            line.contains("\"read_platform\":null,\"flags\":[],\"mask\":"),
            "{g}: flags"
        );
        assert_eq!(field(line, "anchors_snapshot_id"), "S2");
        let (level_text, anchor_text) = line.split_once("\"anchors\":").unwrap();
        let got = pairs(level_text, "{\"t\":", "founder");
        let want: Vec<(String, u64)> = levels.iter().map(|(f, d)| (acc(f), *d)).collect();
        assert_eq!(got, want, "{g} levels (founder, filtered d)");
        // Genomes within t (issue 64; README "Genomes within t and the merged
        // view"): at each level joined, every public genome within t.
        let within: Vec<Vec<(String, u64)>> = level_text
            .split("{\"t\":")
            .skip(1)
            .map(|l| {
                let list = l.split_once("\"within_t\":[").expect("within_t").1;
                pairs(list, "{\"accession\":", "accession")
            })
            .collect();
        let dists = PRIVATE_D.iter().find(|(x, _)| *x == g).unwrap().1;
        let want: Vec<Vec<(String, u64)>> = LADDER[..levels.len()]
            .iter()
            .map(|&t| {
                dists
                    .iter()
                    .filter(|(_, d)| *d <= t)
                    .map(|(h, d)| (acc(h), *d))
                    .collect()
            })
            .collect();
        assert_eq!(within, want, "{g} within_t");
        let got = pairs(anchor_text, "{\"accession\":", "accession");
        let want: Vec<(String, u64)> = anchors.iter().map(|(f, d)| (acc(f), *d)).collect();
        assert_eq!(got, want, "{g} anchors");
    }
    // L to R took 1 to 6: the counter holds the next number.
    assert_eq!(read(&c), "7\n", "counter after the run");
    // Issue 65: the spoken form of each numbered level. Check digits worked out
    // by hand with the published Damm table over the place of the level (t50 = 0
    // to t0 = 5) then the number: 01 gives 3, 13 gives 0, 23 gives 2, 33 gives 5,
    // 43 gives 4, 44 gives 2, 54 gives 4. M and R found at t50 or coarser, so
    // they have no numbered level.
    let spoken = |g: &str, forms: &[&str]| -> String {
        forms
            .iter()
            .map(|f| format!("spoken\tPRIV_{g}\t{f}\n"))
            .collect()
    };
    let want = [
        "isolates\t7\nprovisional\t6\n".to_string(),
        spoken(
            "K",
            &[
                "TST1 t50 1-3",
                "TST1 t25 3-0",
                "TST1 t10 3-2",
                "TST1 t5 3-5",
                "TST1 t2 4-2",
                "TST1 t0 4-4",
            ],
        ),
        spoken("L", &["TST1 t50 1-3", "TST1 t25 3-0", "TST1 t10 3-2"]),
        spoken("N", &["TST1 t50 1-3"]),
        spoken(
            "O",
            &[
                "TST1 t50 1-3",
                "TST1 t25 3-0",
                "TST1 t10 3-2",
                "TST1 t5 3-5",
                "TST1 t2 3-4",
            ],
        ),
        spoken(
            "Q",
            &[
                "TST1 t50 1-3",
                "TST1 t25 3-0",
                "TST1 t10 3-2",
                "TST1 t5 3-5",
            ],
        ),
    ]
    .concat();
    assert_eq!(stdout, want);
    assert!(!lock_of(&c).exists(), "the lock is removed after the run");
    // Rule 10: the table does not change.
    assert_eq!(
        read(full_table()),
        table_before,
        "the founder table changed"
    );

    // The counter goes on from where it was: a second run gives 7 to 12.
    let (out, _) = assign(
        "hand2",
        full_table(),
        public(),
        &["--lab", "LABX", "--counter", s(&c)],
    );
    let labels: Vec<String> = read(&out)
        .lines()
        .map(|l| field(l, "label").to_string())
        .collect();
    assert_eq!(
        labels,
        [
            "TST1-L1:3.3.3.4.4",
            "TST1-L1:3.3.P-LABX-7-78e7",
            "TST1-P-LABX-8-6e4c",
            "TST1-L1:P-LABX-9-f934",
            "TST1-L1:3.3.3.3.P-LABX-10-7f79",
            "TST1-L1:3.3.3.P-LABX-11-f8f1",
            "TST1-P-LABX-12-7831",
        ]
    );
    assert_eq!(read(&c), "13\n");
}

/// Spec issue 57, rule 4: a lab that holds the table built from S1 then S2,
/// the records of the two runs and the public profiles, gives the same records
/// as a lab that built from S1 and S2 in one run. Since issue 64 a lab needs
/// the records and the profiles of every public genome, not only of the
/// founders: each private isolate is compared with every public genome. (That
/// the table of two runs equals the table of one run is shown by
/// tests/feedback_m4.rs.) Also: 1 and 8 threads agree.
#[test]
fn late_start_gives_the_same_records() {
    let t1 = build("late_s1", &["S1.tsv"], None);
    let t2 = build("late_s2", &["S2.tsv"], Some(&t1));
    let late = out_dir("late_founders");
    for g in PUBLIC {
        let f = format!("{}.castp", acc(g));
        fs::copy(public().join(&f), late.join(&f)).unwrap();
    }
    let lab = |test: &str| {
        let c = counter(&out_dir(&format!("{test}_counter")), "1\n");
        [
            "--lab".to_string(),
            "LABX".into(),
            "--counter".into(),
            s(&c).into(),
        ]
    };
    let a = lab("a");
    let a: Vec<&str> = a.iter().map(String::as_str).collect();
    let (ra, _) = assign("from_s1", full_table(), public(), &a);
    let b = lab("b");
    let mut b: Vec<&str> = b.iter().map(String::as_str).collect();
    b.extend(["--threads", "8"]);
    // The late lab holds the records of both runs (issue 64: every public
    // genome is compared, so it needs them all).
    let d = out_dir("late_assign");
    let out = d.join("records.jsonl");
    let mut args = vec!["name", "assign", "--table", s(&t2), "--founders", s(&late)];
    let (r1, r2) = (records_of(&t1), records_of(&t2));
    args.extend(["--records", s(&r1), s(&r2), "-o", s(&out)]);
    args.extend(b.iter().copied());
    let ps: Vec<PathBuf> = PRIVATE.iter().map(|g| private(g)).collect();
    args.extend(ps.iter().map(|p| s(p)));
    cast(&args);
    let rb = out;
    assert_eq!(read(&ra), read(&rb), "late start against replay");
}

/// Rule 10: a private isolate never founds, so a second copy of M does not
/// join the first; each takes its own provisional part.
#[test]
fn private_isolates_never_found() {
    let d = out_dir("never");
    let m2 = d.join("PRIV_M2.castp");
    fs::copy(private("M"), &m2).unwrap();
    let c = counter(&d, "1\n");
    let out = d.join("records.jsonl");
    let pm = private("M");
    cast(&[
        "name",
        "assign",
        "--table",
        s(full_table()),
        "--founders",
        s(public()),
        "--records",
        s(&records_of(full_table())),
        "--lab",
        "LABX",
        "--counter",
        s(&c),
        "-o",
        s(&out),
        s(&pm),
        s(&m2),
    ]);
    let labels: Vec<String> = read(&out)
        .lines()
        .map(|l| field(l, "label").to_string())
        .collect();
    assert_eq!(labels, ["TST1-P-LABX-1-6e4c", "TST1-P-LABX-2-6e4c"]);
}

/// A copy of the full table with one text replaced.
fn edited_table(test: &str, from: &str, to: &str) -> PathBuf {
    let text = read(full_table());
    assert!(text.contains(from), "{from} not in the table");
    let p = out_dir(test).join("table.tsv");
    fs::write(&p, text.replacen(from, to, 1)).unwrap();
    p
}

#[test]
fn refusals() {
    let d = out_dir("refusals");
    let out = d.join("records.jsonl");
    let c = counter(&d, "1\n");
    let (pk, pl) = (private("K"), private("L"));
    let args = |table: &Path, founders: &Path, extra: &[&str], ps: &[&Path]| -> Vec<String> {
        let mut a: Vec<String> = ["name", "assign", "--table", s(table), "--founders"]
            .map(String::from)
            .to_vec();
        a.push(s(founders).into());
        a.extend(["--records".into(), s(&records_of(full_table())).into()]);
        a.extend(["-o".into(), s(&out).into()]);
        a.extend(extra.iter().map(|x| x.to_string()));
        a.extend(ps.iter().map(|p| s(p).to_string()));
        a
    };
    let go = |a: Vec<String>, why: &str| {
        let a: Vec<&str> = a.iter().map(String::as_str).collect();
        refused(&a, why);
    };
    let lab = ["--lab", "LABX", "--counter", s(&c)];

    // An isolate that needs a provisional part, with no --lab: refused.
    go(
        args(full_table(), public(), &[], &[&pk, &pl]),
        "PRIV_L: would found a cluster at t5",
    );
    // --lab without --counter, and a bad lab code.
    go(
        args(full_table(), public(), &["--lab", "LABX"], &[&pk]),
        "--counter",
    );
    go(
        args(
            full_table(),
            public(),
            &["--lab", "LAB-X", "--counter", s(&c)],
            &[&pk],
        ),
        "lab code \"LAB-X\"",
    );
    // A missing or bad counter file.
    let missing = d.join("no_counter.txt");
    go(
        args(
            full_table(),
            public(),
            &["--lab", "LABX", "--counter", s(&missing)],
            &[&pl],
        ),
        "counter file",
    );
    let bad = d.join("bad_counter.txt");
    fs::write(&bad, "0\n").unwrap();
    go(
        args(
            full_table(),
            public(),
            &["--lab", "LABX", "--counter", s(&bad)],
            &[&pl],
        ),
        "expected an integer from 1",
    );
    // Table of another spec version, species or ladder.
    let t = edited_table("tversion", "cast:1-dev.1", "cast:1-dev.9");
    go(
        args(&t, public(), &lab, &[&pk]),
        "founder table: spec version cast:1-dev.9 differs from cast:1-dev.1",
    );
    let t = edited_table("tspecies", "#species\tTST", "#species\tXYZ");
    go(args(&t, public(), &lab, &[&pk]), "unknown species code XYZ");
    let t = edited_table("tladder", "250,100,50", "200,100,50");
    go(
        args(&t, public(), &lab, &[&pk]),
        "ladder 200,100,50,25,10,5,2,0 differs",
    );
    // A label the founder columns do not give.
    let t = edited_table("tlabel", "TST1-L1:3.3.3.4.4", "TST1-L1:3.3.3.5.4");
    go(
        args(&t, public(), &lab, &[&pk]),
        "founder columns give TST1-L1:3.3.3.4.4",
    );
    // A table whose hash of A differs from A's record.
    let a_hash = "3f7bad75e33d7d8d2d0de65efa8ff46f1f0d024e9a3f48a07189aa26ef280bd6";
    let t = edited_table(
        "thash",
        &format!("TEST_A.1\t{a_hash}"),
        &format!("TEST_A.1\t4{}", &a_hash[1..]),
    );
    go(
        args(&t, public(), &lab, &[&pk]),
        "TEST_A.1: the record differs from its row in the founder table",
    );
    // A profile file whose hash differs from the table and the records: A's
    // file holds B's profile. A is compared first.
    let swapped = out_dir("swapped");
    for g in PUBLIC {
        let f = format!("{}.castp", acc(g));
        fs::copy(public().join(&f), swapped.join(&f)).unwrap();
    }
    fs::copy(
        public().join(format!("{}.castp", acc("B"))),
        swapped.join(format!("{}.castp", acc("A"))),
    )
    .unwrap();
    go(
        args(full_table(), &swapped, &lab, &[&pk]),
        "TEST_A.1: profile hash is",
    );
    // A public genome that founds nowhere (I) with no profile file: refused
    // before any distance (issue 64: every public genome is compared).
    let fi = out_dir("missing_public");
    for g in PUBLIC.iter().filter(|g| **g != "I") {
        let f = format!("{}.castp", acc(g));
        fs::copy(public().join(&f), fi.join(&f)).unwrap();
    }
    go(
        args(full_table(), &fi, &lab, &[&pk]),
        "TEST_I.1: no founder profile file",
    );
    // A founder with no profile file: refused before any distance.
    let fd = out_dir("missing_founder");
    for g in PUBLIC.iter().filter(|g| **g != "J") {
        let f = format!("{}.castp", acc(g));
        fs::copy(public().join(&f), fd.join(&f)).unwrap();
    }
    go(
        args(full_table(), &fd, &lab, &[&pk]),
        "TEST_J.1: no founder profile file",
    );
    // A private profile of another spec version: the profile reader refuses
    // it (`assign` checks again, for library callers).
    let old = d.join("PRIV_OLD.castp");
    let mut bytes = fs::read(&pk).unwrap();
    let at = bytes
        .windows(12)
        .position(|w| w == b"cast:1-dev.1")
        .unwrap();
    bytes[at + 11] = b'9';
    fs::write(&old, bytes).unwrap();
    go(
        args(full_table(), public(), &lab, &[&old]),
        "spec version \"cast:1-dev.9\" is not supported",
    );
    // The same isolate name twice.
    go(
        args(full_table(), public(), &lab, &[&pk, &pk]),
        "isolate PRIV_K is given twice",
    );
    // A private isolate named like a founder of the table.
    let as_founder = d.join("TEST_D.1.castp");
    fs::copy(&pk, &as_founder).unwrap();
    go(
        args(full_table(), public(), &lab, &[&as_founder]),
        "isolate TEST_D.1 has the accession of a founder",
    );
    // A private isolate named like a public genome that founds nowhere.
    let as_public = d.join("TEST_I.1.castp");
    fs::copy(&pk, &as_public).unwrap();
    go(
        args(full_table(), public(), &lab, &[&as_public]),
        "isolate TEST_I.1 has the accession of a public genome",
    );
    // A record of a private isolate given as a published record.
    let kd = out_dir("k_record");
    let k_rec = kd.join("k.jsonl");
    let recs = records_of(full_table());
    cast(&[
        "name",
        "assign",
        "--table",
        s(full_table()),
        "--founders",
        s(public()),
        "--records",
        s(&recs),
        "-o",
        s(&k_rec),
        s(&pk),
    ]);
    let mut a = args(full_table(), public(), &lab, &[&pk]);
    let at = a.iter().position(|x| x == "--records").unwrap();
    a.insert(at + 2, s(&k_rec).to_string());
    go(a, "a record of a private isolate is not a public genome");

    assert!(!out.exists(), "a refused run must not write records");
    assert_eq!(read(&c), "1\n", "a refused run must not move the counter");
}

/// An isolate that joins at every level needs no lab code or counter.
#[test]
fn no_counter_needed_when_no_isolate_would_found() {
    let d = out_dir("nocounter");
    let out = d.join("records.jsonl");
    let pk = private("K");
    cast(&[
        "name",
        "assign",
        "--table",
        s(full_table()),
        "--founders",
        s(public()),
        "--records",
        s(&records_of(full_table())),
        "-o",
        s(&out),
        s(&pk),
    ]);
    assert_eq!(field(&read(&out), "label"), "TST1-L1:3.3.3.4.4");
}

/// Fix 5: an existing lock file makes `assign` refuse, and change nothing:
/// not the counter, not the output, not the lock.
#[test]
fn a_held_counter_lock_refuses() {
    let d = out_dir("locked");
    let c = counter(&d, "1\n");
    let lock = lock_of(&c);
    fs::write(&lock, "").unwrap();
    let out = d.join("records.jsonl");
    let pl = private("L");
    refused(
        &[
            "name",
            "assign",
            "--table",
            s(full_table()),
            "--founders",
            s(public()),
            "--records",
            s(&records_of(full_table())),
            "--lab",
            "LABX",
            "--counter",
            s(&c),
            "-o",
            s(&out),
            s(&pl),
        ],
        "another assign run holds the counter",
    );
    assert_eq!(read(&c), "1\n", "the counter changed");
    assert!(!out.exists(), "records were written");
    assert!(lock.exists(), "a lock this run did not take was removed");
    // A run refused after it took the lock (a bad counter value) removes it.
    fs::remove_file(&lock).unwrap();
    fs::write(&c, "0\n").unwrap();
    refused(
        &[
            "name",
            "assign",
            "--table",
            s(full_table()),
            "--founders",
            s(public()),
            "--records",
            s(&records_of(full_table())),
            "--lab",
            "LABX",
            "--counter",
            s(&c),
            "-o",
            s(&out),
            s(&pl),
        ],
        "expected an integer from 1",
    );
    assert!(!lock.exists(), "the lock is left after a refused run");
    assert!(!out.exists());
}

/// SPEC 7.2: with --ont-only every record carries the flag ont-only.
#[test]
fn ont_only_flag() {
    let d = out_dir("ont");
    let out = d.join("records.jsonl");
    let pk = private("K");
    cast(&[
        "name",
        "assign",
        "--table",
        s(full_table()),
        "--founders",
        s(public()),
        "--records",
        s(&records_of(full_table())),
        "--read-platform",
        "ont",
        "--ont-only",
        "-o",
        s(&out),
        s(&pk),
    ]);
    let text = read(&out);
    assert!(
        text.contains(
            "\"first_public_date\":null,\"read_platform\":\"ont\",\"flags\":[\"ont-only\"],\"mask\":"
        ),
        "{text}"
    );
    assert_eq!(field(&text, "label"), "TST1-L1:3.3.3.4.4");
}

/// Oracle: `assign` and `build` share the leader rule. I, a public genome that
/// founds nowhere, named by `assign` against the founders before it (S1 and S2
/// without I and J), gets the label, levels and anchors of its `build` record.
#[test]
fn assign_of_a_public_genome_matches_its_build_record() {
    let d = out_dir("oracle");
    let s2 = read(&m4("S2.tsv"));
    let before_i: String = s2
        .lines()
        .filter(|l| !l.starts_with("TEST_I.1\t") && !l.starts_with("TEST_J.1\t"))
        .map(|l| format!("{l}\n"))
        .collect();
    assert_eq!(before_i.lines().count(), s2.lines().count() - 2);
    let s2_before = d.join("S2.tsv");
    fs::write(&s2_before, before_i).unwrap();
    let table = d.join("table.tsv");
    cast(&[
        "name",
        "build",
        "--species",
        "TST",
        "--snapshots",
        s(&m4("S1.tsv")),
        s(&s2_before),
        "--profiles",
        s(public()),
        "-o",
        s(&table),
        "--records",
        s(&d.join("build_records.jsonl")),
    ]);
    let i = public().join(format!("{}.castp", acc("I")));
    let out = d.join("records.jsonl");
    cast(&[
        "name",
        "assign",
        "--table",
        s(&table),
        "--founders",
        s(public()),
        "--records",
        s(&d.join("build_records.jsonl")),
        "--read-platform",
        "illumina",
        "-o",
        s(&out),
        s(&i),
    ]);
    let got = read(&out);
    let full = read(&Path::new(ROOT).join("tests/expected/m4/records.jsonl"));
    let want = full
        .lines()
        .find(|l| l.contains("\"accession\":\"TEST_I.1\""))
        .unwrap();
    let got = got.trim_end();
    assert_eq!(field(got, "label"), field(want, "label"));
    assert_eq!(field(got, "label"), "TST1-L1:3.3.3.3.8");
    assert_eq!(field(got, "provisional_at"), "null");
    // From the profile hash to read_platform, and from levels to the end.
    let tail = |l: &str| l[l.find("\"levels\":").unwrap()..].to_string();
    assert_eq!(tail(got), tail(want), "levels and anchors");
    assert_eq!(field(got, "profile_hash"), field(want, "profile_hash"));
    assert_eq!(field(got, "read_platform"), field(want, "read_platform"));
    assert_eq!(field(got, "snapshot_id"), field(want, "snapshot_id"));
}
