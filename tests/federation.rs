//! Minimum federation object (SPEC 6.1, record 0025, proposed): signed,
//! append-only record files, a verifier, and merge by set union.
//!
//! The 10 genomes of tests/test-files/m4/ are split between two directories
//! that stand for two nodes. The expected labels are the hand derivation of
//! tests/test-files/m4/README.md (the same values as tests/feedback_m4.rs), so
//! they do not come from the code under test.
//!
//! Run: cargo test --test federation

use std::fs;
use std::path::{Path, PathBuf};
use std::process::{Command, Output};
use std::sync::OnceLock;

const ROOT: &str = env!("CARGO_MANIFEST_DIR");
const LABELS: [(&str, &str); 10] = [
    ("A", "TST1-L1:1.1.1.1.1"),
    ("B", "TST1-L2:2.2.2.2.2"),
    ("C", "TST1-L1:3.3.3.3.3"),
    ("D", "TST1-L1:3.3.3.4.4"),
    ("E", "TST1-L3:4.4.4.5.5"),
    ("F", "TST1-L4:5.5.5.6.6"),
    ("G", "TST1-L1:6.6.6.7.7"),
    ("H", "TST1-L1:3.3.3.3.8"),
    ("I", "TST1-L1:3.3.3.3.8"),
    ("J", "TST1-L1:1.1.1.8.9"),
];
/// Node 1 and node 2 each hold genomes of both snapshots.
const NODE1: [&str; 5] = ["A", "C", "E", "G", "I"];
const NODE2: [&str; 5] = ["B", "D", "F", "H", "J"];
const TIME: &str = "2026-01-01T00:00:00Z";

fn s(p: &Path) -> &str {
    p.to_str().unwrap()
}

fn run(args: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_cast"))
        .args(args)
        .output()
        .unwrap()
}

#[track_caller]
fn cast(args: &[&str]) -> String {
    let out = run(args);
    assert!(
        out.status.success(),
        "cast {args:?} failed: {}",
        String::from_utf8_lossy(&out.stderr)
    );
    String::from_utf8(out.stdout).unwrap()
}

#[track_caller]
fn refused(args: &[&str], why: &str) {
    let out = run(args);
    let err = String::from_utf8_lossy(&out.stderr).into_owned();
    assert!(!out.status.success(), "cast {args:?} must fail");
    assert!(err.contains(why), "want {why:?} in: {err}");
}

fn tmp(name: &str) -> PathBuf {
    let d = PathBuf::from(env!("CARGO_TARGET_TMPDIR")).join(format!("fed_{name}"));
    let _ = fs::remove_dir_all(&d);
    fs::create_dir_all(&d).unwrap();
    d
}

fn profiles() -> &'static Path {
    static DIR: OnceLock<PathBuf> = OnceLock::new();
    DIR.get_or_init(|| {
        let d = tmp("profiles");
        for (g, _) in LABELS {
            let fa = Path::new(ROOT).join(format!("tests/test-files/m4/TEST_{g}.fa.gz"));
            let out = d.join(format!("TEST_{g}.1.castp"));
            cast(&["profile", s(&fa), "-o", s(&out)]);
        }
        d
    })
}

/// Write the rows of one m4 snapshot list that belong to `genomes`.
fn part(dir: &Path, snapshot: &str, genomes: &[&str]) -> PathBuf {
    let full =
        fs::read_to_string(Path::new(ROOT).join(format!("tests/test-files/m4/{snapshot}.tsv")))
            .unwrap();
    let kept: String = full
        .lines()
        .filter(|l| {
            !l.starts_with("TEST_")
                || genomes
                    .iter()
                    .any(|g| l.starts_with(&format!("TEST_{g}.1")))
        })
        .map(|l| format!("{l}\n"))
        .collect();
    let p = dir.join(format!("{snapshot}.tsv"));
    fs::write(&p, kept).unwrap();
    p
}

struct Lab {
    key: PathBuf,
    public: String,
}

fn keygen(dir: &Path, name: &str) -> Lab {
    let key = dir.join(format!("{name}.key"));
    let out = cast(&["fed", "keygen", "-o", s(&key)]);
    let public = out.trim().strip_prefix("public\t").unwrap().to_string();
    Lab { key, public }
}

fn publish(lab: &Lab, snapshot: &Path, file: &Path) -> String {
    cast(&[
        "fed",
        "publish",
        "--key",
        s(&lab.key),
        "--snapshot",
        s(snapshot),
        "--published",
        TIME,
        "--record-file",
        s(file),
    ])
}

fn trust(dir: &Path, labs: &[(&str, &Lab)]) -> PathBuf {
    let mut text = String::from("#cast_trust\t1\nlab\tpublic_key\n");
    for (name, l) in labs {
        text.push_str(&format!("{name}\t{}\n", l.public));
    }
    let p = dir.join("trust.tsv");
    fs::write(&p, text).unwrap();
    p
}

/// Two node directories, each with one record file of its lab.
struct Net {
    dir: PathBuf,
    lab1: Lab,
    lab2: Lab,
    node1: PathBuf,
    node2: PathBuf,
    trust: PathBuf,
}

fn net(name: &str) -> Net {
    let dir = tmp(name);
    let (node1, node2) = (dir.join("node1"), dir.join("node2"));
    fs::create_dir_all(&node1).unwrap();
    fs::create_dir_all(&node2).unwrap();
    let lab1 = keygen(&dir, "lab1");
    let lab2 = keygen(&dir, "lab2");
    for (node, lab, genomes) in [(&node1, &lab1, NODE1), (&node2, &lab2, NODE2)] {
        for snap in ["S1", "S2"] {
            publish(
                lab,
                &part(node, snap, &genomes),
                &node.join("lab.fed.jsonl"),
            );
        }
    }
    let trust = trust(&dir, &[("LAB1", &lab1), ("LAB2", &lab2)]);
    Net {
        dir,
        lab1,
        lab2,
        node1,
        node2,
        trust,
    }
}

fn merge(n: &Net, out: &Path, from: &[&Path]) -> String {
    let mut a = vec!["fed", "merge", "--trust", s(&n.trust), "-o", s(out)];
    a.extend(from.iter().map(|p| s(p)));
    cast(&a)
}

fn derive_args<'a>(n: &'a Net, t: &'a Path, r: &'a Path, from: &[&'a Path]) -> Vec<&'a str> {
    let mut a = vec![
        "fed",
        "derive",
        "--species",
        "TST",
        "--trust",
        s(&n.trust),
        "--profiles",
        s(profiles()),
        "-o",
        s(t),
        "--records",
        s(r),
    ];
    a.extend(from.iter().map(|p| s(p)));
    a
}

fn label_of(records: &str, genome: &str) -> String {
    let line = records
        .lines()
        .find(|l| {
            l.contains(&format!(
                "\"accession\":\"TEST_{genome}.1\",\"profile_hash\""
            ))
        })
        .unwrap();
    line.split("\"label\":\"")
        .nth(1)
        .unwrap()
        .split('"')
        .next()
        .unwrap()
        .to_string()
}

#[test]
fn two_nodes_merge_to_the_same_table_and_labels_in_either_order() {
    let n = net("union");
    let (ab, ba) = (n.dir.join("ab.jsonl"), n.dir.join("ba.jsonl"));
    let out_ab = merge(&n, &ab, &[&n.node1, &n.node2]);
    let out_ba = merge(&n, &ba, &[&n.node2, &n.node1]);
    assert_eq!(fs::read(&ab).unwrap(), fs::read(&ba).unwrap());
    assert_eq!(out_ab, out_ba);
    assert!(out_ab.contains("entries\t10\n"), "{out_ab}");

    // From the two node directories and from the merged file.
    let mut got = Vec::new();
    for (i, from) in [
        vec![n.node1.as_path(), n.node2.as_path()],
        vec![n.node2.as_path(), n.node1.as_path()],
        vec![ba.as_path()],
    ]
    .iter()
    .enumerate()
    {
        let (t, r) = (n.dir.join(format!("t{i}")), n.dir.join(format!("r{i}")));
        cast(&derive_args(&n, &t, &r, from));
        got.push((fs::read(&t).unwrap(), fs::read_to_string(&r).unwrap()));
    }
    assert_eq!(got[0], got[1]);
    assert_eq!(got[0], got[2]);
    for (g, label) in LABELS {
        assert_eq!(label_of(&got[0].1, g), label, "genome {g}");
    }

    // The same table as a build from the two whole snapshot lists.
    let (t, r) = (n.dir.join("t_build"), n.dir.join("r_build"));
    let m4 = Path::new(ROOT).join("tests/test-files/m4");
    cast(&[
        "name",
        "build",
        "--species",
        "TST",
        "--snapshots",
        s(&m4.join("S1.tsv")),
        s(&m4.join("S2.tsv")),
        "--profiles",
        s(profiles()),
        "-o",
        s(&t),
        "--records",
        s(&r),
    ]);
    assert_eq!(fs::read(&t).unwrap(), got[0].0);
}

/// Replace the first `from` in the record file of node 1.
fn tamper(n: &Net, from: &str, to: &str) {
    let f = n.node1.join("lab.fed.jsonl");
    let text = fs::read_to_string(&f).unwrap();
    assert!(text.contains(from), "{from} not in {text}");
    fs::write(&f, text.replacen(from, to, 1)).unwrap();
}

#[test]
fn a_tampered_entry_is_rejected_by_verify_merge_and_derive() {
    let n = net("tamper");
    cast(&[
        "fed",
        "verify",
        "--trust",
        s(&n.trust),
        s(&n.node1),
        s(&n.node2),
    ]);
    tamper(
        &n,
        "2020-03-01\",\"profile_hash",
        "2020-03-02\",\"profile_hash",
    );
    let why = "lab.fed.jsonl:2: the signature does not match";
    refused(&["fed", "verify", "--trust", s(&n.trust), s(&n.node1)], why);
    let out = n.dir.join("m.jsonl");
    refused(
        &[
            "fed",
            "merge",
            "--trust",
            s(&n.trust),
            "-o",
            s(&out),
            s(&n.node1),
            s(&n.node2),
        ],
        why,
    );
    assert!(!out.exists(), "a refused merge writes nothing");
    let (t, r) = (n.dir.join("t"), n.dir.join("r"));
    refused(&derive_args(&n, &t, &r, &[&n.node1, &n.node2]), why);
    assert!(!t.exists() && !r.exists());
}

#[test]
fn a_key_that_is_not_trusted_is_rejected() {
    let n = net("untrusted");
    let only1 = trust(&n.dir, &[("LAB1", &n.lab1)]);
    refused(
        &[
            "fed",
            "verify",
            "--trust",
            s(&only1),
            s(&n.node1),
            s(&n.node2),
        ],
        "is not in the trust list",
    );
}

#[test]
fn a_removed_or_reordered_entry_breaks_the_chain() {
    let n = net("chain");
    let f = n.node1.join("lab.fed.jsonl");
    let text = fs::read_to_string(&f).unwrap();
    let lines: Vec<&str> = text.lines().collect();
    let without_second = [&lines[..1], &lines[2..]].concat().join("\n") + "\n";
    fs::write(&f, without_second).unwrap();
    refused(
        &["fed", "verify", "--trust", s(&n.trust), s(&n.node1)],
        "entry 2 is missing",
    );
}

#[test]
fn verify_reports_the_head_of_each_lab_chain() {
    let n = net("head");
    let full = cast(&["fed", "verify", "--trust", s(&n.trust), s(&n.node1)]);
    // Cut the last entry: the chain still verifies, but the head differs.
    let f = n.node1.join("lab.fed.jsonl");
    let text = fs::read_to_string(&f).unwrap();
    let lines: Vec<&str> = text.lines().collect();
    fs::write(&f, lines[..lines.len() - 1].join("\n") + "\n").unwrap();
    let cut = cast(&["fed", "verify", "--trust", s(&n.trust), s(&n.node1)]);
    let head = |o: &str| {
        o.lines()
            .find(|l| l.starts_with("lab\tLAB1\t"))
            .unwrap()
            .to_string()
    };
    assert!(head(&full).starts_with("lab\tLAB1\t5\t"), "{full}");
    assert!(head(&cut).starts_with("lab\tLAB1\t4\t"), "{cut}");
    assert_ne!(head(&full), head(&cut));
}

#[test]
fn publishing_again_appends_and_never_rewrites() {
    let n = net("append");
    let f = n.node1.join("lab.fed.jsonl");
    let before = fs::read(&f).unwrap();
    let out = publish(&n.lab1, &n.node1.join("S1.tsv"), &f);
    assert!(out.contains("appended\t0\n"), "{out}");
    assert_eq!(fs::read(&f).unwrap(), before);
    let more = publish(&n.lab1, &part(&n.dir, "S2", &["B"]), &f);
    assert!(more.contains("appended\t0\n"), "{more}");
    publish(&n.lab1, &n.node2.join("S2.tsv"), &f);
    assert!(fs::read(&f).unwrap().starts_with(&before));
    // Another lab cannot append to this file.
    refused(
        &[
            "fed",
            "publish",
            "--key",
            s(&n.lab2.key),
            "--snapshot",
            s(&n.node2.join("S1.tsv")),
            "--published",
            TIME,
            "--record-file",
            s(&f),
        ],
        "another key",
    );
}

#[test]
fn two_labs_may_publish_the_same_genome_but_not_two_versions_of_it() {
    let n = net("conflict");
    // Lab 2 publishes genome A too, with the same content: one genome.
    let f2 = n.node2.join("lab.fed.jsonl");
    publish(&n.lab2, &part(&n.dir, "S1", &["A"]), &f2);
    let out = merge(&n, &n.dir.join("m.jsonl"), &[&n.node1, &n.node2]);
    assert!(
        out.contains("entries\t11\n") && out.contains("genomes\t10\n"),
        "{out}"
    );

    // A second lab gives genome C another profile hash.
    let n = net("conflict2");
    let c = part(&n.dir, "S1", &["C"]);
    let text = fs::read_to_string(&c)
        .unwrap()
        .replace("f196fca3", "00000000");
    fs::write(&c, text).unwrap();
    publish(&n.lab2, &c, &n.node2.join("lab.fed.jsonl"));
    refused(
        &[
            "fed",
            "merge",
            "--trust",
            s(&n.trust),
            "-o",
            s(&n.dir.join("m.jsonl")),
            s(&n.node1),
            s(&n.node2),
        ],
        "TEST_C.1: LAB1 and LAB2 disagree",
    );
}

/// An entry that arrives late for a month that was already named would change a
/// label. `--frozen` refuses that (SPEC 7.6: it belongs in the next month).
#[test]
fn a_late_entry_cannot_change_a_name_already_given() {
    let n = net("frozen");
    // First round: node 1 without genome A, the earliest genome.
    let node1b = n.dir.join("node1b");
    fs::create_dir_all(&node1b).unwrap();
    let f = node1b.join("lab.fed.jsonl");
    publish(&n.lab1, &part(&node1b, "S1", &["C", "E"]), &f);
    let (t0, r0) = (n.dir.join("t0"), n.dir.join("r0"));
    cast(&derive_args(&n, &t0, &r0, &[&node1b, &n.node2]));

    // Genome A arrives for the frozen month S1.
    publish(&n.lab1, &part(&node1b, "S1", &["A"]), &f);
    let (t1, r1) = (n.dir.join("t1"), n.dir.join("r1"));
    let mut a = derive_args(&n, &t1, &r1, &[&node1b, &n.node2]);
    a.extend(["--frozen", s(&r0)]);
    refused(&a, "would change a name already given");
    assert!(!t1.exists() && !r1.exists());
}
