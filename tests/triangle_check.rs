//! Triangle check of the single-linkage groups (`cast name triangle` and
//! `cast name diffs`, SPEC 7.10, record 0024), end to end on made-up genomes of
//! known truth.
//!
//! Truth is by construction, not from the code under test. Genomes are random
//! 66 kb sequences with SNPs 5 kb apart, so no SNP has another within the
//! filter window (SPEC 4) and every difference is kept.
//!
//! - `hidden`: C = base + 13 SNPs; A = base; B = C with the base at 8 of the 13
//!   SNP positions replaced by N. B lacks the 8 sites, so d(A,B) = 5,
//!   d(B,C) = 0, d(A,C) = 13; the break is 8 and the cap is 8, all at sites B
//!   lacks (b_lacks 8, filter_term 0).
//! - `drift`: B = A + 4 SNPs, C = B + 4 other SNPs. d(A,B) = d(B,C) = 4 and
//!   d(A,C) = 8: no break (v 0), cap 0, and the visible 8 are above t5, so drift.
//!
//! Run: cargo test --release --test triangle_check

use std::fs;
use std::path::{Path, PathBuf};
use std::process::{Command, Output};

const LEN: usize = 66_000;
/// SNP positions: 5 kb apart.
fn pos(i: usize) -> usize {
    2_500 + 5_000 * i
}

fn tmp(name: &str) -> PathBuf {
    let d = Path::new(env!("CARGO_TARGET_TMPDIR"))
        .join("triangle_check")
        .join(name);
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

fn ok(args: &[&str]) -> String {
    let o = run(args);
    assert!(
        o.status.success(),
        "cast {args:?} failed: {}",
        String::from_utf8_lossy(&o.stderr)
    );
    String::from_utf8(o.stdout).unwrap()
}

fn base() -> Vec<u8> {
    let mut x: u64 = 0x9E37_79B9_7F4A_7C15;
    (0..LEN)
        .map(|_| {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            b"ACGT"[(x >> 33) as usize % 4]
        })
        .collect()
}

fn snp(g: &mut [u8], i: usize) {
    let p = pos(i);
    g[p] = match g[p] {
        b'A' => b'C',
        b'C' => b'G',
        b'G' => b'T',
        _ => b'A',
    };
}

/// Write the three genomes, profile them, build the records and return the
/// work folder.
fn make(name: &str, genomes: [(&str, Vec<u8>); 3]) -> PathBuf {
    let dir = tmp(name);
    fs::create_dir_all(dir.join("castp")).unwrap();
    let mut snap = String::from(
        "#cast_snapshot\t1\n#spec_version\tcast:1-dev.1\n#species\tTST\n#snapshot_id\tS1\n\
         #cutoff_date\t2020-01-31\naccession\tfirst_public_date\tprofile_hash\tread_platform\n",
    );
    for (i, (acc, seq)) in genomes.iter().enumerate() {
        let fa = dir.join(format!("{acc}.fa"));
        fs::write(
            &fa,
            format!(">{acc}\n{}\n", String::from_utf8(seq.clone()).unwrap()),
        )
        .unwrap();
        let out = ok(&[
            "profile",
            fa.to_str().unwrap(),
            "-o",
            dir.join(format!("castp/{acc}.castp")).to_str().unwrap(),
        ]);
        let hash = out
            .lines()
            .find_map(|l| l.strip_prefix("profile_hash\t"))
            .unwrap();
        snap += &format!("{acc}\t2020-01-0{}\t{hash}\tunknown\n", i + 1);
    }
    fs::write(dir.join("snap.tsv"), snap).unwrap();
    ok(&[
        "name",
        "build",
        "--species",
        "TST",
        "--profiles",
        dir.join("castp").to_str().unwrap(),
        "--snapshots",
        dir.join("snap.tsv").to_str().unwrap(),
        "-o",
        dir.join("table.tsv").to_str().unwrap(),
        "--records",
        dir.join("rec.jsonl").to_str().unwrap(),
    ]);
    dir
}

fn triangle(dir: &Path, extra: &[&str]) -> (String, String, String) {
    let out = dir.join("tri.tsv");
    let groups = dir.join("tri.groups.tsv");
    let (table, records) = (dir.join("table.tsv"), dir.join("rec.jsonl"));
    let mut args = vec![
        "name",
        "triangle",
        "--table",
        table.to_str().unwrap(),
        "--records",
        records.to_str().unwrap(),
        "--levels",
        "10,5",
        "-o",
        out.to_str().unwrap(),
        "--groups",
        groups.to_str().unwrap(),
    ];
    args.extend_from_slice(extra);
    let stdout = ok(&args);
    (
        stdout,
        fs::read_to_string(out).unwrap(),
        fs::read_to_string(groups).unwrap(),
    )
}

/// Columns of the row of the pair (a, c) at level t.
fn row(tsv: &str, t: &str) -> std::collections::HashMap<String, String> {
    let mut lines = tsv.lines().filter(|l| !l.starts_with('#'));
    let head: Vec<&str> = lines.next().unwrap().split('\t').collect();
    let line = lines
        .find(|l| l.split('\t').next() == Some(t))
        .unwrap_or_else(|| panic!("no row at t{t}:\n{tsv}"));
    head.iter()
        .zip(line.split('\t'))
        .map(|(h, v)| (h.to_string(), v.to_string()))
        .collect()
}

fn hidden_set() -> [(&'static str, Vec<u8>); 3] {
    let a = base();
    let mut c = a.clone();
    for i in 0..13 {
        snp(&mut c, i);
    }
    let mut b = c.clone();
    for i in 5..13 {
        b[pos(i)] = b'N';
    }
    [("X1.1", a), ("X2.1", b), ("X3.1", c)]
}

#[test]
fn hidden_differences_account_for_the_whole_break() {
    let dir = make("hidden", hidden_set());
    let (stdout, tsv, groups) =
        triangle(&dir, &["--profiles", dir.join("castp").to_str().unwrap()]);
    assert!(stdout.contains("bound_violations\t0"), "{stdout}");
    assert!(stdout.contains("record_mismatches\t0"), "{stdout}");
    for t in ["10", "5"] {
        let r = row(&tsv, t);
        assert_eq!((r["a"].as_str(), r["c"].as_str()), ("X1.1", "X3.1"));
        assert_eq!(r["via"], "X2.1");
        assert_eq!(r["d_ac"], "13");
        assert_eq!(r["sum_links"], "5");
        assert_eq!(r["v"], "8");
        assert_eq!(r["cap_u"], "8");
        assert_eq!(r["slack"], "0");
        assert_eq!(r["seen"], "5");
        assert_eq!(r["b_lacks"], "8");
        assert_eq!(r["filter_term"], "0");
        assert_eq!(r["verdict"], "hidden");
        assert_eq!(r["evidence"], "exact");
    }
    assert!(
        groups.contains("\t3\t1\t1\t1\t0\t1\t0\t13\t8\t8\tbreak"),
        "{groups}"
    );
}

#[test]
fn diffs_files_give_the_same_cap_without_profiles() {
    let dir = make("hidden_fed", hidden_set());
    let p = |a: &str| dir.join(format!("castp/{a}.castp"));
    let mut files = Vec::new();
    for (a, c) in [("X1.1", "X2.1"), ("X2.1", "X3.1"), ("X1.1", "X3.1")] {
        let f = dir.join(format!("{a}__{c}.diffs"));
        // The order of the two names does not change the file.
        ok(&[
            "name",
            "diffs",
            p(c).to_str().unwrap(),
            p(a).to_str().unwrap(),
            "-o",
            f.to_str().unwrap(),
        ]);
        files.push(f.to_str().unwrap().to_string());
    }
    let mut extra = vec!["--diffs"];
    extra.extend(files.iter().map(String::as_str));
    let (_, tsv, _) = triangle(&dir, &extra);
    let r = row(&tsv, "5");
    assert_eq!(
        (
            r["cap_u"].as_str(),
            r["slack"].as_str(),
            r["evidence"].as_str()
        ),
        ("8", "0", "exact")
    );
    // The middle genome's profile alone adds the split of the cap.
    let only_b = dir.join("only_b");
    fs::create_dir_all(&only_b).unwrap();
    fs::copy(p("X2.1"), only_b.join("X2.1.castp")).unwrap();
    let mut extra2 = vec!["--profiles", only_b.to_str().unwrap(), "--diffs"];
    extra2.extend(files.iter().map(String::as_str));
    let (_, tsv2, _) = triangle(&dir, &extra2);
    let r2 = row(&tsv2, "5");
    assert_eq!(
        (r2["b_lacks"].as_str(), r2["filter_term"].as_str()),
        ("8", "0")
    );
}

#[test]
fn without_identifiers_there_is_no_cap_only_a_labelled_estimate() {
    let dir = make("hidden_est", hidden_set());
    let pairs = dir.join("pairs.tsv");
    fs::write(
        &pairs,
        "a\tc\td_filtered\tn_filtered\nX1.1\tX3.1\t13\t60000\n",
    )
    .unwrap();
    let (stdout, tsv, groups) = triangle(
        &dir,
        &["--pairs", pairs.to_str().unwrap(), "--hole-rate", "0.5"],
    );
    assert!(stdout.contains("exact\t0"), "{stdout}");
    let r = row(&tsv, "5");
    assert_eq!(r["cap_u"], "NA");
    assert_eq!(r["slack"], "NA");
    assert_eq!(r["verdict"], "unchecked");
    assert_eq!(r["evidence"], "estimate");
    assert_eq!(r["est_hidden"], "6.5");
    assert!(groups.contains("unchecked"), "{groups}");
}

#[test]
fn chaining_without_a_break_is_drift() {
    let a = base();
    let mut b = a.clone();
    for i in 0..4 {
        snp(&mut b, i);
    }
    let mut c = b.clone();
    for i in 4..8 {
        snp(&mut c, i);
    }
    let dir = make("drift", [("Y1.1", a), ("Y2.1", b), ("Y3.1", c)]);
    let (stdout, tsv, groups) =
        triangle(&dir, &["--profiles", dir.join("castp").to_str().unwrap()]);
    assert!(stdout.contains("bound_violations\t0"), "{stdout}");
    let r = row(&tsv, "5");
    assert_eq!(r["d_ac"], "8");
    assert_eq!(r["sum_links"], "8");
    assert_eq!(r["v"], "0");
    assert_eq!(r["cap_u"], "0");
    assert_eq!(r["slack"], "0");
    assert_eq!(r["verdict"], "drift");
    // At t10 the pair is within t: nothing is flagged.
    assert!(!tsv.lines().any(|l| l.starts_with("10\t")), "{tsv}");
    assert!(groups.contains("drift"), "{groups}");
}

#[test]
fn output_does_not_depend_on_threads_or_tile() {
    let dir = make("threads", hidden_set());
    let prof = dir.join("castp");
    let (_, one, g1) = triangle(
        &dir,
        &[
            "--profiles",
            prof.to_str().unwrap(),
            "--threads",
            "1",
            "--tile",
            "1",
        ],
    );
    let (_, four, g4) = triangle(
        &dir,
        &[
            "--profiles",
            prof.to_str().unwrap(),
            "--threads",
            "4",
            "--tile",
            "32",
        ],
    );
    assert_eq!(one, four);
    assert_eq!(g1, g4);
}

#[test]
fn a_diffs_file_of_another_spec_version_or_hash_is_refused() {
    let dir = make("refuse", hidden_set());
    let p = |a: &str| dir.join(format!("castp/{a}.castp"));
    let f = dir.join("X1.1__X3.1.diffs");
    ok(&[
        "name",
        "diffs",
        p("X1.1").to_str().unwrap(),
        p("X3.1").to_str().unwrap(),
        "-o",
        f.to_str().unwrap(),
    ]);
    let text = fs::read_to_string(&f).unwrap();
    for (what, bad) in [
        ("spec version", text.replace("cast:1-dev.1", "cast:2-dev.1")),
        (
            "hash",
            text.replacen(
                &text.lines().nth(2).unwrap().split('\t').nth(2).unwrap()[..8],
                "00000000",
                1,
            ),
        ),
    ] {
        let g = dir.join("bad.diffs");
        fs::write(&g, bad).unwrap();
        let o = run(&[
            "name",
            "triangle",
            "--table",
            dir.join("table.tsv").to_str().unwrap(),
            "--records",
            dir.join("rec.jsonl").to_str().unwrap(),
            "--diffs",
            g.to_str().unwrap(),
            "-o",
            dir.join("x.tsv").to_str().unwrap(),
            "--groups",
            dir.join("x.g.tsv").to_str().unwrap(),
        ]);
        assert!(!o.status.success(), "{what}: a bad file was accepted");
    }
}
