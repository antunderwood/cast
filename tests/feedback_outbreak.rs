//! Outbreak tools milestone feedback test (spec issue 81). Issue 83: `cast mask`
//! end to end on the hand-written pileup of tests/test-files/outbreak/.
//!
//! The expected masked positions and mixture counts are copied from the hand
//! count in tests/test-files/outbreak/README.md. The masked FASTA is also checked
//! against the recorded output of analysis/nanopore/scripts/mask.py (agreement
//! rule) on the same pileup, in tests/expected/outbreak/mask_py_agreement.fa.
//!
//! Run: cargo test --release --test feedback_outbreak

use std::fs;
use std::io::Write;
use std::path::{Path, PathBuf};
use std::process::{Command, Output};

const ROOT: &str = env!("CARGO_MANIFEST_DIR");

/// Hand count: (contig, 1-based positions masked for low depth, for disagreement).
const LOW_DEPTH: [(&str, u32); 3] = [("ctg1", 2), ("ctg1", 3), ("ctg2", 3)];
const DISAGREE: [(&str, u32); 14] = [
    ("ctg1", 6),
    ("ctg1", 7),
    ("ctg1", 8),
    ("ctg1", 9),
    ("ctg1", 10),
    ("ctg1", 11),
    ("ctg1", 12),
    ("ctg1", 13),
    ("ctg1", 14),
    ("ctg1", 15),
    ("ctg1", 16),
    ("ctg1", 19),
    ("ctg1", 20),
    ("ctg2", 2),
];
const ASSEMBLY: [(&str, &str); 2] = [
    ("ctg1", "ACGTTGCAACGGTACCATGNAGCTAGGTCA"),
    ("ctg2", "ACGTAC"),
];

fn files() -> PathBuf {
    Path::new(ROOT).join("tests/test-files/outbreak")
}

fn tmp(name: &str) -> PathBuf {
    let d = Path::new(env!("CARGO_TARGET_TMPDIR"))
        .join("feedback_outbreak")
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

/// Run `cast mask` on the test files; return (masked FASTA, report text, stdout).
fn mask(dir: &Path, assembly: &Path, pileup: &Path, extra: &[&str]) -> (String, String, String) {
    let out = dir.join("masked.fa");
    let rep = dir.join("mask.tsv");
    let mut args = vec![
        "mask",
        "--assembly",
        assembly.to_str().unwrap(),
        "--pileup",
        pileup.to_str().unwrap(),
        "-o",
        out.to_str().unwrap(),
        "--report",
        rep.to_str().unwrap(),
    ];
    args.extend_from_slice(extra);
    let o = run(&args);
    assert!(
        o.status.success(),
        "cast mask failed: {}",
        String::from_utf8_lossy(&o.stderr)
    );
    (
        fs::read_to_string(out).unwrap(),
        fs::read_to_string(rep).unwrap(),
        String::from_utf8(o.stdout).unwrap(),
    )
}

fn default_mask(dir: &Path, extra: &[&str]) -> (String, String, String) {
    mask(
        dir,
        &files().join("asm.fa"),
        &files().join("asm.pileup"),
        extra,
    )
}

fn parse_fasta(text: &str) -> Vec<(String, String)> {
    let mut out: Vec<(String, String)> = Vec::new();
    for line in text.lines() {
        if let Some(h) = line.strip_prefix('>') {
            out.push((h.to_string(), String::new()));
        } else {
            out.last_mut().unwrap().1.push_str(line);
        }
    }
    out
}

/// The report as field -> value (magic line, then one header row and one value row).
fn report_fields(report: &str) -> Vec<(String, String)> {
    let lines: Vec<&str> = report.lines().collect();
    assert_eq!(
        lines.len(),
        3,
        "report: magic line, header, one row:\n{report}"
    );
    assert_eq!(lines[0], "#cast_mask_report\t1");
    let h: Vec<&str> = lines[1].split('\t').collect();
    let v: Vec<&str> = lines[2].split('\t').collect();
    assert_eq!(h.len(), v.len(), "header and row differ in columns");
    h.iter()
        .zip(v.iter())
        .map(|(a, b)| (a.to_string(), b.to_string()))
        .collect()
}

fn field<'a>(fields: &'a [(String, String)], name: &str) -> &'a str {
    &fields
        .iter()
        .find(|(k, _)| k == name)
        .unwrap_or_else(|| panic!("no column {name}"))
        .1
}

/// Rule 5: unmasked + masked = bases; masked by reason adds up; contigs keep name
/// and length. The masked positions are those of the hand count.
#[test]
fn mask_conserves_bases() {
    let dir = tmp("conserve");
    let (fasta, report, _) = default_mask(&dir, &[]);
    let contigs = parse_fasta(&fasta);
    assert_eq!(contigs.len(), ASSEMBLY.len());
    for ((name, seq), (want_name, want_seq)) in contigs.iter().zip(ASSEMBLY.iter()) {
        assert_eq!(name, want_name);
        assert_eq!(seq.len(), want_seq.len(), "{name} changed length");
        for (i, (got, orig)) in seq.bytes().zip(want_seq.bytes()).enumerate() {
            let pos = (i + 1) as u32;
            let masked = LOW_DEPTH.contains(&(name.as_str(), pos))
                || DISAGREE.contains(&(name.as_str(), pos));
            if masked {
                assert_eq!(got, b'N', "{name} {pos} must be masked");
            } else {
                assert_eq!(got, orig, "{name} {pos} must keep its base");
            }
        }
    }
    let f = report_fields(&report);
    assert_eq!(field(&f, "bases"), "36");
    assert_eq!(field(&f, "masked_bases"), "17");
    assert_eq!(field(&f, "unmasked_bases"), "19");
    assert_eq!(field(&f, "masked_low_depth"), "3");
    assert_eq!(field(&f, "masked_disagree"), "14");
    assert_eq!(field(&f, "positions_not_in_pileup"), "0");
}

/// Rule 6 on the hand-written pileup: the same masked FASTA as mask.py.
#[test]
fn mask_equals_reference_script() {
    let dir = tmp("script");
    let (fasta, _, _) = default_mask(&dir, &[]);
    let want =
        fs::read_to_string(Path::new(ROOT).join("tests/expected/outbreak/mask_py_agreement.fa"))
            .unwrap();
    assert_eq!(fasta, want);
}

/// Rule 7: the mixed-position count of the hand count (and of mixcheck.sh's awk rule).
#[test]
fn mixture_count_is_exact() {
    let dir = tmp("mixture");
    let (_, report, stdout) = default_mask(&dir, &[]);
    let f = report_fields(&report);
    assert_eq!(field(&f, "positions_tested"), "18");
    assert_eq!(field(&f, "mixed_positions"), "5");
    assert_eq!(field(&f, "mixed_per_mb"), "277777.778");
    // Mixture depths of the 18 tested positions: 10 x 20, 25, 3 x 30, 4 x 100.
    assert_eq!(field(&f, "median_tested_depth"), "20");
    assert_eq!(field(&f, "tested_non_acgt_assembly"), "0");
    // No limit given: the count is reported and no genome is flagged (record 0017).
    assert_eq!(field(&f, "mixture_limit"), "NA");
    assert_eq!(field(&f, "flag"), "");
    assert!(stdout.contains("mixed_positions\t5\n"), "{stdout}");
}

/// A genome above the limit carries the flag; at or under it, none.
#[test]
fn mixture_limit_sets_the_flag() {
    for (limit, flag) in [
        ("200000", "mixed"),
        ("277777.5", "mixed"),
        ("300000", ""),
        ("277777.8", ""),
    ] {
        let dir = tmp(&format!("limit_{limit}"));
        let (_, report, _) = default_mask(&dir, &["--mixture-limit", limit]);
        let f = report_fields(&report);
        assert_eq!(field(&f, "mixture_limit"), limit, "limit {limit}");
        assert_eq!(field(&f, "flag"), flag, "limit {limit}");
    }
    for bad in ["-1", "nan", "inf"] {
        let dir = tmp(&format!("limit_bad_{bad}"));
        let o = run(&[
            "mask",
            "--assembly",
            files().join("asm.fa").to_str().unwrap(),
            "--pileup",
            files().join("asm.pileup").to_str().unwrap(),
            "-o",
            dir.join("m.fa").to_str().unwrap(),
            "--report",
            dir.join("r.tsv").to_str().unwrap(),
            &format!("--mixture-limit={bad}"),
        ]);
        assert!(!o.status.success(), "limit {bad} must be refused");
        let err = String::from_utf8_lossy(&o.stderr);
        assert!(err.contains("mixture limit"), "limit {bad}: {err}");
    }
    // -0 is 0 in the report.
    let dir = tmp("limit_zero");
    let (_, report, _) = default_mask(&dir, &["--mixture-limit=-0"]);
    assert_eq!(field(&report_fields(&report), "mixture_limit"), "0");
}

/// The report carries the spec version and the tool versions it is told.
#[test]
fn report_records_versions() {
    let dir = tmp("versions");
    let (_, report, _) = default_mask(&dir, &[]);
    let f = report_fields(&report);
    assert_eq!(field(&f, "spec_version"), cast::SPEC_VERSION);
    assert_eq!(field(&f, "bwa_version"), "NA");
    assert_eq!(field(&f, "samtools_version"), "NA");
    let dir = tmp("versions_given");
    let (_, report, _) = default_mask(
        &dir,
        &[
            "--bwa-version",
            "0.7.19-r1273",
            "--samtools-version",
            "1.21",
        ],
    );
    let f = report_fields(&report);
    assert_eq!(field(&f, "bwa_version"), "0.7.19-r1273");
    assert_eq!(field(&f, "samtools_version"), "1.21");
}

/// Gzip inputs give byte-identical outputs to plain inputs.
#[test]
fn gzip_inputs_give_the_same_output() {
    let dir = tmp("gzip");
    let gz = |src: &Path, dst: &Path| {
        let mut e = flate2::write::GzEncoder::new(
            fs::File::create(dst).unwrap(),
            flate2::Compression::default(),
        );
        e.write_all(&fs::read(src).unwrap()).unwrap();
        e.finish().unwrap();
    };
    let asm = dir.join("asm.fa.gz");
    let pil = dir.join("asm.pileup.gz");
    gz(&files().join("asm.fa"), &asm);
    gz(&files().join("asm.pileup"), &pil);
    let plain = default_mask(&tmp("gzip_plain"), &[]);
    let zipped = mask(&dir, &asm, &pil, &[]);
    assert_eq!(plain.0, zipped.0);
    assert_eq!(plain.1, zipped.1);
}

/// A pileup made against another assembly is refused, not masked silently.
#[test]
fn pileup_of_another_assembly_is_refused() {
    let dir = tmp("other");
    let other = dir.join("other.fa");
    fs::write(
        &other,
        ">ctg1\nTCGTTGCAACGGTACCATGNAGCTAGGTCA\n>ctg2\nACGTAC\n",
    )
    .unwrap();
    let o = run(&[
        "mask",
        "--assembly",
        other.to_str().unwrap(),
        "--pileup",
        files().join("asm.pileup").to_str().unwrap(),
        "-o",
        dir.join("m.fa").to_str().unwrap(),
        "--report",
        dir.join("r.tsv").to_str().unwrap(),
    ]);
    assert!(!o.status.success());
    let err = String::from_utf8_lossy(&o.stderr);
    assert!(err.contains("ctg1") && err.contains("line 1"), "{err}");
}

/// Two runs give byte-identical outputs (CLAUDE.md, determinism).
#[test]
fn mask_is_deterministic() {
    let a = default_mask(&tmp("det_a"), &["--mixture-limit", "1000"]);
    let b = default_mask(&tmp("det_b"), &["--mixture-limit", "1000"]);
    assert_eq!(a, b);
}

/// A contig with no reads is missing from `samtools mpileup -a` text: it is
/// masked whole (no read support), counted, and the run warns.
#[test]
fn contig_missing_from_the_pileup_is_masked() {
    let dir = tmp("missing_contig");
    let pileup = dir.join("ctg1_only.pileup");
    let text = fs::read_to_string(files().join("asm.pileup")).unwrap();
    let kept: String = text
        .lines()
        .filter(|l| l.starts_with("ctg1\t"))
        .map(|l| format!("{l}\n"))
        .collect();
    fs::write(&pileup, kept).unwrap();
    let out = dir.join("masked.fa");
    let rep = dir.join("mask.tsv");
    let o = run(&[
        "mask",
        "--assembly",
        files().join("asm.fa").to_str().unwrap(),
        "--pileup",
        pileup.to_str().unwrap(),
        "-o",
        out.to_str().unwrap(),
        "--report",
        rep.to_str().unwrap(),
    ]);
    assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
    assert!(String::from_utf8_lossy(&o.stderr).contains("6 of 36 positions are not in the pileup"));
    let contigs = parse_fasta(&fs::read_to_string(out).unwrap());
    assert_eq!(contigs[1], ("ctg2".to_string(), "NNNNNN".to_string()));
    let f = report_fields(&fs::read_to_string(rep).unwrap());
    assert_eq!(field(&f, "positions_not_in_pileup"), "6");
    // ctg2 had 1 low-depth position (ctg2 3) and 1 disagree (ctg2 2): now all 6 low depth.
    assert_eq!(field(&f, "masked_low_depth"), "8");
    assert_eq!(field(&f, "masked_disagree"), "13");
}

/// An output that is also an input is refused before anything is written.
#[test]
fn output_over_an_input_is_refused() {
    let dir = tmp("same_path");
    let asm = dir.join("asm.fa");
    fs::copy(files().join("asm.fa"), &asm).unwrap();
    let o = run(&[
        "mask",
        "--assembly",
        asm.to_str().unwrap(),
        "--pileup",
        files().join("asm.pileup").to_str().unwrap(),
        "-o",
        asm.to_str().unwrap(),
        "--report",
        dir.join("r.tsv").to_str().unwrap(),
    ]);
    assert!(!o.status.success());
    assert_eq!(
        fs::read(&asm).unwrap(),
        fs::read(files().join("asm.fa")).unwrap()
    );
}

// ---------------------------------------------------------------------------
// Issue 85: the mixture flag in records, founder eligibility and the merged
// view (spec issue 81 rules 8 and 9). Input: the 10 hand-built genomes of
// tests/test-files/m4 and the hand-built mixed genome M of
// tests/test-files/outbreak/mixed. Every expected label, list and join below is
// copied from the hand work in tests/test-files/outbreak/mixed/README.md. The
// labels of every genome but M are also checked against a build without M
// (metamorphic check: a flagged genome never founds, so it can change no
// other label).

const M4_GENOMES: [&str; 10] = ["A", "B", "C", "D", "E", "F", "G", "H", "I", "J"];

/// Labels of the build of m4/S1.tsv and m4/S2.tsv (m4/README.md); with M
/// flagged, every one of them is the same.
const M4_LABELS: [(&str, &str); 10] = [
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

/// M flagged: joins A at t250 to t5 and would found at t2, so its label stops at t5.
const M_LABEL: &str = "TST1-L1:1.1.1";

/// Control, the same build without the flag: M founds at t2 and t0 (number 3),
/// and J joins M there.
const UNFLAGGED_LABELS: [(&str, &str); 6] = [
    ("M", "TST1-L1:1.1.1.3.3"),
    ("J", "TST1-L1:1.1.1.3.3"),
    ("C", "TST1-L1:3.3.3.4.4"),
    ("D", "TST1-L1:3.3.3.5.5"),
    ("H", "TST1-L1:3.3.3.4.9"),
    ("I", "TST1-L1:3.3.3.4.9"),
];

/// The joins that M alone would hold: A (1) and B (2), one link M-B, at t250 to t5.
const NOT_JOINED: &str = "TEST_A.1\t1\tTEST_B.1\t2\t1\t1\t1\tmixed-not-joined\tNA\tNA\t-";

fn mixed_dir() -> PathBuf {
    files().join("mixed")
}

fn m4_file(name: &str) -> PathBuf {
    Path::new(ROOT).join("tests/test-files/m4").join(name)
}

fn acc(g: &str) -> String {
    format!("TEST_{g}.1")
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

fn s(p: &Path) -> &str {
    p.to_str().unwrap()
}

/// Profiles of the 10 m4 genomes and of M, `<accession>.castp`, made once.
fn mixed_profiles() -> &'static Path {
    static DIR: std::sync::OnceLock<PathBuf> = std::sync::OnceLock::new();
    DIR.get_or_init(|| {
        let d = tmp("mixed_profiles");
        for g in M4_GENOMES {
            let fa = m4_file(&format!("TEST_{g}.fa.gz"));
            ok(&[
                "profile",
                s(&fa),
                "-o",
                s(&d.join(format!("{}.castp", acc(g)))),
            ]);
        }
        let fa = mixed_dir().join("TEST_M.fa.gz");
        ok(&["profile", s(&fa), "-o", s(&d.join("TEST_M.1.castp"))]);
        d
    })
}

/// `cast name build` over the snapshots; returns (table, records, stdout).
fn name_build(test: &str, snapshots: &[PathBuf], extra: &[&str]) -> (PathBuf, PathBuf, String) {
    let d = tmp(test);
    let (table, records) = (d.join("table.tsv"), d.join("records.jsonl"));
    let mut args = vec!["name", "build", "--species", "TST", "--snapshots"];
    args.extend(snapshots.iter().map(|p| s(p)));
    args.extend(["--profiles", s(mixed_profiles()), "-o", s(&table)]);
    args.extend(["--records", s(&records)]);
    args.extend(extra);
    let out = ok(&args);
    (table, records, out)
}

fn with_m() -> Vec<PathBuf> {
    vec![mixed_dir().join("S1.tsv"), m4_file("S2.tsv")]
}

fn without_m() -> Vec<PathBuf> {
    vec![m4_file("S1.tsv"), m4_file("S2.tsv")]
}

/// `cast name merged` with both reports; returns (view, groups, joins).
fn name_merged(test: &str, table: &Path, records: &[&Path]) -> (String, String, String) {
    let d = tmp(test);
    let (v, g, j) = (
        d.join("view.tsv"),
        d.join("groups.tsv"),
        d.join("joins.tsv"),
    );
    let mut args = vec!["name", "merged", "--table", s(table), "--records"];
    args.extend(records.iter().map(|p| s(p)));
    args.extend(["-o", s(&v), "--groups", s(&g), "--joins", s(&j)]);
    ok(&args);
    let r = |p: &Path| fs::read_to_string(p).unwrap();
    (r(&v), r(&g), r(&j))
}

/// The value text of `"key":` in one JSON record line, up to the next `,"`.
fn json_field<'a>(line: &'a str, key: &str) -> &'a str {
    let pat = format!("\"{key}\":");
    let rest = line
        .split_once(&pat)
        .unwrap_or_else(|| panic!("no {key}"))
        .1;
    match rest.find(",\"") {
        Some(i) => &rest[..i],
        None => rest,
    }
}

/// (accession, label) of each record line.
fn labels(records: &Path) -> Vec<(String, String)> {
    fs::read_to_string(records)
        .unwrap()
        .lines()
        .map(|l| {
            (
                json_field(l, "accession").trim_matches('"').to_string(),
                json_field(l, "label").trim_matches('"').to_string(),
            )
        })
        .collect()
}

fn record_of(records: &Path, accession: &str) -> String {
    let want = format!("\"{accession}\"");
    fs::read_to_string(records)
        .unwrap()
        .lines()
        .find(|l| json_field(l, "accession") == want)
        .unwrap_or_else(|| panic!("no record of {accession}"))
        .to_string()
}

/// The levels of a record as (t, founder, [(listed accession, founder)]).
type Level = (u64, String, Vec<(String, String)>);

fn levels(record: &str) -> Vec<Level> {
    let v = cast_json(record);
    v["levels"]
        .as_array()
        .iter()
        .map(|l| {
            let within = l["within_t"]
                .as_array()
                .iter()
                .map(|w| (w["accession"].as_str(), w["founder"].as_str()))
                .collect();
            (
                l["t"].as_str().parse().unwrap(),
                l["founder"].as_str(),
                within,
            )
        })
        .collect()
}

/// Rows after the column line of a TSV with `#` header lines.
fn body(text: &str) -> Vec<&str> {
    text.lines()
        .skip_while(|l| l.starts_with('#'))
        .skip(1)
        .collect()
}

/// Rule 8 (spec issue 81): a hand-built 50:50 mix of two lineages 400 SNPs
/// apart gets a label cut at the last level it joins, founds nothing, and the
/// merged view does not join the two lineages through it. Every other label,
/// and the founder table, are byte-identical to the build without it.
#[test]
fn mixed_genome_never_bridges() {
    let reports = mixed_dir().join("mask_reports");
    let (table, records, out) =
        name_build("mixed_flagged", &with_m(), &["--mask-reports", s(&reports)]);
    assert!(out.contains("mask_reports\t11\nmixed\t1\n"), "{out}");
    let (table0, records0, _) = name_build("mixed_without_m", &without_m(), &[]);

    // The founder table: M founds nothing, so it is the table without M.
    assert_eq!(
        fs::read_to_string(&table).unwrap(),
        fs::read_to_string(&table0).unwrap()
    );
    // Labels: M cut at t5; every other genome as by hand and as without M.
    let got = labels(&records);
    let mut want: Vec<(String, String)> = M4_LABELS
        .iter()
        .map(|(g, l)| (acc(g), l.to_string()))
        .collect();
    assert_eq!(labels(&records0), want, "build without M");
    want.insert(2, (acc("M"), M_LABEL.to_string()));
    assert_eq!(got, want);

    // M's record: the flag; founder A at t250 to t5 and null at t2 and t0
    // (below its cut), with its lists at all 8 levels (Ant, 2026-12-14).
    let m = record_of(&records, "TEST_M.1");
    assert_eq!(json_field(&m, "flags"), "[\"mixed\"]");
    assert!(m.contains("\"read_platform\":\"illumina\",\"flags\":[\"mixed\"],\"mask\""));
    assert!(!m.contains("\"private\""));
    let lv = levels(&m);
    let a_b = vec![(acc("A"), acc("A")), (acc("B"), acc("B"))];
    let mut want_m: Vec<Level> = [250, 100, 50, 25, 10, 5]
        .iter()
        .map(|&t| (t, acc("A"), a_b.clone()))
        .collect();
    for t in [2, 0] {
        want_m.push((t, "null".into(), vec![(acc("B"), acc("B"))]));
    }
    assert_eq!(lv, want_m);
    assert!(
        m.contains(
            "{\"t\":2,\"founder\":null,\"founder_profile_hash\":null,\"d\":null,\
                    \"n\":null,\"d_filtered\":null,\"n_filtered\":null,\"d_per_mb_shared\":null,\
                    \"within_t\":[{\"accession\":\"TEST_B.1\""
        ),
        "{m}"
    );
    let anchors = json_field(&m, "anchors");
    assert!(
        anchors.starts_with("[{\"accession\":\"TEST_A.1\""),
        "{anchors}"
    );
    assert_eq!(anchors.matches("\"accession\"").count(), 1, "{anchors}");
    // No other record carries flags (no report, or an empty flag: A).
    for (g, _) in M4_LABELS {
        assert!(!record_of(&records, &acc(g)).contains("\"flags\""), "{g}");
    }
    // Every entry of M in a later list says "mixed":true; no other entry does.
    let text = fs::read_to_string(&records).unwrap();
    assert_eq!(
        text.matches("\"mixed\":true").count(),
        text.matches("{\"accession\":\"TEST_M.1\"").count()
    );
    assert!(text.matches("\"mixed\":true").count() > 0);
    // J lists M at every level; at t2 and t0 M has no cluster: founder null.
    let j = levels(&record_of(&records, "TEST_J.1"));
    for (t, _, within) in &j {
        let want_f = if *t >= 5 { acc("A") } else { "null".into() };
        assert!(
            within.contains(&(acc("M"), want_f.clone())),
            "J at t{t}: {within:?}"
        );
    }

    // The merged view: m4's, byte for byte. The joins: m4's two, plus A-B not
    // joined at t250 to t5.
    let (view, groups, joins) = name_merged("mixed_merged", &table, &[&records]);
    let (view0, groups0, joins0) = name_merged("mixed_merged_without_m", &table0, &[&records0]);
    assert_eq!(view, view0);
    let mut want_joins: Vec<String> = Vec::new();
    for t in [250, 100, 50, 25, 10, 5] {
        want_joins.push(format!("{t}\t{NOT_JOINED}"));
        for j0 in body(&joins0) {
            if j0.starts_with(&format!("{t}\t")) {
                want_joins.push(j0.to_string());
            }
        }
    }
    assert_eq!(body(&joins0).len(), 2, "m4 has two joins");
    assert_eq!(body(&joins), want_joins);
    // Groups: M is one more genome of A's group at t250 to t5.
    let genomes = |text: &str, t: &str| -> String {
        body(text)
            .into_iter()
            .find(|l| l.starts_with(&format!("{t}\tTEST_A.1\t1\t")))
            .unwrap()
            .to_string()
    };
    for (t, n0, n) in [
        ("250", "1\t8\t0", "1\t9\t0"),
        ("50", "2\t8\t1", "2\t9\t1"),
        ("5", "1\t2\t0", "1\t3\t0"),
        ("2", "1\t1\t0", "1\t1\t0"),
    ] {
        assert!(genomes(&groups0, t).ends_with(n0), "{t}");
        assert!(
            genomes(&groups, t).ends_with(n),
            "{t}: {}",
            genomes(&groups, t)
        );
    }
}

/// The distances of M that the README derives from its construction.
#[test]
fn mixed_genome_distances_match_construction() {
    let p = |g: &str| mixed_profiles().join(format!("{}.castp", acc(g)));
    let prof = cast::read_profile(&p("M")).unwrap();
    assert_eq!(prof.sites().len(), 47_252, "59,970 - 397 x 31 - 411");
    // (genome, filtered d, n), or n None where the README does not fix it.
    for (g, d, n) in [
        ("A", 3, Some(47_162)),
        ("B", 0, Some(47_252)),
        ("J", 0, Some(47_252)),
        ("C", 33, None),
        ("D", 37, None),
        ("F", 63, Some(45_362)),
        ("G", 48, None),
        ("H", 34, None),
        ("I", 34, None),
    ] {
        let out = ok(&["dist", s(&p("M")), s(&p(g))]);
        let row: Vec<&str> = out.lines().nth(1).unwrap().split('\t').collect();
        assert_eq!(row[6], d.to_string(), "M-{g} filtered d");
        if let Some(n) = n {
            assert_eq!(row[4], n.to_string(), "M-{g} n");
        }
        // The 90% rule against the smaller profile, M's.
        let n_before: u64 = row[4].parse().unwrap();
        assert!(10 * n_before >= 9 * 47_252, "M-{g} passes the 90% rule");
    }
    let out = ok(&["dist", s(&p("M")), s(&p("E"))]);
    let n: u64 = out
        .lines()
        .nth(1)
        .unwrap()
        .split('\t')
        .nth(4)
        .unwrap()
        .parse()
        .unwrap();
    assert!(10 * n < 9 * 47_252, "M-E fails the 90% rule: n {n}");
}

/// Control: without the mask reports, M founds at t2 and t0, J joins M, the
/// numbers of later founders move, and M joins lineages A and B in the merged
/// view. So the flag is what rule 8 rests on.
#[test]
fn unflagged_mixed_genome_founds_and_bridges() {
    let (table, records, out) = name_build("mixed_unflagged", &with_m(), &[]);
    assert!(!out.contains("mixed\t"), "{out}");
    let got = labels(&records);
    for (g, l) in UNFLAGGED_LABELS {
        assert!(got.contains(&(acc(g), l.to_string())), "{g}: {got:?}");
    }
    assert!(!record_of(&records, "TEST_M.1").contains("\"flags\""));
    let (_, _, joins) = name_merged("mixed_unflagged_merged", &table, &[&records]);
    for t in [250, 100, 50, 25, 10, 5] {
        let want = format!(
            "{t}\tTEST_A.1\t1\tTEST_B.1\t2\t1\t1\t1\tbridge\tTEST_A.1\t1\tTEST_B.1,TEST_M.1"
        );
        assert!(body(&joins).contains(&want.as_str()), "{t}:\n{joins}");
    }
}

/// `cast name assign --mask-reports`: the private isolate PRIV_MIX (M's
/// genome) carries the flag, keeps the label it has without the flag (it joins
/// J's clusters at t2 and t0, so it would found nowhere), and the merged view
/// of the m4 records plus its record does not join B with A or J through it.
#[test]
fn mixed_private_isolate_never_bridges() {
    let (table, records, _) = name_build("mixed_m4_table", &without_m(), &[]);
    let d = tmp("mixed_assign");
    let prof = d.join("PRIV_MIX.castp");
    fs::copy(mixed_profiles().join("TEST_M.1.castp"), &prof).unwrap();
    let reports = mixed_dir().join("mask_reports");
    let assign = |name: &str, extra: &[&str]| -> PathBuf {
        let counter = d.join(format!("{name}.counter"));
        fs::write(&counter, "1\n").unwrap();
        let out = d.join(format!("{name}.jsonl"));
        let mut args = vec!["name", "assign", "--table", s(&table)];
        args.extend(["--founders", s(mixed_profiles()), "--records", s(&records)]);
        args.extend(["--lab", "LABX", "--counter", s(&counter), "-o", s(&out)]);
        args.extend(extra);
        args.push(s(&prof));
        ok(&args);
        out
    };
    let flagged = assign("flagged", &["--mask-reports", s(&reports)]);
    let plain = assign("plain", &[]);
    let want_label = "TST1-L1:1.1.1.8.9";
    for (out, flags) in [(&flagged, "[\"mixed\"]"), (&plain, "[]")] {
        let r = fs::read_to_string(out).unwrap();
        assert_eq!(json_field(&r, "label"), format!("\"{want_label}\""));
        assert_eq!(json_field(&r, "flags"), flags);
        assert_eq!(json_field(&r, "provisional_at"), "null");
    }
    // ONT-only and mixed: both words, in that order.
    let both = assign("both", &["--mask-reports", s(&reports), "--ont-only"]);
    let r = fs::read_to_string(&both).unwrap();
    assert!(
        r.contains(",\"flags\":[\"ont-only\",\"mixed\"],\"mask\""),
        "{r}"
    );

    let (view0, _, joins0) = name_merged("mixed_assign_m4", &table, &[&records]);
    let (view, _, joins) = name_merged("mixed_assign_flagged", &table, &[&records, &flagged]);
    assert_eq!(view, view0);
    let rows = body(&joins);
    for t in [250, 100, 50, 25, 10, 5] {
        assert!(
            rows.contains(&format!("{t}\t{NOT_JOINED}").as_str()),
            "{t}:\n{joins}"
        );
    }
    // At t2 and t0 PRIV_MIX is in J's cluster (number 8 at t2, 9 at t0).
    for (t, j) in [(2, 8), (0, 9)] {
        let want = format!("{t}\tTEST_B.1\t2\tTEST_J.1\t{j}\t1\t1\t1\tmixed-not-joined\tNA\tNA\t-");
        assert!(rows.contains(&want.as_str()), "{t}:\n{joins}");
    }
    assert_eq!(rows.len(), body(&joins0).len() + 8);
    let (_, _, joins) = name_merged("mixed_assign_plain", &table, &[&records, &plain]);
    let want = "50\tTEST_A.1\t1\tTEST_B.1\t2\t1\t1\t1\tbridge\tTEST_A.1\t1\tPRIV_MIX,TEST_B.1";
    assert!(body(&joins).contains(&want), "{joins}");
}

/// A private isolate with the flag `low-n` (record 0018 draft) never bridges two
/// clusters, like a `mixed` one: its record is the `mixed` record with the other
/// flag word, and the merged view is the same.
#[test]
fn low_n_private_isolate_never_bridges() {
    let (table, records, _) = name_build("lown_m4_table", &without_m(), &[]);
    let d = tmp("lown_assign");
    let prof = d.join("PRIV_MIX.castp");
    fs::copy(mixed_profiles().join("TEST_M.1.castp"), &prof).unwrap();
    let reports = mixed_dir().join("mask_reports");
    let counter = d.join("flagged.counter");
    fs::write(&counter, "1\n").unwrap();
    let out = d.join("flagged.jsonl");
    let mut args = vec!["name", "assign", "--table", s(&table)];
    args.extend(["--founders", s(mixed_profiles()), "--records", s(&records)]);
    args.extend(["--lab", "LABX", "--counter", s(&counter), "-o", s(&out)]);
    args.extend(["--mask-reports", s(&reports), s(&prof)]);
    ok(&args);
    let mixed_text = fs::read_to_string(&out).unwrap();
    assert!(mixed_text.contains("\"flags\":[\"mixed\"]"));
    let low = d.join("lown.jsonl");
    fs::write(
        &low,
        mixed_text.replace("\"flags\":[\"mixed\"]", "\"flags\":[\"low-n\"]"),
    )
    .unwrap();
    let (view0, _, joins0) = name_merged("lown_assign_m4", &table, &[&records]);
    let (view, _, joins) = name_merged("lown_assign_flagged", &table, &[&records, &low]);
    assert_eq!(view, view0);
    let rows = body(&joins);
    for t in [250, 100, 50, 25, 10, 5] {
        assert!(
            rows.contains(&format!("{t}\t{NOT_JOINED}").as_str()),
            "{t}:\n{joins}"
        );
    }
    assert_eq!(rows.len(), body(&joins0).len() + 8);
}

/// Mask reports that cannot be read are refused before any distance: another
/// spec version, a flag word other than `mixed`, a file that is not a mask
/// report. A missing folder is refused; a genome with no report has no flag.
#[test]
fn bad_mask_reports_are_refused() {
    let good = fs::read_to_string(mixed_dir().join("mask_reports/TEST_M.1.mask.tsv")).unwrap();
    for (name, text, why) in [
        (
            "version",
            good.replace("\ncast:1-dev.1\t", "\ncast:1-dev.999\t"),
            "spec version",
        ),
        (
            "count",
            good.replace("\t417\t6950.000\t", "\tx\t6950.000\t"),
            "mixed_positions must be a whole number",
        ),
        (
            "bases",
            good.replace("\ncast:1-dev.1\t60000\t", "\ncast:1-dev.1\t59999\t"),
            "positions_tested is above bases",
        ),
        (
            "magic",
            good.replace("#cast_mask_report\t1", "#cast_mask\t1"),
            "#cast_mask_report",
        ),
        (
            "short",
            good.lines().take(2).map(|l| format!("{l}\n")).collect(),
            "line",
        ),
    ] {
        let d = full_reports(&format!("bad_report_{name}"));
        fs::write(d.join("TEST_M.1.mask.tsv"), text).unwrap();
        let mut args = vec!["name", "build", "--species", "TST", "--snapshots"];
        let snaps = with_m();
        args.extend(snaps.iter().map(|p| s(p)));
        let (t, r) = (d.join("t.tsv"), d.join("r.jsonl"));
        args.extend([
            "--profiles",
            s(mixed_profiles()),
            "-o",
            s(&t),
            "--records",
            s(&r),
        ]);
        args.extend(["--mask-reports", s(&d)]);
        let o = run(&args);
        assert!(!o.status.success(), "{name} must be refused");
        let err = String::from_utf8_lossy(&o.stderr);
        assert!(
            err.contains("TEST_M.1.mask.tsv") && err.contains(why),
            "{name}: {err}"
        );
        assert!(!t.exists() && !r.exists(), "{name}: nothing written");
    }
    let d = tmp("bad_report_folder");
    let missing = d.join("no_such_folder");
    let mut args = vec!["name", "build", "--species", "TST", "--snapshots"];
    let snaps = with_m();
    args.extend(snaps.iter().map(|p| s(p)));
    let (t, r) = (d.join("t.tsv"), d.join("r.jsonl"));
    args.extend([
        "--profiles",
        s(mixed_profiles()),
        "-o",
        s(&t),
        "--records",
        s(&r),
    ]);
    args.extend(["--mask-reports", s(&missing)]);
    assert!(!run(&args).status.success(), "a missing folder is refused");
    // A genome without a report is refused, and every missing one is named.
    let d = full_reports("bad_report_missing");
    for g in ["C", "M"] {
        fs::remove_file(d.join(format!("{}.mask.tsv", acc(g)))).unwrap();
    }
    let mut args = vec!["name", "build", "--species", "TST", "--snapshots"];
    args.extend(snaps.iter().map(|p| s(p)));
    args.extend(["--profiles", s(mixed_profiles()), "-o", s(&t)]);
    args.extend(["--records", s(&r), "--mask-reports", s(&d)]);
    let o = run(&args);
    assert!(!o.status.success(), "missing reports must be refused");
    let err = String::from_utf8_lossy(&o.stderr);
    assert!(
        err.contains("no mask report <accession>.mask.tsv for TEST_M.1, TEST_C.1"),
        "{err}"
    );
    // The SAL limit (75) and the refusal of a species with no limit are
    // checked in name_records' unit tests: the snapshots here are TST.
}

/// A copy of tests/test-files/outbreak/mixed/mask_reports (a report for each
/// of the 11 genomes, and PRIV_MIX's) in a new folder.
fn full_reports(test: &str) -> PathBuf {
    let d = tmp(test);
    for e in fs::read_dir(mixed_dir().join("mask_reports")).unwrap() {
        let e = e.unwrap();
        fs::copy(e.path(), d.join(e.file_name())).unwrap();
    }
    d
}

/// A later run from the previous table and records reads a flagged record
/// (fewer than 8 levels) and gives the records and table of one run.
#[test]
fn flagged_record_is_read_back_by_a_later_run() {
    let reports = mixed_dir().join("mask_reports");
    let s1 = mixed_dir().join("S1.tsv");
    let s2 = m4_file("S2.tsv");
    let (full_t, full_r, _) = name_build(
        "mixed_full",
        &[s1.clone(), s2.clone()],
        &["--mask-reports", s(&reports)],
    );
    let (t1, r1, _) = name_build("mixed_first", &[s1], &["--mask-reports", s(&reports)]);
    let (t2, r2, _) = name_build(
        "mixed_second",
        &[s2],
        &["--previous", s(&t1), "--previous-records", s(&r1)],
    );
    assert_eq!(fs::read(&t2).unwrap(), fs::read(&full_t).unwrap());
    let joined = fs::read_to_string(&r1).unwrap() + &fs::read_to_string(&r2).unwrap();
    assert_eq!(joined, fs::read_to_string(&full_r).unwrap());
}

/// A small JSON reader for the record lines of these tests, so that the
/// expected values do not come from cast's own reader. Values are kept as
/// text; `null` is the text "null".
#[derive(Debug, Clone)]
enum J {
    Text(String),
    List(Vec<J>),
    Obj(Vec<(String, J)>),
}

impl J {
    fn as_array(&self) -> Vec<&J> {
        match self {
            J::List(v) => v.iter().collect(),
            other => panic!("not a list: {other:?}"),
        }
    }
    fn as_str(&self) -> String {
        match self {
            J::Text(t) => t.clone(),
            other => panic!("not a value: {other:?}"),
        }
    }
}

impl std::ops::Index<&str> for J {
    type Output = J;
    fn index(&self, key: &str) -> &J {
        match self {
            J::Obj(kv) => {
                &kv.iter()
                    .find(|(k, _)| k == key)
                    .unwrap_or_else(|| panic!("no {key}"))
                    .1
            }
            other => panic!("not an object: {other:?}"),
        }
    }
}

fn cast_json(text: &str) -> J {
    fn value(b: &[u8], i: &mut usize) -> J {
        match b[*i] {
            b'{' => {
                *i += 1;
                let mut kv = Vec::new();
                while b[*i] != b'}' {
                    if b[*i] == b',' {
                        *i += 1;
                    }
                    let J::Text(k) = value(b, i) else { panic!() };
                    assert_eq!(b[*i], b':');
                    *i += 1;
                    kv.push((k, value(b, i)));
                }
                *i += 1;
                J::Obj(kv)
            }
            b'[' => {
                *i += 1;
                let mut v = Vec::new();
                while b[*i] != b']' {
                    if b[*i] == b',' {
                        *i += 1;
                    }
                    v.push(value(b, i));
                }
                *i += 1;
                J::List(v)
            }
            b'"' => {
                // Records of these tests hold no escapes.
                let start = *i + 1;
                let end = start + b[start..].iter().position(|&c| c == b'"').unwrap();
                *i = end + 1;
                J::Text(String::from_utf8(b[start..end].to_vec()).unwrap())
            }
            _ => {
                let start = *i;
                while !matches!(b[*i], b',' | b']' | b'}') {
                    *i += 1;
                }
                J::Text(String::from_utf8(b[start..*i].to_vec()).unwrap())
            }
        }
    }
    let mut i = 0;
    value(text.as_bytes(), &mut i)
}

/// `cast name ...` that must succeed; returns (stdout, stderr).
fn ok_with_stderr(args: &[&str]) -> (String, String) {
    let o = run(args);
    let err = String::from_utf8(o.stderr).unwrap();
    assert!(o.status.success(), "cast {args:?} failed: {err}");
    (String::from_utf8(o.stdout).unwrap(), err)
}

/// Counts and warnings of `--mask-reports` (review of issue 85): stdout gives
/// the reports read and the genomes flagged, for build and for assign; stderr
/// names every `*.mask.tsv` of the folder that matches no genome of the run,
/// and a report whose own flag differs from the flag made from its counts. An
/// isolate without a report is refused. With `--spoken`, the flagged
/// M has the spoken forms of the 4 numbered levels it joined (t50 to t5).
#[test]
fn mask_report_counts_and_warnings() {
    // A's report says "mixed" in its own flag column, but its counts (0
    // mixed) are under the limit: the flag made from the counts is used.
    let reports = full_reports("mask_counts_reports");
    let a = reports.join("TEST_A.1.mask.tsv");
    let text = fs::read_to_string(&a)
        .unwrap()
        .replace("\t1000\t\tNA", "\t1000\tmixed\tNA");
    fs::write(&a, text).unwrap();
    let d = tmp("mask_counts");
    let (t, r) = (d.join("table.tsv"), d.join("records.jsonl"));
    let mut args = vec!["name", "build", "--species", "TST", "--snapshots"];
    let snaps = with_m();
    args.extend(snaps.iter().map(|p| s(p)));
    args.extend([
        "--profiles",
        s(mixed_profiles()),
        "-o",
        s(&t),
        "--records",
        s(&r),
    ]);
    args.extend(["--mask-reports", s(&reports), "--spoken"]);
    let (out, err) = ok_with_stderr(&args);
    // 11 genomes, 11 reports; PRIV_MIX.mask.tsv names no genome here.
    assert!(
        out.starts_with("genomes\t11\nfounders\t9\nmask_reports\t11\nmixed\t1\n"),
        "{out}"
    );
    assert!(
        err.contains("TEST_A.1.mask.tsv says flag \"mixed\"")
            && err.contains("is \"\", which is used"),
        "{err}"
    );
    assert!(!record_of(&r, "TEST_A.1").contains("\"flags\""));
    assert!(
        err.contains("PRIV_MIX.mask.tsv matches no genome of this run"),
        "{err}"
    );
    assert!(!err.contains("TEST_M.1.mask.tsv matches"), "{err}");
    let spoken: Vec<&str> = out
        .lines()
        .filter(|l| l.starts_with("spoken\tTEST_M.1\t"))
        .collect();
    assert_eq!(spoken.len(), 4, "{out}");
    for (l, level) in spoken.iter().zip(["t50 1-", "t25 1-", "t10 1-", "t5 1-"]) {
        assert!(l.contains(&format!("TST1 {level}")), "{l}");
    }

    // assign: one isolate, PRIV_MIX, with its report; the 11 others are unmatched.
    let (table, records, _) = name_build("mask_counts_m4", &without_m(), &[]);
    let prof = d.join("PRIV_MIX.castp");
    fs::copy(mixed_profiles().join("TEST_M.1.castp"), &prof).unwrap();
    let out_r = d.join("priv.jsonl");
    let (out, err) = ok_with_stderr(&[
        "name",
        "assign",
        "--table",
        s(&table),
        "--founders",
        s(mixed_profiles()),
        "--records",
        s(&records),
        "-o",
        s(&out_r),
        "--mask-reports",
        s(&reports),
        s(&prof),
    ]);
    assert!(
        out.starts_with("isolates\t1\nprovisional\t0\nmask_reports\t1\nmixed\t1\n"),
        "{out}"
    );
    for f in [
        "TEST_A.1.mask.tsv",
        "TEST_J.1.mask.tsv",
        "TEST_M.1.mask.tsv",
    ] {
        assert!(
            err.contains(&format!("{f} matches no isolate of this run")),
            "{err}"
        );
    }
    // An isolate without a report is refused.
    let other = d.join("PRIV_OTHER.castp");
    fs::copy(mixed_profiles().join("TEST_M.1.castp"), &other).unwrap();
    let out_o = d.join("other.jsonl");
    let o = run(&[
        "name",
        "assign",
        "--table",
        s(&table),
        "--founders",
        s(mixed_profiles()),
        "--records",
        s(&records),
        "-o",
        s(&out_o),
        "--mask-reports",
        s(&reports),
        s(&other),
    ]);
    assert!(!o.status.success());
    let err = String::from_utf8_lossy(&o.stderr);
    assert!(
        err.contains("no mask report <accession>.mask.tsv for PRIV_OTHER"),
        "{err}"
    );
    assert!(!out_o.exists());
}

/// A previous record with an empty founder is refused unless it is flagged
/// `mixed` (then the empty founders are the levels it did not join).
#[test]
fn empty_founder_only_in_a_flagged_record() {
    let (t1, r1, _) = name_build("empty_founder_s1", &[m4_file("S1.tsv")], &[]);
    let text = fs::read_to_string(&r1).unwrap();
    let edited = text.replacen("\"founder\":\"TEST_A.1\"", "\"founder\":\"\"", 1);
    assert_ne!(edited, text);
    let bad = t1.with_file_name("edited.jsonl");
    fs::write(&bad, edited).unwrap();
    let d = tmp("empty_founder_s2");
    let mut args = vec!["name", "build", "--species", "TST", "--snapshots"];
    let s2 = m4_file("S2.tsv");
    args.push(s(&s2));
    let (t, r) = (d.join("t.tsv"), d.join("r.jsonl"));
    args.extend([
        "--profiles",
        s(mixed_profiles()),
        "-o",
        s(&t),
        "--records",
        s(&r),
    ]);
    args.extend(["--previous", s(&t1), "--previous-records", s(&bad)]);
    let o = run(&args);
    assert!(!o.status.success(), "an empty founder must be refused");
    let err = String::from_utf8_lossy(&o.stderr);
    assert!(err.contains("founder is empty"), "{err}");
}

/// The mask report that `cast mask --mixture-limit` writes for the hand-written
/// pileup (5 mixed of 18 tested, 277,777.778 per Mb; above 200,000: `mixed`),
/// copied as the report of `accession` into a new folder.
fn cast_mask_report_for(test: &str, accession: &str) -> PathBuf {
    let dir = tmp(test);
    let (_, report, _) = default_mask(&dir, &["--mixture-limit", "200000"]);
    let f = report_fields(&report);
    assert_eq!(field(&f, "flag"), "mixed");
    // Every other genome of the m4 set: A's clean report.
    let reports = dir.join("reports");
    fs::create_dir_all(&reports).unwrap();
    let clean = mixed_dir().join("mask_reports/TEST_A.1.mask.tsv");
    for g in M4_GENOMES {
        fs::copy(&clean, reports.join(format!("{}.mask.tsv", acc(g)))).unwrap();
    }
    fs::write(reports.join(format!("{accession}.mask.tsv")), report).unwrap();
    reports
}

/// Chain: a report written by `cast mask` is read by `cast name build
/// --mask-reports`, and its flag reaches the record of that genome.
#[test]
fn cast_mask_report_reaches_the_record() {
    let reports = cast_mask_report_for("chain_mask", "TEST_I.1");
    let (_, records, out) = name_build(
        "chain_build",
        &without_m(),
        &["--mask-reports", s(&reports)],
    );
    assert!(out.contains("mask_reports\t10\nmixed\t1\n"), "{out}");
    let i = record_of(&records, "TEST_I.1");
    assert!(
        i.contains("\"read_platform\":\"illumina\",\"flags\":[\"mixed\"],\"mask\""),
        "{i}"
    );
}

/// Rule 9 on the hand-built set: I founds nowhere and bridges nothing
/// (m4/README.md: its lists name only genomes of its own clusters, and no
/// genome lists I across clusters). Flagged by a report of `cast mask`, it
/// changes no label, no row of the founder table and nothing in the merged
/// view; its record differs only by the flag.
#[test]
fn rule9_flagging_a_quiet_genome_changes_nothing() {
    let reports = cast_mask_report_for("rule9_mask", "TEST_I.1");
    let (t1, r1, _) = name_build(
        "rule9_flagged",
        &without_m(),
        &["--mask-reports", s(&reports)],
    );
    let (t0, r0, _) = name_build("rule9_plain", &without_m(), &[]);
    assert_eq!(fs::read(&t1).unwrap(), fs::read(&t0).unwrap());
    assert_eq!(labels(&r1), labels(&r0));
    let want: Vec<(String, String)> = M4_LABELS
        .iter()
        .map(|(g, l)| (acc(g), l.to_string()))
        .collect();
    assert_eq!(labels(&r1), want);
    let flagged = fs::read_to_string(&r1).unwrap();
    let plain = fs::read_to_string(&r0).unwrap();
    // J lists I; each such entry says "mixed":true.
    assert_eq!(
        flagged.matches(",\"mixed\":true").count(),
        flagged.matches("{\"accession\":\"TEST_I.1\"").count()
    );
    assert_eq!(
        flagged
            .replacen(",\"flags\":[\"mixed\"]", "", 1)
            .replace(",\"mixed\":true", ""),
        plain,
        "only the flag of I differs"
    );
    assert_eq!(
        name_merged("rule9_merged_flagged", &t1, &[&r1]),
        name_merged("rule9_merged_plain", &t0, &[&r0])
    );
}

/// A flagged genome that joins no level from t50 down has a label with no
/// numbered level, so `--spoken` writes no spoken line for it. A is first in
/// the order: flagged, it joins nothing, its record still has 8 levels (all
/// with a null founder) and its label is the bare species label `TST1`.
#[test]
fn flagged_genome_that_joins_nothing_has_no_spoken_form() {
    let reports = cast_mask_report_for("spoken_a_mask", "TEST_A.1");
    let (_, r, out) = name_build(
        "spoken_a",
        &without_m(),
        &["--mask-reports", s(&reports), "--spoken"],
    );
    let a = record_of(&r, &acc("A"));
    assert_eq!(json_field(&a, "label"), "\"TST1\"", "{a}");
    let lv = levels(&a);
    assert_eq!(lv.len(), 8, "{a}");
    assert!(lv.iter().all(|l| l.1 == "null"), "{a}");
    assert!(
        !out.lines().any(|l| l.starts_with("spoken\tTEST_A.1\t")),
        "{out}"
    );
    assert!(
        out.lines().any(|l| l.starts_with("spoken\tTEST_B.1\t")),
        "{out}"
    );
}

/// Ant (2026-12-14): a flagged private isolate keeps its provisional part.
/// m4's PRIV_L would found at t5 (m4/README.md: `TST1-L1:3.3.P-LABX-1-78e7`);
/// flagged, it has the same label, `provisional_at` 5, the flag, and takes
/// counter value 1.
#[test]
fn flagged_private_isolate_keeps_its_provisional_part() {
    let (table, records, _) = name_build("priv_l_table", &without_m(), &[]);
    let d = tmp("priv_l");
    let prof = d.join("PRIV_L.castp");
    ok(&["profile", s(&m4_file("PRIV_L.fa.gz")), "-o", s(&prof)]);
    let reports = d.join("reports");
    fs::create_dir_all(&reports).unwrap();
    fs::copy(
        mixed_dir().join("mask_reports/TEST_M.1.mask.tsv"),
        reports.join("PRIV_L.mask.tsv"),
    )
    .unwrap();
    let counter = d.join("counter");
    fs::write(&counter, "1\n").unwrap();
    let out = d.join("priv.jsonl");
    let stdout = ok(&[
        "name",
        "assign",
        "--table",
        s(&table),
        "--founders",
        s(mixed_profiles()),
        "--records",
        s(&records),
        "--lab",
        "LABX",
        "--counter",
        s(&counter),
        "--mask-reports",
        s(&reports),
        "-o",
        s(&out),
        s(&prof),
    ]);
    assert!(
        stdout.contains("provisional\t1\nmask_reports\t1\nmixed\t1\n"),
        "{stdout}"
    );
    let r = fs::read_to_string(&out).unwrap();
    assert_eq!(json_field(&r, "label"), "\"TST1-L1:3.3.P-LABX-1-78e7\"");
    assert_eq!(json_field(&r, "provisional_at"), "5");
    assert!(r.contains(",\"flags\":[\"mixed\"],\"mask\""), "{r}");
    assert_eq!(fs::read_to_string(&counter).unwrap(), "2\n");
}

/// The flag in each list entry (Ant, 2026-12-14): a node that does not hold
/// M's record still never bridges through M. PRIV_BX is B's profile named as a
/// private isolate against the build with M flagged: it joins B at every level
/// and lists B (0) and M (0, its founder A at t250 to t5). The merged view of
/// the public records WITHOUT M's record, plus PRIV_BX's record, does not join
/// A and B: the entry of M says "mixed":true. Control: with that key taken out
/// of the entries, the view joins A and B through M.
#[test]
fn merged_view_without_the_flagged_record_never_bridges() {
    let reports = mixed_dir().join("mask_reports");
    let (table, records, _) = name_build("bx_table", &with_m(), &["--mask-reports", s(&reports)]);
    let d = tmp("bx");
    let prof = d.join("PRIV_BX.castp");
    fs::copy(mixed_profiles().join("TEST_B.1.castp"), &prof).unwrap();
    let out = d.join("bx.jsonl");
    ok(&[
        "name",
        "assign",
        "--table",
        s(&table),
        "--founders",
        s(mixed_profiles()),
        "--records",
        s(&records),
        "-o",
        s(&out),
        s(&prof),
    ]);
    let bx = fs::read_to_string(&out).unwrap();
    assert_eq!(json_field(&bx, "label"), "\"TST1-L2:2.2.2.2.2\"");
    let lv = levels(&bx);
    assert_eq!(lv.len(), 8);
    for (t, f, within) in &lv {
        assert_eq!(f, &acc("B"), "t{t}");
        let m_founder = if *t >= 5 { acc("A") } else { "null".into() };
        assert_eq!(
            within,
            &vec![(acc("B"), acc("B")), (acc("M"), m_founder)],
            "t{t}"
        );
    }
    // Public records without M's line.
    let without_m_record: String = fs::read_to_string(&records)
        .unwrap()
        .lines()
        .filter(|l| json_field(l, "accession") != "\"TEST_M.1\"")
        .map(|l| format!("{l}\n"))
        .collect();
    let public = d.join("public_without_m.jsonl");
    fs::write(&public, &without_m_record).unwrap();
    assert_eq!(without_m_record.lines().count(), 10);
    let (view, _, joins) = name_merged("bx_merged", &table, &[&public, &out]);
    let (view0, _, _) = name_merged("bx_merged_m4", &table, &[&public]);
    assert_eq!(view, view0, "A and B are not joined");
    // The links PRIV_BX-M, A side M, B side PRIV_BX: not joined.
    for t in [250, 100, 50, 25, 10, 5] {
        let want = format!("{t}\t{NOT_JOINED}");
        assert!(body(&joins).contains(&want.as_str()), "{t}:\n{joins}");
    }
    // Control: without the key in the entries, M bridges.
    let stripped = d.join("bx_stripped.jsonl");
    fs::write(&stripped, bx.replace(",\"mixed\":true", "")).unwrap();
    let (_, _, joins) = name_merged("bx_merged_stripped", &table, &[&public, &stripped]);
    let want = "50\tTEST_A.1\t1\tTEST_B.1\t2\t1\t1\t1\tbridge\tTEST_A.1\t1\tPRIV_BX,TEST_M.1";
    assert!(body(&joins).contains(&want), "{joins}");
}

// ---------------------------------------------------------------------------
// Issue 86: `cast name query`, outbreak candidates at a level (spec issue 81,
// rules 1 to 4). The expected rows are copied from the hand work in
// tests/test-files/m4/README.md, section "Outbreak query (issue 86)", and from
// tests/test-files/outbreak/mixed/README.md for the mixed genome M.

/// `cast name query`; returns the output text.
fn name_query(test: &str, table: &Path, records: &[&Path], extra: &[&str]) -> String {
    let d = tmp(test);
    let out = d.join("query.tsv");
    let mut args = vec!["name", "query", "--table", s(table), "--records"];
    args.extend(records.iter().map(|p| s(p)));
    args.extend(extra);
    args.extend(["-o", s(&out)]);
    ok(&args);
    let text = fs::read_to_string(&out).unwrap();
    // Rule 2, on every query: the header says candidates only, and no word
    // rules a genome out.
    assert!(
        text.contains("\n#note\tcandidates only; confirm by direct d (SPEC 7.7)\n"),
        "{text}"
    );
    let low = text.to_lowercase();
    assert!(
        !low.contains("exclu") && !low.contains("ruled out"),
        "{text}"
    );
    text
}

/// Rows of a query as (t, accession, relation, d_filtered, path), for the
/// tests that do not check every column.
fn query_rows(text: &str) -> Vec<(u64, String, String, String, String)> {
    body(text)
        .into_iter()
        .map(|l| {
            let f: Vec<&str> = l.split('\t').collect();
            assert_eq!(f.len(), 11, "{l}");
            (
                f[0].parse().unwrap(),
                f[1].to_string(),
                f[3].to_string(),
                f[4].to_string(),
                f[8].to_string(),
            )
        })
        .collect()
}

fn row(
    t: u64,
    g: &str,
    relation: &str,
    d: &str,
    path: &str,
) -> (u64, String, String, String, String) {
    (t, acc(g), relation.into(), d.into(), path.into())
}

/// The build of m4 without M, made once: (table, records).
fn m4_names() -> &'static (PathBuf, PathBuf) {
    static N: std::sync::OnceLock<(PathBuf, PathBuf)> = std::sync::OnceLock::new();
    N.get_or_init(|| {
        let (t, r, _) = name_build("query_m4_build", &without_m(), &[]);
        (t, r)
    })
}

/// Rules 1 and 3 on every record of a build: a query for A at t returns every
/// genome in A's list at t, and A for every genome that lists A; and every
/// genome with A's founder at t.
fn check_every_listed_pair(test: &str, table: &Path, records: &Path) {
    let text = fs::read_to_string(records).unwrap();
    let recs: Vec<(String, Vec<Level>)> = text
        .lines()
        .map(|l| {
            (
                json_field(l, "accession").trim_matches('"').to_string(),
                levels(l),
            )
        })
        .collect();
    let all = "250,100,50,25,10,5,2,0";
    let mut found: Vec<(String, Vec<(u64, String)>)> = Vec::new();
    for (a, _) in &recs {
        let out = name_query(
            &format!("{test}_{a}"),
            table,
            &[records],
            &["--accession", a, "--levels", all],
        );
        let got = query_rows(&out)
            .into_iter()
            .map(|(t, g, _, _, _)| (t, g))
            .collect();
        found.push((a.clone(), got));
    }
    let has = |a: &str, t: u64, b: &str| {
        found
            .iter()
            .find(|(x, _)| x == a)
            .unwrap()
            .1
            .contains(&(t, b.to_string()))
    };
    let mut pairs = 0;
    for (a, lv) in &recs {
        for (t, founder, within) in lv {
            for (b, _) in within {
                assert!(has(a, *t, b), "query {a} at t{t} misses {b}");
                assert!(has(b, *t, a), "query {b} at t{t} misses {a}");
                pairs += 1;
            }
            if founder != "null" {
                for (b, lv_b) in &recs {
                    let same = lv_b.iter().any(|(tb, fb, _)| tb == t && fb == founder);
                    if same {
                        assert!(has(a, *t, b), "query {a} at t{t} misses {b} (same cluster)");
                    }
                }
            }
        }
    }
    assert!(pairs > 50, "{pairs} listed pairs");
}

/// Rule 1 (and rule 3) on the hand-built m4 set and on the set with the
/// flagged mixed genome M.
#[test]
fn query_finds_every_listed_pair() {
    let (table, records) = m4_names();
    check_every_listed_pair("query_pairs_m4", table, records);
    let reports = mixed_dir().join("mask_reports");
    let (table, records, _) = name_build(
        "query_pairs_mixed_build",
        &with_m(),
        &["--mask-reports", s(&reports)],
    );
    check_every_listed_pair("query_pairs_mixed", &table, &records);
}

/// Hand results, m4 README "Outbreak query (issue 86)": I at the default
/// levels (t5 and t2), every column.
#[test]
fn query_by_accession_matches_hand_results() {
    let (table, records) = m4_names();
    let out = name_query("query_i", table, &[records], &["--accession", "TEST_I.1"]);
    assert!(out.starts_with("#cast_query\t2\n"), "{out}");
    assert!(
        out.contains("\n#note\tcandidates only; confirm by direct d (SPEC 7.7)\n"),
        "{out}"
    );
    assert!(
        out.contains("\n#query\taccession\tTEST_I.1\n#levels\t5,2\n"),
        "{out}"
    );
    let want = "t\taccession\tlabel\trelation\td_filtered\td_unfiltered\tn_before_filter\t\
                n_after_filter\tpath\tflags\tconfirm\n\
                5\tTEST_I.1\tTST1-L1:3.3.3.3.8\tquery\tNA\tNA\tNA\tNA\tNA\t-\t-\n\
                5\tTEST_C.1\tTST1-L1:3.3.3.3.3\tsame_cluster\t1\t1\t59940\t59940\tNA\t-\t-\n\
                5\tTEST_D.1\tTST1-L1:3.3.3.4.4\tsame_cluster\t5\t5\t59820\t59820\tNA\t-\t-\n\
                5\tTEST_H.1\tTST1-L1:3.3.3.3.8\tsame_cluster\t0\t0\t59970\t59970\tNA\t-\t-\n\
                2\tTEST_I.1\tTST1-L1:3.3.3.3.8\tquery\tNA\tNA\tNA\tNA\tNA\t-\t-\n\
                2\tTEST_C.1\tTST1-L1:3.3.3.3.3\tsame_cluster\t1\t1\t59940\t59940\tNA\t-\t-\n\
                2\tTEST_H.1\tTST1-L1:3.3.3.3.8\tsame_cluster\t0\t0\t59970\t59970\tNA\t-\t-\n";
    assert!(out.ends_with(&format!("\n{want}")), "{out}");

    // F at t50: G lists F (15), and the join A-F that G-F holds puts all of
    // A's t50 cluster in F's merged group.
    let out = name_query(
        "query_f",
        table,
        &[records],
        &["--accession", "TEST_F.1", "--levels", "50"],
    );
    let fg = "TEST_F.1,TEST_G.1";
    assert_eq!(
        query_rows(&out),
        [
            row(50, "F", "query", "NA", "NA"),
            row(50, "G", "listed_within_t", "15", "NA"),
            row(50, "A", "merged_group", "NA", fg),
            row(50, "C", "merged_group", "NA", fg),
            row(50, "D", "merged_group", "NA", fg),
            row(50, "H", "merged_group", "NA", fg),
            row(50, "I", "merged_group", "NA", fg),
            row(50, "J", "merged_group", "NA", fg),
        ]
    );
    assert!(
        out.contains(
            "\n50\tTEST_G.1\tTST1-L1:6.6.6.7.7\tlisted_within_t\t15\t15\t59520\t59520\tNA\t-\tbridge\n"
        ),
        "{out}"
    );

    // J at t50: A's cluster, and F through the join that G-F holds (path
    // from J's side).
    let out = name_query(
        "query_j",
        table,
        &[records],
        &["--accession", "TEST_J.1", "--levels", "50"],
    );
    assert_eq!(
        query_rows(&out),
        [
            row(50, "J", "query", "NA", "NA"),
            row(50, "A", "same_cluster", "3", "NA"),
            row(50, "C", "same_cluster", "33", "NA"),
            row(50, "D", "same_cluster", "37", "NA"),
            row(50, "G", "same_cluster", "48", "NA"),
            row(50, "H", "same_cluster", "34", "NA"),
            row(50, "I", "same_cluster", "34", "NA"),
            row(50, "F", "merged_group", "NA", "TEST_G.1,TEST_F.1"),
        ]
    );
    // J's full row against A: the filter removes J's block (d 23 -> 3) and
    // 2,008 shared sites (m4 README; n 59,489 by hand, filtered n from
    // `cast dist`), so a swap of two columns fails here.
    assert!(
        out.contains(
            "\n50\tTEST_A.1\tTST1-L1:1.1.1.1.1\tsame_cluster\t3\t23\t59489\t57481\tNA\t-\t-\n"
        ),
        "{out}"
    );
    // G at t50: A's cluster. C, D, H and I are 75 to 79 from G (more than
    // 50; the 2t case of SPEC 7.9): same_cluster with d NA. J lists G (48).
    let out = name_query(
        "query_g",
        table,
        &[records],
        &["--accession", "TEST_G.1", "--levels", "50"],
    );
    assert_eq!(
        query_rows(&out),
        [
            row(50, "G", "query", "NA", "NA"),
            row(50, "A", "same_cluster", "45", "NA"),
            row(50, "C", "same_cluster", "NA", "NA"),
            row(50, "D", "same_cluster", "NA", "NA"),
            row(50, "H", "same_cluster", "NA", "NA"),
            row(50, "I", "same_cluster", "NA", "NA"),
            row(50, "J", "same_cluster", "48", "NA"),
            row(50, "F", "listed_within_t", "15", "NA"),
        ]
    );
    // A at t0: E is 0 SNPs from A but shares 85% of the sites (90% rule),
    // so no list holds the pair and E is not returned; the header says so.
    let out = name_query(
        "query_a",
        table,
        &[records],
        &["--accession", "TEST_A.1", "--levels", "0"],
    );
    assert_eq!(query_rows(&out), [row(0, "A", "query", "NA", "NA")]);
    assert!(
        out.contains("under 90% of the smaller profile's sites"),
        "{out}"
    );
    // B and E are in no list and no cluster of another genome: alone.
    let out = name_query(
        "query_b",
        table,
        &[records],
        &["--accession", "TEST_B.1", "--levels", "250,0"],
    );
    assert_eq!(
        query_rows(&out),
        [
            row(250, "B", "query", "NA", "NA"),
            row(0, "B", "query", "NA", "NA")
        ]
    );
}

/// Hand results: a label names one cluster at each level it numbers, and the
/// founder table gives the coarser levels (t250, t100) from its finest founder.
#[test]
fn query_by_label_matches_hand_results() {
    let (table, records) = m4_names();
    // C's cluster down to t5; t2 is finer than the label.
    let out = name_query(
        "query_label_c",
        table,
        &[records],
        &["--label", "TST1-L1:3.3.3"],
    );
    assert!(out.contains("\n#query\tlabel\tTST1-L1:3.3.3\n"), "{out}");
    assert!(out.contains("\n#levels_not_answered\t2\n"), "{out}");
    assert_eq!(
        query_rows(&out),
        [
            row(5, "C", "same_cluster", "NA", "NA"),
            row(5, "D", "same_cluster", "NA", "NA"),
            row(5, "H", "same_cluster", "NA", "NA"),
            row(5, "I", "same_cluster", "NA", "NA"),
        ]
    );
    // G's cluster at t25 (number 6). G lists F (15): F is listed_within_t,
    // with G (the member that lists it) in the path, before merged_group.
    let out = name_query(
        "query_label_g",
        table,
        &[records],
        &["--label", "TST1-L1:6", "--levels", "25"],
    );
    assert!(out.contains("\n#levels_not_answered\t-\n"), "{out}");
    assert_eq!(
        query_rows(&out),
        [
            row(25, "G", "same_cluster", "NA", "NA"),
            row(25, "F", "listed_within_t", "15", "TEST_G.1"),
        ]
    );
    // F's t50 cluster (L4): at t100 F is in A's cluster, with all but B and E.
    let out = name_query(
        "query_label_f",
        table,
        &[records],
        &["--label", "TST1-L4", "--levels", "100,50"],
    );
    let t100: Vec<_> = ["A", "C", "D", "F", "G", "H", "I", "J"]
        .iter()
        .map(|g| row(100, g, "same_cluster", "NA", "NA"))
        .collect();
    let mut want = t100;
    want.push(row(50, "F", "same_cluster", "NA", "NA"));
    want.push(row(50, "G", "listed_within_t", "15", "TEST_F.1"));
    for g in ["A", "C", "D", "H", "I", "J"] {
        want.push(row(50, g, "merged_group", "NA", "NA"));
    }
    let got = query_rows(&out);
    // The path of a merged row from F's cluster to A's: the join G-F.
    for w in want.iter_mut().filter(|r| r.2 == "merged_group") {
        w.4 = "TEST_F.1,TEST_G.1".into();
    }
    assert_eq!(got, want);
}

/// Labels that name no cluster, or another species or version, are refused.
#[test]
fn bad_query_is_refused() {
    let (table, records) = m4_names();
    let d = tmp("query_bad");
    let out = d.join("q.tsv");
    for (args, why) in [
        (vec!["--label", "TST1-L2:3"], "inside"),
        (vec!["--label", "TST1-L9"], "no founder"),
        (vec!["--label", "TST1-L1:3.3.P-LABX-1-78e7"], "provisional"),
        (vec!["--label", "TST2-L1"], "version"),
        (vec!["--label", "SAL1-L1"], "species"),
        (vec!["--label", "TST1"], "names no cluster"),
        (vec!["--accession", "TEST_Z.1"], "no record"),
        (vec!["--accession", "TEST_A.1", "--levels", "7"], "ladder"),
        (
            vec!["--accession", "TEST_A.1", "--label", "TST1-L1"],
            "cannot be used",
        ),
    ] {
        let mut a = vec![
            "name",
            "query",
            "--table",
            s(table),
            "--records",
            s(records),
        ];
        a.extend(args.iter());
        a.extend(["-o", s(&out)]);
        let o = run(&a);
        let err = String::from_utf8_lossy(&o.stderr);
        assert!(!o.status.success(), "{args:?} passed");
        assert!(err.contains(why), "{args:?}: {err}");
        assert!(!out.exists(), "{args:?} wrote output");
    }
}

/// Rule 4: the same table, records and query, in any order of the records
/// files and of the lines in them, give byte-identical output.
#[test]
fn query_is_deterministic() {
    let (table, records) = m4_names();
    let d = tmp("query_order");
    let text = fs::read_to_string(records).unwrap();
    let lines: Vec<&str> = text.lines().collect();
    let (one, two) = (d.join("one.jsonl"), d.join("two.jsonl"));
    let rev = |v: &[&str]| v.iter().rev().map(|l| format!("{l}\n")).collect::<String>();
    fs::write(&one, rev(&lines[..4])).unwrap();
    fs::write(&two, rev(&lines[4..])).unwrap();
    for (g, levels) in [
        ("TEST_F.1", "250,100,50,25"),
        ("TEST_I.1", "5,2,0"),
        ("TEST_J.1", "50"),
    ] {
        let a = name_query(
            "query_order_a",
            table,
            &[records],
            &["--accession", g, "--levels", levels],
        );
        let b = name_query(
            "query_order_b",
            table,
            &[&two, &one],
            &["--accession", g, "--levels", levels],
        );
        assert_eq!(a, b, "{g}");
    }
}

/// The mixed genome M (flagged): a candidate where it is listed, never a
/// bridge to another cluster (spec issue 81 section 3.4). Hand results from
/// tests/test-files/outbreak/mixed/README.md.
#[test]
fn query_with_mixed_genome() {
    let reports = mixed_dir().join("mask_reports");
    let (table, records, _) = name_build(
        "query_mixed_build",
        &with_m(),
        &["--mask-reports", s(&reports)],
    );
    let r = [records.as_path()];
    // M at t5: A's cluster (A, J); B listed (d 0). At t2 M has no cluster: B
    // (M's list) and J (J lists M).
    let out = name_query("query_mixed_m", &table, &r, &["--accession", "TEST_M.1"]);
    assert_eq!(
        query_rows(&out),
        [
            row(5, "M", "query", "NA", "NA"),
            row(5, "A", "same_cluster", "3", "NA"),
            row(5, "J", "same_cluster", "0", "NA"),
            row(5, "B", "listed_within_t", "0", "NA"),
            row(2, "M", "query", "NA", "NA"),
            row(2, "B", "listed_within_t", "0", "NA"),
            row(2, "J", "listed_within_t", "0", "NA"),
        ]
    );
    assert!(
        out.contains("\n5\tTEST_M.1\tTST1-L1:1.1.1\tquery\tNA\tNA\tNA\tNA\tNA\tmixed\t-\n"),
        "{out}"
    );
    // B at t5: M lists B, so M is a candidate, flagged; A's cluster is not
    // joined through M.
    let out = name_query(
        "query_mixed_b",
        &table,
        &r,
        &["--accession", "TEST_B.1", "--levels", "5"],
    );
    assert_eq!(
        query_rows(&out),
        [
            row(5, "B", "query", "NA", "NA"),
            row(5, "M", "listed_within_t", "0", "NA")
        ]
    );
    assert!(
        out.contains(
            "\n5\tTEST_M.1\tTST1-L1:1.1.1\tlisted_within_t\t0\t0\t47252\t47252\tNA\tmixed\t-\n"
        ),
        "{out}"
    );
    // By label (review of issue 86, record 0017: the query lists a flagged
    // genome): B's t5 cluster gives M (M lists B); J's t2 cluster (8) gives
    // M (J lists M; M has no t2 cluster). The path names the member.
    let out = name_query(
        "query_mixed_label_b",
        &table,
        &r,
        &["--label", "TST1-L2:2.2.2", "--levels", "5"],
    );
    assert_eq!(
        query_rows(&out),
        [
            row(5, "B", "same_cluster", "NA", "NA"),
            row(5, "M", "listed_within_t", "0", "TEST_B.1")
        ]
    );
    let out = name_query(
        "query_mixed_label_j",
        &table,
        &r,
        &["--label", "TST1-L1:1.1.1.8", "--levels", "2"],
    );
    assert_eq!(
        query_rows(&out),
        [
            row(2, "J", "same_cluster", "NA", "NA"),
            row(2, "M", "listed_within_t", "0", "TEST_J.1")
        ]
    );
}

/// A private isolate (assign): candidates at the levels it joined; at the
/// level where it would found, the genomes of its finest list within t. O joins C at t2 and would found at
/// t0 (m4 README, "Private isolates").
#[test]
fn query_private_isolate() {
    let (table, records) = m4_names();
    let d = tmp("query_private");
    let p = d.join("PRIV_O.castp");
    ok(&["profile", s(&m4_file("PRIV_O.fa.gz")), "-o", s(&p)]);
    let counter = d.join("counter");
    fs::write(&counter, "4\n").unwrap();
    let o = d.join("o.jsonl");
    ok(&[
        "name",
        "assign",
        "--table",
        s(table),
        "--founders",
        s(mixed_profiles()),
        "--records",
        s(records),
        "--lab",
        "LABX",
        "--counter",
        s(&counter),
        "-o",
        s(&o),
        s(&p),
    ]);
    let out = name_query(
        "query_private_o",
        table,
        &[records, &o],
        &["--accession", "PRIV_O", "--levels", "2,0"],
    );
    // t0 is answered from O's t2 list: C (1), H (2) and I (2), none within
    // 0, so t0 has the query row only.
    assert!(out.contains("\n#levels_not_answered\t-\n"), "{out}");
    assert!(
        out.contains("\n2\tPRIV_O\tTST1-L1:3.3.3.3.P-LABX-4-7f79\tquery\t"),
        "{out}"
    );
    assert_eq!(
        query_rows(&out),
        [
            row(2, "O", "query", "NA", "NA"),
            row(2, "C", "same_cluster", "1", "NA"),
            row(2, "H", "same_cluster", "2", "NA"),
            row(2, "I", "same_cluster", "2", "NA"),
            row(0, "O", "query", "NA", "NA"),
        ]
        .map(|mut r| {
            if r.1 == "TEST_O.1" {
                r.1 = "PRIV_O".into();
            }
            r
        })
    );
}

// ---------------------------------------------------------------------------
// Issue 87: `cast name migrate` with a given band (spec issue 81, rules 10, 11,
// 13 and 14; record 0014) on the hand-built pair of spec versions in
// tests/test-files/outbreak/migrate. Every expected label, founder row and map
// row below is copied from the hand work in its README.md.

/// The genomes of the migration set, in the order key of migrate/S1.tsv.
const MIG_GENOMES: [&str; 5] = ["A", "K", "M", "N", "B"];

/// v1 labels (migrate/README.md, "v1 build").
const MIG_V1_LABELS: [(&str, &str); 5] = [
    ("A", "TST1-L1:1.1.1.1.1"),
    ("K", "TST1-L1:1.1.1.2.2"),
    ("M", "TST1-L1:1.1.1.3.3"),
    ("N", "TST1-L1:1.1.1.3.4"),
    ("B", "TST1-L2:2.2.2.4.5"),
];

/// Case 1: v2 "up" with h_t = 2. K at t5 + h keeps; M at t5 + h + 1 moves.
const MIG_UP_H2_LABELS: [(&str, &str); 5] = [
    ("A", "TST2-L1:1.1.1.1.1"),
    ("K", "TST2-L1:1.1.1.2.2"),
    ("M", "TST2-L1:1.1.3.3.3"),
    ("N", "TST2-L1:1.1.1.5.4"),
    ("B", "TST2-L2:2.2.2.4.5"),
];

/// Case 2: v2 "up" with h_t = 1: K and M both found at t5, in order (3, 4).
const MIG_UP_H1_LABELS: [(&str, &str); 5] = [
    ("A", "TST2-L1:1.1.1.1.1"),
    ("K", "TST2-L1:1.1.3.2.2"),
    ("M", "TST2-L1:1.1.4.3.3"),
    ("N", "TST2-L1:1.1.1.5.4"),
    ("B", "TST2-L2:2.2.2.4.5"),
];

/// Case 3: v2 "low" (only lowers d) with h_t = 0: every number kept.
const MIG_LOW_H0_LABELS: [(&str, &str); 5] = [
    ("A", "TST2-L1:1.1.1.1.1"),
    ("K", "TST2-L1:1.1.1.2.2"),
    ("M", "TST2-L1:1.1.1.3.3"),
    ("N", "TST2-L1:1.1.1.3.4"),
    ("B", "TST2-L2:2.2.2.4.5"),
];

fn mig_file(name: &str) -> PathBuf {
    files().join("migrate").join(name)
}

/// The assembly of genome `g` in version `v` ("v1", "up" or "low").
fn mig_assembly(v: &str, g: &str) -> PathBuf {
    match (v, g) {
        (_, "A" | "B") => m4_file(&format!("TEST_{g}.fa.gz")),
        ("up", "N") => mig_file("v1/TEST_N.fa.gz"),
        _ => mig_file(&format!("{v}/TEST_{g}.fa.gz")),
    }
}

/// The profiles `<accession>.castp` of version `v`, made once per version:
/// v1 with `cast profile` (this build's spec version), "up" and "low" with the
/// test-only second version.
fn mig_profiles(v: &'static str) -> PathBuf {
    use std::collections::HashMap;
    use std::sync::{Mutex, OnceLock};
    static DIRS: OnceLock<Mutex<HashMap<&'static str, PathBuf>>> = OnceLock::new();
    let mut dirs = DIRS.get_or_init(Default::default).lock().unwrap();
    dirs.entry(v)
        .or_insert_with(|| {
            let d = tmp(&format!("mig_profiles_{v}"));
            for g in MIG_GENOMES {
                let fa = mig_assembly(v, g);
                let out = d.join(format!("{}.castp", acc(g)));
                if v == "v1" {
                    ok(&["profile", s(&fa), "-o", s(&out)]);
                } else {
                    let seqs: Vec<Vec<u8>> = cast::read_assembly(&fa)
                        .unwrap()
                        .into_iter()
                        .map(|c| c.seq)
                        .collect();
                    let (p, _) =
                        cast::profile::profile_assembly_test_version(&seqs, cast::DEFAULT_K)
                            .unwrap();
                    cast::write_profile(&out, &p).unwrap();
                }
            }
            d
        })
        .clone()
}

/// The v1 founder table and records of migrate/S1.tsv, made once.
fn mig_v1() -> (PathBuf, PathBuf) {
    static V1: std::sync::OnceLock<(PathBuf, PathBuf)> = std::sync::OnceLock::new();
    V1.get_or_init(|| {
        let d = tmp("mig_v1");
        let (table, records) = (d.join("v1.tsv"), d.join("v1.jsonl"));
        ok(&[
            "name",
            "build",
            "--species",
            "TST",
            "--snapshots",
            s(&mig_file("S1.tsv")),
            "--profiles",
            s(&mig_profiles("v1")),
            "-o",
            s(&table),
            "--records",
            s(&records),
        ]);
        (table, records)
    })
    .clone()
}

/// The arguments of `cast name migrate` from v1 to version `v` with a band,
/// writing into a new folder `test`; returns the args and the three outputs.
fn mig_args(
    test: &str,
    v: &'static str,
    band: &str,
    records: &[&Path],
) -> (Vec<String>, PathBuf, PathBuf, PathBuf) {
    let (table, _) = mig_v1();
    let d = tmp(test);
    let (t2, r2, map) = (d.join("v2.tsv"), d.join("v2.jsonl"), d.join("map.tsv"));
    let mut args: Vec<String> = ["name", "migrate", "--old-table", s(&table), "--old-records"]
        .iter()
        .map(|x| x.to_string())
        .collect();
    args.extend(records.iter().map(|p| s(p).to_string()));
    for (k, v) in [
        ("--profiles", s(&mig_profiles(v)).to_string()),
        ("--band", s(&mig_file(band)).to_string()),
        ("--out-table", s(&t2).to_string()),
        ("--out-records", s(&r2).to_string()),
        ("--map", s(&map).to_string()),
    ] {
        args.push(k.to_string());
        args.push(v);
    }
    (args, t2, r2, map)
}

/// Migrate from v1 to version `v` with a band; returns (v2 table, v2 records, map).
fn migrate(test: &str, v: &'static str, band: &str) -> (PathBuf, PathBuf, PathBuf) {
    let (_, records) = mig_v1();
    let (args, t2, r2, map) = mig_args(test, v, band, &[&records]);
    let a: Vec<&str> = args.iter().map(String::as_str).collect();
    ok(&a);
    (t2, r2, map)
}

fn expect_labels(records: &Path, want: &[(&str, &str)]) {
    let want: Vec<(String, String)> = want.iter().map(|(g, l)| (acc(g), l.to_string())).collect();
    assert_eq!(labels(records), want, "{}", records.display());
}

/// Rule 10 (spec issue 81; record 0014, consequences): a genome whose v2 d to
/// its founder is t + h_t keeps its label; one at t + h_t + 1 moves.
#[test]
fn migrate_keeps_genome_within_band() {
    let (_, v1_records) = mig_v1();
    expect_labels(&v1_records, &MIG_V1_LABELS);
    let (_, records, _) = migrate("mig_up_h2", "up", "band_h2.tsv");
    expect_labels(&records, &MIG_UP_H2_LABELS);
    // The band of each level is read at its own level: h_t = 2 at t5 only
    // gives the same labels.
    let (_, records_t5, _) = migrate("mig_up_t5_h2", "up", "band_t5_h2.tsv");
    expect_labels(&records_t5, &MIG_UP_H2_LABELS);
    // K is 7 = 5 + 2 from A at t5 in v2 and keeps A; M is 8 and moves.
    let k = levels(&record_of(&records, "TEST_K.1"));
    assert_eq!((k[5].0, k[5].1.as_str()), (5, "TEST_A.1"));
    let rk = record_of(&records, "TEST_K.1");
    let v = cast_json(&rk);
    let t5 = v["levels"].as_array()[5];
    assert_eq!(t5["d_filtered"].as_str(), "7");
    assert_eq!(t5["n"].as_str(), "59760");
    let m = levels(&record_of(&records, "TEST_M.1"));
    assert_eq!((m[4].0, m[4].1.as_str()), (10, "TEST_A.1"));
    assert_eq!((m[5].0, m[5].1.as_str()), (5, "TEST_M.1"));
}

/// Case 1 of migrate/README.md: the v2 founder table (founds_at, founders,
/// numbers) and the map, as worked out by hand. The numbers do not follow the
/// row order, so the table has the number columns (layout 2), and it reads
/// back to the same bytes.
#[test]
fn migrate_table_and_map_match_hand_work() {
    let (table, _, map) = migrate("mig_table", "up", "band_h2.tsv");
    let text = fs::read_to_string(&table).unwrap();
    assert!(text.starts_with("#cast_founder_table\t2\n#spec_version\tcast:2-test.1\n"));
    let a = "TEST_A.1";
    let want = [
        (
            "TEST_A.1",
            "250",
            [a; 8].join("\t"),
            "1\t1\t1\t1\t1\t1\t1\t1",
        ),
        (
            "TEST_K.1",
            "2",
            format!("{a}\t{a}\t{a}\t{a}\t{a}\t{a}\tTEST_K.1\tTEST_K.1"),
            ".\t.\t.\t.\t.\t.\t2\t2",
        ),
        (
            "TEST_M.1",
            "5",
            format!("{a}\t{a}\t{a}\t{a}\t{a}\tTEST_M.1\tTEST_M.1\tTEST_M.1"),
            ".\t.\t.\t.\t.\t3\t3\t3",
        ),
        (
            "TEST_N.1",
            "2",
            format!("{a}\t{a}\t{a}\t{a}\t{a}\t{a}\tTEST_N.1\tTEST_N.1"),
            ".\t.\t.\t.\t.\t.\t5\t4",
        ),
        (
            "TEST_B.1",
            "250",
            ["TEST_B.1"; 8].join("\t"),
            "2\t2\t2\t2\t2\t2\t4\t5",
        ),
    ];
    let rows = body(&text);
    assert_eq!(rows.len(), want.len());
    for (row, (accession, founds_at, founders, numbers)) in rows.iter().zip(&want) {
        let f: Vec<&str> = row.split('\t').collect();
        assert_eq!(f.len(), 22, "{row}");
        assert_eq!((f[0], f[4]), (*accession, *founds_at), "{row}");
        assert_eq!(f[5..13].join("\t"), *founders, "{row}");
        assert_eq!(f[13..21].join("\t"), *numbers, "{row}");
    }
    let back = cast::name::read_founder_table(&table).unwrap();
    assert_eq!(cast::name::founder_table_text(&back), text);
    let map = fs::read_to_string(&map).unwrap();
    assert_eq!(
        map,
        "#cast_label_map\t1\n#from\tcast:1-dev.1\n#to\tcast:2-test.1\n\
         #band_h\t2,2,2,2,2,2,2,2\n\
         accession\told_label\tnew_label\n\
         TEST_M.1\tTST1-L1:1.1.1.3.3\tTST2-L1:1.1.3.3.3\n\
         TEST_N.1\tTST1-L1:1.1.1.3.4\tTST2-L1:1.1.1.5.4\n"
    );
}

/// Rule 14, new founders (migrate/README.md case 2): with h_t = 1, K and then
/// M found at t5, and get the next free numbers in order, 3 and 4, above the
/// v1 numbers (A 1, B 2).
#[test]
fn migrate_new_founders_get_next_free_numbers() {
    let (_, records, _) = migrate("mig_up_h1", "up", "band_h1.tsv");
    expect_labels(&records, &MIG_UP_H1_LABELS);
}

/// Rule 11 (migrate/README.md case 3): with h_t = 0, a v2 that only lowers d
/// changes no label. The map has no row, and the table keeps layout 1: it is
/// the v1 table with the v2 spec version and labels.
#[test]
fn migrate_lower_d_keeps_every_label() {
    let (table, records, map) = migrate("mig_low_h0", "low", "band_h0.tsv");
    expect_labels(&records, &MIG_LOW_H0_LABELS);
    assert_eq!(body(&fs::read_to_string(&map).unwrap()), Vec::<&str>::new());
    let (v1_table, _) = mig_v1();
    let strip = |p: &Path| -> Vec<String> {
        fs::read_to_string(p)
            .unwrap()
            .lines()
            .filter(|l| !l.starts_with("#spec_version"))
            .map(|l| {
                // Drop the profile hash (it changes with the version) and the
                // spec major of the label.
                let mut f: Vec<String> = l.split('\t').map(str::to_string).collect();
                if f.len() == 14 && f[0].starts_with("TEST_") {
                    f[1].clear();
                    f[13] = f[13].replacen("TST1", "TST", 1).replacen("TST2", "TST", 1);
                }
                f.join("\t")
            })
            .collect()
    };
    assert!(fs::read_to_string(&table)
        .unwrap()
        .starts_with("#cast_founder_table\t1\n"));
    assert_eq!(strip(&table), strip(&v1_table));
}

/// Rule 14 (spec issue 81): every v1 founder stays a founder at every level
/// where it founded, with the same number, in all three cases.
#[test]
fn migrate_founders_keep_their_numbers() {
    let (v1_table, _) = mig_v1();
    let v1 = cast::name::read_founder_table(&v1_table).unwrap();
    for (test, v, band) in [
        ("mig_keep_up_h2", "up", "band_h2.tsv"),
        ("mig_keep_up_h1", "up", "band_h1.tsv"),
        ("mig_keep_low_h0", "low", "band_h0.tsv"),
    ] {
        let (table, _, _) = migrate(test, v, band);
        let v2 = cast::name::read_founder_table(&table).unwrap();
        for old in &v1.rows {
            let new = v2
                .rows
                .iter()
                .find(|r| r.accession == old.accession)
                .unwrap_or_else(|| panic!("{test}: {} is no longer a founder", old.accession));
            assert!(new.founds_at <= old.founds_at, "{test}: {}", old.accession);
            for level in old.founds_at..8 {
                assert_eq!(
                    new.numbers[level], old.numbers[level],
                    "{test}: {} at level {level}",
                    old.accession
                );
            }
        }
    }
}

/// Rule 13 (spec issue 81): any input order of the records, and any thread
/// count or memory limit, give byte-identical v2 outputs.
#[test]
fn migrate_is_deterministic_in_any_order() {
    let (t1, r1, m1) = migrate("mig_order_ref", "up", "band_h2.tsv");
    // The v1 records split into two files, given in reverse order of lines.
    let (_, records) = mig_v1();
    let d = tmp("mig_order_in");
    let lines: Vec<String> = fs::read_to_string(&records)
        .unwrap()
        .lines()
        .rev()
        .map(|l| format!("{l}\n"))
        .collect();
    let (a, b) = (d.join("b.jsonl"), d.join("a.jsonl"));
    fs::write(&a, lines[..2].concat()).unwrap();
    fs::write(&b, lines[2..].concat()).unwrap();
    let (mut args, t2, r2, m2) = mig_args("mig_order_out", "up", "band_h2.tsv", &[&a, &b]);
    args.extend(["--threads", "3", "--max-profiles-in-memory", "2"].map(String::from));
    let x: Vec<&str> = args.iter().map(String::as_str).collect();
    ok(&x);
    for (p, q) in [(&t1, &t2), (&r1, &r2), (&m1, &m2)] {
        assert_eq!(
            fs::read(p).unwrap(),
            fs::read(q).unwrap(),
            "{}",
            q.display()
        );
    }
}

/// `cast name migrate` never compares a v1 profile with a v2 profile: a v1
/// profile among the v2 profiles is refused, and nothing is written.
#[test]
fn migrate_refuses_a_v1_profile() {
    let d = tmp("mig_v1_profile_in");
    for g in MIG_GENOMES {
        let name = format!("{}.castp", acc(g));
        let from = if g == "K" {
            mig_profiles("v1")
        } else {
            mig_profiles("up")
        };
        fs::copy(from.join(&name), d.join(&name)).unwrap();
    }
    let (_, records) = mig_v1();
    let (mut args, t2, r2, m2) = mig_args("mig_v1_profile", "up", "band_h2.tsv", &[&records]);
    let at = args.iter().position(|a| a == "--profiles").unwrap();
    args[at + 1] = s(&d).to_string();
    let x: Vec<&str> = args.iter().map(String::as_str).collect();
    let o = run(&x);
    let err = String::from_utf8(o.stderr).unwrap();
    assert!(!o.status.success());
    assert!(
        err.contains("TEST_K.1")
            && err.contains("spec version \"cast:1-dev.1\" is not supported")
            && err.contains("(supported: cast:2-test.1)"),
        "{err}"
    );
    for p in [t2, r2, m2] {
        assert!(!p.exists(), "{}", p.display());
    }
}

/// A band file that does not follow the ladder, or has a bad h_t, is refused.
#[test]
fn migrate_refuses_a_bad_band() {
    let good = fs::read_to_string(mig_file("band_h2.tsv")).unwrap();
    let d = tmp("mig_bad_band_in");
    let (_, records) = mig_v1();
    for (i, (bad, why)) in [
        (good.replacen("5\t2\tNA", "5\t-1\tNA", 1), "h_t must be"),
        (
            good.replacen("10\t2\tNA\tNA\n", "", 1),
            "one row for each level",
        ),
        (good.replacen("10\t2", "5\t2", 1), "expected t = 10"),
        (
            good.replacen("#cast_band\t1", "#cast_band\t2", 1),
            "#cast_band",
        ),
        (
            good.replacen("0\t2\tNA\tNA", "0\t2\tmany\tNA", 1),
            "pairs must be",
        ),
        (
            good.replacen("250\t2\tNA", "250\t18446744073709551615\tNA", 1),
            "too large",
        ),
    ]
    .iter()
    .enumerate()
    {
        let band = d.join(format!("band{i}.tsv"));
        fs::write(&band, bad).unwrap();
        let (mut args, ..) = mig_args(
            &format!("mig_bad_band{i}"),
            "up",
            "band_h2.tsv",
            &[&records],
        );
        let at = args.iter().position(|a| a == "--band").unwrap();
        args[at + 1] = s(&band).to_string();
        let x: Vec<&str> = args.iter().map(String::as_str).collect();
        let o = run(&x);
        let err = String::from_utf8(o.stderr).unwrap();
        assert!(!o.status.success(), "{why}");
        assert!(err.contains(why), "{why}: {err}");
    }
}

/// A genome flagged `mixed` keeps the rule of issue 85 in v2: on the mixed set
/// (tests/test-files/outbreak/mixed) with the same assemblies under v2 and
/// h_t = 0, M still founds nowhere and keeps its cut label, and every label
/// keeps its numbers.
#[test]
fn migrate_keeps_the_mixed_rule() {
    let reports = mixed_dir().join("mask_reports");
    let (table, records, _) =
        name_build("mig_mixed_v1", &with_m(), &["--mask-reports", s(&reports)]);
    let v2 = tmp("mig_mixed_profiles");
    let mut genomes: Vec<(String, PathBuf)> = M4_GENOMES
        .iter()
        .map(|g| (acc(g), m4_file(&format!("TEST_{g}.fa.gz"))))
        .collect();
    genomes.push(("TEST_M.1".into(), mixed_dir().join("TEST_M.fa.gz")));
    for (a, fa) in &genomes {
        let seqs: Vec<Vec<u8>> = cast::read_assembly(fa)
            .unwrap()
            .into_iter()
            .map(|c| c.seq)
            .collect();
        let (p, _) = cast::profile::profile_assembly_test_version(&seqs, cast::DEFAULT_K).unwrap();
        cast::write_profile(&v2.join(format!("{a}.castp")), &p).unwrap();
    }
    let d = tmp("mig_mixed");
    let (t2, r2, map) = (d.join("v2.tsv"), d.join("v2.jsonl"), d.join("map.tsv"));
    ok(&[
        "name",
        "migrate",
        "--old-table",
        s(&table),
        "--old-records",
        s(&records),
        "--profiles",
        s(&v2),
        "--band",
        s(&mig_file("band_h0.tsv")),
        "--out-table",
        s(&t2),
        "--out-records",
        s(&r2),
        "--map",
        s(&map),
    ]);
    let want: Vec<(String, String)> = labels(&records)
        .into_iter()
        .map(|(a, l)| (a, l.replacen("TST1", "TST2", 1)))
        .collect();
    assert_eq!(labels(&r2), want);
    assert_eq!(
        want.iter().find(|(a, _)| a == "TEST_M.1").unwrap().1,
        "TST2-L1:1.1.1"
    );
    let rm = record_of(&r2, "TEST_M.1");
    assert_eq!(json_field(&rm, "flags"), "[\"mixed\"]");
    assert!(!fs::read_to_string(&t2).unwrap().contains("TEST_M.1"));
    assert_eq!(body(&fs::read_to_string(&map).unwrap()), Vec::<&str>::new());
}

/// Case 4 of migrate/README.md: the keep step reads the filtered d. Under v2,
/// J is 23 SNPs from A, of which the recombination filter removes 20 (a dense
/// block); filtered d 3 is within t2 + h_t (2), so J keeps every number.
#[test]
fn migrate_keep_reads_filtered_d() {
    let d = tmp("mig_j");
    let (v1p, v2p) = (d.join("v1"), d.join("v2"));
    fs::create_dir_all(&v1p).unwrap();
    fs::create_dir_all(&v2p).unwrap();
    let a = m4_file("TEST_A.fa.gz");
    for (v2, j) in [
        (false, mig_file("v1/TEST_J.fa.gz")),
        (true, m4_file("TEST_J.fa.gz")),
    ] {
        for (name, fa) in [("TEST_A.1", &a), ("TEST_J.1", &j)] {
            let dir = if v2 { &v2p } else { &v1p };
            let out = dir.join(format!("{name}.castp"));
            if !v2 {
                ok(&["profile", s(fa), "-o", s(&out)]);
            } else {
                let seqs: Vec<Vec<u8>> = cast::read_assembly(fa)
                    .unwrap()
                    .into_iter()
                    .map(|c| c.seq)
                    .collect();
                let (p, _) =
                    cast::profile::profile_assembly_test_version(&seqs, cast::DEFAULT_K).unwrap();
                cast::write_profile(&out, &p).unwrap();
            }
        }
    }
    let (t1, r1) = (d.join("v1.tsv"), d.join("v1.jsonl"));
    ok(&[
        "name",
        "build",
        "--species",
        "TST",
        "--snapshots",
        s(&mig_file("SJ.tsv")),
        "--profiles",
        s(&v1p),
        "-o",
        s(&t1),
        "--records",
        s(&r1),
    ]);
    expect_labels(
        &r1,
        &[("A", "TST1-L1:1.1.1.1.1"), ("J", "TST1-L1:1.1.1.1.2")],
    );
    let (t2, r2, map) = (d.join("v2.tsv"), d.join("v2.jsonl"), d.join("map.tsv"));
    ok(&[
        "name",
        "migrate",
        "--old-table",
        s(&t1),
        "--old-records",
        s(&r1),
        "--profiles",
        s(&v2p),
        "--band",
        s(&mig_file("band_h2.tsv")),
        "--out-table",
        s(&t2),
        "--out-records",
        s(&r2),
        "--map",
        s(&map),
    ]);
    expect_labels(
        &r2,
        &[("A", "TST2-L1:1.1.1.1.1"), ("J", "TST2-L1:1.1.1.1.2")],
    );
    let rj = record_of(&r2, "TEST_J.1");
    let v = cast_json(&rj);
    let t10 = v["levels"].as_array()[4];
    assert_eq!(
        (t10["d"].as_str(), t10["d_filtered"].as_str()),
        ("23".to_string(), "3".to_string())
    );
    assert_eq!(body(&fs::read_to_string(&map).unwrap()), Vec::<&str>::new());
}

/// Refusals with a reason, and nothing written: an output that is also an
/// input, a missing v2 profile, an output folder that does not exist, and a
/// v1 table of a spec version this build cannot migrate from.
#[test]
fn migrate_refusals() {
    let (table, records) = mig_v1();
    let v1_bytes = fs::read(&records).unwrap();
    let d = tmp("mig_refuse_in");
    let other = d.join("other_version.tsv");
    fs::write(
        &other,
        fs::read_to_string(&table)
            .unwrap()
            .replacen("cast:1-dev.1", "cast:1-dev.9", 1),
    )
    .unwrap();
    let no_k = d.join("profiles_no_k");
    fs::create_dir_all(&no_k).unwrap();
    for g in ["A", "M", "N", "B"] {
        let name = format!("{}.castp", acc(g));
        fs::copy(mig_profiles("up").join(&name), no_k.join(&name)).unwrap();
    }
    let cases: [(&str, &str, String, &str); 4] = [
        (
            "over_input",
            "--out-records",
            s(&records).to_string(),
            "is also the input",
        ),
        (
            "no_profile",
            "--profiles",
            s(&no_k).to_string(),
            "TEST_K.1: no v2 profile file",
        ),
        (
            "no_folder",
            "--map",
            s(&d.join("absent/map.tsv")).to_string(),
            "output folder does not exist",
        ),
        (
            "other_version",
            "--old-table",
            s(&other).to_string(),
            "knows no migration from spec version cast:1-dev.9",
        ),
    ];
    for (test, key, value, why) in cases {
        let (mut args, t2, r2, m2) = mig_args(
            &format!("mig_refuse_{test}"),
            "up",
            "band_h2.tsv",
            &[&records],
        );
        let at = args.iter().position(|a| a == key).unwrap();
        args[at + 1] = value;
        let x: Vec<&str> = args.iter().map(String::as_str).collect();
        let o = run(&x);
        let err = String::from_utf8(o.stderr).unwrap();
        assert!(!o.status.success(), "{test}");
        assert!(err.contains(why), "{test}: {err}");
        assert!(!t2.exists() && !m2.exists(), "{test}");
        if test != "over_input" {
            assert!(!r2.exists(), "{test}");
        }
    }
    // The refused run left the v1 records as they were.
    assert_eq!(fs::read(&records).unwrap(), v1_bytes);
}

// Issue 88: band calibration, the churn report and the release gate (spec issue
// 81, rule 12; record 0014 steps 6 and 7) on the same hand-built pair of spec
// versions. The expected values are copied from the hand work in
// tests/test-files/outbreak/migrate/README.md ("Calibration and churn").

/// `cast name migrate` from v1 to version `v` with `--churn`, these flags in
/// place of the band file, and these extra flags; returns the run, the folder of
/// the outputs and the churn file.
fn mig_churn(
    test: &str,
    v: &'static str,
    band: &[&str],
    extra: &[&str],
) -> (Output, PathBuf, PathBuf) {
    let (_, records) = mig_v1();
    let (mut args, t2, _, _) = mig_args(test, v, "band_h2.tsv", &[&records]);
    let at = args.iter().position(|a| a == "--band").unwrap();
    args.drain(at..at + 2);
    args.extend(band.iter().map(|x| x.to_string()));
    let d = t2.parent().unwrap().to_path_buf();
    let churn = d.join("churn.tsv");
    args.extend(["--churn".to_string(), s(&churn).to_string()]);
    args.extend(extra.iter().map(|x| x.to_string()));
    let a: Vec<&str> = args.iter().map(String::as_str).collect();
    (run(&a), d, churn)
}

/// The head of a churn report of the hand-built pair.
fn churn_header() -> String {
    format!(
        "#cast_churn\t1\n#from\t{}\n#to\t{}\nlevel\tkept\tmoved\tfraction\n",
        cast::SPEC_VERSION,
        cast::TEST_V2_SPEC_VERSION
    )
}

/// Rule 12: the churn report equals the hand count, and the gate fails above 1%
/// down to t5 (exit 3, every output written); a change inside the band passes.
#[test]
fn gate_counts_churn_exactly() {
    let header = churn_header();
    // Case 1, h_t = 2: M moves at t5, N at t2. Of 5 genomes, 1 moved from t250
    // to t5: 0.2 > 1%, so the gate fails.
    let h2 = mig_file("band_h2.tsv");
    let (o, d, churn) = mig_churn("mig_gate_h2", "up", &["--band", s(&h2)], &[]);
    assert_eq!(
        o.status.code(),
        Some(3),
        "{}",
        String::from_utf8_lossy(&o.stderr)
    );
    assert_eq!(
        fs::read_to_string(&churn).unwrap(),
        format!(
            "{header}t250\t5\t0\t0.000000\nt100\t5\t0\t0.000000\nt50\t5\t0\t0.000000\n\
             t25\t5\t0\t0.000000\nt10\t5\t0\t0.000000\nt5\t4\t1\t0.200000\n\
             t2\t4\t1\t0.200000\nt0\t5\t0\t0.000000\nt250_to_t5\t4\t1\t0.200000\n\
             gate\tfail\t0.200000\n"
        )
    );
    // Every output is written although the gate failed.
    for f in ["v2.tsv", "v2.jsonl", "map.tsv"] {
        assert!(d.join(f).is_file(), "{f}");
    }
    assert_eq!(
        String::from_utf8_lossy(&o.stdout).lines().last(),
        Some("gate\tfail\t1/5")
    );
    // Case 2, h_t = 1: K and M move at t5, N at t2: 2 of 5.
    let h1 = mig_file("band_h1.tsv");
    let (o, _, churn) = mig_churn("mig_gate_h1", "up", &["--band", s(&h1)], &[]);
    assert_eq!(o.status.code(), Some(3));
    assert_eq!(
        fs::read_to_string(&churn).unwrap(),
        format!(
            "{header}t250\t5\t0\t0.000000\nt100\t5\t0\t0.000000\nt50\t5\t0\t0.000000\n\
             t25\t5\t0\t0.000000\nt10\t5\t0\t0.000000\nt5\t3\t2\t0.400000\n\
             t2\t4\t1\t0.200000\nt0\t5\t0\t0.000000\nt250_to_t5\t3\t2\t0.400000\n\
             gate\tfail\t0.400000\n"
        )
    );
    // Case 3, "low" with h_t = 0 (rule 11): no number moves, the gate passes.
    let h0 = mig_file("band_h0.tsv");
    let (o, _, churn) = mig_churn("mig_gate_h0", "low", &["--band", s(&h0)], &[]);
    assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
    assert_eq!(
        fs::read_to_string(&churn).unwrap(),
        format!(
            "{header}t250\t5\t0\t0.000000\nt100\t5\t0\t0.000000\nt50\t5\t0\t0.000000\n\
             t25\t5\t0\t0.000000\nt10\t5\t0\t0.000000\nt5\t5\t0\t0.000000\n\
             t2\t5\t0\t0.000000\nt0\t5\t0\t0.000000\nt250_to_t5\t5\t0\t0.000000\n\
             gate\tpass\n"
        )
    );
    assert_eq!(
        String::from_utf8_lossy(&o.stdout).lines().last(),
        Some("gate\tpass\t0/5")
    );
}

/// The band measured from the data, by hand (README, "Calibration and churn"):
/// at t5 the pairs K-A (d 4 to 7), M-A (5 to 8) and N-A (4 to 4) count, with
/// changes 3, 3 and 0, so h_5 = 3. The pairs M-A at t10 (d 5, not above t/2 = 5)
/// and N-M at t2 (d 1, not above 1) do not count. Every other level has no pair
/// and takes the floor of 1 SNP. Run with this band, K and M keep A at t5, N
/// moves at t2 only (its v1 founder M is 4 away, above 2 + 1), and the gate passes.
#[test]
fn calibrate_measures_the_band_by_hand() {
    let band_dir = tmp("mig_calibrate_band");
    let band = band_dir.join("band.tsv");
    let (o, d, churn) = mig_churn(
        "mig_calibrate",
        "up",
        &["--calibrate", "--band-out", s(&band)],
        &[],
    );
    assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
    let want_band = "#cast_band\t1\nt\th_t\tpairs\tpercentile\n\
                     250\t1\t0\tNA\n100\t1\t0\tNA\n50\t1\t0\tNA\n25\t1\t0\tNA\n\
                     10\t1\t0\tNA\n5\t3\t3\t99\n2\t1\t0\tNA\n0\t1\t0\tNA\n";
    assert_eq!(fs::read_to_string(&band).unwrap(), want_band);
    expect_labels(
        &d.join("v2.jsonl"),
        &[
            ("A", "TST2-L1:1.1.1.1.1"),
            ("K", "TST2-L1:1.1.1.2.2"),
            ("M", "TST2-L1:1.1.1.3.3"),
            ("N", "TST2-L1:1.1.1.5.4"),
            ("B", "TST2-L2:2.2.2.4.5"),
        ],
    );
    assert_eq!(
        fs::read_to_string(&churn).unwrap(),
        format!(
            "{}t250\t5\t0\t0.000000\nt100\t5\t0\t0.000000\nt50\t5\t0\t0.000000\n\
             t25\t5\t0\t0.000000\nt10\t5\t0\t0.000000\nt5\t5\t0\t0.000000\n\
             t2\t4\t1\t0.200000\nt0\t5\t0\t0.000000\nt250_to_t5\t5\t0\t0.000000\n\
             gate\tpass\n",
            churn_header()
        )
    );
    // The band file is a band file: migrate with it gives the same outputs.
    let (o2, d2, churn2) = mig_churn("mig_calibrate_again", "up", &["--band", s(&band)], &[]);
    assert!(o2.status.success());
    for f in ["v2.tsv", "v2.jsonl", "map.tsv"] {
        assert_eq!(
            fs::read(d.join(f)).unwrap(),
            fs::read(d2.join(f)).unwrap(),
            "{f}"
        );
    }
    assert_eq!(fs::read(&churn).unwrap(), fs::read(&churn2).unwrap());
    // The same band for every thread count.
    let band4 = band_dir.join("band4.tsv");
    let (o4, _, _) = mig_churn(
        "mig_calibrate_threads",
        "up",
        &["--calibrate", "--band-out", s(&band4), "--threads", "4"],
        &[],
    );
    assert!(o4.status.success());
    assert_eq!(fs::read_to_string(&band4).unwrap(), want_band);
}

/// A band is given or measured, not both; `--band-out` needs `--calibrate`.
#[test]
fn calibrate_flags_are_refused_together() {
    let h2 = mig_file("band_h2.tsv");
    let out = tmp("mig_calibrate_refuse").join("band.tsv");
    let cases: [(&[&str], &str); 3] = [
        (&["--calibrate", "--band", s(&h2)], "cannot be used with"),
        (&["--band", s(&h2), "--band-out", s(&out)], "--calibrate"),
        (&[], "--band"),
    ];
    for (i, (band, why)) in cases.into_iter().enumerate() {
        let (o, d, _) = mig_churn(&format!("mig_calibrate_refuse_{i}"), "up", band, &[]);
        let err = String::from_utf8_lossy(&o.stderr);
        assert!(!o.status.success() && err.contains(why), "{i}: {err}");
        assert!(!d.join("v2.jsonl").exists(), "{i}");
    }
}

/// Low read support (record 0017, issue 84): a genome with fewer than half of
/// its bases tested is flagged `mixed`, with no mixed position. Exactly half
/// is not flagged. The report's own flag column is not used.
#[test]
fn low_read_support_is_flagged_mixed() {
    let set_bases = |dir: &Path, g: &str, bases: u64| {
        let p = dir.join(format!("{}.mask.tsv", acc(g)));
        let text = fs::read_to_string(&p).unwrap();
        let mut lines: Vec<String> = text.lines().map(String::from).collect();
        let mut row: Vec<String> = lines[2].split('\t').map(String::from).collect();
        // Column 2 is `bases`; positions_tested stays 60,000.
        row[1] = bases.to_string();
        lines[2] = row.join("\t");
        fs::write(&p, lines.join("\n") + "\n").unwrap();
    };
    let d = full_reports("low_support_reports");
    set_bases(&d, "C", 120_001); // 60,000 x 2 < 120,001: flagged
    set_bases(&d, "D", 120_000); // exactly half: not flagged
    let (_, r, _) = name_build("low_support", &with_m(), &["--mask-reports", s(&d)]);
    assert!(
        record_of(&r, &acc("C")).contains("\"flags\":[\"mixed\"]"),
        "{}",
        record_of(&r, &acc("C"))
    );
    assert!(!record_of(&r, &acc("D")).contains("\"flags\""));
    assert!(record_of(&r, &acc("M")).contains("\"flags\":[\"mixed\"]"));
}

// ---------------------------------------------------------------------------
// Issue 103: the `confirm` column of `cast name query` (spec issue 101,
// section 3.2 item 3). Expected values are the hand derivations in
// tests/test-files/m4/README.md ("Genomes within t and the merged view": the
// bridge joins A-F at t50 and F-G at t25, genomes G and F) and in
// tests/test-files/m4-bridge/README.md (X, Y, Z, W: a bridge at t5 held by Z).

/// (accession, relation, confirm) of the rows of a query, at one level.
fn confirm_rows(text: &str) -> Vec<(String, String, String)> {
    body(text)
        .into_iter()
        .map(|l| {
            let f: Vec<&str> = l.split('\t').collect();
            (f[1].to_string(), f[3].to_string(), f[10].to_string())
        })
        .collect()
}

fn crow(a: &str, relation: &str, confirm: &str) -> (String, String, String) {
    (a.into(), relation.into(), confirm.into())
}

#[test]
fn query_marks_bridge_rows_in_m4() {
    let (table, records) = m4_names();
    let q = |test: &str, extra: &[&str]| name_query(test, table, &[records], extra);
    // The header carries the bridge note and the new column.
    let out = q("confirm_f", &["--accession", "TEST_F.1", "--levels", "50"]);
    assert!(out.starts_with("#cast_query\t2\n"), "{out}");
    assert!(
        out.contains(
            "\n#note\ta bridge hangs on one genome; a close mixed culture can make one; \
             confirm by a direct comparison of reads before an outbreak call (SPEC 7.9, 7.7)\n"
        ),
        "{out}"
    );
    assert!(out.contains("\tpath\tflags\tconfirm\n"), "{out}");
    // F at t50: F and G hold the bridge of join A-F, and every path crosses
    // it, so every row is a bridge.
    let mut want = vec![
        crow("TEST_F.1", "query", "bridge"),
        crow("TEST_G.1", "listed_within_t", "bridge"),
    ];
    want.extend(["A", "C", "D", "H", "I", "J"].map(|g| crow(&acc(g), "merged_group", "bridge")));
    assert_eq!(confirm_rows(&out), want);
    // J at t50: J holds no bridge. G (same cluster, holds the bridge) and F
    // (path crosses the bridge) are marked; A, C, D, H, I are not.
    let out = q("confirm_j", &["--accession", "TEST_J.1", "--levels", "50"]);
    assert_eq!(
        confirm_rows(&out),
        [
            crow("TEST_J.1", "query", "-"),
            crow("TEST_A.1", "same_cluster", "-"),
            crow("TEST_C.1", "same_cluster", "-"),
            crow("TEST_D.1", "same_cluster", "-"),
            crow("TEST_G.1", "same_cluster", "bridge"),
            crow("TEST_H.1", "same_cluster", "-"),
            crow("TEST_I.1", "same_cluster", "-"),
            crow("TEST_F.1", "merged_group", "bridge"),
        ]
    );
    // I at t5 and t2: no join at these levels, so no row is marked.
    let out = q("confirm_i", &["--accession", "TEST_I.1"]);
    assert!(confirm_rows(&out).iter().all(|r| r.2 == "-"), "{out}");
    // By label (F's cluster at t100 and t50): t100 has no join; t50 marks
    // F, G and the merged group.
    let out = q(
        "confirm_label",
        &["--label", "TST1-L4", "--levels", "100,50"],
    );
    let marks: Vec<(String, String)> = body(&out)
        .into_iter()
        .map(|l| {
            let f: Vec<&str> = l.split('\t').collect();
            (f[0].to_string(), f[10].to_string())
        })
        .collect();
    assert!(
        marks.iter().all(|(t, c)| (t == "50") == (c == "bridge")),
        "{out}"
    );
    assert!(
        marks.iter().filter(|(t, _)| t == "50").count() == 8,
        "{out}"
    );
}

/// The bridge set at t5: the join of X and Y is held by Z alone.
#[test]
fn query_marks_bridge_held_by_one_genome() {
    let d = tmp("confirm_bridge_set");
    let bdir = Path::new(ROOT).join("tests/test-files/m4-bridge");
    let profs = d.join("profiles");
    fs::create_dir_all(&profs).unwrap();
    for g in ["X", "Y", "Z", "W"] {
        let fa = bdir.join(format!("BR_{g}.fa.gz"));
        ok(&[
            "profile",
            s(&fa),
            "-o",
            s(&profs.join(format!("BR_{g}.1.castp"))),
        ]);
    }
    let (table, records) = (d.join("table.tsv"), d.join("records.jsonl"));
    ok(&[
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
    let ask = |g: &str, level: &str| {
        let acc = format!("BR_{g}.1");
        let out = name_query(
            &format!("confirm_bridge_{g}_{level}"),
            &table,
            &[&records],
            &["--accession", &acc, "--levels", level],
        );
        confirm_rows(&out)
    };
    // X: Z (same cluster, holds the bridge), then Y and W across it (rows
    // in order of first public date: X, Y, Z, W).
    assert_eq!(
        ask("X", "5"),
        [
            crow("BR_X.1", "query", "-"),
            crow("BR_Z.1", "same_cluster", "bridge"),
            crow("BR_Y.1", "merged_group", "bridge"),
            crow("BR_W.1", "merged_group", "bridge"),
        ]
    );
    // Y: W (same cluster, no bridge), Z (lists Y, holds the bridge), X
    // across the bridge.
    assert_eq!(
        ask("Y", "5"),
        [
            crow("BR_Y.1", "query", "-"),
            crow("BR_W.1", "same_cluster", "-"),
            crow("BR_Z.1", "listed_within_t", "bridge"),
            crow("BR_X.1", "merged_group", "bridge"),
        ]
    );
    // Z holds the bridge: every row is marked, whatever its relation.
    let z = ask("Z", "5");
    assert_eq!(z[0], crow("BR_Z.1", "query", "bridge"));
    assert!(z.iter().all(|r| r.2 == "bridge"), "{z:?}");
    // W holds nothing: Z (listed) and X (across the bridge) are marked, Y
    // (same cluster) is not.
    assert_eq!(
        ask("W", "5"),
        [
            crow("BR_W.1", "query", "-"),
            crow("BR_Y.1", "same_cluster", "-"),
            crow("BR_Z.1", "listed_within_t", "bridge"),
            crow("BR_X.1", "merged_group", "bridge"),
        ]
    );
    // t2: no join, no mark.
    assert!(ask("W", "2").iter().all(|r| r.2 == "-"));
}

/// Records of a file as lines, without those of the accessions given.
fn records_without(src: &Path, test: &str, drop: &[&str]) -> PathBuf {
    let out = tmp(test).join("records.jsonl");
    let kept: String = fs::read_to_string(src)
        .unwrap()
        .lines()
        .filter(|l| {
            let a = json_field(l, "accession").trim_matches('"').to_string();
            !drop.contains(&a.as_str())
        })
        .map(|l| format!("{l}\n"))
        .collect();
    fs::write(&out, kept).unwrap();
    out
}

/// Issue 100: a pair is in the record of the later genome only. A lab that
/// holds the record of the earlier genome and not the later one gets no row
/// and no sign of the loss; a lab that holds the later one only still gets the
/// pair, with the earlier genome counted in `listed_without_record`. The header
/// says so and gives the number of records read.
#[test]
fn query_with_a_missing_record_loses_the_pair_silently() {
    let d = tmp("partial_set");
    let bdir = Path::new(ROOT).join("tests/test-files/m4-bridge");
    let profs = d.join("profiles");
    fs::create_dir_all(&profs).unwrap();
    for g in ["X", "Y", "Z", "W"] {
        let fa = bdir.join(format!("BR_{g}.fa.gz"));
        ok(&[
            "profile",
            s(&fa),
            "-o",
            s(&profs.join(format!("BR_{g}.1.castp"))),
        ]);
    }
    let (table, records) = (d.join("table.tsv"), d.join("records.jsonl"));
    let (table, records) = (&table, &records);
    ok(&[
        "name",
        "build",
        "--species",
        "TST",
        "--snapshots",
        s(&bdir.join("S1.tsv")),
        "--profiles",
        s(&profs),
        "-o",
        s(table),
        "--records",
        s(records),
    ]);
    let all = fs::read_to_string(records).unwrap();
    let n = all.lines().count();
    // Z lists Y at t5 (5 SNPs) and no other record lists Z; Z is in the
    // table under no founder row (README of m4-bridge). Z is the later genome
    // of the pair, Y the earlier.
    let (l, e, t) = ("BR_Z.1".to_string(), "BR_Y.1".to_string(), 5u64);
    let ask = |test: &str, recs: &Path, who: &str| {
        name_query(
            test,
            table,
            &[recs],
            &["--accession", who, "--levels", &t.to_string()],
        )
    };
    let has = |out: &str, g: &str| query_rows(out).iter().any(|r| r.1 == g);
    // Every record held: E returns L.
    let full = ask("partial_full", records, &e);
    assert!(has(&full, &l), "{full}");
    assert!(full.contains(&format!("\n#records_read\t{n}\n")), "{full}");
    // The record of L missing: E's query has no row for L and no sign of the
    // loss in the counts.
    let no_l = records_without(records, "partial_no_l", &[&l, "BR_W.1"]);
    let out = ask("partial_no_l_q", &no_l, &e);
    assert!(!has(&out, &l), "{out}");
    assert!(
        out.contains(&format!("\n#records_read\t{}\n", n - 2)),
        "{out}"
    );
    assert!(out.contains("\n#listed_without_record\t0\n"), "{out}");
    // The record of E missing: L's query still has E, and the header counts it.
    let no_e = records_without(records, "partial_no_e", &[&e]);
    let out = ask("partial_no_e_q", &no_e, &l);
    assert!(has(&out, &e), "{out}");
    assert!(
        out.contains(&format!("\n#records_read\t{}\n", n - 1)),
        "{out}"
    );
    assert!(!out.contains("\n#listed_without_record\t0\n"), "{out}");
    // The header tells the lab what a missing record hides.
    assert!(
        out.contains("A pair is in the record of the later genome only (SPEC 7.4)"),
        "{out}"
    );
}
