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
