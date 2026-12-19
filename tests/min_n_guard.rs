//! The minimum shared-site guard (record 0018 draft, ticket B), acceptance tests:
//! the boundary, no change to d or n, a flagged genome keeps its label and founds
//! or bridges nothing, a species with no value is refused, and the flags do not
//! depend on the order of the input.
//!
//! Run: cargo test --release --test min_n_guard

use std::fs;
use std::io::Read;
use std::path::{Path, PathBuf};
use std::process::Command;

const ROOT: &str = env!("CARGO_MANIFEST_DIR");
const CAST: &str = env!("CARGO_BIN_EXE_cast");

fn cast(args: &[&str]) -> Result<String, String> {
    let o = Command::new(CAST).args(args).output().unwrap();
    if o.status.success() {
        Ok(String::from_utf8(o.stdout).unwrap())
    } else {
        Err(String::from_utf8_lossy(&o.stderr).into_owned())
    }
}

fn s(p: &Path) -> &str {
    p.to_str().unwrap()
}

fn work(test: &str) -> PathBuf {
    let d = Path::new(env!("CARGO_TARGET_TMPDIR"))
        .join("min_n_guard")
        .join(test);
    let _ = fs::remove_dir_all(&d);
    fs::create_dir_all(&d).unwrap();
    d
}

fn m4(name: &str) -> PathBuf {
    Path::new(ROOT).join("tests/test-files/m4").join(name)
}

fn expected(name: &str) -> PathBuf {
    Path::new(ROOT).join("tests/expected/m4").join(name)
}

/// The assembly of `PRIV_K` cut to its first `keep` bases, as an uncompressed FASTA:
/// a genome that shares about `keep / 60,000` of the sites.
fn truncated(dir: &Path, name: &str, keep: usize) -> PathBuf {
    let mut text = String::new();
    flate2::read::MultiGzDecoder::new(fs::File::open(m4("PRIV_K.fa.gz")).unwrap())
        .read_to_string(&mut text)
        .unwrap();
    let seq: String = text.lines().filter(|l| !l.starts_with('>')).collect();
    let path = dir.join(format!("{name}.fa"));
    fs::write(&path, format!(">{name}\n{}\n", &seq[..keep])).unwrap();
    path
}

/// Profiles of the 10 public genomes and of the isolates K, L and a truncated one.
fn setup(test: &str) -> (PathBuf, PathBuf, Vec<PathBuf>) {
    let d = work(test);
    let public = d.join("public");
    let private = d.join("private");
    fs::create_dir_all(&public).unwrap();
    fs::create_dir_all(&private).unwrap();
    for g in ["A", "B", "C", "D", "E", "F", "G", "H", "I", "J"] {
        cast(&[
            "profile",
            s(&m4(&format!("TEST_{g}.fa.gz"))),
            "-o",
            s(&public.join(format!("TEST_{g}.1.castp"))),
        ])
        .unwrap();
    }
    let mut isolates = Vec::new();
    for g in ["K", "L"] {
        let out = private.join(format!("PRIV_{g}.castp"));
        cast(&["profile", s(&m4(&format!("PRIV_{g}.fa.gz"))), "-o", s(&out)]).unwrap();
        isolates.push(out);
    }
    let small = truncated(&d, "PRIV_Z", 24_000);
    let out = private.join("PRIV_Z.castp");
    cast(&["profile", s(&small), "-o", s(&out)]).unwrap();
    isolates.push(out);
    (d, public, isolates)
}

fn assign(
    d: &Path,
    public: &Path,
    isolates: &[PathBuf],
    tag: &str,
    extra: &[&str],
) -> Result<String, String> {
    let table = d.join(format!("table_{tag}.tsv"));
    fs::copy(expected("founder_table.tsv"), &table).unwrap();
    let counter = d.join(format!("counter_{tag}"));
    fs::write(&counter, "1\n").unwrap();
    let out = d.join(format!("records_{tag}.jsonl"));
    let records = expected("records.jsonl");
    let mut args = vec![
        "name",
        "assign",
        "--table",
        s(&table),
        "--founders",
        s(public),
        "--records",
        s(&records),
        "--lab",
        "LABX",
        "--counter",
        s(&counter),
        "-o",
        s(&out),
    ];
    args.extend_from_slice(extra);
    args.push("--");
    args.extend(isolates.iter().map(|p| s(p)));
    cast(&args)?;
    Ok(fs::read_to_string(out).unwrap())
}

fn record_of<'a>(records: &'a str, name: &str) -> &'a str {
    records
        .lines()
        .find(|l| l.contains(&format!("\"accession\":\"{name}\"")))
        .unwrap_or_else(|| panic!("no record for {name}"))
}

fn label_of(record: &str) -> &str {
    let at = record.find("\"label\":\"").unwrap() + 9;
    &record[at..at + record[at..].find('"').unwrap()]
}

#[test]
fn a_low_n_isolate_is_flagged_keeps_its_label_and_nothing_else_changes() {
    let (d, public, isolates) = setup("flag");
    let plain = assign(&d, &public, &isolates, "plain", &[]).unwrap();
    let guarded = assign(&d, &public, &isolates, "guard", &["--min-n-guard"]).unwrap();
    // Only the truncated isolate has the flag.
    assert!(record_of(&guarded, "PRIV_Z").contains("\"low-n\""));
    assert!(!record_of(&guarded, "PRIV_K").contains("low-n"));
    assert!(!record_of(&guarded, "PRIV_L").contains("low-n"));
    assert!(!plain.contains("low-n"));
    // It keeps its label, and every figure of every record is the same: the flag
    // is the only difference (d and n are not changed by the guard).
    for g in ["PRIV_K", "PRIV_L", "PRIV_Z"] {
        assert_eq!(
            label_of(record_of(&plain, g)),
            label_of(record_of(&guarded, g))
        );
    }
    let strip = |r: &str| r.replace(",\"flags\":[\"low-n\"]", ",\"flags\":[]");
    assert_eq!(
        strip(record_of(&guarded, "PRIV_Z")),
        record_of(&plain, "PRIV_Z")
    );
    assert_eq!(record_of(&guarded, "PRIV_K"), record_of(&plain, "PRIV_K"));
}

#[test]
fn the_flags_do_not_depend_on_the_order_of_the_isolates() {
    let (d, public, isolates) = setup("order");
    let forward = assign(&d, &public, &isolates, "f", &["--min-n-guard"]).unwrap();
    let mut rev = isolates.clone();
    rev.reverse();
    let backward = assign(&d, &public, &rev, "b", &["--min-n-guard"]).unwrap();
    for g in ["PRIV_K", "PRIV_L", "PRIV_Z"] {
        let (a, b) = (record_of(&forward, g), record_of(&backward, g));
        assert_eq!(a.contains("low-n"), b.contains("low-n"), "{g}");
    }
}

#[test]
fn a_species_with_no_value_is_refused_by_dist() {
    let (_d, public, _isolates) = setup("refuse");
    let a = public.join("TEST_A.1.castp");
    let b = public.join("TEST_B.1.castp");
    let e = cast(&["dist", "--min-n-guard", "ECO", s(&a), s(&b)]).unwrap_err();
    assert!(e.contains("no minimum-n value"), "{e}");
    // A species code that exists in the table but is unset is refused too.
    assert!(cast(&["dist", "--min-n-guard", "unknown", s(&a), s(&b)]).is_err());
}

#[test]
fn dist_prints_the_same_d_and_n_with_or_without_the_guard() {
    let (_d, public, _) = setup("dist");
    let a = public.join("TEST_A.1.castp");
    let b = public.join("TEST_B.1.castp");
    let plain = cast(&["dist", s(&a), s(&b)]).unwrap();
    let guarded = cast(&["dist", "--min-n-guard", "TST", s(&a), s(&b)]).unwrap();
    let (pl, gl): (Vec<_>, Vec<_>) = (
        plain.lines().nth(1).unwrap().split('\t').collect(),
        guarded.lines().nth(1).unwrap().split('\t').collect(),
    );
    assert_eq!(
        &gl[..pl.len()],
        &pl[..],
        "every column before low_n is unchanged"
    );
    assert_eq!(
        gl.last(),
        Some(&"false"),
        "about 50,000 shared sites against a median of 50,000"
    );
    // The pair in either order.
    let swapped = cast(&["dist", "--min-n-guard", "TST", s(&b), s(&a)]).unwrap();
    assert_eq!(
        swapped.lines().nth(1).unwrap().split('\t').next_back(),
        Some("false")
    );
}

/// A genome that would found a cluster at the coarsest level, from the first 24,000
/// bases of TEST_A with every slot changed (about 590 SNPs from TEST_A): and a
/// genome whose `n` with the others is about 40% of theirs.
fn distant_short_genome(dir: &Path) -> PathBuf {
    let mut text = String::new();
    flate2::read::MultiGzDecoder::new(fs::File::open(m4("TEST_A.fa.gz")).unwrap())
        .read_to_string(&mut text)
        .unwrap();
    let seq: String = text.lines().filter(|l| !l.starts_with('>')).collect();
    let mut b: Vec<u8> = seq.as_bytes()[..24_000].to_vec();
    let mut p = 100;
    while p < b.len() - 100 {
        b[p] = if b[p] == b'A' { b'C' } else { b'A' };
        p += 40;
    }
    let path = dir.join("TEST_Z.fa");
    fs::write(
        &path,
        format!(">TEST_Z\n{}\n", String::from_utf8(b).unwrap()),
    )
    .unwrap();
    path
}

#[test]
fn a_low_n_public_genome_never_founds_and_keeps_every_other_label() {
    let d = work("build");
    let profiles = d.join("profiles");
    fs::create_dir_all(&profiles).unwrap();
    for g in ["A", "B", "C", "D", "E"] {
        cast(&[
            "profile",
            s(&m4(&format!("TEST_{g}.fa.gz"))),
            "-o",
            s(&profiles.join(format!("TEST_{g}.1.castp"))),
        ])
        .unwrap();
    }
    let z = distant_short_genome(&d);
    let out = cast(&["profile", s(&z), "-o", s(&profiles.join("TEST_Z.1.castp"))]).unwrap();
    let hash = out
        .lines()
        .find_map(|l| l.strip_prefix("profile_hash\t"))
        .unwrap();
    // S1 plus Z, the last by date.
    let s1 = fs::read_to_string(m4("S1.tsv")).unwrap();
    let snap = d.join("S.tsv");
    fs::write(
        &snap,
        format!("{s1}TEST_Z.1\t2020-12-01\t{hash}\tillumina\n"),
    )
    .unwrap();
    let build = |tag: &str, extra: &[&str]| -> (String, String) {
        let (table, records) = (
            d.join(format!("table_{tag}.tsv")),
            d.join(format!("rec_{tag}.jsonl")),
        );
        let mut args = vec![
            "name",
            "build",
            "--species",
            "TST",
            "--snapshots",
            s(&snap),
            "--profiles",
            s(&profiles),
            "-o",
            s(&table),
            "--records",
            s(&records),
        ];
        args.extend_from_slice(extra);
        cast(&args).unwrap();
        (
            fs::read_to_string(table).unwrap(),
            fs::read_to_string(records).unwrap(),
        )
    };
    let (table0, rec0) = build("plain", &[]);
    let (table1, rec1) = build("guard", &["--min-n-guard"]);
    // Without the guard Z is a founder; with it Z is not, and nobody else changes.
    assert!(
        table0.contains("TEST_Z.1"),
        "the fixture must found without the guard"
    );
    assert!(
        !table1.contains("TEST_Z.1"),
        "a low-n genome must not found"
    );
    let others = |t: &str| t.lines().filter(|l| !l.contains("TEST_Z.1")).count();
    assert_eq!(others(&table1) + 1, table0.lines().count());
    for g in ["A", "B", "C", "D", "E"] {
        let (a, b) = (
            record_of(&rec0, &format!("TEST_{g}.1")),
            record_of(&rec1, &format!("TEST_{g}.1")),
        );
        assert_eq!(label_of(a), label_of(b));
    }
    let z1 = record_of(&rec1, "TEST_Z.1");
    assert!(z1.contains("\"flags\":[\"low-n\"]"), "{z1}");
    assert!(!record_of(&rec0, "TEST_Z.1").contains("low-n"));
    // The first genome of a species has no reference set: never flagged.
    assert!(!record_of(&rec1, "TEST_A.1").contains("low-n"));
}
