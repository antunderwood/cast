//! Milestone 1 feedback test: `cast profile` and `cast dist` end to end on the
//! small hand-designed test assemblies (tests/test-files/m1/).
//!
//! Expected values come from ticket 1 (tests/expected/m1/, signed off by Ant on
//! issue 11) and from the hand counts in tests/test-files/m1/README.md. The
//! profile hashes come from `scripts/profile_hash.py` (the Python construction in
//! docs/decisions/0010-profile-file-layout.md) run on the expected profiles; it
//! shares no code with this crate.
//!
//! Run: cargo test --test feedback_m1

use std::collections::BTreeMap;
use std::fs;
use std::path::{Path, PathBuf};
use std::process::{Command, Output};

const ROOT: &str = env!("CARGO_MANIFEST_DIR");

// python3 scripts/profile_hash.py tests/expected/m1/tiny_profile_{a,b,c}.tsv
// Spec version cast:1-dev.1 (issue 31). If these fail after a code change, see
// the module comment of tests/determinism.rs: raise N, do not just record anew.
const HASH_A: &str = "c87d65cd777c17fc74952c9b13d10ddca36dc5980736c2591a0bf7825bafc122";
const HASH_B: &str = "c2cc638a9b75662b1fbac7e5ba77dda0bad9c091c26bcf2d7ba74a9d8526dcf5";
const HASH_C: &str = "8ad7f68adb4c9888d39c3d8dcc35c78e521797db5d442ab17b2526f3d6c70f41";

/// Added to every hash failure (issue 31).
const BUMP: &str = "If the profile changed on purpose: raise N in SPEC_VERSION \
                    (cast:1-dev.N, src/lib.rs) by 1, change docs/SPEC.md section 1 \
                    and the default in scripts/profile_hash.py to match, then \
                    record the new hashes. Do not record new hashes under the old N \
                    (scripts/check_version_bump.sh fails in CI).";

fn test_file(name: &str) -> PathBuf {
    Path::new(ROOT).join("tests/test-files/m1").join(name)
}

fn expected(name: &str) -> String {
    fs::read_to_string(Path::new(ROOT).join("tests/expected/m1").join(name)).unwrap()
}

/// A separate output folder for each test, so tests that run at the same time
/// never read a file another test is writing.
fn out_dir(test: &str) -> PathBuf {
    let d = Path::new(env!("CARGO_TARGET_TMPDIR"))
        .join("feedback_m1")
        .join(test);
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

/// `cast profile` on a file, returning the output path and the key/value lines printed.
fn profile_file(test: &str, input: &Path, stem: &str) -> (PathBuf, BTreeMap<String, String>) {
    let output = out_dir(test).join(format!("{stem}.castp"));
    let stdout = cast(&[
        "profile",
        input.to_str().unwrap(),
        "-o",
        output.to_str().unwrap(),
    ]);
    let kv = stdout
        .lines()
        .map(|l| {
            let (k, v) = l.split_once('\t').expect("key<TAB>value line");
            (k.to_string(), v.to_string())
        })
        .collect();
    (output, kv)
}

fn profile(test: &str, name: &str) -> (PathBuf, BTreeMap<String, String>) {
    profile_file(test, &test_file(&format!("{name}.fa")), name)
}

/// Expected (site_id, allele) list from ticket 1, ascending site_id.
fn expected_sites(name: &str) -> Vec<(u64, u8)> {
    expected(&format!("tiny_profile_{name}.tsv"))
        .lines()
        .skip(1)
        .map(|l| {
            let (id, a) = l.split_once('\t').unwrap();
            (id.parse().unwrap(), a.as_bytes()[0])
        })
        .collect()
}

#[test]
fn profile_sites_match_ticket_1() {
    for name in ["a", "b", "c"] {
        let (path, _) = profile("sites", name);
        let p = cast::read_profile(&path).unwrap();
        let got: Vec<(u64, u8)> = p.sites().iter().map(|s| (s.id, s.allele)).collect();
        assert_eq!(
            got,
            expected_sites(name),
            "{name}.fa: (site_id, allele) set"
        );
        // A literal on purpose: a bump of N must be noticed here too (issue 31).
        assert_eq!(p.spec_version(), "cast:1-dev.1");
        assert_eq!(p.k(), 31);
    }
}

#[test]
fn profile_prints_hash_and_window_counts() {
    // Hand counts, tests/test-files/m1/README.md. a.fa and b.fa: 250 windows,
    // 46 hold a non-ACGT base, 1 palindromic, 2 not single-copy, 201 sites.
    // c.fa: 190 windows, 56 non-ACGT, 0 palindromic, 4 not single-copy, 130 sites.
    let cases = [
        ("a", HASH_A, [250, 46, 1, 2, 201]),
        ("b", HASH_B, [250, 46, 1, 2, 201]),
        ("c", HASH_C, [190, 56, 0, 4, 130]),
    ];
    let keys = [
        "windows",
        "removed_non_acgt",
        "removed_palindromic",
        "removed_not_single_copy",
        "sites",
    ];
    for (name, hash, counts) in cases {
        let (_, kv) = profile("counts", name);
        assert_eq!(kv["profile_hash"], hash, "{name}.fa profile hash. {BUMP}");
        for (k, v) in keys.iter().zip(counts) {
            assert_eq!(kv[*k], v.to_string(), "{name}.fa {k}");
        }
        // Every window is used once (rule 9 of spec issue 7).
        let parts: u64 = keys[1..]
            .iter()
            .map(|k| kv[*k].parse::<u64>().unwrap())
            .sum();
        assert_eq!(
            parts,
            kv["windows"].parse::<u64>().unwrap(),
            "{name}.fa accounting"
        );
    }
}

#[test]
fn site_positions_match_the_hand_table() {
    // Every kept window of hand_windows.tsv must be stored at its own contig and
    // 0-based centre offset, in the contig order of its file.
    let contig_index = |file: &str, contig: &str| -> u32 {
        let text = fs::read_to_string(test_file(file)).unwrap();
        text.lines()
            .filter(|l| l.starts_with('>'))
            .position(|l| l[1..].split_whitespace().next() == Some(contig))
            .unwrap() as u32
    };
    let table = expected("hand_windows.tsv");
    let mut checked = 0;
    for row in table.lines().skip(1) {
        let f: Vec<&str> = row.split('\t').collect();
        let (file, contig, centre, site_id, allele, outcome) =
            (f[0], f[1], f[2], f[9], f[10], f[11]);
        let stem = file.trim_end_matches(".fa");
        let (path, _) = profile("positions", stem);
        let p = cast::read_profile(&path).unwrap();
        let id: Option<u64> = site_id.parse().ok();
        let found = id.and_then(|id| p.sites().iter().position(|s| s.id == id));
        if outcome == "kept" {
            let i = found.unwrap_or_else(|| panic!("{row}: site missing"));
            assert_eq!(p.sites()[i].allele, allele.as_bytes()[0], "{row}: allele");
            let pos = p.positions()[i];
            assert_eq!(pos.contig, contig_index(file, contig), "{row}: contig");
            assert_eq!(pos.offset, centre.parse::<u32>().unwrap(), "{row}: offset");
            checked += 1;
        } else {
            assert!(found.is_none(), "{row}: removed site is in the profile");
        }
    }
    assert_eq!(
        checked, 14,
        "kept rows in hand_windows.tsv (cut -f12 | grep -c kept)"
    );
}

#[test]
fn gzip_input_gives_the_same_profile() {
    use std::io::Write;
    let gz = out_dir("gzip").join("a.fa.gz");
    let mut enc = flate2::write::GzEncoder::new(fs::File::create(&gz).unwrap(), Default::default());
    enc.write_all(&fs::read(test_file("a.fa")).unwrap())
        .unwrap();
    enc.finish().unwrap();
    let (_, kv) = profile_file("gzip", &gz, "a_gz");
    assert_eq!(kv["profile_hash"], HASH_A, "{BUMP}");
}

#[test]
fn dist_reports_all_pairs_with_d_and_n() {
    let paths: Vec<String> = ["a", "b", "c"]
        .iter()
        .map(|n| profile("dist", n).0.to_str().unwrap().to_string())
        .collect();
    let mut args = vec!["dist"];
    args.extend(paths.iter().map(|s| s.as_str()));
    let stdout = cast(&args);
    let lines: Vec<&str> = stdout.lines().collect();
    assert_eq!(
        lines[0],
        "spec_version\ta_hash\tb_hash\td\tn\td_per_mb_shared\t\
         d_filtered\tn_filtered\tmasked_sites\tmasked_differences\tw\talpha"
    );
    // d and n signed off in ticket 1 (tiny_pairs.tsv): a with b is 2 and 147,
    // as in the hand count. a and b share no site with c (different sequence).
    let ab = expected("tiny_pairs.tsv");
    assert!(ab.contains("a.fa\tb.fa\t2\t147\n"));
    let want = [
        format!("cast:1-dev.1\t{HASH_A}\t{HASH_B}\t2\t147\t13605.442\t2\t147\t0\t0\t1000\t0.001"),
        format!("cast:1-dev.1\t{HASH_A}\t{HASH_C}\t0\t0\tNA\t0\t0\t0\t0\t1000\t0.001"),
        format!("cast:1-dev.1\t{HASH_B}\t{HASH_C}\t0\t0\tNA\t0\t0\t0\t0\t1000\t0.001"),
    ];
    assert_eq!(
        &lines[1..],
        &want.iter().map(|s| s.as_str()).collect::<Vec<_>>()[..]
    );
}

#[test]
fn dist_of_a_profile_with_itself() {
    let (p, _) = profile("self", "a");
    let s = p.to_str().unwrap();
    let stdout = cast(&["dist", s, s]);
    let row = stdout.lines().nth(1).unwrap();
    // Rule 1: d = 0 and n = the site count (201, hand count).
    assert_eq!(
        row,
        format!("cast:1-dev.1\t{HASH_A}\t{HASH_A}\t0\t201\t0.000\t0\t201\t0\t0\t1000\t0.001")
    );
}

#[test]
fn dist_refuses_a_different_k_before_printing() {
    let a = profile("k", "a").0;
    let a15 = out_dir("k").join("a15.castp");
    cast(&[
        "profile",
        test_file("a.fa").to_str().unwrap(),
        "-o",
        a15.to_str().unwrap(),
        "--k",
        "15",
    ]);
    let out = run(&["dist", a.to_str().unwrap(), a15.to_str().unwrap()]);
    assert!(!out.status.success());
    assert!(out.stdout.is_empty(), "nothing printed before the refusal");
    let err = String::from_utf8_lossy(&out.stderr);
    assert!(err.contains("different k: 31 and 15"), "{err}");
}

#[test]
fn damaged_profile_files_are_refused() {
    let (good, _) = profile("damaged", "a");
    let bytes = fs::read(&good).unwrap();
    let mut wrong_magic = bytes.clone();
    wrong_magic[0] = b'X';
    let mut extra = bytes.clone();
    extra.push(0);
    let cases: [(&str, Vec<u8>); 3] = [
        ("truncated", bytes[..bytes.len() - 1].to_vec()),
        ("wrong_magic", wrong_magic),
        ("extra_byte", extra),
    ];
    for (name, content) in cases {
        let path = out_dir("damaged").join(format!("{name}.castp"));
        fs::write(&path, content).unwrap();
        let err = cast::read_profile(&path).unwrap_err().to_string();
        assert!(err.contains("not a CAST profile file"), "{name}: {err}");
    }
}

#[test]
fn contigs_shorter_than_k_give_no_sites() {
    let fa = out_dir("short").join("short.fa");
    fs::write(&fa, ">s1\nACGTACGTACGTACGTACGTACGTACGTAC\n>s2\nACGT\n").unwrap();
    let (_, kv) = profile_file("short", &fa, "short");
    assert_eq!(kv["windows"], "0");
    assert_eq!(kv["sites"], "0");
}

/// Issue 31: the reference hash script, SPEC 1 and the crate use one version
/// string, so the hashes above, printed by the script, are for the version this
/// build writes.
#[test]
fn profile_hash_script_and_spec_use_this_spec_version() {
    let v = cast::SPEC_VERSION;
    let script = fs::read_to_string(Path::new(ROOT).join("scripts/profile_hash.py")).unwrap();
    assert!(
        script.contains(&format!("version=\"{v}\"")),
        "scripts/profile_hash.py: the default version is not {v}. {BUMP}"
    );
    let spec = fs::read_to_string(Path::new(ROOT).join("docs/SPEC.md")).unwrap();
    assert!(
        spec.contains(&format!("The current value is `{v}`.")),
        "docs/SPEC.md section 1 does not give {v} as the current value. {BUMP}"
    );
}
