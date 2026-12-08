//! Milestone 2 feedback test: the recombination filter (SPEC 4, F1) end to end on
//! the hand-built pairs in tests/test-files/m2/ (issues 40 and 41).
//!
//! Expected values: worked out by hand in tests/test-files/m2/README.md, then
//! checked with `recomb_filter_free` and `_threshold` in
//! analysis/flank_rescue/rescue.py, Python code that shares nothing with
//! src/recomb.rs (tests/test-files/m2/check_with_rescue.py).
//!
//! Run: cargo test --test feedback_m2

use std::fs;
use std::path::{Path, PathBuf};
use std::process::Command;

const ROOT: &str = env!("CARGO_MANIFEST_DIR");

const HEADER: &str = "spec_version\ta_hash\tb_hash\td\tn\td_per_mb_shared\t\
                      d_filtered\tn_filtered\tmasked_sites\tmasked_differences\tw\talpha";

fn cast(args: &[&str]) -> String {
    let out = Command::new(env!("CARGO_BIN_EXE_cast"))
        .args(args)
        .output()
        .expect("run cast");
    assert!(
        out.status.success(),
        "cast {:?} failed: {}",
        args,
        String::from_utf8_lossy(&out.stderr)
    );
    String::from_utf8(out.stdout).unwrap()
}

fn profile(test: &str, name: &str) -> PathBuf {
    profile_with_sites(test, name, 4970)
}

/// Profiles tests/test-files/m2/{name}.fa and checks the site count, worked out
/// by hand in README.md: a contig of L bases gives L - 30 sites.
fn profile_with_sites(test: &str, name: &str, sites: u64) -> PathBuf {
    let dir = Path::new(env!("CARGO_TARGET_TMPDIR"))
        .join("feedback_m2")
        .join(test);
    fs::create_dir_all(&dir).unwrap();
    let out = dir.join(format!("{name}.castp"));
    let input = Path::new(ROOT)
        .join("tests/test-files/m2")
        .join(format!("{name}.fa"));
    let stdout = cast(&[
        "profile",
        input.to_str().unwrap(),
        "-o",
        out.to_str().unwrap(),
    ]);
    // Hand count: 5,000 random bases give 4,970 windows, all single-copy.
    assert!(stdout.contains(&format!("\nsites\t{sites}\n")), "{stdout}");
    out
}

/// The last 6 fields of the one row of `cast dist A B`.
fn filter_fields(a: &Path, b: &Path) -> Vec<String> {
    let stdout = cast(&["dist", a.to_str().unwrap(), b.to_str().unwrap()]);
    let lines: Vec<&str> = stdout.lines().collect();
    assert_eq!(lines.len(), 2, "{stdout}");
    assert_eq!(lines[0], HEADER);
    let f: Vec<&str> = lines[1].split('\t').collect();
    assert_eq!(f.len(), 12, "{}", lines[1]);
    f[3..5]
        .iter()
        .chain(&f[6..])
        .map(|s| s.to_string())
        .collect()
}

/// One import of 20 SNPs inside a contig, 2 background SNPs far from it.
/// README.md: d = 22, n = 4,310, T = 16, masked sites = 10 (21 - 2T) + 1,999 = 1,889,
/// all 20 import SNPs masked, the 2 background SNPs kept.
#[test]
fn import_inside_a_contig_is_masked() {
    let a = profile("import", "import_a");
    let b = profile("import", "import_b");
    let want = ["22", "4310", "2", "2421", "1889", "20", "1000", "0.001"];
    assert_eq!(filter_fields(&a, &b), want);
    // Rule 3 (symmetry) on this pair; ticket 41 tests it in general.
    assert_eq!(filter_fields(&b, &a), want);
}

/// Issue 41, case (a): the import of import_b.fa, with B's contig broken inside it
/// at offset 1,910 (README.md). A is one contig. B loses the import SNP at 1,900,
/// so d = 21, n = 4,300 and T = 15. Each B contig holds 10 or 9 import SNPs, under
/// T, so the scan in B's order alone finds nothing. The scan in A's order masks
/// [581, 2,479]: 1,899 sites, 19 differences.
#[test]
fn import_cut_by_a_contig_end_in_b_only() {
    let a = profile("cut", "import_a");
    let b = profile_with_sites("cut", "cut_b", 4940);
    let want = ["21", "4300", "2", "2401", "1899", "19", "1000", "0.001"];
    assert_eq!(filter_fields(&a, &b), want);
    assert_eq!(filter_fields(&b, &a), want);
}

/// Issue 41, case (b): B is the reverse complement of import_b.fa. The sites and
/// alleles are the same (canonical identifiers), B's order is A's reversed, and a
/// forward window in one order is a backward window in the other, so every value
/// equals the import-inside-a-contig pair.
#[test]
fn reverse_complemented_b_gives_the_same_values() {
    let a = profile("rc", "import_a");
    let b = profile("rc", "rc_b");
    let want = ["22", "4310", "2", "2421", "1889", "20", "1000", "0.001"];
    assert_eq!(filter_fields(&a, &b), want);
    assert_eq!(filter_fields(&b, &a), want);
}

/// Issue 41, case (c): import_b.fa broken at 1,480 (next to the import) and 3,300,
/// with the three contigs written last first. n = 4,310 - 20 - 30 = 4,260, T = 16.
/// The scan in A's order masks [571, 2,459]: 1,889 sites, all 20 import SNPs. In B's
/// order the contig of the import follows the contig of the genome's end; windows
/// stop at that contig end, so they add nothing. A window that ran on across it
/// would mask 849 more sites (README.md).
#[test]
fn reordered_b_contigs_give_the_same_mask() {
    let a = profile("reorder", "import_a");
    let b = profile_with_sites("reorder", "reorder_b", 4910);
    let want = ["22", "4260", "2", "2371", "1889", "20", "1000", "0.001"];
    assert_eq!(filter_fields(&a, &b), want);
    assert_eq!(filter_fields(&b, &a), want);
}

/// Issue 41, case (d): d = 2 is below the filter (SPEC 4 step 1). d = 3 runs the
/// filter, but T = 6 at the defaults, so no window of 3 differences reaches it.
#[test]
fn d_of_2_and_3_are_unchanged_at_the_defaults() {
    let a = profile("small_d", "import_a");
    let b2 = profile("small_d", "d2_b");
    let b3 = profile("small_d", "d3_b");
    let want2 = ["2", "4910", "2", "4910", "0", "0", "1000", "0.001"];
    let want3 = ["3", "4880", "3", "4880", "0", "0", "1000", "0.001"];
    assert_eq!(filter_fields(&a, &b2), want2);
    assert_eq!(filter_fields(&b2, &a), want2);
    assert_eq!(filter_fields(&a, &b3), want3);
    assert_eq!(filter_fields(&b3, &a), want3);
}

/// Issue 41, case (e): T on its floor of 3. `cast dist` has no option for w or
/// alpha (spec issue 39, open question 2), so this calls the library with w = 100
/// and alpha = 0.1. For d = 3, n = 4,880: lambda = 0.0615, m = 48, alpha / m =
/// 2.08e-3 and P(X >= 2) = 1.81e-3, so the Poisson rule gives 2 and the floor
/// lifts it to 3. The 3 SNPs are shared sites 1,970, 1,980 and 1,990; the forward
/// window from the first and the backward window from the last hit, and mask
/// [1,891, 2,069]: 179 sites. With T = 2 the mask would be [1,881, 2,079].
#[test]
fn threshold_on_its_floor_of_3() {
    let a = cast::read_profile(&profile("floor", "import_a")).unwrap();
    let b = cast::read_profile(&profile("floor", "d3_b")).unwrap();
    let p = cast::FilterParams::new(100, 0.1).unwrap();
    assert_eq!(cast::threshold(3, 4880, &p), 3);
    let want = cast::FilteredComparison {
        unfiltered: cast::Comparison { d: 3, n: 4880 },
        filtered: cast::Comparison { d: 0, n: 4701 },
        masked_sites: 179,
        masked_differences: 3,
        params: p,
    };
    assert_eq!(cast::filtered_distance(&a, &b, &p).unwrap(), want);
    assert_eq!(cast::filtered_distance(&b, &a, &p).unwrap(), want);
}

/// Rule 5 (self): nothing differs, so nothing is masked.
#[test]
fn self_comparison_is_unchanged() {
    let a = profile("self", "import_a");
    assert_eq!(
        filter_fields(&a, &a),
        ["0", "4970", "0", "4970", "0", "0", "1000", "0.001"]
    );
}

/// T pinned for a table of (d, n, w, alpha), from `_threshold` in rescue.py:
/// `python3 tests/test-files/m2/check_with_rescue.py --thresholds`.
/// It holds ordinary values, both sides of each step of T at n = 100,000, the
/// floor of 3, n under w (m = 1), n just under and at 2w (m = floor(n / w)),
/// and lambda over 500 (d = 2, n = 3: lambda = 667).
#[test]
fn threshold_matches_the_python_reference() {
    #[rustfmt::skip]
    let table: &[(u64, u64, u64, f64, u64)] = &[
        (3, 4310, 1000, 0.001, 6),
        (22, 4310, 1000, 0.001, 16),
        (2, 3, 1000, 0.001, 749),
        (5, 100000, 1000, 0.001, 4),
        (50, 100000, 1000, 0.001, 7),
        (400, 100000, 1000, 0.001, 16),
        (40, 999, 1000, 0.001, 62),
        (40, 1999, 1000, 0.001, 36),
        (40, 2000, 1000, 0.001, 37),
        (1000, 3000000, 1000, 0.001, 7),
        (30000, 3000000, 1000, 0.001, 30),
        (50, 100000, 250, 0.01, 4),
        (50, 100000, 2000, 0.0001, 9),
        (50, 100000, 500, 0.001, 6),
        (3, 100000, 1000, 0.001, 3),
        (4, 100000, 1000, 0.001, 4),
        (12, 100000, 1000, 0.001, 4),
        (13, 100000, 1000, 0.001, 5),
        (27, 100000, 1000, 0.001, 5),
        (28, 100000, 1000, 0.001, 6),
        (46, 100000, 1000, 0.001, 6),
        (47, 100000, 1000, 0.001, 7),
        (71, 100000, 1000, 0.001, 7),
        (72, 100000, 1000, 0.001, 8),
        (99, 100000, 1000, 0.001, 8),
        (100, 100000, 1000, 0.001, 9),
    ];
    for &(d, n, w, alpha, t) in table {
        let p = cast::FilterParams::new(w, alpha).unwrap();
        assert_eq!(
            cast::threshold(d, n, &p),
            t,
            "d={d} n={n} w={w} alpha={alpha}"
        );
    }
}

/// lambda = w when every shared site differs. exp(-1000) is below the smallest
/// f64, where the Python reference never stops; here T stops at w + 1, which
/// masks nothing, as any T above w would.
#[test]
fn threshold_stops_when_every_site_differs() {
    let p = cast::FilterParams::default();
    assert_eq!(cast::threshold(3, 3, &p), 1001);
}

/// Fields of the one row of `cast dist A B` with extra options, as in `filter_fields`.
fn filter_fields_with(a: &Path, b: &Path, options: &[&str]) -> Vec<String> {
    let mut args = vec!["dist", a.to_str().unwrap(), b.to_str().unwrap()];
    args.extend(options);
    let stdout = cast(&args);
    let lines: Vec<&str> = stdout.lines().collect();
    assert_eq!(lines.len(), 2, "{stdout}");
    assert_eq!(lines[0], HEADER);
    let f: Vec<&str> = lines[1].split('\t').collect();
    assert_eq!(f.len(), 12, "{}", lines[1]);
    f[3..5]
        .iter()
        .chain(&f[6..])
        .map(|s| s.to_string())
        .collect()
}

/// Issue 43 (Ant, 2026-12-08): with the filter off, `d` and `n` do not change and
/// the 6 filter columns read NA, so the layout stays 12 columns.
#[test]
fn filter_off_writes_na_in_the_filter_columns() {
    let a = profile("off", "import_a");
    let b = profile("off", "import_b");
    assert_eq!(
        filter_fields_with(&a, &b, &["--recomb-filter", "off"]),
        ["22", "4310", "NA", "NA", "NA", "NA", "NA", "NA"]
    );
    assert_eq!(
        filter_fields_with(&a, &b, &["--recomb-filter", "on"]),
        filter_fields(&a, &b)
    );
}

/// Issue 43: `--window 500` on the import pair. README.md (this pair):
/// lambda = 22 / 4,310 x 500 = 2.55, m = floor(4,310 / 500) = 8, so the limit is
/// 1e-3 / 8 = 1.25e-4 and T = 11. Backward windows hit from import SNP 10 and
/// forward windows up to import SNP 9, so the mask is [s10 - 499, s9 + 499]:
/// 10 (21 - 2T) + 999 = 989 sites, with all 20 import SNPs and no background SNP.
/// `check_with_rescue.py A.castp B.castp 500 0.001` gives the same values.
#[test]
fn window_option_changes_t_and_the_mask() {
    let a = profile("window", "import_a");
    let b = profile("window", "import_b");
    assert_eq!(
        filter_fields_with(&a, &b, &["--window", "500"]),
        ["22", "4310", "2", "3321", "989", "20", "500", "0.001"]
    );
    let p = cast::FilterParams::new(500, 1e-3).unwrap();
    assert_eq!(cast::threshold(22, 4310, &p), 11);
}

/// Issue 43: `--alpha 0.01` and `--window 250` print as given. With w = 250,
/// alpha = 0.01: lambda = 1.28, m = 17, the limit is 5.9e-4, and P(X >= 7) = 3.6e-4,
/// so T = 7 (`check_with_rescue.py --tail 22 4310 250 0.01`).
#[test]
fn alpha_option_is_printed_as_given() {
    let a = profile("alpha", "import_a");
    let b = profile("alpha", "import_b");
    let f = filter_fields_with(&a, &b, &["--window", "250", "--alpha", "0.01"]);
    assert_eq!(&f[6..], ["250", "0.01"]);
    let p = cast::FilterParams::new(250, 0.01).unwrap();
    assert_eq!(cast::threshold(22, 4310, &p), 7);
}

/// Out-of-range values are refused before anything is printed.
#[test]
fn bad_filter_options_are_refused() {
    let a = profile("bad", "import_a");
    let b = profile("bad", "import_b");
    for opts in [
        &["--window", "0"][..],
        &["--alpha", "0"],
        &["--alpha", "1"],
        &["--alpha", "1e-7"],
        &["--recomb-filter", "maybe"],
        &["--alpha", "NaN"],
        &["--window", "4294967296"],
        &["--recomb-filter", "off", "--window", "500"],
        &["--recomb-filter", "off", "--alpha", "0.01"],
    ] {
        let mut args = vec!["dist", a.to_str().unwrap(), b.to_str().unwrap()];
        args.extend(opts);
        let out = Command::new(env!("CARGO_BIN_EXE_cast"))
            .args(&args)
            .output()
            .unwrap();
        assert!(!out.status.success(), "{opts:?} was accepted");
        assert!(
            out.stdout.is_empty(),
            "{opts:?}: printed before the refusal"
        );
    }
}
