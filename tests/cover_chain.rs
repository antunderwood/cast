//! The hash chain of table ids, `verify` by binary search, and the tail rebuild.
//!
//! Real data: the 39 genome Klebsiella matrix (filtered d on public assemblies), split into
//! five snapshots of eight genomes (the last has seven). The snapshot split is ours.
//! A fixture, `tests/expected/cover_chain_golden.txt`, pins the chain bytes and a fault case.
// Index loops over a matrix read clearer than iterator chains here.
#![allow(clippy::needless_range_loop)]

use cast::cover::*;
use std::fs;
use std::path::Path;

const SPEC: &str = "cast:1-dev.1";
const MEDIAN: u64 = 4_000_000;

fn matrix() -> (Vec<String>, Vec<Vec<u32>>) {
    let p = format!(
        "{}/tests/expected/cover_kleb39_matrix.tsv",
        env!("CARGO_MANIFEST_DIR")
    );
    read_matrix(&fs::read_to_string(p).unwrap()).unwrap()
}

/// Genomes in matrix order, snapshot `snap_of(i)`, dates ascending.
fn genomes(names: &[String], snap_of: impl Fn(usize) -> u32) -> Vec<GenomeIn> {
    names
        .iter()
        .enumerate()
        .map(|(i, a)| GenomeIn {
            key: GenomeKey {
                snapshot: snap_of(i),
                public_date: format!("2025-01-{:02}", i + 1),
                accession: a.clone(),
            },
            n: MEDIAN,
            mixed: false,
            profile_hash: hash_of(i, 0),
        })
        .collect()
}

/// A stand-in profile hash for genome `i`, version `v` of its assembly.
fn hash_of(i: usize, v: u64) -> String {
    format!("{:064x}", (i as u64 + 1) * 1000 + v)
}

fn build(names: &[String], m: &[Vec<u32>], gs: Vec<GenomeIn>) -> Table {
    let at: std::collections::BTreeMap<&str, usize> = names
        .iter()
        .enumerate()
        .map(|(i, a)| (a.as_str(), i))
        .collect();
    build_ordered(
        "KPN",
        gs,
        MEDIAN,
        |a, b| m[at[a]][at[b]],
        &Params::default(),
    )
    .unwrap()
}

/// A table of chain version 2 (accessions and profile hashes), as the second version wrote it.
fn build_v2(names: &[String], m: &[Vec<u32>], gs: Vec<GenomeIn>) -> Table {
    let mut t = build(names, m, gs);
    t.chain_version = 2;
    t
}

/// A table of chain version 1 (accessions only), as the first version of the file wrote it.
fn build_v1(names: &[String], m: &[Vec<u32>], gs: Vec<GenomeIn>) -> Table {
    let mut t = build(names, m, gs);
    t.chain_version = 1;
    for x in &mut t.meta {
        x.profile_hash = NO_HASH.into();
    }
    t
}

struct Rng(u64);
impl Rng {
    fn next(&mut self) -> u64 {
        self.0 ^= self.0 >> 12;
        self.0 ^= self.0 << 25;
        self.0 ^= self.0 >> 27;
        self.0.wrapping_mul(0x2545F4914F6CDD1D)
    }
    fn below(&mut self, n: u64) -> u64 {
        self.next() % n
    }
}

fn shuffle<T>(v: &mut [T], r: &mut Rng) {
    for i in (1..v.len()).rev() {
        v.swap(i, r.below(i as u64 + 1) as usize);
    }
}

fn snap5(i: usize) -> u32 {
    (i / 8 + 1) as u32
}

#[test]
fn input_order_never_matters_only_the_key() {
    let (names, m) = matrix();
    let base = table_text(&build(&names, &m, genomes(&names, snap5)), SPEC);
    let mut r = Rng(3);
    for _ in 0..20 {
        let mut gs = genomes(&names, snap5);
        shuffle(&mut gs, &mut r);
        assert_eq!(table_text(&build(&names, &m, gs), SPEC), base);
    }
}

fn golden(version: u32) -> String {
    let v1 = version == 1;
    let (names, m) = matrix();
    let bld = match version {
        1 => build_v1,
        2 => build_v2,
        _ => build,
    };
    let ok = bld(&names, &m, genomes(&names, snap5));
    // The fault case: a node that took the genomes of snapshots 3 to 5 in another order
    // (the last 23 genomes shuffled among those positions, so the snapshot membership
    // changes from snapshot 3 on).
    let mut moved: Vec<usize> = (16..39).collect();
    let mut r = Rng(11);
    shuffle(&mut moved, &mut r);
    let snap_of = |i: usize| -> u32 {
        if i < 16 {
            snap5(i)
        } else {
            snap5(moved[i - 16])
        }
    };
    // the dates follow the position, as they would for a node that numbered by arrival
    let bad = bld(&names, &m, genomes(&names, snap_of));
    let mut s = String::new();
    for (label, t) in [("ok", &ok), ("shuffled", &bad)] {
        for (snap, h) in chain(t, SPEC) {
            s.push_str(&format!("{label}\t{snap}\t{h}\n"));
        }
        s.push_str(&format!("{label}\ttable_id\t{}\n", table_id(t, SPEC)));
    }
    let c = compare_chains(&chain(&ok, SPEC), &chain(&bad, SPEC));
    s.push_str(&format!(
        "fault\t{:?}\t{:?}\t{}\n",
        c.relation,
        c.first_diff.map(|x| x.0),
        c.comparisons
    ));
    if !v1 {
        // The replaced assembly: genome 12 (snapshot 2) is re-submitted under the same
        // accession with another profile. Same distances, same addresses, other id,
        // first differing snapshot 2 (index 1).
        let mut gs = genomes(&names, snap5);
        gs[12].profile_hash = hash_of(12, 7);
        let rep = bld(&names, &m, gs);
        for (snap, h) in chain(&rep, SPEC) {
            s.push_str(&format!("replaced\t{snap}\t{h}\n"));
        }
        s.push_str(&format!("replaced\ttable_id\t{}\n", table_id(&rep, SPEC)));
        let c = compare_chains(&chain(&ok, SPEC), &chain(&rep, SPEC));
        s.push_str(&format!(
            "replaced_fault\t{:?}\t{:?}\t{}\n",
            c.relation,
            c.first_diff.map(|x| x.0),
            c.comparisons
        ));
    }
    s
}

fn golden_file(name: &str) -> String {
    let p = Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests/expected")
        .join(name);
    fs::read_to_string(&p).unwrap_or_default()
}

#[test]
fn chain_v1_matches_its_golden_file_and_the_fault_case_is_found() {
    assert_eq!(
        golden(1),
        golden_file("cover_chain_golden.txt"),
        "the v1 chain bytes changed: the encoding of the chain is part of the spec version"
    );
}

#[test]
fn chain_v2_matches_its_golden_file_with_shuffle_and_replaced_assembly() {
    assert_eq!(
        golden(2),
        golden_file("cover_chain_v2_golden.txt"),
        "the v2 chain bytes changed: the encoding of the chain is part of the spec version"
    );
}

#[test]
fn chain_v3_matches_its_golden_file_with_shuffle_and_replaced_assembly() {
    assert_eq!(
        golden(3),
        golden_file("cover_chain_v3_golden.txt"),
        "the v3 chain bytes changed: the encoding of the chain is part of the spec version"
    );
}

#[test]
fn a_shuffled_tail_changes_the_id_from_the_divergence_on_and_nothing_before() {
    let (names, m) = matrix();
    let ok = build(&names, &m, genomes(&names, snap5));
    let mut moved: Vec<usize> = (16..39).collect();
    shuffle(&mut moved, &mut Rng(11));
    let snap_of = |i: usize| {
        if i < 16 {
            snap5(i)
        } else {
            snap5(moved[i - 16])
        }
    };
    let bad = build(&names, &m, genomes(&names, snap_of));
    let (ca, cb) = (chain(&ok, SPEC), chain(&bad, SPEC));
    assert_ne!(table_id(&ok, SPEC), table_id(&bad, SPEC));
    assert_eq!(ca[..2], cb[..2], "snapshots 1 and 2 are the same");
    let c = compare_chains(&ca, &cb);
    assert_eq!(c.relation, ChainRelation::Differ);
    assert_eq!(c.first_diff.map(|x| x.0), Some(2));
    // addresses of every genome in the shared snapshots are the same under both tables
    let reg = |t: &Table, a: &str| {
        let g = t.accessions.iter().position(|x| x == a).unwrap();
        let ix = |x: &str| names.iter().position(|n| n == x).unwrap();
        render(
            t,
            &t.address_registered(g, |x| m[ix(a)][ix(&t.accessions[x])]),
        )
    };
    for a in names.iter().take(16) {
        assert_eq!(reg(&ok, a), reg(&bad, a), "address of {a} changed");
    }
}

#[test]
fn binary_search_finds_the_first_difference_in_at_most_one_plus_log2_comparisons() {
    // 1,000 injected differences in chains of 40 snapshots
    let mut r = Rng(5);
    let mk = |len: usize| -> Vec<(u32, String)> {
        (0..len)
            .map(|i| (i as u32 + 1, format!("{:064x}", i)))
            .collect()
    };
    for _ in 0..1000 {
        let len = 40;
        let a = mk(len);
        let k = r.below(len as u64) as usize;
        // a difference at k changes every later prefix hash (that is what a chain does)
        let b: Vec<(u32, String)> = a
            .iter()
            .enumerate()
            .map(|(i, x)| {
                if i >= k {
                    (x.0, format!("{:064x}", 1000 + i))
                } else {
                    x.clone()
                }
            })
            .collect();
        let c = compare_chains(&a, &b);
        assert_eq!(c.relation, ChainRelation::Differ);
        assert_eq!(c.first_diff.map(|x| x.0), Some(k));
        assert!(c.comparisons <= 1 + 6, "{} comparisons", c.comparisons);
    }
    // identical, behind, ahead, empty
    let a = mk(10);
    assert_eq!(compare_chains(&a, &a).relation, ChainRelation::Identical);
    assert_eq!(compare_chains(&a[..6], &a).relation, ChainRelation::ABehind);
    assert_eq!(compare_chains(&a, &a[..6]).relation, ChainRelation::BBehind);
    assert_eq!(compare_chains(&[], &a).relation, ChainRelation::ABehind);
    assert_eq!(compare_chains(&[], &[]).relation, ChainRelation::Identical);
}

#[test]
fn a_chain_covers_the_spec_version_and_every_accession() {
    let (names, m) = matrix();
    let t = build(&names, &m, genomes(&names, snap5));
    let id = table_id(&t, SPEC);
    assert_ne!(
        id,
        table_id(&t, "cast:1-dev.2"),
        "the spec version is in the chain"
    );
    let mut t2 = t.clone();
    t2.accessions[20].push('x');
    assert_ne!(id, table_id(&t2, SPEC), "an accession is in the chain");
    // version 3 hashes the table order: a swap inside a snapshot is another table
    let mut t3 = t.clone();
    t3.accessions.swap(1, 2);
    t3.meta.swap(1, 2);
    assert_ne!(
        id,
        table_id(&t3, SPEC),
        "v3: order inside a snapshot is in the id"
    );
    // versions 1 and 2 sorted the accessions of a snapshot: same id (their known gap)
    let (mut a2, mut b2) = (t.clone(), t3.clone());
    a2.chain_version = 2;
    b2.chain_version = 2;
    assert_eq!(table_id(&a2, SPEC), table_id(&b2, SPEC));
}

#[test]
fn tail_rebuild_equals_a_full_rebuild_byte_for_byte() {
    let (names, m) = matrix();
    let at: std::collections::BTreeMap<&str, usize> = names
        .iter()
        .enumerate()
        .map(|(i, a)| (a.as_str(), i))
        .collect();
    let full = build(&names, &m, genomes(&names, snap5));
    let want = table_text(&full, SPEC);
    for from in 1..=5u32 {
        let (rebuilt, kept) = rebuild_tail(&full, from, genomes(&names, snap5), MEDIAN, |a, b| {
            m[at[a]][at[b]]
        })
        .unwrap();
        assert_eq!(kept, ((from - 1) * 8) as usize);
        assert_eq!(table_text(&rebuilt, SPEC), want, "from snapshot {from}");
    }
    // a node that is behind (snapshots 1 to 3 only) appends 4 and 5 and gets the full table
    let behind = build(
        &names,
        &m,
        genomes(&names, snap5)
            .into_iter()
            .filter(|g| g.key.snapshot <= 3)
            .collect(),
    );
    let c = compare_chains(&chain(&behind, SPEC), &chain(&full, SPEC));
    assert_eq!(c.relation, ChainRelation::ABehind);
    let (caught_up, kept) = rebuild_tail(&behind, 4, genomes(&names, snap5), MEDIAN, |a, b| {
        m[at[a]][at[b]]
    })
    .unwrap();
    assert_eq!(kept, 24);
    assert_eq!(table_text(&caught_up, SPEC), want);
    // a different past is refused
    let mut moved = genomes(&names, snap5);
    moved[3].key.snapshot = 4;
    assert!(rebuild_tail(&full, 4, moved, MEDIAN, |a, b| m[at[a]][at[b]]).is_err());
}

#[test]
fn an_edited_table_file_fails_its_own_id() {
    let (names, m) = matrix();
    let t = build(&names, &m, genomes(&names, snap5));
    let text = table_text(&t, SPEC);
    assert!(read_table_text(&text).is_ok());
    let id = table_id(&t, SPEC);
    let e = read_table_text(&text.replacen(&id, &"0".repeat(64), 1)).unwrap_err();
    assert!(e.to_string().contains("table_id"), "{e}");
    // change a snapshot of one genome row (the id no longer matches the list)
    let row = format!("{}\t2\t", names[10]);
    let edited = text.replacen(&row, &format!("{}\t3\t", names[10]), 1);
    assert_ne!(edited, text);
    assert!(read_table_text(&edited).is_err());
}

#[test]
fn a_replaced_assembly_changes_the_id_but_not_the_addresses_and_verify_names_the_snapshot() {
    let (names, m) = matrix();
    let ok = build(&names, &m, genomes(&names, snap5));
    let mut gs = genomes(&names, snap5);
    gs[12].profile_hash = hash_of(12, 7); // genome 12 is in snapshot 2
    let rep = build(&names, &m, gs);
    assert_ne!(table_id(&ok, SPEC), table_id(&rep, SPEC));
    assert_eq!(ok.founders, rep.founders);
    assert_eq!(ok.primary, rep.primary);
    let c = compare_chains(&chain(&ok, SPEC), &chain(&rep, SPEC));
    assert_eq!(c.first_diff.map(|x| x.0), Some(1));
    // the version 1 chain of the same two tables cannot see it
    let (mut a, mut b) = (ok.clone(), rep.clone());
    a.chain_version = 1;
    b.chain_version = 1;
    assert_eq!(table_id(&a, SPEC), table_id(&b, SPEC));
    // a v1 id never equals a v2 id
    assert_ne!(table_id(&a, SPEC), table_id(&ok, SPEC));
    // a tail rebuild from snapshot 3 refuses a changed hash before it
    let mut gs2 = genomes(&names, snap5);
    gs2[12].profile_hash = hash_of(12, 7);
    let at: std::collections::BTreeMap<&str, usize> = names
        .iter()
        .enumerate()
        .map(|(i, a)| (a.as_str(), i))
        .collect();
    assert!(rebuild_tail(&ok, 3, gs2.clone(), MEDIAN, |x, y| m[at[x]][at[y]]).is_err());
    // from snapshot 2 on it rebuilds, and equals a full build of the replaced list
    let (t, kept) = rebuild_tail(&ok, 2, gs2, MEDIAN, |x, y| m[at[x]][at[y]]).unwrap();
    assert_eq!(kept, 8);
    assert_eq!(table_text(&t, SPEC), table_text(&rep, SPEC));
}

#[test]
fn a_version_1_table_file_is_still_read_and_written_unchanged() {
    let (names, m) = matrix();
    let t = build_v1(&names, &m, genomes(&names, snap5));
    let text = table_text(&t, SPEC);
    assert!(text.starts_with("#cast_cover_table\t1\n"));
    assert!(!text.contains("profile_hash"));
    let (back, spec) = read_table_text(&text).unwrap();
    assert_eq!(back.chain_version, 1);
    assert_eq!(back, t);
    assert_eq!(table_text(&back, &spec), text);
    // a version 2 file is still read and written unchanged
    let t_v2 = build_v2(&names, &m, genomes(&names, snap5));
    let v2 = table_text(&t_v2, SPEC);
    assert!(v2.starts_with("#cast_cover_table\t2\n"));
    let (back2, spec2) = read_table_text(&v2).unwrap();
    assert_eq!(back2.chain_version, 2);
    assert_eq!(back2, t_v2);
    assert_eq!(table_text(&back2, &spec2), v2);
    // and a version 3 file says so
    let v3 = table_text(&build(&names, &m, genomes(&names, snap5)), SPEC);
    assert!(v3.starts_with("#cast_cover_table\t3\n"));
    let (back3, _) = read_table_text(&v3).unwrap();
    assert_eq!(back3.chain_version, 3);
    let v2 = v3;
    assert!(v2.contains("accession\tsnapshot\tpublic_date\tprofile_hash\tstatus"));
    // a hash that is not 64 hex digits is refused
    let bad = v2.replacen(&hash_of(3, 0), "XYZ", 1);
    assert!(read_table_text(&bad).is_err());
    // tables of the two versions do not merge
    let t2 = build(&names, &m, genomes(&names, snap5));
    assert!(t.merge_append(&t2).is_err());
}

#[test]
fn the_rules_of_the_table_are_in_the_id() {
    let (names, m) = matrix();
    let at: std::collections::BTreeMap<&str, usize> = names
        .iter()
        .enumerate()
        .map(|(i, a)| (a.as_str(), i))
        .collect();
    let mk = |p: &Params| {
        build_ordered(
            "KPN",
            genomes(&names, snap5),
            MEDIAN,
            |a, b| m[at[a]][at[b]],
            p,
        )
        .unwrap()
    };
    let base = mk(&Params::default());
    let id = table_id(&base, SPEC);
    for p in [
        Params {
            delta: 2,
            ..Params::default()
        },
        Params {
            levels: vec![250],
            ..Params::default()
        },
        Params {
            refuse_mixed: false,
            ..Params::default()
        },
        Params {
            low_n_den: 3,
            ..Params::default()
        },
    ] {
        assert_ne!(id, table_id(&mk(&p), SPEC), "{p:?}");
    }
    // the same rules give the same id
    assert_eq!(id, table_id(&mk(&Params::default()), SPEC));
}

/// Review finding: the version 2 id did not cover the public date order inside a snapshot,
/// the refusal status or the species, so two tables with different regions and names could
/// share one id. Version 3 covers all three; the old versions keep their ids.
#[test]
fn version_3_ids_differ_when_only_date_order_refusal_or_species_differ() {
    let (names, m) = matrix();
    let base = genomes(&names, snap5);
    let ok = build(&names, &m, base.clone());
    let ok2 = build_v2(&names, &m, base.clone());

    // 1. the same accessions and hashes, two genomes of one snapshot with their dates swapped
    let mut gs = base.clone();
    let (d2, d3) = (gs[2].key.public_date.clone(), gs[3].key.public_date.clone());
    gs[2].key.public_date = d3;
    gs[3].key.public_date = d2;
    let swapped = build(&names, &m, gs.clone());
    assert_ne!(ok.accessions, swapped.accessions, "the table order moved");
    assert_ne!(
        table_id(&ok, SPEC),
        table_id(&swapped, SPEC),
        "v3 sees the date order"
    );
    assert_eq!(
        table_id(&ok2, SPEC),
        table_id(&build_v2(&names, &m, gs), SPEC),
        "v2 did not: the gap the review found"
    );

    // 1b. one public date edited without changing the order
    let mut gs = base.clone();
    gs[5].key.public_date = "2025-01-06x".into();
    assert_ne!(
        table_id(&ok, SPEC),
        table_id(&build(&names, &m, gs), SPEC),
        "the date text is in the id"
    );

    // 2. one genome refused for low n against registered
    let mut gs = base.clone();
    gs[5].n = 10;
    let refused = build(&names, &m, gs.clone());
    assert!(refused.meta[5].refused.is_some());
    assert_ne!(
        table_id(&ok, SPEC),
        table_id(&refused, SPEC),
        "v3 sees the refusal"
    );
    assert_eq!(
        table_id(&ok2, SPEC),
        table_id(&build_v2(&names, &m, gs), SPEC),
        "v2 did not"
    );
    // the mixture flag is a refusal too, and its reason is told apart from low n
    let mut gs = base.clone();
    gs[5].mixed = true;
    let mixed = build(&names, &m, gs);
    assert_ne!(table_id(&ok, SPEC), table_id(&mixed, SPEC));
    assert_ne!(table_id(&refused, SPEC), table_id(&mixed, SPEC));

    // 3. the species
    let mut other = ok.clone();
    other.species = "ECO".into();
    assert_ne!(
        table_id(&ok, SPEC),
        table_id(&other, SPEC),
        "v3 sees the species"
    );
    let (mut a, mut b) = (ok2.clone(), ok2.clone());
    a.species = "KPN".into();
    b.species = "ECO".into();
    assert_eq!(table_id(&a, SPEC), table_id(&b, SPEC), "v2 did not");

    // and the tail rebuild refuses a prefix whose refusal changed with the median n
    let at: std::collections::BTreeMap<&str, usize> = names
        .iter()
        .enumerate()
        .map(|(i, a)| (a.as_str(), i))
        .collect();
    let dist = |x: &str, y: &str| m[at[x]][at[y]];
    assert!(rebuild_tail(&ok, 3, base.clone(), MEDIAN * 100, dist).is_err());
    assert!(rebuild_tail(&ok, 3, base, MEDIAN, dist).is_ok());
}
