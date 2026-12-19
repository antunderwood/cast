//! Single-linkage cluster names with an append-only alias log (record 0022, draft).
//!
//! Real data: the 39 genome Klebsiella outbreak and the 300 genome C. jejuni matrices of
//! filtered d (public assemblies, accession order standing in for public order). Names are
//! exact over the edges given; these tests check the rules, not the completeness of edges.
// Index loops over a matrix read clearer than iterator chains here.
#![allow(clippy::needless_range_loop)]

use cast::cluster::*;
use cast::cover::*;
use std::collections::BTreeMap;
use std::fs;

const SPEC: &str = "cast:1-dev.1";
const MEDIAN: u64 = 1000;
const LEVELS: [u32; 4] = [50, 25, 10, 5];

fn matrix(name: &str) -> (Vec<String>, Vec<Vec<u32>>) {
    let p = format!("{}/tests/expected/{name}", env!("CARGO_MANIFEST_DIR"));
    read_matrix(&fs::read_to_string(p).unwrap()).unwrap()
}

fn genomes(names: &[String], per_snapshot: usize) -> Vec<GenomeIn> {
    names
        .iter()
        .enumerate()
        .map(|(i, a)| GenomeIn {
            key: GenomeKey {
                snapshot: (i / per_snapshot + 1) as u32,
                public_date: format!("2025-{:02}-{:02}", 1 + (i / per_snapshot) % 12, 1 + i % 28),
                accession: a.clone(),
            },
            n: MEDIAN,
            mixed: false,
            profile_hash: NO_HASH.into(),
        })
        .collect()
}

/// A table with the t250 founder level only (the region), as the recommended design pins.
fn table(names: &[String], m: &[Vec<u32>], gs: Vec<GenomeIn>) -> Table {
    let at: BTreeMap<&str, usize> = names
        .iter()
        .enumerate()
        .map(|(i, a)| (a.as_str(), i))
        .collect();
    let params = Params {
        levels: vec![250],
        ..Params::default()
    };
    build_ordered("TST", gs, MEDIAN, |a, b| m[at[a]][at[b]], &params).unwrap()
}

fn names_of(t: &Table, names: &[String], m: &[Vec<u32>]) -> Names {
    let at: BTreeMap<&str, usize> = names
        .iter()
        .enumerate()
        .map(|(i, a)| (a.as_str(), i))
        .collect();
    cluster_table(t, &LEVELS, |a, b| m[at[a]][at[b]])
}

/// Components of "d at most t" by an independent union-find over every pair.
fn components(t: &Table, names: &[String], m: &[Vec<u32>], th: u32) -> BTreeMap<String, String> {
    let at: BTreeMap<&str, usize> = names
        .iter()
        .enumerate()
        .map(|(i, a)| (a.as_str(), i))
        .collect();
    let live: Vec<&str> = t
        .accessions
        .iter()
        .enumerate()
        .filter(|(g, _)| t.meta[*g].refused.is_none())
        .map(|(_, a)| a.as_str())
        .collect();
    let mut p: Vec<usize> = (0..live.len()).collect();
    fn find(p: &mut [usize], x: usize) -> usize {
        let mut r = x;
        while p[r] != r {
            r = p[r];
        }
        let mut c = x;
        while p[c] != r {
            let n = p[c];
            p[c] = r;
            c = n;
        }
        r
    }
    for i in 0..live.len() {
        for j in 0..i {
            if m[at[live[i]]][at[live[j]]] <= th {
                let (a, b) = (find(&mut p, i), find(&mut p, j));
                if a != b {
                    p[a.max(b)] = a.min(b); // the earlier position is the root
                }
            }
        }
    }
    // the root is the earliest member in table order
    (0..live.len())
        .map(|i| {
            let r = find(&mut p, i);
            (live[i].to_string(), live[r].to_string())
        })
        .collect()
}

#[test]
fn names_are_the_components_named_by_the_earliest_member_on_real_data() {
    for (file, per) in [
        ("cover_kleb39_matrix.tsv", 8),
        ("cover_cj300_matrix.tsv", 50),
    ] {
        let (names, m) = matrix(file);
        let t = table(&names, &m, genomes(&names, per));
        let n = names_of(&t, &names, &m);
        for (li, &th) in LEVELS.iter().enumerate() {
            let want = components(&t, &names, &m, th);
            for a in &t.accessions {
                assert_eq!(n.name_of(li, a), Some(want[a].as_str()), "{file} t{th} {a}");
            }
        }
    }
}

#[test]
fn no_close_pair_is_split_at_any_named_level_on_real_data() {
    // the cover address splits 1, 3, 7 and 5 close pairs of jejuni at t50, t25, t5, t2;
    // single linkage splits none, by construction, and this checks the code does
    let (names, m) = matrix("cover_cj300_matrix.tsv");
    let t = table(&names, &m, genomes(&names, 50));
    let n = names_of(&t, &names, &m);
    for (li, &th) in LEVELS.iter().enumerate() {
        for a in 0..names.len() {
            for b in 0..a {
                if m[a][b] <= th {
                    assert_eq!(
                        n.name_of(li, &names[a]),
                        n.name_of(li, &names[b]),
                        "split pair at t{th}"
                    );
                }
            }
        }
    }
}

#[test]
fn cluster_widths_on_real_jejuni_are_the_published_floor() {
    // widest pair in a single-linkage cluster, C. jejuni 300: t50 170, t25 118, t10 29, t5 15
    // (labels synthesis, section 2.1)
    let (names, m) = matrix("cover_cj300_matrix.tsv");
    let t = table(&names, &m, genomes(&names, 50));
    let n = names_of(&t, &names, &m);
    let want = [170u32, 118, 29, 15];
    for (li, &w) in want.iter().enumerate() {
        let mut widest = 0;
        for a in 0..names.len() {
            for b in 0..a {
                if n.name_of(li, &names[a]) == n.name_of(li, &names[b]) {
                    widest = widest.max(m[a][b]);
                }
            }
        }
        assert_eq!(
            widest, w,
            "t{}: measured on real d, single linkage chains",
            LEVELS[li]
        );
    }
}

#[test]
fn a_new_genome_never_takes_an_existing_name_and_names_change_only_through_the_log() {
    let (names, m) = matrix("cover_cj300_matrix.tsv");
    let gs = genomes(&names, 50);
    let t = table(&names, &m, gs);
    let at: BTreeMap<&str, usize> = names
        .iter()
        .enumerate()
        .map(|(i, a)| (a.as_str(), i))
        .collect();
    let mut n = Names::new(&LEVELS, &t);
    let mut prev: BTreeMap<(usize, String), String> = BTreeMap::new();
    let mut seen_rows = 0;
    for a in &t.accessions {
        n.add(a, "2025-01-01", |o| m[at[a.as_str()]][at[o]])
            .unwrap();
        // names of earlier members: unchanged, or resolved forward through the new rows
        for ((li, member), old) in &prev {
            let now = n.name_of(*li, member).unwrap().to_string();
            if &now != old {
                assert_eq!(
                    resolve(&n.log, LEVELS[*li], old),
                    now,
                    "{member} t{}",
                    LEVELS[*li]
                );
            }
        }
        seen_rows = n.log.len();
        for li in 0..LEVELS.len() {
            prev.insert((li, a.clone()), n.name_of(li, a).unwrap().to_string());
            // the new member's name is an earlier or equal member, never a name given to a later one
            let name = n.name_of(li, a).unwrap();
            assert!(
                t.accessions.iter().position(|x| x == name)
                    <= t.accessions.iter().position(|x| x == a)
            );
        }
    }
    assert!(seen_rows > 0, "jejuni merges clusters as it grows");
    // every name ever held resolves to the final name of its cluster: 100%
    for row in &n.log {
        let li = LEVELS.iter().position(|&t| t == row.level).unwrap();
        let fin = resolve(&n.log, row.level, &row.old);
        assert!(
            !n.members_of(li, &fin).is_empty(),
            "{} is not a live name",
            fin
        );
    }
    // the log passes its own check against the table's order
    check_log(&t, &n.log).unwrap();
}

#[test]
fn the_log_only_grows_when_the_table_grows_and_input_order_is_irrelevant() {
    let (names, m) = matrix("cover_cj300_matrix.tsv");
    let full = table(&names, &m, genomes(&names, 50));
    let a = names_of(&full, &names, &m);
    // the first three snapshots only
    let part: Vec<GenomeIn> = genomes(&names, 50)
        .into_iter()
        .filter(|g| g.key.snapshot <= 3)
        .collect();
    let tp = table(&names, &m, part);
    let b = names_of(&tp, &names, &m);
    assert!(
        is_extension(&b.log, &a.log),
        "the log of the prefix is a prefix of the full log"
    );
    assert!(b.log.len() < a.log.len());
    // shuffling the genome list changes nothing: the table order is by key
    let mut gs = genomes(&names, 50);
    gs.reverse();
    let t2 = table(&names, &m, gs);
    assert_eq!(table_text(&t2, SPEC), table_text(&full, SPEC));
    let c = names_of(&t2, &names, &m);
    assert_eq!(c.log, a.log);
}

#[test]
fn refused_genomes_are_not_members_and_never_bridge() {
    // a chain a - x - b with d(a,x) = d(x,b) = 4 and d(a,b) = 8 at t5: x bridges a and b,
    // unless x is refused (low n), then a and b stay apart
    let names: Vec<String> = ["GCA_1", "GCA_2", "GCA_3"]
        .iter()
        .map(|s| s.to_string())
        .collect();
    let m = vec![vec![0, 4, 8], vec![4, 0, 4], vec![8, 4, 0]];
    let mut gs = genomes(&names, 1);
    let t = table(&names, &m, gs.clone());
    let n = names_of(&t, &names, &m);
    // order by key: GCA_1, GCA_2, GCA_3 in snapshots 1, 2, 3; one cluster at t5
    assert_eq!(n.name_of(3, "GCA_3"), Some("GCA_1"));
    gs[1].n = 10; // GCA_2 refused for low n
    let t = table(&names, &m, gs);
    let n = names_of(&t, &names, &m);
    assert_eq!(n.name_of(3, "GCA_2"), None);
    assert_eq!(n.name_of(3, "GCA_1"), Some("GCA_1"));
    assert_eq!(n.name_of(3, "GCA_3"), Some("GCA_3"));
    assert!(n.log.is_empty());
}

#[test]
fn provisional_keys_sort_last_join_public_clusters_and_deposit_with_an_alias() {
    let names: Vec<String> = ["GCA_1", "GCA_2", "GCA_3", "GCA_4"]
        .iter()
        .map(|s| s.to_string())
        .collect();
    // two public clusters at t5 (GCA_1, GCA_2 at d 20), GCA_3 near GCA_1, GCA_4 deposited later
    let m = vec![
        vec![0, 20, 3, 30],
        vec![20, 0, 25, 30],
        vec![3, 25, 0, 30],
        vec![30, 30, 30, 0],
    ];
    let t = table(&names, &m, genomes(&names, 1));
    let at: BTreeMap<&str, usize> = names
        .iter()
        .enumerate()
        .map(|(i, a)| (a.as_str(), i))
        .collect();
    let mut n = Names::new(&[5], &t);
    for a in ["GCA_1", "GCA_2", "GCA_3"] {
        n.add(a, "2025-01-01", |o| m[at[a]][at[o]]).unwrap();
    }
    assert_eq!(n.name_of(0, "GCA_3"), Some("GCA_1"));
    assert_eq!(n.cluster_count(0), 2);
    // a private isolate near GCA_2 takes the public name, not its own
    n.add(
        "~LAB-7",
        "2025-02-01",
        |o| if o == "GCA_2" { 4 } else { 40 },
    )
    .unwrap();
    assert_eq!(n.name_of(0, "~LAB-7"), Some("GCA_2"));
    // a private isolate with no neighbour is named by its own key
    n.add("~LAB-9", "2025-02-02", |_| 99).unwrap();
    assert_eq!(n.name_of(0, "~LAB-9"), Some("~LAB-9"));
    // a private isolate that bridges the two public clusters: the registered name wins,
    // the later public name becomes an alias, the bridge is the provisional key
    n.add("~LAB-3", "2025-03-01", |o| {
        if o == "GCA_1" || o == "GCA_2" {
            5
        } else {
            60
        }
    })
    .unwrap();
    assert_eq!(n.name_of(0, "GCA_2"), Some("GCA_1"));
    let row = n.log.last().unwrap();
    assert_eq!(
        (row.old.as_str(), row.new.as_str(), row.bridge.as_str()),
        ("GCA_2", "GCA_1", "~LAB-3")
    );
    assert_eq!(resolve(&n.log, 5, "GCA_2"), "GCA_1");
    // two provisional keys only: the smallest key names the cluster; depositing the one that
    // is not the name, into a cluster that has a registered member, changes no name
    n.add(
        "~LAB-5",
        "2025-03-02",
        |o| if o == "~LAB-9" { 2 } else { 90 },
    )
    .unwrap();
    assert_eq!(n.name_of(0, "~LAB-5"), Some("~LAB-5"));
    // GCA_4 is the deposit of ~LAB-5: its cluster held only provisional keys, so it is renamed
    let before = n.log.len();
    n.deposit("~LAB-5", "GCA_4", "2025-04-01").unwrap();
    assert_eq!(n.name_of(0, "GCA_4"), Some("GCA_4"));
    assert_eq!(n.name_of(0, "~LAB-9"), Some("GCA_4"));
    assert_eq!(n.log.len(), before + 1);
    assert_eq!(resolve(&n.log, 5, "~LAB-5"), "GCA_4");
    // ~LAB-9 was already an alias of ~LAB-5 (the smaller key), so it resolves forward twice
    assert_eq!(resolve(&n.log, 5, "~LAB-9"), "GCA_4");
    // errors
    assert!(n.deposit("GCA_1", "GCA_3", "x").is_err());
    assert!(n.add("GCA_1", "x", |_| 0).is_err());
    assert!(n.add("plain", "x", |_| 0).is_err());
    check_log(&t, &n.log).unwrap();
}

#[test]
fn the_head_covers_table_and_log_and_the_log_file_refuses_edits() {
    let (names, m) = matrix("cover_kleb39_matrix.tsv");
    let t = table(&names, &m, genomes(&names, 8));
    let n = names_of(&t, &names, &m);
    let id = table_id(&t, SPEC);
    let h = head(&id, &n.log);
    assert_eq!(h, head(&id, &n.log));
    // a different table, or one more row, or a reordered row, changes the head
    assert_ne!(h, head(&"0".repeat(64), &n.log));
    let mut more = n.log.clone();
    more.push(Alias {
        level: 5,
        old: "b".into(),
        new: "a".into(),
        date: "2025-01-01".into(),
        bridge: "c".into(),
    });
    assert_ne!(h, head(&id, &more));
    // the log file round-trips and checks its own head
    let text = log_text(&n.log, SPEC, &id);
    let (rows, spec, tid) = read_log_text(&text).unwrap();
    assert_eq!(
        (rows.as_slice(), spec.as_str(), tid.as_str()),
        (n.log.as_slice(), SPEC, id.as_str())
    );
    assert_eq!(log_text(&rows, &spec, &tid), text);
    if n.log.len() >= 2 {
        // swap two rows: refused
        let mut lines: Vec<&str> = text.lines().collect();
        let k = lines
            .iter()
            .position(|l| *l == "level\told\tnew\tdate\tbridge")
            .unwrap()
            + 1;
        lines.swap(k, k + 1);
        assert!(read_log_text(&lines.join("\n")).is_err());
        // drop a row: refused
        let dropped: Vec<&str> = lines
            .iter()
            .enumerate()
            .filter(|(i, _)| *i != k)
            .map(|(_, l)| *l)
            .collect();
        assert!(read_log_text(&dropped.join("\n")).is_err());
    }
    // a log row whose new name does not rank before the old one is refused against the table
    let bad = vec![Alias {
        level: 5,
        old: names[0].clone(),
        new: names[1].clone(),
        date: "d".into(),
        bridge: "b".into(),
    }];
    assert!(check_log(&t, &bad).is_err());
}

#[test]
fn region_candidates_give_the_all_pairs_names_on_real_data_and_skip_pairs() {
    // SYNTHESIS section 11: edges come from exact d to earlier genomes whose t250 primary is
    // in the new genome's t250 ball, no signature index. Measured against all pairs.
    for (file, per) in [
        ("cover_kleb39_matrix.tsv", 8),
        ("cover_cj300_matrix.tsv", 50),
    ] {
        let (names, m) = matrix(file);
        let t = table(&names, &m, genomes(&names, per));
        let at: BTreeMap<&str, usize> = names
            .iter()
            .enumerate()
            .map(|(i, a)| (a.as_str(), i))
            .collect();
        let full = names_of(&t, &names, &m);
        let (n, cost) = cluster_table_by_region(&t, &LEVELS, |a, b| m[at[a]][at[b]]);
        eprintln!("{file}: {cost:?}");
        let mut differ = 0;
        for li in 0..LEVELS.len() {
            for a in &t.accessions {
                if n.name_of(li, a) != full.name_of(li, a) {
                    differ += 1;
                }
            }
        }
        eprintln!("{file}: genomes with another name than all pairs: {differ}");
        assert_eq!(differ, 0, "{file}");
        // pinned counts: exact distances skipped because the region is not in the ball
        let want = if file.contains("kleb") {
            (0, 741)
        } else {
            (36208, 44850)
        };
        assert_eq!((cost.skipped, cost.all_pairs), want, "{file}");
    }
}

fn al(level: u32, old: &str, new: &str, bridge: &str) -> Alias {
    Alias {
        level,
        old: old.into(),
        new: new.into(),
        date: "2025-01-01".into(),
        bridge: bridge.into(),
    }
}

/// Review findings on the log: fields hashed without separators, no cycle guard, no check of
/// the bridge, the level or a second alias of one name, a deposit that is not the latest.
#[test]
fn the_log_hashes_fields_not_a_tab_joined_row_and_refuses_bad_rows() {
    // a tab inside a field: version 1 hashed two different rows alike, version 2 does not
    let a = [al(5, "x\ty", "z", "b")];
    let b = [al(5, "x", "y\tz", "b")];
    assert_eq!(
        log_chain_v(&a, 1),
        log_chain_v(&b, 1),
        "the old gap, kept for old files"
    );
    assert_ne!(log_chain_v(&a, 2), log_chain_v(&b, 2));
    assert_ne!(head("id", &a), head("id", &b));
    // names with a tab or a line break are refused when they are made
    let names: Vec<String> = ["GCA_1", "GCA_2"].iter().map(|s| s.to_string()).collect();
    let m = vec![vec![0, 1], vec![1, 0]];
    let t = table(&names, &m, genomes(&names, 1));
    let mut n = Names::new(&[5], &t);
    assert!(n.add("~a\tb", "x", |_| 9).is_err());
    assert!(n.add("~a\nb", "x", |_| 9).is_err());
    assert!(n.add("~ab", "2025\t01", |_| 9).is_err());
    assert!(check_rows(&[al(5, "GCA_2", "GCA_1", "a b")]).is_err());

    // a log file of version 1 is still read, and its own head is checked as version 1
    let good = vec![al(5, "GCA_2", "GCA_1", "GCA_2")];
    let id = table_id(&t, SPEC);
    let v2 = log_text(&good, SPEC, &id);
    assert!(v2.starts_with("#cast_cover_log\t2\n"));
    let v1 = v2
        .replacen("#cast_cover_log\t2", "#cast_cover_log\t1", 1)
        .replace(&head(&id, &good), &head_v(&id, &good, 1));
    assert_eq!(read_log_text(&v1).unwrap().0, good);
    assert!(
        read_log_text(&v2.replacen("log\t2", "log\t1", 1)).is_err(),
        "head is of the other version"
    );
    assert!(
        read_log_text(&v2.replace("rows\t1", "rows\t1\nrows\t1")).is_err(),
        "a key given twice"
    );

    // rows that read_log_text refuses even with a correct head
    let bad: Vec<(&str, Vec<Alias>)> = vec![
        (
            "a level that is not named",
            vec![al(7, "GCA_2", "GCA_1", "GCA_2")],
        ),
        (
            "a name aliased to itself",
            vec![al(5, "GCA_2", "GCA_2", "GCA_2")],
        ),
        (
            "one old name aliased twice at a level",
            vec![
                al(5, "GCA_2", "GCA_1", "GCA_2"),
                al(5, "GCA_2", "~LAB-1", "GCA_2"),
            ],
        ),
        (
            "a cycle",
            vec![
                al(5, "A", "B", "A"),
                al(5, "B", "C", "A"),
                al(5, "C", "A", "A"),
            ],
        ),
    ];
    for (why, rows) in bad {
        let text = log_text(&rows, SPEC, &id);
        assert!(read_log_text(&text).is_err(), "{why} was read");
    }
    // the same old name at two different levels is fine
    check_rows(&[
        al(5, "GCA_2", "GCA_1", "GCA_2"),
        al(10, "GCA_2", "GCA_1", "GCA_2"),
    ])
    .unwrap();

    // resolve stops at a cycle instead of looping, and try_resolve says so
    let cyc = vec![al(5, "A", "B", "A"), al(5, "B", "A", "A")];
    assert_eq!(resolve(&cyc, 5, "A"), "A");
    assert!(try_resolve(&cyc, 5, "A").is_err());
    assert_eq!(try_resolve(&good, 5, "GCA_2"), Ok("GCA_1".to_string()));

    // check_log: a bridge that is neither a genome of the table nor a provisional key, or
    // that the table refused, and a level outside the named ones
    assert!(check_log(&t, &[al(5, "GCA_2", "GCA_1", "GCA_nope")]).is_err());
    check_log(&t, &[al(5, "GCA_2", "GCA_1", "~LAB-3")]).unwrap();
    check_log(&t, &good).unwrap();
    assert!(check_log(&t, &[al(3, "GCA_2", "GCA_1", "GCA_2")]).is_err());
    let mut gs = genomes(&names, 1);
    gs[1].n = 10;
    let at: BTreeMap<&str, usize> = names
        .iter()
        .enumerate()
        .map(|(i, a)| (a.as_str(), i))
        .collect();
    let tr = build_ordered(
        "TST",
        gs,
        MEDIAN,
        |a, b| m[at[a]][at[b]],
        &Params {
            levels: vec![250],
            ..Params::default()
        },
    )
    .unwrap();
    assert!(tr.meta[1].refused.is_some());
    assert!(
        check_log(&tr, &[al(5, "~LAB-1", "GCA_1", "GCA_2")]).is_err(),
        "refused bridge"
    );
}

#[test]
fn a_deposit_must_be_later_than_every_registered_member() {
    let names: Vec<String> = ["GCA_1", "GCA_2", "GCA_3"]
        .iter()
        .map(|s| s.to_string())
        .collect();
    let m = vec![vec![0, 90, 90], vec![90, 0, 90], vec![90, 90, 0]];
    let t = table(&names, &m, genomes(&names, 1));
    let mut n = Names::new(&[5], &t);
    n.add("GCA_3", "x", |_| 90).unwrap(); // a registered member at the end of the table order
    n.add("~LAB-1", "x", |_| 90).unwrap();
    // GCA_2 is earlier than the member GCA_3: its name could outrank a name already in use
    assert!(matches!(
        n.deposit("~LAB-1", "GCA_2", "x"),
        Err(ClusterError::NotLater { .. })
    ));
    assert_eq!(n.name_of(0, "~LAB-1"), Some("~LAB-1"), "nothing changed");
    // a deposit at the end is fine
    let mut n = Names::new(&[5], &t);
    n.add("GCA_1", "x", |_| 90).unwrap();
    n.add("~LAB-1", "x", |_| 90).unwrap();
    n.deposit("~LAB-1", "GCA_3", "x").unwrap();
}

#[test]
fn region_candidates_compute_each_exact_distance_once() {
    let (names, m) = matrix("cover_cj300_matrix.tsv");
    let t = table(&names, &m, genomes(&names, 50));
    let at: BTreeMap<&str, usize> = names
        .iter()
        .enumerate()
        .map(|(i, a)| (a.as_str(), i))
        .collect();
    let calls = std::cell::Cell::new(0u64);
    let seen = std::cell::RefCell::new(std::collections::BTreeSet::new());
    let (_, cost) = cluster_table_by_region(&t, &LEVELS, |a, b| {
        calls.set(calls.get() + 1);
        seen.borrow_mut().insert((a.to_string(), b.to_string()));
        m[at[a]][at[b]]
    });
    assert_eq!(
        calls.get(),
        seen.borrow().len() as u64,
        "a distance was asked twice"
    );
    assert_eq!(calls.get(), cost.computed, "the cost counts the calls");
}
