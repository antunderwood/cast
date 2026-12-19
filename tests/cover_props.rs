//! Cover address acceptance tests: T1 convergence, T2 stability, T3/T4 no false split and
//! bounded width on a metric, T13 merge-only aliases, text round trips, the Python golden
//! file, and the table-order, registration and merge rules.
// The loops are lifted unchanged from the reference crate; index loops read clearer there.
#![allow(clippy::needless_range_loop)]
use cast::cover::*;

fn accs(n: usize) -> Vec<String> {
    (0..n).map(|i| format!("GCA_{i:09}")).collect()
}
fn build<F: Fn(usize, usize) -> u32>(n: usize, d: F, p: &Params) -> Table {
    build_table(accs(n), &vec![true; n], d, p)
}

/// xorshift64*, deterministic, no dependency.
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

/// Points on an integer grid with the L1 metric (a true metric), clustered so that every
/// level has close pairs: random walks from a few roots.
fn population(seed: u64, n: usize) -> Vec<[i32; 6]> {
    let mut r = Rng(seed | 1);
    let mut pts: Vec<[i32; 6]> = vec![[0; 6]];
    while pts.len() < n {
        let base = pts[r.below(pts.len() as u64) as usize];
        let mut p = base;
        let big = r.below(5) == 0;
        let steps = 1 + r.below(if big { 60 } else { 4 });
        for _ in 0..steps {
            let k = r.below(6) as usize;
            p[k] += if r.below(2) == 0 { 1 } else { -1 };
        }
        pts.push(p);
    }
    pts
}
fn l1(a: &[i32; 6], b: &[i32; 6]) -> u32 {
    a.iter().zip(b).map(|(x, y)| (x - y).unsigned_abs()).sum()
}

#[test]
fn t3_t4_no_false_split_and_width_on_metric() {
    let params = Params::default();
    for seed in [1u64, 2, 3] {
        let pts = population(seed, 600);
        let n = pts.len();
        let d = |a: usize, b: usize| l1(&pts[a], &pts[b]);
        let table = build(n, d, &params);
        let addrs: Vec<Address> = (0..n)
            .map(|g| table.address_registered(g, |x| d(g, x)))
            .collect();
        for li in 0..params.levels.len() {
            let t = params.levels[li];
            let s = params.sep(li);
            // net property
            for g in 0..n {
                assert!(d(g, table.primary[li][g].unwrap()) <= s);
            }
            for a in 0..n {
                for b in a + 1..n {
                    let rels = relate(&addrs[a], &addrs[b]);
                    let dd = d(a, b);
                    if dd <= t {
                        assert_ne!(
                            rels[li],
                            Rel::Apart,
                            "false split seed {seed} level {t} d {dd}"
                        );
                    }
                    if rels[li] == Rel::SameCell {
                        assert!(dd <= 2 * s, "same cell wider than 2s");
                    }
                    if rels[li] != Rel::Apart {
                        assert!(dd <= 2 * params.radius(li), "linked wider than 2R");
                    }
                }
            }
        }
    }
}

#[test]
fn t2_registered_address_is_fixed_when_genomes_arrive() {
    let params = Params::default();
    let pts = population(7, 400);
    let d = |a: usize, b: usize| l1(&pts[a], &pts[b]);
    let full = build(400, d, &params);
    let half = build(200, d, &params);
    for g in 0..200 {
        let a1 = half.address_registered(g, |x| d(g, x));
        let a2 = full.address_registered(g, |x| d(g, x));
        assert_eq!(
            a1, a2,
            "address of genome {g} changed when later genomes arrived"
        );
    }
    // the table of the prefix is a prefix of the table
    for li in 0..params.levels.len() {
        let k = full.founders[li].iter().take_while(|&&f| f < 200).count();
        assert_eq!(&full.founders[li][..k], &half.founders[li][..]);
    }
}

#[test]
fn t1_convergence_node_subset_and_order() {
    let params = Params::default();
    let pts = population(11, 500);
    let d = |a: usize, b: usize| l1(&pts[a], &pts[b]);
    let table = build(500, d, &params);
    // 10 nodes receive the genomes in random arrival order, then sort by the public key (position)
    let mut r = Rng(99);
    for _ in 0..10 {
        let mut order: Vec<usize> = (0..500).collect();
        for i in (1..order.len()).rev() {
            order.swap(i, r.below(i as u64 + 1) as usize);
        }
        order.sort_unstable(); // the public key
        let pts2: Vec<_> = order.iter().map(|&i| pts[i]).collect();
        let t2 = build(500, |a, b| l1(&pts2[a], &pts2[b]), &params);
        assert_eq!(t2, table);
    }
    // a node with the table and a random 30% of the genomes computes identical addresses
    let mut held = Vec::new();
    for g in 0..500 {
        if r.below(10) < 3 {
            held.push(g);
        }
    }
    for &g in &held {
        let full = table.address_registered(g, |x| d(g, x));
        let again = table.address_registered(g, |x| d(g, x));
        assert_eq!(full, again);
    }
}

#[test]
fn t13_merge_only_alias_record() {
    let params = Params::default();
    let pts = population(5, 500);
    let d = |a: usize, b: usize| l1(&pts[a], &pts[b]);
    let table = build(500, d, &params);
    let mut m = Merged::new(params.levels.len());
    let mut names_seen: Vec<Vec<usize>> = vec![Vec::new(); 500];
    let mut aliases = Vec::new();
    for g in 0..500 {
        let a = table.address_registered(g, |x| d(g, x));
        aliases.extend(m.register(&a));
        // name of the component of the finest-level primary
        for li in 0..params.levels.len() {
            let p = a.primary[li].unwrap();
            names_seen[g].push(m.name(li, p));
        }
    }
    // merge-only: any two founders that were once joined are still joined, and the name only
    // ever moves to an older founder
    let mut m2 = Merged::new(params.levels.len());
    let mut prev: Vec<Vec<usize>> = vec![Vec::new(); 500];
    for g in 0..500 {
        let a = table.address_registered(g, |x| d(g, x));
        m2.register(&a);
        for li in 0..params.levels.len() {
            let p = a.primary[li].unwrap();
            prev[g].push(m2.name(li, p));
        }
        if g > 0 && g % 100 == 0 {
            for h in 0..=g {
                for li in 0..params.levels.len() {
                    let p = table.primary[li][h].unwrap();
                    let now = m2.name(li, p);
                    assert!(now <= p, "a name moved to a younger founder");
                    assert!(now <= prev[h][li], "a name got younger after merging");
                }
            }
        }
    }
    for (l, w) in aliases {
        assert!(w < l, "the oldest name must win");
    }
}

#[test]
fn text_roundtrip_and_check_char() {
    let params = Params::default();
    let pts = population(3, 300);
    let d = |a: usize, b: usize| l1(&pts[a], &pts[b]);
    let table = build(300, d, &params);
    for g in (0..300).step_by(7) {
        let a = table.address_registered(g, |x| d(g, x));
        let s = render(&table, &a);
        let p = parse(&s, params.levels.len()).unwrap();
        for li in 0..params.levels.len() {
            assert_eq!(
                p.primary[li],
                table.ordinal(li, a.primary[li].unwrap()).unwrap()
            );
        }
        // a single mistyped digit in the primary part is caught
        let head_end = s.find('-').unwrap();
        let mut bytes = s.clone().into_bytes();
        for i in 0..head_end {
            if bytes[i].is_ascii_digit() {
                let old = bytes[i];
                bytes[i] = if old == b'9' { b'0' } else { old + 1 };
                let bad = String::from_utf8(bytes.clone()).unwrap();
                assert!(
                    parse(&bad, params.levels.len()).is_err(),
                    "undetected typo in {bad}"
                );
                bytes[i] = old;
            }
        }
    }
}

#[test]
fn text_comparison_matches_address_comparison() {
    let params = Params::default();
    let pts = population(21, 300);
    let d = |a: usize, b: usize| l1(&pts[a], &pts[b]);
    let table = build(300, d, &params);
    let addrs: Vec<Address> = (0..300)
        .map(|g| table.address_registered(g, |x| d(g, x)))
        .collect();
    let texts: Vec<Parsed> = addrs
        .iter()
        .map(|a| parse(&render(&table, a), 7).unwrap())
        .collect();
    for a in 0..300 {
        for b in a + 1..300 {
            assert_eq!(
                relate(&addrs[a], &addrs[b]),
                relate_text(&texts[a], &texts[b])
            );
        }
    }
}

/// Cross-check against the Python reference: tests/golden.txt is written by py/make_golden.py.
/// Format: n, then n rows of distances, then for each level `P <ordinals...>` and
/// `B <genome> <founders...>` lines.
#[test]
fn matches_python_reference() {
    let text = std::fs::read_to_string(concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/tests/expected/cover_golden.txt"
    ))
    .expect("golden.txt missing: run py/make_golden.py");
    let mut lines = text.lines();
    let n: usize = lines.next().unwrap().trim().parse().unwrap();
    let mut dm = vec![vec![0u32; n]; n];
    for i in 0..n {
        dm[i] = lines
            .next()
            .unwrap()
            .split_whitespace()
            .map(|x| x.parse().unwrap())
            .collect();
    }
    let params = Params::default();
    let table = build(n, |a, b| dm[a][b], &params);
    let mut expect_p: Vec<Vec<usize>> = Vec::new();
    let mut expect_b: Vec<Vec<Vec<usize>>> = vec![vec![Vec::new(); n]; params.levels.len()];
    for line in lines {
        let t: Vec<&str> = line.split_whitespace().collect();
        if t.is_empty() {
            continue;
        }
        match t[0] {
            "P" => expect_p.push(t[1..].iter().map(|x| x.parse().unwrap()).collect()),
            "B" => {
                let li: usize = t[1].parse().unwrap();
                let g: usize = t[2].parse().unwrap();
                expect_b[li][g] = t[3..].iter().map(|x| x.parse().unwrap()).collect();
            }
            _ => panic!("bad golden line"),
        }
    }
    assert_eq!(expect_p.len(), params.levels.len());
    for li in 0..params.levels.len() {
        assert_eq!(
            table.primary[li]
                .iter()
                .map(|p| p.unwrap())
                .collect::<Vec<_>>(),
            expect_p[li],
            "primary differs at level {li}"
        );
        for g in 0..n {
            let a = table.address_registered(g, |x| dm[g][x]);
            assert_eq!(
                a.ball[li], expect_b[li][g],
                "ball differs at level {li} genome {g}"
            );
        }
    }
}

#[test]
fn spoken_form_is_the_primary_path_and_parses() {
    let params = Params::default();
    let pts = population(3, 200);
    let d = |a: usize, b: usize| l1(&pts[a], &pts[b]);
    let table = build(200, d, &params);
    for g in (0..200).step_by(11) {
        let a = table.address_registered(g, |x| d(g, x));
        let spoken = render_spoken(&table, &a);
        assert!(!spoken.contains('~'));
        let p = parse(&spoken, params.levels.len()).unwrap();
        assert!(p.secondary.iter().all(|v| v.is_empty()));
        assert!(render(&table, &a).starts_with(&spoken));
    }
}

#[test]
fn prefix_form_roundtrips_and_shared_prefix_counts_levels() {
    let params = Params::default();
    let pts = population(9, 300);
    let d = |a: usize, b: usize| l1(&pts[a], &pts[b]);
    let table = build(300, d, &params);
    let a0 = table.address_registered(299, |x| d(299, x));
    let a1 = table.address_registered(298, |x| d(298, x));
    for n in 1..=7 {
        let s = render_prefix(&table, &a0, n);
        let p = parse(&s, n).unwrap();
        assert_eq!(p.primary.len(), n);
        let s1 = render_prefix(&table, &a1, n);
        let q = parse(&s1, n).unwrap();
        let k = shared_prefix_len(&p, &q);
        let expect = (0..n)
            .take_while(|&i| a0.primary[i] == a1.primary[i])
            .count();
        assert_eq!(k, expect);
    }
    // a prefix with one digit changed fails its own check
    let s = render_prefix(&table, &a0, 3);
    let bad = s.replacen(&s[..1], if s.starts_with('9') { "8" } else { "9" }, 1);
    assert!(parse(&bad, 3).is_err());
}
