//! Sites: strand, filters, window accounting and no imputed bases (ticket 3, #13).
//!
//! Spec issue #7 rules 4, 8, 9 and 12, and the flank rule decided on 2026-12-07
//! (comment on #13): a window with exactly one ambiguous base in its flanks counts
//! as a copy under every identifier it could spell, so one N in one repeat copy
//! never makes the other copy look single-copy.
//!
//! Independent checks: hand counts on a small repeat genome (below) and a
//! brute-force string method (`reference_sites`, in this file) that shares no
//! code with the crate. The ticket 1 hand table is checked in tests/feedback_m1.rs.
//!
//! Run: cargo test --test prop_site

use proptest::prelude::*;
use std::collections::{BTreeMap, BTreeSet};

const K: usize = 31;
const F: usize = 15;

fn sites(contigs: &[&str], k: usize) -> BTreeSet<(u64, u8)> {
    let seqs: Vec<Vec<u8>> = contigs.iter().map(|s| s.as_bytes().to_vec()).collect();
    let (p, _) = cast::profile_assembly(&seqs, k).unwrap();
    p.sites().iter().map(|s| (s.id, s.allele)).collect()
}

fn counts(contigs: &[&str], k: usize) -> cast::WindowCounts {
    let seqs: Vec<Vec<u8>> = contigs.iter().map(|s| s.as_bytes().to_vec()).collect();
    cast::profile_assembly(&seqs, k).unwrap().1
}

// ---------------------------------------------------------------- hand vectors

/// 200 bp, seeded random (Python random.Random(20261209)). The 61 bp at offsets
/// 20 to 80 are copied to offsets 120 to 180. Offset 130 (repeat offset 10) is G.
const REPEAT: &str = "GGTGGACCCCCCGCTAGTTGTGCTCTAACTGAACAACGCGAGTCCTGACGTCACGGTCGCGTGGAGAGACCCCTACTATTCAGCGTAGGTTTCATAGATTTGAACAACCGGCCATATAAATGCTCTAACTGAACAACGCGAGTCCTGACGTCACGGTCGCGTGGAGAGACCCCTACTATTCGAGGGGGCGCTAAGGCGAC";

fn with(seq: &str, at: usize, s: &str) -> String {
    format!("{}{}{}", &seq[..at], s, &seq[at + s.len()..])
}

#[test]
fn repeat_genome_hand_count() {
    // 170 windows. Each copy has 61 - 30 = 31 windows wholly inside the repeat,
    // all removed as not single-copy: 170 - 62 = 108 sites.
    assert_eq!(&REPEAT[20..81], &REPEAT[120..181]);
    let c = counts(&[REPEAT], K);
    assert_eq!(
        (c.windows, c.removed_not_single_copy, c.sites),
        (170, 62, 108)
    );
}

#[test]
fn one_n_in_a_repeat_flank_lets_no_paralog_in() {
    // N at offset 130 is held by the windows centred 115 to 145 (31 windows).
    // Centres 115 to 134 were sites and are lost (20). Centres 135 to 145 lie
    // wholly in copy 2 with the N in a flank; counted under all 4 spellings, they
    // still pair with copy 1 (centres 35 to 45), so copy 1 gains no site.
    // Expected: 108 - 20 = 88 sites, every one of them already a site before.
    // Without the flank rule the count is 99: 11 paralog sites of copy 1.
    let before = sites(&[REPEAT], K);
    for code in ["N", "R", "n"] {
        let seq = with(REPEAT, 130, code);
        let after = sites(&[seq.as_str()], K);
        assert_eq!(after.len(), 88, "{code} at offset 130");
        assert!(after.is_subset(&before), "{code}: a site was gained");
        let c = counts(&[seq.as_str()], K);
        assert_eq!(c.removed_non_acgt, 31, "{code}");
        assert_eq!(c.removed_not_single_copy, 31 + 20, "{code}");
    }
}

#[test]
fn any_single_odd_character_is_spelled_all_four_ways() {
    // Y (C or T) at offset 130, where both copies read G. The code is not trusted:
    // if the assembler is wrong, G is the true base and copy 2 still pairs with
    // copy 1. So Y, a gap and U give the same 88 sites as N (decision of
    // 2026-12-07 on #13).
    for code in ["Y", "-", "U", "*"] {
        let seq = with(REPEAT, 130, code);
        assert_eq!(sites(&[seq.as_str()], K).len(), 88, "{code} at offset 130");
    }
}

#[test]
fn two_ambiguous_bases_are_a_stated_limit() {
    // NN at offsets 130 and 131. Windows centred 135 to 145 hold both and are
    // not expanded, so copy 1 centres 35 to 45 become single-copy (11 sites).
    // Centre 146 holds only offset 131 and is expanded. Lost: 20 (centres 115
    // to 134), the same as for one N. 108 - 20 + 11 = 99.
    let seq = with(REPEAT, 130, "NN");
    assert_eq!(sites(&[seq.as_str()], K).len(), 99);
}

// ---------------------------------------------------------------- brute force

fn rc(s: &[u8]) -> Vec<u8> {
    s.iter()
        .rev()
        .map(|b| match b {
            b'A' => b'T',
            b'C' => b'G',
            b'G' => b'C',
            b'T' => b'A',
            _ => b'N',
        })
        .collect()
}

fn to_int(s: &[u8]) -> u64 {
    s.iter().fold(0, |v, b| {
        (v << 2) | b"ACGT".iter().position(|x| x == b).unwrap() as u64
    })
}

/// Sites by brute force over strings: no rolling values, no bit tricks beyond the
/// final base-4 number.
fn reference_sites(contigs: &[String], k: usize) -> BTreeSet<(u64, u8)> {
    let f = (k - 1) / 2;
    let mut copies: BTreeMap<u64, Vec<Option<u8>>> = BTreeMap::new();
    for contig in contigs {
        let s = contig.to_ascii_uppercase().into_bytes();
        if s.len() < k {
            continue;
        }
        for i in 0..=s.len() - k {
            let w = &s[i..i + k];
            let flanks: Vec<u8> = [&w[..f], &w[f + 1..]].concat();
            let mid = w[f];
            let bad: Vec<usize> = (0..flanks.len())
                .filter(|&j| !b"ACGT".contains(&flanks[j]))
                .collect();
            let spellings: Vec<Vec<u8>> = match bad.len() {
                0 => vec![flanks.clone()],
                1 => b"ACGT"
                    .iter()
                    .map(|&b| {
                        let mut x = flanks.clone();
                        x[bad[0]] = b;
                        x
                    })
                    .collect(),
                _ => vec![],
            };
            for sp in spellings {
                let (l, r) = sp.split_at(f);
                let fwd = [l, r].concat();
                let rev = [rc(r), rc(l)].concat();
                if fwd == rev {
                    continue;
                }
                let allele = if bad.is_empty() && b"ACGT".contains(&mid) {
                    Some(if fwd < rev { mid } else { rc(&[mid])[0] })
                } else {
                    None
                };
                copies
                    .entry(to_int(fwd.min(rev).as_slice()))
                    .or_default()
                    .push(allele);
            }
        }
    }
    copies
        .into_iter()
        .filter_map(|(id, v)| match v[..] {
            [Some(a)] => Some((id, a)),
            _ => None,
        })
        .collect()
}

// ---------------------------------------------------------------- random genomes

/// Random genomes with a planted repeat (exact, or with one differing base at a
/// random offset; forward or reverse-complemented; one N, R or Y inside the
/// copy), and a few more ambiguous, lowercase or gap characters anywhere.
fn genome() -> impl Strategy<Value = Vec<String>> {
    let contig = (
        proptest::collection::vec(prop::sample::select(b"ACGT".to_vec()), 60..400),
        proptest::collection::vec(
            (
                any::<prop::sample::Index>(),
                prop::sample::select(b"NRYSWKMBDHVnac-".to_vec()),
            ),
            0..4,
        ),
    );
    (
        proptest::collection::vec(contig, 1..4),
        any::<prop::sample::Index>(),
        any::<prop::sample::Index>(),
        20usize..90,
        any::<bool>(),
        any::<bool>(),
        any::<prop::sample::Index>(),
        any::<prop::sample::Index>(),
        prop::sample::select(b"NRY".to_vec()),
    )
        .prop_map(|(contigs, src, dst, len, mutate, flip, mis, mark, code)| {
            let mut seqs: Vec<Vec<u8>> = contigs.iter().map(|(s, _)| s.clone()).collect();
            // Plant a repeat from contig 0 into the last contig.
            let a = &seqs[0];
            if a.len() > len {
                let start = src.index(a.len() - len);
                let mut rep = a[start..start + len].to_vec();
                if mutate {
                    let m = mis.index(len);
                    rep[m] = if rep[m] == b'A' { b'C' } else { b'A' };
                }
                if flip {
                    rep = rep
                        .iter()
                        .rev()
                        .map(|&b| match b {
                            b'A' => b'T',
                            b'C' => b'G',
                            b'G' => b'C',
                            _ => b'A',
                        })
                        .collect();
                }
                // One ambiguous base inside the planted copy; with `mutate` it
                // sometimes sits on the differing base.
                rep[mark.index(len)] = code;
                let last = seqs.len() - 1;
                let b = &mut seqs[last];
                if b.len() > len {
                    let at = dst.index(b.len() - len);
                    b[at..at + len].copy_from_slice(&rep);
                }
            }
            for (seq, (_, marks)) in seqs.iter_mut().zip(&contigs) {
                for (ix, code) in marks {
                    let i = ix.index(seq.len());
                    seq[i] = *code;
                }
            }
            seqs.into_iter()
                .map(|s| String::from_utf8(s).unwrap())
                .collect()
        })
}

fn rc_str(s: &str) -> String {
    String::from_utf8(
        s.bytes()
            .rev()
            .map(|b| match b.to_ascii_uppercase() {
                b'A' => b'T',
                b'C' => b'G',
                b'G' => b'C',
                b'T' => b'A',
                b'R' => b'Y',
                b'Y' => b'R',
                b'K' => b'M',
                b'M' => b'K',
                b'B' => b'V',
                b'V' => b'B',
                b'D' => b'H',
                b'H' => b'D',
                x => x, // N, S, W and gaps are their own complement
            })
            .collect(),
    )
    .unwrap()
}

proptest! {
    // No failure files are written into the repository; a failing case is printed.
    #![proptest_config(ProptestConfig {
        cases: 300,
        failure_persistence: None,
        ..ProptestConfig::default()
    })]

    /// Every site, allele and filter matches the brute-force method, for several k.
    #[test]
    fn sites_match_brute_force(g in genome(), k in prop::sample::select(vec![3usize, 5, 7, 11, 21, 31])) {
        let refs: Vec<&str> = g.iter().map(|s| s.as_str()).collect();
        prop_assert_eq!(sites(&refs, k), reference_sites(&g, k));
    }

    /// Rule 4 and rule 5: a contig given as its reverse complement, and contigs in
    /// another order, give the same sites.
    #[test]
    fn strand_and_contig_order_do_not_matter(g in genome()) {
        let refs: Vec<&str> = g.iter().map(|s| s.as_str()).collect();
        let flipped: Vec<String> = g.iter().rev().enumerate()
            .map(|(i, s)| if i % 2 == 0 { rc_str(s) } else { s.clone() })
            .collect();
        let frefs: Vec<&str> = flipped.iter().map(|s| s.as_str()).collect();
        prop_assert_eq!(sites(&refs, K), sites(&frefs, K));
    }

    /// Rule 9: every window is counted once.
    #[test]
    fn window_accounting(g in genome()) {
        let refs: Vec<&str> = g.iter().map(|s| s.as_str()).collect();
        let c = counts(&refs, K);
        let total: u64 = g.iter().map(|s| (s.len() + 1).saturating_sub(K) as u64).sum();
        prop_assert_eq!(c.windows, total);
        prop_assert_eq!(c.removed_non_acgt + c.removed_palindromic + c.removed_not_single_copy + c.sites, c.windows);
    }

    /// Rule 12: replacing one base with N gains no site, and no site keeps a
    /// window that holds that base. This holds when no other non-ACGT base lies
    /// within k - 1 bases: a window that holds two ambiguous bases is not spelled
    /// out (the stated limit), so there a paralog can still get in. To test every
    /// case, other non-ACGT bases near the N are first set to A in both genomes.
    #[test]
    fn one_n_gains_no_site(g in genome(), which in any::<prop::sample::Index>(), at in any::<prop::sample::Index>()) {
        let c = which.index(g.len());
        let p = at.index(g[c].len());
        let mut clean = g.clone();
        let mut bytes = clean[c].clone().into_bytes();
        let near = p.saturating_sub(K - 1)..(p + K).min(bytes.len());
        for b in &mut bytes[near] {
            if !b"ACGTacgt".contains(b) {
                *b = b'A';
            }
        }
        clean[c] = String::from_utf8(bytes).unwrap();
        let mut masked = clean.clone();
        masked[c].replace_range(p..p + 1, "N");
        let seqs = |x: &[String]| -> Vec<Vec<u8>> { x.iter().map(|s| s.as_bytes().to_vec()).collect() };
        let (before, _) = cast::profile_assembly(&seqs(&clean), K).unwrap();
        let (after, _) = cast::profile_assembly(&seqs(&masked), K).unwrap();
        let old: BTreeSet<(u64, u8)> = before.sites().iter().map(|s| (s.id, s.allele)).collect();
        for (s, pos) in after.sites().iter().zip(after.positions()) {
            prop_assert!(old.contains(&(s.id, s.allele)), "site {} was gained", s.id);
            let holds = pos.contig as usize == c && (pos.offset as usize).abs_diff(p) <= F;
            prop_assert!(!holds, "site {} holds the N", s.id);
        }
    }

    /// Edges: k = 3 and up, contigs from k - 1 to k + 4 bases long, with ambiguous,
    /// lowercase or gap characters anywhere, the first and last base included.
    #[test]
    fn short_contigs_match_brute_force(
        (k, g) in prop::sample::select(vec![3usize, 5, 7, 31]).prop_flat_map(|k| (
            Just(k),
            proptest::collection::vec(
                proptest::collection::vec(
                    prop::sample::select(b"ACGTACGTACGTNRna-".to_vec()), k - 1..k + 5),
                1..4),
        ))
    ) {
        let g: Vec<String> = g.into_iter().map(|s| String::from_utf8(s).unwrap()).collect();
        let refs: Vec<&str> = g.iter().map(|s| s.as_str()).collect();
        prop_assert_eq!(sites(&refs, k), reference_sites(&g, k));
    }
}
