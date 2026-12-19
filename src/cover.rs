//! Cover addresses: stable, merge-only, human-usable labels (decision draft of the
//! labels thread, `SPEC_cover_address.md`; ported from its reference crate `cast-labels`).
//!
//! Rule, per level with threshold `t` (SNPs), over genomes in table order:
//!
//! * `s = floor(t / 2)`, the founder separation.
//! * A genome founds a cell if no earlier founder of the level is within `s`; otherwise its
//!   *primary* is the earliest founder within `s`.
//! * Its *ball* is every founder at or before it within `R = s + t + delta`.
//! * Link (earlier `a`, later `b`): `primary(a)` is in `ball(b)`.
//!
//! The guarantee (no false split: `d(a, b) <= t` implies a link) holds when `d` is a metric
//! and every genome has an earlier founder within `s`. Filtered `d` is not a metric on
//! real polymorphic data, so on real sets the guarantee fails for 0 to 0.2% of close pairs
//! (see the decision draft). A label is never evidence that two isolates are unrelated.
//!
//! Table order is `(snapshot, public date, accession)`, never the public date alone: a
//! backdated genome would change registered addresses. A merge of two founder sets is a
//! new table version made by appending, so old addresses stay valid under the old table.
//! Registration is refused when `n` is below the minimum-n fraction of the species median
//! (`crate::minn`) or when the mixture flag is set.
//!
//! Integer arithmetic only; no hash, no clock, no unordered container reaches the output.

use std::collections::BTreeMap;
use std::fmt::Write as _;

use thiserror::Error;

use crate::minn;

/// The ladder of thresholds, coarse to fine.
pub const LADDER: [u32; 7] = [250, 100, 50, 25, 10, 5, 2];

/// The margin of the ball radius. `delta = 2` failed its pre-registered validation.
pub const DELTA: u32 = 1;

/// Parameters of the rule. They are part of the specification version.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Params {
    pub levels: Vec<u32>,
    pub delta: u32,
}

impl Default for Params {
    fn default() -> Self {
        Params {
            levels: LADDER.to_vec(),
            delta: DELTA,
        }
    }
}

impl Params {
    /// Founder separation at level index `li`: `floor(t / 2)`.
    pub fn sep(&self, li: usize) -> u32 {
        self.levels[li] / 2
    }
    /// Ball radius at level index `li`: `s + t + delta`.
    pub fn radius(&self, li: usize) -> u32 {
        self.sep(li) + self.levels[li] + self.delta
    }
}

/// The sort key of a genome in a table: the snapshot that first saw it, its public date
/// (ISO `YYYY-MM-DD`, compared as text), its accession.
#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub struct GenomeKey {
    pub snapshot: u32,
    pub public_date: String,
    pub accession: String,
}

/// Put genomes in table order. Duplicate accessions are an error: a genome enters once.
pub fn table_order(mut genomes: Vec<GenomeKey>) -> Result<Vec<GenomeKey>, CoverError> {
    genomes.sort();
    for w in genomes.windows(2) {
        if w[0].accession == w[1].accession {
            return Err(CoverError::DuplicateAccession(w[0].accession.clone()));
        }
    }
    Ok(genomes)
}

#[derive(Debug, Error, PartialEq, Eq)]
pub enum CoverError {
    #[error("accession {0:?} appears twice in one table")]
    DuplicateAccession(String),
    #[error("tables of different parameters cannot be merged")]
    ParamsDiffer,
    #[error("address text: {0}")]
    Text(String),
}

/// Why a genome may not be registered.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Refusal {
    /// `n` is below the minimum-n fraction of the species median.
    LowN { n: u64, median: u64 },
    /// The mixture flag of record 0017 is set; the n guard cannot see mixtures.
    Mixed,
}

/// Decide whether a genome may be registered (found cells, hold an immutable address).
/// A refused genome may still be queried: its address is then provisional.
pub fn registration(n: u64, median_n: u64, mixed: bool) -> Result<(), Refusal> {
    if mixed {
        return Err(Refusal::Mixed);
    }
    if minn::is_low_n(n, median_n) {
        return Err(Refusal::LowN {
            n,
            median: median_n,
        });
    }
    Ok(())
}

/// The founder table of one specification version and one snapshot. Genomes are the
/// positions `0..accessions.len()` in table order. A refused genome has no primary and
/// founds nothing.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Table {
    pub params: Params,
    /// The table version: 1 for a table built from a snapshot, +1 per merge.
    pub version: u32,
    pub accessions: Vec<String>,
    /// `founders[li]`: founder positions in ordinal order. Increasing in a table built
    /// from a snapshot; in a merged table, founders of the appended table follow.
    pub founders: Vec<Vec<usize>>,
    /// `primary[li][g]`: primary founder position of genome `g`; `None` if refused.
    pub primary: Vec<Vec<Option<usize>>>,
}

/// Build the table from genomes in table order. `d(a, b)` is the filtered distance of
/// positions `a` and `b`; `eligible[g]` is false for a genome refused by `registration`.
/// Cost: genomes times founders, per level.
pub fn build_table<F: Fn(usize, usize) -> u32>(
    accessions: Vec<String>,
    eligible: &[bool],
    d: F,
    params: &Params,
) -> Table {
    let n = accessions.len();
    assert_eq!(eligible.len(), n, "one eligibility flag per genome");
    let mut founders = Vec::new();
    let mut primary = Vec::new();
    for li in 0..params.levels.len() {
        let s = params.sep(li);
        let mut f: Vec<usize> = Vec::new();
        let mut p: Vec<Option<usize>> = vec![None; n];
        for g in 0..n {
            if !eligible[g] {
                continue;
            }
            match f.iter().find(|&&x| d(g, x) <= s) {
                Some(&x) => p[g] = Some(x),
                None => {
                    f.push(g);
                    p[g] = Some(g);
                }
            }
        }
        founders.push(f);
        primary.push(p);
    }
    Table {
        params: params.clone(),
        version: 1,
        accessions,
        founders,
        primary,
    }
}

/// The result of appending one table to another: the new table and, per level, the map
/// from the other table's founder ordinals to their ordinals in the new table. That map
/// is the rename record; ordinals of the first table do not change.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Merge {
    pub table: Table,
    /// `(level index, ordinal in the other table, ordinal in the new table)`.
    pub renamed: Vec<(usize, usize, usize)>,
}

impl Table {
    /// 1-based ordinal of founder position `f` at level `li` (its rank in table order).
    pub fn ordinal(&self, li: usize, f: usize) -> Option<usize> {
        self.founders[li]
            .iter()
            .position(|&x| x == f)
            .map(|i| i + 1)
    }

    /// Append `other`'s founders after this table's, giving a new table version. Genomes
    /// and founders already present (same accession) keep their place and their ordinal;
    /// founders new at a level follow in the other table's order. Registered addresses under `self` stay valid under the
    /// merged table; addresses of `other` map through `renamed`. This does not recompute
    /// anything from distances, so it needs no private data.
    pub fn merge_append(&self, other: &Table) -> Result<Merge, CoverError> {
        if self.params != other.params {
            return Err(CoverError::ParamsDiffer);
        }
        let mut accessions = self.accessions.clone();
        let mut pos: BTreeMap<String, usize> = accessions
            .iter()
            .enumerate()
            .map(|(i, a)| (a.clone(), i))
            .collect();
        // position in `other` -> position in the merged table
        let map: Vec<usize> = other
            .accessions
            .iter()
            .map(|a| {
                *pos.entry(a.clone()).or_insert_with(|| {
                    accessions.push(a.clone());
                    accessions.len() - 1
                })
            })
            .collect();
        let levels = self.params.levels.len();
        let mut founders = self.founders.clone();
        let mut primary: Vec<Vec<Option<usize>>> = self
            .primary
            .iter()
            .map(|p| {
                let mut p = p.clone();
                p.resize(accessions.len(), None);
                p
            })
            .collect();
        let mut renamed = Vec::new();
        for li in 0..levels {
            for &f in &other.founders[li] {
                let nf = map[f];
                if !founders[li].contains(&nf) {
                    founders[li].push(nf);
                }
            }
            for (i, &f) in other.founders[li].iter().enumerate() {
                let nf = map[f];
                let new_ord = founders[li]
                    .iter()
                    .position(|&x| x == nf)
                    .expect("just inserted")
                    + 1;
                renamed.push((li, i + 1, new_ord));
            }
            for (g, p) in other.primary[li].iter().enumerate() {
                let ng = map[g];
                if primary[li][ng].is_none() {
                    primary[li][ng] = p.map(|x| map[x]);
                }
            }
        }
        Ok(Merge {
            table: Table {
                params: self.params.clone(),
                version: self.version.max(other.version) + 1,
                accessions,
                founders,
                primary,
            },
            renamed,
        })
    }
}

/// The address of one sample. `primary[li]` is `None` when the sample is a query that no
/// founder covers at that level (it would found a cell; its address is provisional there).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Address {
    pub primary: Vec<Option<usize>>,
    /// Sorted founder positions within the ball radius, per level.
    pub ball: Vec<Vec<usize>>,
}

impl Table {
    /// Address of the registered genome `g`: founders at or before `g` only, so it never
    /// depends on what was added later. `dist(x)` is the distance from `g` to genome `x`.
    pub fn address_registered<F: Fn(usize) -> u32>(&self, g: usize, dist: F) -> Address {
        self.address_upto(g + 1, dist)
    }

    /// Address of a new sample against every founder.
    pub fn address_query<F: Fn(usize) -> u32>(&self, dist: F) -> Address {
        self.address_upto(self.accessions.len(), dist)
    }

    fn address_upto<F: Fn(usize) -> u32>(&self, upto: usize, dist: F) -> Address {
        let mut primary = Vec::new();
        let mut ball = Vec::new();
        for li in 0..self.params.levels.len() {
            let (s, r) = (self.params.sep(li), self.params.radius(li));
            let mut prim = None;
            let mut b = Vec::new();
            for &f in self.founders[li].iter().filter(|&&f| f < upto) {
                let dd = dist(f);
                if prim.is_none() && dd <= s {
                    prim = Some(f);
                }
                if dd <= r {
                    b.push(f);
                }
            }
            b.sort_unstable();
            primary.push(prim);
            ball.push(b);
        }
        Address { primary, ball }
    }
}

/// How two addresses relate at one level.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Rel {
    /// Same primary cell: at most `t` SNPs apart when `d` is a metric.
    SameCell,
    /// One primary lies in the other's ball: a possible link, at most `2R` apart.
    Contained,
    /// Neither: a prompt not to compare; never evidence that the isolates are unrelated.
    Apart,
}

/// Compare two addresses level by level.
pub fn relate(a: &Address, b: &Address) -> Vec<Rel> {
    (0..a.primary.len())
        .map(|li| match (a.primary[li], b.primary[li]) {
            (Some(x), Some(y)) if x == y => Rel::SameCell,
            (pa, pb) => {
                let ab = pa.is_some_and(|x| b.ball[li].binary_search(&x).is_ok());
                let ba = pb.is_some_and(|y| a.ball[li].binary_search(&y).is_ok());
                if ab || ba {
                    Rel::Contained
                } else {
                    Rel::Apart
                }
            }
        })
        .collect()
}

/// The finest level index at which the two addresses are linked.
pub fn finest_link(rels: &[Rel]) -> Option<usize> {
    rels.iter().rposition(|r| *r != Rel::Apart)
}

// ------------------------------------------------------------------ merge-only alias record

/// Merge-only view: connected components of founders, per level. A component is named by
/// its earliest founder (oldest name wins); the other names are kept as aliases.
#[derive(Clone, Debug, Default)]
pub struct Merged {
    parent: Vec<BTreeMap<usize, usize>>,
}

impl Merged {
    pub fn new(levels: usize) -> Self {
        Merged {
            parent: vec![BTreeMap::new(); levels],
        }
    }
    fn find(&mut self, li: usize, x: usize) -> usize {
        let mut r = *self.parent[li].entry(x).or_insert(x);
        while r != self.parent[li][&r] {
            r = self.parent[li][&r];
        }
        let mut c = x;
        while c != r {
            let nx = self.parent[li][&c];
            self.parent[li].insert(c, r);
            c = nx;
        }
        r
    }
    /// Record that founders `a` and `b` are linked at level `li`. Returns the alias
    /// `(loser, winner)` if this merged two components.
    pub fn link(&mut self, li: usize, a: usize, b: usize) -> Option<(usize, usize)> {
        let (ra, rb) = (self.find(li, a), self.find(li, b));
        if ra == rb {
            return None;
        }
        let (w, l) = (ra.min(rb), ra.max(rb));
        self.parent[li].insert(l, w);
        Some((l, w))
    }
    /// The current name of the component of founder `x`.
    pub fn name(&mut self, li: usize, x: usize) -> usize {
        self.find(li, x)
    }
    /// Register a sample: its primary is merged with every founder in its ball.
    pub fn register(&mut self, a: &Address) -> Vec<(usize, usize)> {
        let mut out = Vec::new();
        for li in 0..a.primary.len() {
            if let Some(p) = a.primary[li] {
                for &f in &a.ball[li] {
                    if let Some(x) = self.link(li, p, f) {
                        out.push(x);
                    }
                }
            }
        }
        out
    }
}

// ------------------------------------------------------------------ rendering for people

/// Check character of a string of digits: weighted sum modulo 11, weights 1 to 10
/// repeating by position, `X` for 10. It detects every single digit error and every
/// adjacent swap (a weight is never 0 modulo 11 and neighbouring weights differ by 1).
pub fn check_char(digits: &str) -> char {
    let mut sum: u32 = 0;
    for (i, c) in digits.chars().filter(|c| c.is_ascii_digit()).enumerate() {
        sum += ((i as u32 % 10) + 1) * c.to_digit(10).expect("digit");
    }
    match (11 - sum % 11) % 11 {
        10 => 'X',
        v => (b'0' + v as u8) as char,
    }
}

fn path_head(t: &Table, a: &Address, levels: usize) -> String {
    let mut head = String::new();
    for li in 0..levels.min(a.primary.len()) {
        if li > 0 {
            head.push('.');
        }
        let o = a.primary[li].and_then(|p| t.ordinal(li, p)).unwrap_or(0);
        write!(head, "{o}").expect("write to String");
    }
    head
}

/// Written form: `3.17.52.201-4~3:50,51;4:199`. The primary path, a check character, then
/// the other cells of the ball as `level:ordinal,ordinal` groups after `~`.
pub fn render(t: &Table, a: &Address) -> String {
    let head = path_head(t, a, a.primary.len());
    let mut s = format!("{head}-{}", check_char(&head));
    let mut groups = Vec::new();
    for li in 0..a.primary.len() {
        let mut o: Vec<usize> = a.ball[li]
            .iter()
            .filter(|&&f| Some(f) != a.primary[li])
            .filter_map(|&f| t.ordinal(li, f))
            .collect();
        o.sort_unstable();
        if !o.is_empty() {
            let list: Vec<String> = o.iter().map(|x| x.to_string()).collect();
            groups.push(format!("{}:{}", li + 1, list.join(",")));
        }
    }
    if !groups.is_empty() {
        s.push('~');
        s.push_str(&groups.join(";"));
    }
    s
}

/// Spoken form: the primary path and its check character, for example
/// `2.79.121.159.174.179.183-7`.
pub fn render_spoken(t: &Table, a: &Address) -> String {
    render_prefix(t, a, a.primary.len())
}

/// Spoken prefix: the first `levels` primary ordinals with a check character over that
/// prefix, for example `2.79.121-3` (family, subfamily, cluster).
pub fn render_prefix(t: &Table, a: &Address, levels: usize) -> String {
    let head = path_head(t, a, levels);
    format!("{head}-{}", check_char(&head))
}

/// A parsed text address: primary ordinals and secondary ordinals per level (1-based, 0 = none).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Parsed {
    pub primary: Vec<usize>,
    pub secondary: Vec<Vec<usize>>,
}

/// How many leading levels two spoken prefixes agree on. Stops at the first difference.
pub fn shared_prefix_len(a: &Parsed, b: &Parsed) -> usize {
    a.primary
        .iter()
        .zip(&b.primary)
        .take_while(|(x, y)| x == y && **x != 0)
        .count()
}

/// Parse and check the text form. `levels` is the number of levels expected.
pub fn parse(text: &str, levels: usize) -> Result<Parsed, CoverError> {
    let bad = |m: &str| CoverError::Text(m.into());
    let (main, sec) = match text.split_once('~') {
        Some((m, s)) => (m, Some(s)),
        None => (text, None),
    };
    let (head, check) = main
        .split_once('-')
        .ok_or_else(|| bad("missing check character"))?;
    if check.chars().count() != 1 || check_char(head) != check.chars().next().expect("one char") {
        return Err(bad(
            "check character does not match: a digit was mistyped or two were swapped",
        ));
    }
    let primary: Vec<usize> = head
        .split('.')
        .map(|x| x.parse::<usize>())
        .collect::<Result<_, _>>()
        .map_err(|_| bad("a level is not a number"))?;
    if primary.len() != levels {
        return Err(CoverError::Text(format!(
            "expected {levels} levels, found {}",
            primary.len()
        )));
    }
    let mut secondary = vec![Vec::new(); levels];
    if let Some(sec) = sec {
        for g in sec.split(';') {
            let (l, list) = g
                .split_once(':')
                .ok_or_else(|| bad("bad secondary group"))?;
            let l: usize = l.parse().map_err(|_| bad("bad level in secondary group"))?;
            if l == 0 || l > levels {
                return Err(bad("secondary level out of range"));
            }
            for x in list.split(',') {
                secondary[l - 1].push(
                    x.parse()
                        .map_err(|_| bad("bad ordinal in secondary group"))?,
                );
            }
        }
    }
    Ok(Parsed { primary, secondary })
}

/// Text-level comparison for two people reading addresses aloud.
pub fn relate_text(a: &Parsed, b: &Parsed) -> Vec<Rel> {
    (0..a.primary.len())
        .map(|li| {
            let (pa, pb) = (a.primary[li], b.primary[li]);
            if pa != 0 && pa == pb {
                Rel::SameCell
            } else if (pa != 0 && b.secondary[li].contains(&pa))
                || (pb != 0 && a.secondary[li].contains(&pb))
            {
                Rel::Contained
            } else {
                Rel::Apart
            }
        })
        .collect()
}

#[cfg(test)]
mod unit {
    use super::*;

    #[test]
    fn params_default() {
        let p = Params::default();
        assert_eq!(p.sep(0), 125);
        assert_eq!(p.radius(0), 125 + 250 + 1);
        assert_eq!(p.sep(6), 1);
        assert_eq!(p.radius(6), 1 + 2 + 1);
        assert_eq!(p.sep(4), 5);
    }

    #[test]
    fn check_char_detects_all_single_errors_and_adjacent_swaps() {
        for n in 0..10000u32 {
            let s = format!("{n:04}");
            let c = check_char(&s);
            let b: Vec<u8> = s.bytes().collect();
            for i in 0..4 {
                for v in b'0'..=b'9' {
                    if v != b[i] {
                        let mut x = b.clone();
                        x[i] = v;
                        assert_ne!(
                            check_char(std::str::from_utf8(&x).unwrap()),
                            c,
                            "single {s}"
                        );
                    }
                }
                if i < 3 && b[i] != b[i + 1] {
                    let mut x = b.clone();
                    x.swap(i, i + 1);
                    assert_ne!(check_char(std::str::from_utf8(&x).unwrap()), c, "swap {s}");
                }
            }
        }
    }

    #[test]
    fn table_order_is_snapshot_then_date_then_accession() {
        let k = |s: u32, d: &str, a: &str| GenomeKey {
            snapshot: s,
            public_date: d.into(),
            accession: a.into(),
        };
        // a backdated genome in a later snapshot stays after every earlier snapshot
        let o = table_order(vec![
            k(2, "2019-01-01", "B"),
            k(1, "2024-05-05", "C"),
            k(1, "2024-05-05", "A"),
            k(1, "2020-02-02", "D"),
        ])
        .unwrap();
        let acc: Vec<&str> = o.iter().map(|g| g.accession.as_str()).collect();
        assert_eq!(acc, ["D", "A", "C", "B"]);
        assert_eq!(
            table_order(vec![k(1, "x", "A"), k(2, "y", "A")]),
            Err(CoverError::DuplicateAccession("A".into()))
        );
    }

    #[test]
    fn registration_refuses_low_n_and_mixed() {
        assert_eq!(registration(1000, 1000, false), Ok(()));
        assert_eq!(registration(500, 1000, false), Ok(())); // exactly half is not below half
        assert_eq!(
            registration(499, 1000, false),
            Err(Refusal::LowN {
                n: 499,
                median: 1000
            })
        );
        assert_eq!(registration(1000, 1000, true), Err(Refusal::Mixed));
    }
}
