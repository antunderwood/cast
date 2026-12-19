//! ALTERNATIVE LABEL DESIGN. The labels synthesis chose, for the recommended path, one pinned
//! founder table at t250 (this module with a ladder of `[250]`) plus single-linkage cluster
//! names and an alias log (`crate::cluster`, record 0022 draft). The cover ball, delta, the
//! seven-level ladder, the check character and the tile logic below are kept, tested, as an
//! alternative; they are not on the recommended path.
//!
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

/// The order rule of a table. One rule is defined; a table file naming another is refused.
pub const ORDER: &str = "snapshot,public_date,accession";

/// Parameters of the rule. They are the parameters of a table version: a change to any of
/// them is a new table version (and, when it changes `d` or the labels, a new spec version).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Params {
    /// The ladder of thresholds, coarse to fine.
    pub levels: Vec<u32>,
    /// The ball margin. `delta = 2` failed its pre-registered validation.
    pub delta: u32,
    /// Founder separation `s = t * sep_num / sep_den` (integer division): 1/2.
    pub sep_num: u32,
    pub sep_den: u32,
    /// A registration is refused when `n * low_n_den < median * low_n_num`: 1/2.
    pub low_n_num: u64,
    pub low_n_den: u64,
    /// A registration is refused when the mixture flag of record 0017 is set.
    pub refuse_mixed: bool,
}

impl Default for Params {
    fn default() -> Self {
        Params {
            levels: LADDER.to_vec(),
            delta: DELTA,
            sep_num: 1,
            sep_den: 2,
            low_n_num: minn::FRACTION_NUMERATOR,
            low_n_den: minn::FRACTION_DENOMINATOR,
            refuse_mixed: true,
        }
    }
}

impl Params {
    /// Founder separation at level index `li`: `floor(t / 2)` by default.
    pub fn sep(&self, li: usize) -> u32 {
        self.levels[li] * self.sep_num / self.sep_den
    }
    /// Ball radius at level index `li`: `s + t + delta`.
    pub fn radius(&self, li: usize) -> u32 {
        self.sep(li) + self.levels[li] + self.delta
    }
    /// Decide whether a genome may be registered (found cells, hold an immutable
    /// address). A refused genome may still be queried: its address is then provisional.
    pub fn registration(&self, n: u64, median_n: u64, mixed: bool) -> Result<(), Refusal> {
        if mixed && self.refuse_mixed {
            return Err(Refusal::Mixed);
        }
        if (n as u128) * (self.low_n_den as u128) < (median_n as u128) * (self.low_n_num as u128) {
            return Err(Refusal::LowN {
                n,
                median: median_n,
            });
        }
        Ok(())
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
    #[error("tables of different species cannot be merged: {0:?} and {1:?}")]
    SpeciesDiffer(String, String),
    #[error("cover table file: {0}")]
    File(String),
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
    /// Refused by the caller, who gave no reason (`build_table` with an eligibility mask).
    Unspecified,
}

/// What a table records about one genome besides its accession.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Meta {
    pub snapshot: u32,
    pub public_date: String,
    /// The profile hash of the genome (record 0010, 64 lowercase hex), or `-` when none is
    /// given. In a table of chain version 2 it is part of the table id, so a replaced
    /// assembly under the same accession changes the id.
    pub profile_hash: String,
    /// `None`: registered. `Some`: refused, so it founds nothing and has no primary.
    pub refused: Option<Refusal>,
}

impl Default for Meta {
    fn default() -> Self {
        Meta {
            snapshot: 1,
            public_date: "0000-00-00".into(),
            profile_hash: NO_HASH.into(),
            refused: None,
        }
    }
}

/// The profile hash of a genome that has none.
pub const NO_HASH: &str = "-";

/// The chain version a new table gets. 3 names, for every genome in table order, its
/// accession, profile hash, public date and registration status, and the species in the
/// seed (review fix: version 2 left the date order, the refusals and the species out of the
/// id). 2 (accessions and profile hashes) and 1 (accessions only) are still read and written
/// unchanged.
pub const CHAIN_VERSION: u32 = 3;

fn is_hash(h: &str) -> bool {
    h == NO_HASH
        || (h.len() == 64
            && h.bytes()
                .all(|b| b.is_ascii_digit() || (b'a'..=b'f').contains(&b)))
}

/// The founder table of one specification version and one snapshot. Genomes are the
/// positions `0..accessions.len()` in table order. A refused genome has no primary and
/// founds nothing.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Table {
    pub params: Params,
    /// The species code the table is for (empty when not set).
    pub species: String,
    /// The table version: 1 for a table built from a snapshot, +1 per merge.
    pub version: u32,
    /// The table file and chain version: 1 (accessions) or 2 (accessions and profile hashes).
    pub chain_version: u32,
    pub accessions: Vec<String>,
    /// One entry per genome: where it came from and whether it was registered.
    pub meta: Vec<Meta>,
    /// `founders[li]`: founder positions in ordinal order. Increasing in a table built
    /// from a snapshot; in a merged table, founders of the appended table follow.
    pub founders: Vec<Vec<usize>>,
    /// `primary[li][g]`: primary founder position of genome `g`; `None` if refused.
    pub primary: Vec<Vec<Option<usize>>>,
}

/// The greedy step for one level: walk genomes `start..eligible.len()` in table order. A
/// genome with no earlier founder within `s` founds a cell; otherwise its primary is the
/// earliest founder within `s`. `f` and `p` already hold the decisions for `0..start`.
fn extend_level<F: Fn(usize, usize) -> u32>(
    f: &mut Vec<usize>,
    p: &mut [Option<usize>],
    start: usize,
    eligible: &[bool],
    d: &F,
    s: u32,
) {
    for g in start..eligible.len() {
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
        extend_level(&mut f, &mut p, 0, eligible, &d, s);
        founders.push(f);
        primary.push(p);
    }
    let meta = eligible
        .iter()
        .map(|&ok| Meta {
            refused: (!ok).then_some(Refusal::Unspecified),
            ..Meta::default()
        })
        .collect();
    Table {
        params: params.clone(),
        species: String::new(),
        version: 1,
        chain_version: CHAIN_VERSION,
        accessions,
        meta,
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
        if self.chain_version != other.chain_version {
            return Err(CoverError::File(format!(
                "tables of chain versions {} and {} cannot be merged: rebuild one",
                self.chain_version, other.chain_version
            )));
        }
        if self.species != other.species {
            return Err(CoverError::SpeciesDiffer(
                self.species.clone(),
                other.species.clone(),
            ));
        }
        let mut accessions = self.accessions.clone();
        let mut meta = self.meta.clone();
        let mut pos: BTreeMap<String, usize> = accessions
            .iter()
            .enumerate()
            .map(|(i, a)| (a.clone(), i))
            .collect();
        // position in `other` -> position in the merged table
        let mut map: Vec<usize> = Vec::with_capacity(other.accessions.len());
        for (i, a) in other.accessions.iter().enumerate() {
            let at = *pos.entry(a.clone()).or_insert_with(|| {
                accessions.push(a.clone());
                meta.push(other.meta[i].clone());
                accessions.len() - 1
            });
            map.push(at);
        }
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
                species: self.species.clone(),
                version: self.version.max(other.version) + 1,
                chain_version: self.chain_version,
                accessions,
                meta,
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
    for (li, prim) in a.primary.iter().take(levels).enumerate() {
        if li > 0 {
            head.push('.');
        }
        let o = prim.and_then(|p| t.ordinal(li, p)).unwrap_or(0);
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

// ------------------------------------------------------------------ building from genomes

/// One genome offered to a table: its key, its shared-site count `n` against the species
/// (its own `n`, as for the guard of record 0018) and the mixture flag.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct GenomeIn {
    pub key: GenomeKey,
    pub n: u64,
    pub mixed: bool,
    /// The profile hash, or `-`.
    pub profile_hash: String,
}

/// Build a table from genomes: put them in table order, refuse those that may not be
/// registered (`Params::registration`), and build the founders over the rest. `dist` gives
/// the filtered distance between two accessions.
pub fn build_ordered<F: Fn(&str, &str) -> u32>(
    species: &str,
    genomes: Vec<GenomeIn>,
    median_n: u64,
    dist: F,
    params: &Params,
) -> Result<Table, CoverError> {
    let mut genomes = genomes;
    genomes.sort_by(|a, b| a.key.cmp(&b.key));
    for w in genomes.windows(2) {
        if w[0].key.accession == w[1].key.accession {
            return Err(CoverError::DuplicateAccession(w[0].key.accession.clone()));
        }
    }
    let refused: Vec<Option<Refusal>> = genomes
        .iter()
        .map(|g| params.registration(g.n, median_n, g.mixed).err())
        .collect();
    let eligible: Vec<bool> = refused.iter().map(Option::is_none).collect();
    let accessions: Vec<String> = genomes.iter().map(|g| g.key.accession.clone()).collect();
    let mut t = build_table(
        accessions.clone(),
        &eligible,
        |a, b| dist(&accessions[a], &accessions[b]),
        params,
    );
    t.species = species.to_string();
    t.meta = genomes
        .iter()
        .zip(refused)
        .map(|(g, refused)| Meta {
            snapshot: g.key.snapshot,
            public_date: g.key.public_date.clone(),
            profile_hash: g.profile_hash.clone(),
            refused,
        })
        .collect();
    Ok(t)
}

// ------------------------------------------------------------------ the table file

/// The first line of a founder table file.
pub const TABLE_MAGIC: &str = "#cast_cover_table\t1";
/// The first line of a founder table file of chain version 2 (profile hashes in the chain).
pub const TABLE_MAGIC_2: &str = "#cast_cover_table\t2";
/// The first line of a founder table file of chain version 3 (dates, status and species too).
pub const TABLE_MAGIC_3: &str = "#cast_cover_table\t3";

fn status_word(r: &Option<Refusal>) -> String {
    match r {
        None => "ok".into(),
        Some(Refusal::Mixed) => "mixed".into(),
        Some(Refusal::LowN { n, median }) => format!("low-n:{n}:{median}"),
        Some(Refusal::Unspecified) => "refused".into(),
    }
}

fn parse_status(w: &str) -> Option<Option<Refusal>> {
    match w {
        "ok" => Some(None),
        "mixed" => Some(Some(Refusal::Mixed)),
        "refused" => Some(Some(Refusal::Unspecified)),
        _ => {
            let rest = w.strip_prefix("low-n:")?;
            let (n, m) = rest.split_once(':')?;
            Some(Some(Refusal::LowN {
                n: n.parse().ok()?,
                median: m.parse().ok()?,
            }))
        }
    }
}

/// The text of a founder table file. Deterministic: no clock, no map order. Every rule
/// that decides the table is a header line, so a table says how it was made.
pub fn table_text(t: &Table, spec_version: &str) -> String {
    let p = &t.params;
    let v2 = t.chain_version >= 2;
    let magic = match t.chain_version {
        0 | 1 => TABLE_MAGIC,
        2 => TABLE_MAGIC_2,
        _ => TABLE_MAGIC_3,
    };
    let mut s = format!("{magic}\n");
    let mut line = |k: &str, v: String| {
        s.push_str(k);
        s.push('\t');
        s.push_str(&v);
        s.push('\n');
    };
    line("spec_version", spec_version.into());
    line("species", t.species.clone());
    line("table_version", t.version.to_string());
    line("order", ORDER.into());
    line(
        "ladder",
        p.levels
            .iter()
            .map(u32::to_string)
            .collect::<Vec<_>>()
            .join(","),
    );
    line("delta", p.delta.to_string());
    line("separation", format!("{}/{}", p.sep_num, p.sep_den));
    line("refuse_low_n", format!("{}/{}", p.low_n_num, p.low_n_den));
    line("refuse_mixed", p.refuse_mixed.to_string());
    let ch = chain(t, spec_version);
    line("table_id", ch.last().map_or(String::new(), |x| x.1.clone()));
    for (snap, h) in &ch {
        line(&format!("chain_s{snap}"), h.clone());
    }
    for (li, f) in t.founders.iter().enumerate() {
        let names: Vec<&str> = f.iter().map(|&g| t.accessions[g].as_str()).collect();
        line(&format!("founders_t{}", p.levels[li]), names.join(","));
    }
    s.push_str("accession\tsnapshot\tpublic_date");
    if v2 {
        s.push_str("\tprofile_hash");
    }
    s.push_str("\tstatus");
    for t_ in &p.levels {
        s.push_str(&format!("\tt{t_}"));
    }
    s.push('\n');
    for g in 0..t.accessions.len() {
        s.push_str(&format!(
            "{}\t{}\t{}",
            t.accessions[g], t.meta[g].snapshot, t.meta[g].public_date
        ));
        if v2 {
            s.push('\t');
            s.push_str(&t.meta[g].profile_hash);
        }
        s.push('\t');
        s.push_str(&status_word(&t.meta[g].refused));
        for li in 0..p.levels.len() {
            s.push('\t');
            match t.primary[li][g] {
                Some(x) => s.push_str(&t.accessions[x]),
                None => s.push('-'),
            }
        }
        s.push('\n');
    }
    s
}

/// Read and check a founder table file. Returns the table and the spec version it names.
/// The reader checks what the writer promises: parameters present and well formed, every
/// founder a genome of the table, every primary a founder of its level, founders their own
/// primary, and a refused genome with no primary.
pub fn read_table_text(text: &str) -> Result<(Table, String), CoverError> {
    let bad = |m: String| CoverError::File(m);
    let mut lines = text.lines();
    let chain_version = match lines.next() {
        Some(TABLE_MAGIC) => 1,
        Some(TABLE_MAGIC_2) => 2,
        Some(TABLE_MAGIC_3) => 3,
        _ => {
            return Err(bad(
                "expected the magic line #cast_cover_table<TAB>1, 2 or 3".into(),
            ))
        }
    };
    let v2 = chain_version >= 2;
    let mut kv = BTreeMap::new();
    let mut header: Option<&str> = None;
    let mut rows: Vec<&str> = Vec::new();
    for l in lines {
        if header.is_some() {
            if !l.is_empty() {
                rows.push(l);
            }
        } else if l.starts_with("accession\t") {
            header = Some(l);
        } else if let Some((k, v)) = l.split_once('\t') {
            if kv.insert(k, v).is_some() {
                return Err(bad(format!("{k} given twice")));
            }
        } else {
            return Err(bad(format!("bad header line {l:?}")));
        }
    }
    let header = header.ok_or_else(|| bad("no column line".into()))?;
    let get = |k: &str| {
        kv.get(k)
            .copied()
            .ok_or_else(|| bad(format!("missing {k}")))
    };
    let frac = |k: &str| -> Result<(u64, u64), CoverError> {
        let (a, b) = get(k)?
            .split_once('/')
            .ok_or_else(|| bad(format!("{k} must be a/b")))?;
        let (a, b): (u64, u64) = (
            a.parse().map_err(|_| bad(format!("{k}: not a number")))?,
            b.parse().map_err(|_| bad(format!("{k}: not a number")))?,
        );
        if b == 0 {
            return Err(bad(format!("{k}: zero denominator")));
        }
        Ok((a, b))
    };
    if get("order")? != ORDER {
        return Err(bad(format!(
            "order rule {:?} is not defined here (only {ORDER:?})",
            get("order")?
        )));
    }
    let levels: Vec<u32> = get("ladder")?
        .split(',')
        .map(|x| x.parse::<u32>())
        .collect::<Result<_, _>>()
        .map_err(|_| bad("ladder: not numbers".into()))?;
    if levels.is_empty() || levels.windows(2).any(|w| w[0] <= w[1]) {
        return Err(bad("ladder must be strictly decreasing".into()));
    }
    let delta: u32 = get("delta")?
        .parse()
        .map_err(|_| bad("delta: not a number".into()))?;
    let (sn, sd) = frac("separation")?;
    let (ln, ld) = frac("refuse_low_n")?;
    let refuse_mixed = match get("refuse_mixed")? {
        "true" => true,
        "false" => false,
        v => return Err(bad(format!("refuse_mixed {v:?}: expected true or false"))),
    };
    let params = Params {
        levels: levels.clone(),
        delta,
        sep_num: sn as u32,
        sep_den: sd as u32,
        low_n_num: ln,
        low_n_den: ld,
        refuse_mixed,
    };
    let version: u32 = get("table_version")?
        .parse()
        .map_err(|_| bad("table_version: not a number".into()))?;
    let mut want = vec!["accession", "snapshot", "public_date"];
    if v2 {
        want.push("profile_hash");
    }
    want.push("status");
    let mut want = want.into_iter().map(String::from).collect::<Vec<_>>();
    let cut = if v2 { 5 } else { 4 }; // fields before the per-level primaries
    want.extend(levels.iter().map(|t| format!("t{t}")));
    if header.split('\t').collect::<Vec<_>>() != want {
        return Err(bad("column line does not match the ladder".into()));
    }
    let mut accessions = Vec::new();
    let mut meta = Vec::new();
    let mut prim_names: Vec<Vec<&str>> = vec![Vec::new(); levels.len()];
    for r in &rows {
        let f: Vec<&str> = r.split('\t').collect();
        if f.len() != want.len() {
            return Err(bad(format!("row {r:?}: expected {} fields", want.len())));
        }
        accessions.push(f[0].to_string());
        meta.push(Meta {
            snapshot: f[1]
                .parse()
                .map_err(|_| bad(format!("row {r:?}: bad snapshot")))?,
            public_date: f[2].to_string(),
            profile_hash: if v2 {
                if !is_hash(f[3]) {
                    return Err(bad(format!("row {r:?}: bad profile_hash")));
                }
                f[3].to_string()
            } else {
                NO_HASH.to_string()
            },
            refused: parse_status(f[cut - 1])
                .ok_or_else(|| bad(format!("row {r:?}: bad status")))?,
        });
        for (li, v) in f[cut..].iter().enumerate() {
            prim_names[li].push(v);
        }
    }
    let at: BTreeMap<&str, usize> = accessions
        .iter()
        .enumerate()
        .map(|(i, a)| (a.as_str(), i))
        .collect();
    if at.len() != accessions.len() {
        return Err(bad("an accession appears twice".into()));
    }
    let mut founders = Vec::new();
    let mut primary = Vec::new();
    for (li, t_) in levels.iter().enumerate() {
        let list = get(&format!("founders_t{t_}"))?;
        let f: Vec<usize> = if list.is_empty() {
            Vec::new()
        } else {
            list.split(',')
                .map(|a| {
                    at.get(a)
                        .copied()
                        .ok_or_else(|| bad(format!("founder {a:?} is not a genome of the table")))
                })
                .collect::<Result<_, _>>()?
        };
        let mut p = Vec::new();
        for (g, v) in prim_names[li].iter().enumerate() {
            if *v == "-" {
                if meta[g].refused.is_none() {
                    return Err(bad(format!(
                        "{}: registered but no primary at t{t_}",
                        accessions[g]
                    )));
                }
                p.push(None);
            } else {
                let x = *at
                    .get(v)
                    .ok_or_else(|| bad(format!("primary {v:?} is not a genome of the table")))?;
                if !f.contains(&x) {
                    return Err(bad(format!("primary {v:?} is not a founder at t{t_}")));
                }
                if meta[g].refused.is_some() {
                    return Err(bad(format!(
                        "{} is refused but has a primary",
                        accessions[g]
                    )));
                }
                p.push(Some(x));
            }
        }
        for &x in &f {
            if p[x] != Some(x) {
                return Err(bad(format!(
                    "founder {} is not its own primary at t{t_}",
                    accessions[x]
                )));
            }
        }
        founders.push(f);
        primary.push(p);
    }
    let table = Table {
        params,
        species: get("species")?.to_string(),
        version,
        chain_version,
        accessions,
        meta,
        founders,
        primary,
    };
    // the chain is derived from the genome list; a stored chain that does not match it
    // means the list or the chain was edited
    let spec = get("spec_version")?.to_string();
    let ch = chain(&table, &spec);
    let id = ch.last().map_or(String::new(), |x| x.1.clone());
    if get("table_id")? != id {
        return Err(bad(
            "table_id does not match the genome list: the list or the id was edited".into(),
        ));
    }
    for (snap, h) in &ch {
        if get(&format!("chain_s{snap}"))? != h {
            return Err(bad(format!(
                "chain at snapshot {snap} does not match the genome list"
            )));
        }
    }
    if kv.keys().filter(|k| k.starts_with("chain_s")).count() != ch.len() {
        return Err(bad("the chain names a snapshot that has no genome".into()));
    }
    Ok((table, spec))
}

// ------------------------------------------------------------------ input files

/// Read a square distance matrix as TSV: a first line with the accessions (the first cell
/// is ignored), then one line per accession starting with its name. The matrix must be
/// symmetric with a zero diagonal and the row names must match the column names in order.
pub fn read_matrix(text: &str) -> Result<(Vec<String>, Vec<Vec<u32>>), CoverError> {
    let bad = |m: String| CoverError::File(format!("matrix: {m}"));
    let mut lines = text.lines().filter(|l| !l.is_empty());
    let head = lines.next().ok_or_else(|| bad("empty".into()))?;
    let names: Vec<String> = head.split('\t').skip(1).map(String::from).collect();
    let mut m: Vec<Vec<u32>> = Vec::with_capacity(names.len());
    for (i, l) in lines.enumerate() {
        let mut f = l.split('\t');
        let name = f.next().unwrap_or("");
        if names.get(i).map(String::as_str) != Some(name) {
            return Err(bad(format!(
                "row {} is {name:?}, expected the column order",
                i + 1
            )));
        }
        let row: Vec<u32> = f
            .map(|x| x.parse::<u32>())
            .collect::<Result<_, _>>()
            .map_err(|_| bad(format!("row {name:?}: not whole numbers")))?;
        if row.len() != names.len() {
            return Err(bad(format!(
                "row {name:?}: expected {} values",
                names.len()
            )));
        }
        m.push(row);
    }
    if m.len() != names.len() {
        return Err(bad("not square".into()));
    }
    for i in 0..m.len() {
        if m[i][i] != 0 {
            return Err(bad(format!("{}: diagonal is not 0", names[i])));
        }
        for j in 0..i {
            if m[i][j] != m[j][i] {
                return Err(bad(format!("{} and {}: not symmetric", names[i], names[j])));
            }
        }
    }
    Ok((names, m))
}

/// Read the genome list of a table: TSV with the columns
/// `accession snapshot public_date n mixed` (`mixed` is 0 or 1), optionally followed by
/// `profile_hash` (64 lowercase hex, or `-`); without it every genome has no hash.
pub fn read_genomes(text: &str) -> Result<Vec<GenomeIn>, CoverError> {
    let bad = |m: String| CoverError::File(format!("genomes: {m}"));
    let mut lines = text.lines().filter(|l| !l.is_empty());
    let cols = match lines.next() {
        Some("accession\tsnapshot\tpublic_date\tn\tmixed") => 5,
        Some("accession\tsnapshot\tpublic_date\tn\tmixed\tprofile_hash") => 6,
        _ => {
            return Err(bad(
                "expected the column line accession, snapshot, public_date, n, mixed \
                 (and optionally profile_hash)"
                    .into(),
            ))
        }
    };
    let mut out = Vec::new();
    for l in lines {
        let f: Vec<&str> = l.split('\t').collect();
        if f.len() != cols {
            return Err(bad(format!("{l:?}: expected {cols} fields")));
        }
        let profile_hash = if cols == 6 { f[5] } else { NO_HASH };
        if !is_hash(profile_hash) {
            return Err(bad(format!(
                "{l:?}: profile_hash must be 64 lowercase hex or -"
            )));
        }
        out.push(GenomeIn {
            key: GenomeKey {
                snapshot: f[1]
                    .parse()
                    .map_err(|_| bad(format!("{l:?}: bad snapshot")))?,
                public_date: f[2].to_string(),
                accession: f[0].to_string(),
            },
            n: f[3].parse().map_err(|_| bad(format!("{l:?}: bad n")))?,
            profile_hash: profile_hash.to_string(),
            mixed: match f[4] {
                "0" => false,
                "1" => true,
                _ => return Err(bad(format!("{l:?}: mixed must be 0 or 1"))),
            },
        });
    }
    Ok(out)
}

// ------------------------------------------------------------------ hash chain of table ids

use sha2::{Digest, Sha256};

fn hex(b: &[u8]) -> String {
    b.iter().map(|x| format!("{x:02x}")).collect()
}

/// The hash chain of a table, one entry per snapshot in increasing snapshot order:
/// `h_k = SHA-256(h_(k-1) || spec version || snapshot || sorted accessions of snapshot k)`
/// (chain version 1), and in chain version 2 each accession is followed by its profile hash
/// and the input starts with a version tag, so a v1 id never equals a v2 id,
/// with `h_0` of 32 zero bytes (in chain version 2, the hash of the table's rules: ladder,
/// delta, separation, refusal fractions) and every string and count length-prefixed (big endian), so
/// no two different inputs give the same bytes. The accession lists include refused
/// genomes: the chain names the universe, not the registered subset. Returns the snapshot
/// number and the lowercase hex of each `h_k`. The last entry is the table id.
pub fn chain(t: &Table, spec_version: &str) -> Vec<(u32, String)> {
    let v2 = t.chain_version >= 2;
    let v3 = t.chain_version >= 3;
    // (position in table order, accession, meta); positions are kept so that version 3 can
    // hash the table order itself, which decides founders, regions and earliest-member names
    let mut by_snapshot: BTreeMap<u32, Vec<(usize, &str, &Meta)>> = BTreeMap::new();
    for (g, (a, m)) in t.accessions.iter().zip(&t.meta).enumerate() {
        by_snapshot.entry(m.snapshot).or_default().push((g, a, m));
    }
    // Version 2 starts the chain from the table's rules, so two tables built under different
    // ladders, deltas or refusal rules never share an id. Version 1 starts from zeros.
    // Version 3 adds the species to the rules.
    let mut prev = if v2 {
        let p = &t.params;
        let text = format!(
            "cast-cover-params-{}\0{}ladder={};delta={};sep={}/{};low_n={}/{};refuse_mixed={}",
            if v3 { 3 } else { 2 },
            if v3 {
                format!("species={}:{};", t.species.len(), t.species)
            } else {
                String::new()
            },
            p.levels
                .iter()
                .map(u32::to_string)
                .collect::<Vec<_>>()
                .join(","),
            p.delta,
            p.sep_num,
            p.sep_den,
            p.low_n_num,
            p.low_n_den,
            p.refuse_mixed
        );
        Sha256::digest(text.as_bytes()).into()
    } else {
        [0u8; 32]
    };
    let mut out = Vec::new();
    for (snap, mut gs) in by_snapshot {
        // versions 1 and 2 hash the accessions sorted; version 3 hashes table order
        if !v3 {
            gs.sort_unstable_by(|x, y| x.1.cmp(y.1));
        }
        let mut h = Sha256::new();
        if v3 {
            h.update(b"cast-cover-chain-3\0");
        } else if v2 {
            h.update(b"cast-cover-chain-2\0");
        }
        h.update(prev);
        h.update((spec_version.len() as u32).to_be_bytes());
        h.update(spec_version.as_bytes());
        h.update(snap.to_be_bytes());
        h.update((gs.len() as u64).to_be_bytes());
        for (pos, a, m) in gs {
            if v3 {
                h.update((pos as u64).to_be_bytes());
            }
            h.update((a.len() as u32).to_be_bytes());
            h.update(a.as_bytes());
            if v2 {
                h.update((m.profile_hash.len() as u32).to_be_bytes());
                h.update(m.profile_hash.as_bytes());
            }
            if v3 {
                let d = &m.public_date;
                h.update((d.len() as u32).to_be_bytes());
                h.update(d.as_bytes());
                let st = status_word(&m.refused);
                h.update((st.len() as u32).to_be_bytes());
                h.update(st.as_bytes());
            }
        }
        prev = h.finalize().into();
        out.push((snap, hex(&prev)));
    }
    out
}

/// The table id: the last hash of the chain (empty for a table with no genomes).
pub fn table_id(t: &Table, spec_version: &str) -> String {
    chain(t, spec_version)
        .pop()
        .map_or_else(String::new, |(_, h)| h)
}

/// How two chains relate.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ChainRelation {
    Identical,
    /// A is a proper prefix of B: A is behind and can append.
    ABehind,
    /// B is a proper prefix of A.
    BBehind,
    /// They differ at a snapshot that both hold.
    Differ,
}

/// The result of comparing two chains by binary search over the prefix hashes.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct ChainCompare {
    pub relation: ChainRelation,
    /// For `Differ`: the 0-based index of the first differing snapshot, and the snapshot
    /// numbers of A and B there.
    pub first_diff: Option<(usize, u32, u32)>,
    /// Hash comparisons made (at most `1 + ceil(log2(common length))`).
    pub comparisons: usize,
}

/// Compare two chains. A prefix hash covers everything before it, so equality at index `k`
/// means equality at every earlier index, and the first difference is found by binary search.
pub fn compare_chains(a: &[(u32, String)], b: &[(u32, String)]) -> ChainCompare {
    let l = a.len().min(b.len());
    let mut comparisons = 0;
    if l > 0 {
        comparisons += 1;
        if a[l - 1].1 != b[l - 1].1 {
            let (mut lo, mut hi) = (0, l - 1); // differs at hi
            while lo < hi {
                let mid = (lo + hi) / 2;
                comparisons += 1;
                if a[mid].1 == b[mid].1 {
                    lo = mid + 1;
                } else {
                    hi = mid;
                }
            }
            return ChainCompare {
                relation: ChainRelation::Differ,
                first_diff: Some((lo, a[lo].0, b[lo].0)),
                comparisons,
            };
        }
    }
    let relation = match a.len().cmp(&b.len()) {
        std::cmp::Ordering::Equal => ChainRelation::Identical,
        std::cmp::Ordering::Less => ChainRelation::ABehind,
        std::cmp::Ordering::Greater => ChainRelation::BBehind,
    };
    ChainCompare {
        relation,
        first_diff: None,
        comparisons,
    }
}

/// Rebuild a table from snapshot `from_snapshot` on, keeping everything before it. `genomes`
/// is the whole universe (the same list a full build would take); the genomes of earlier
/// snapshots must be exactly those of `old`, so the kept part is the same by construction.
/// The result equals a full rebuild, byte for byte, and costs only the tail. `old` must be a
/// table built from a snapshot (founders in increasing position), not a merged table.
pub fn rebuild_tail<F: Fn(&str, &str) -> u32>(
    old: &Table,
    from_snapshot: u32,
    genomes: Vec<GenomeIn>,
    median_n: u64,
    dist: F,
) -> Result<(Table, usize), CoverError> {
    let mut genomes = genomes;
    genomes.sort_by(|a, b| a.key.cmp(&b.key));
    for w in genomes.windows(2) {
        if w[0].key.accession == w[1].key.accession {
            return Err(CoverError::DuplicateAccession(w[0].key.accession.clone()));
        }
    }
    if old
        .founders
        .iter()
        .any(|f| f.windows(2).any(|w| w[0] >= w[1]))
    {
        return Err(CoverError::File(
            "a merged table cannot be rebuilt from a snapshot".into(),
        ));
    }
    let kept = old
        .meta
        .iter()
        .take_while(|m| m.snapshot < from_snapshot)
        .count();
    let prefix: Vec<&GenomeIn> = genomes
        .iter()
        .take_while(|g| g.key.snapshot < from_snapshot)
        .collect();
    let refused_prefix: Vec<Option<Refusal>> = prefix
        .iter()
        .map(|g| old.params.registration(g.n, median_n, g.mixed).err())
        .collect();
    let same = prefix.len() == kept
        && prefix
            .iter()
            .zip(&old.accessions)
            .zip(&old.meta)
            .zip(&refused_prefix)
            .all(|(((g, a), m), r)| {
                g.key.accession == *a
                    && g.key.snapshot == m.snapshot
                    && g.key.public_date == m.public_date
                    && (old.chain_version < 2 || g.profile_hash == m.profile_hash)
                    && (old.chain_version < 3 || *r == m.refused)
            });
    if !same {
        return Err(CoverError::File(format!(
            "the genome list differs from the table before snapshot {from_snapshot}: \
             rebuild from an earlier snapshot"
        )));
    }
    let refused: Vec<Option<Refusal>> = genomes
        .iter()
        .map(|g| old.params.registration(g.n, median_n, g.mixed).err())
        .collect();
    let eligible: Vec<bool> = refused.iter().map(Option::is_none).collect();
    let accessions: Vec<String> = genomes.iter().map(|g| g.key.accession.clone()).collect();
    let n = accessions.len();
    let d = |a: usize, b: usize| dist(&accessions[a], &accessions[b]);
    let mut founders = Vec::new();
    let mut primary = Vec::new();
    for li in 0..old.params.levels.len() {
        let mut f: Vec<usize> = old.founders[li]
            .iter()
            .copied()
            .filter(|&x| x < kept)
            .collect();
        let mut p: Vec<Option<usize>> = old.primary[li][..kept].to_vec();
        p.resize(n, None);
        extend_level(&mut f, &mut p, kept, &eligible, &d, old.params.sep(li));
        founders.push(f);
        primary.push(p);
    }
    let meta = genomes
        .iter()
        .zip(refused)
        .map(|(g, refused)| Meta {
            snapshot: g.key.snapshot,
            public_date: g.key.public_date.clone(),
            profile_hash: g.profile_hash.clone(),
            refused,
        })
        .collect();
    Ok((
        Table {
            params: old.params.clone(),
            species: old.species.clone(),
            version: old.version,
            chain_version: old.chain_version,
            accessions,
            meta,
            founders,
            primary,
        },
        kept,
    ))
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
        let p = Params::default();
        assert_eq!(p.registration(1000, 1000, false), Ok(()));
        // exactly half is not below half
        assert_eq!(p.registration(500, 1000, false), Ok(()));
        assert_eq!(
            p.registration(499, 1000, false),
            Err(Refusal::LowN {
                n: 499,
                median: 1000
            })
        );
        assert_eq!(p.registration(1000, 1000, true), Err(Refusal::Mixed));
        // the rule is a parameter: a table that does not refuse mixtures, or refuses at 1/3
        let q = Params {
            refuse_mixed: false,
            low_n_num: 1,
            low_n_den: 3,
            ..Params::default()
        };
        assert_eq!(q.registration(1000, 1000, true), Ok(()));
        assert_eq!(q.registration(334, 1000, false), Ok(()));
        assert!(q.registration(333, 1000, false).is_err());
    }
}
