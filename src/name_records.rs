//! Reading the records that `cast name build` and `cast name assign` write
//! (record 0013), for `cast name assign`, `cast name build --previous` and
//! `cast name merged` (issue 64).
//!
//! A small JSON reader is enough: the records are written by `cast` with a
//! fixed layout. No JSON library is needed.

use crate::name::{
    check_spec, check_table, order_key, read_founder_table, FounderTable, NameError, PublicGenome,
    LADDER,
};
use std::collections::{HashMap, HashSet};
use std::io::{BufRead, BufReader};
use std::path::{Path, PathBuf};

/// Call `f` with each line of a JSON lines file as a JSON value, with its line
/// number (counted from 1, blank lines included). Blank lines (empty or white
/// space only) are skipped. One line is held in memory at a time.
pub(crate) fn read_json_lines(
    path: &Path,
    mut f: impl FnMut(usize, Json) -> Result<(), NameError>,
) -> Result<(), NameError> {
    let io = |source| NameError::Io {
        path: path.to_path_buf(),
        source,
    };
    let file = std::fs::File::open(path).map_err(io)?;
    for (i, line) in BufReader::new(file).lines().enumerate() {
        let line = line.map_err(io)?;
        if line.trim().is_empty() {
            continue;
        }
        let v = Json::parse(&line).map_err(|reason| NameError::Format {
            path: path.to_path_buf(),
            line: i + 1,
            reason,
        })?;
        f(i + 1, v)?;
    }
    Ok(())
}

/// The string value of `key` in an object.
pub(crate) fn json_string(o: &Json, key: &str) -> Result<String, String> {
    match o.get(key) {
        Some(Json::Str(x)) => Ok(x.clone()),
        _ => Err(format!("no string {key}")),
    }
}

/// The list value of `key` in an object.
pub(crate) fn json_list<'a>(o: &'a Json, key: &str) -> Result<&'a [Json], String> {
    match o.get(key) {
        Some(Json::Arr(x)) => Ok(x),
        _ => Err(format!("no list {key}")),
    }
}

/// The value of `key` in an object as a whole number (digits only).
pub(crate) fn json_u64(o: &Json, key: &str) -> Result<u64, String> {
    match o.get(key) {
        Some(Json::Num(x)) if !x.is_empty() && x.bytes().all(|b| b.is_ascii_digit()) => {
            x.parse().map_err(|_| format!("{key} {x} is too large"))
        }
        _ => Err(format!("no whole number {key}")),
    }
}

/// The `t` of each level of a record, checked against [`LADDER`]: the levels
/// must be the first `len` levels of the ladder, coarse to fine.
pub(crate) fn check_level_ts(levels: &[Json]) -> Result<(), String> {
    if levels.len() > LADDER.len() {
        return Err(format!("more than {} levels", LADDER.len()));
    }
    for (i, l) in levels.iter().enumerate() {
        if json_u64(l, "t")? != LADDER[i] {
            return Err(format!("level {} must have t {}", i + 1, LADDER[i]));
        }
    }
    Ok(())
}

/// The founder table of `--previous` and the public genomes of its records
/// (`--previous-records`), for `cast name build` (issue 64). The table is
/// checked first ([`check_table`], species `species`), then the records
/// against it ([`read_public_records`]).
pub fn read_previous(
    table: &Path,
    records: &[PathBuf],
    species: &str,
) -> Result<(FounderTable, Vec<PublicGenome>), NameError> {
    let t = read_founder_table(table)?;
    check_table(&t, Some(species))?;
    let g = read_public_records(records, &t)?;
    Ok((t, g))
}

/// The public genomes of the records of `cast name build` (issue 64), checked
/// against the founder table they were made with, in order-key order (SPEC
/// 7.3 step 1).
///
/// Refused: a record of another spec version or species (checked first, so a
/// record of another version is refused with that reason whatever else it
/// holds); a private record; a record whose snapshot is not in the table; an
/// accession given twice; a record without 8 levels; a founder that is not a
/// founder of that level in the table; a founder of the table without a
/// record, or whose record has another profile hash or other founders. A
/// genome that founds nowhere is not in the table, so a missing record of such
/// a genome cannot be seen: the records must be complete (all records of every
/// run up to the table).
pub fn read_public_records(
    paths: &[PathBuf],
    table: &FounderTable,
) -> Result<Vec<PublicGenome>, NameError> {
    let snap_index: HashMap<&str, usize> = table
        .snapshots
        .iter()
        .enumerate()
        .map(|(i, s)| (s.as_str(), i))
        .collect();
    let rows: HashMap<&str, usize> = table
        .rows
        .iter()
        .enumerate()
        .map(|(i, r)| (r.accession.as_str(), i))
        .collect();
    let mut seen = HashSet::new();
    let mut out = Vec::new();
    for path in paths {
        read_json_lines(path, |line, v| {
            let at = |e: NameError| NameError::InRecord {
                path: path.clone(),
                line,
                source: Box::new(e),
            };
            let bad = |reason: String| NameError::Format {
                path: path.clone(),
                line,
                reason,
            };
            let accession = json_string(&v, "accession").map_err(bad)?;
            let what = format!("record of {accession}");
            let spec = json_string(&v, "spec_version").map_err(bad)?;
            check_spec(what.clone(), &spec).map_err(at)?;
            let species = json_string(&v, "species").map_err(bad)?;
            if species != table.species {
                return Err(at(NameError::SpeciesMismatch {
                    what,
                    found: species,
                    expected: table.species.clone(),
                }));
            }
            let g = public_genome(&v).map_err(bad)?;
            if !snap_index.contains_key(g.snapshot_id.as_str()) {
                return Err(bad(format!(
                    "{}: snapshot {} is not in the founder table; give the records of the \
                     runs that made the table",
                    g.accession, g.snapshot_id
                )));
            }
            for (level, f) in g.founders.iter().enumerate() {
                let ok = rows
                    .get(f.as_str())
                    .is_some_and(|&r| table.rows[r].founds_at <= level);
                if !ok {
                    return Err(bad(format!(
                        "{}: founder {f} at t{} is not a founder of that level in the table",
                        g.accession, LADDER[level]
                    )));
                }
            }
            if let Some(&r) = rows.get(g.accession.as_str()) {
                let row = &table.rows[r];
                if row.profile_hash != g.profile_hash || row.founders != g.founders {
                    return Err(bad(format!(
                        "{}: the record differs from its row in the founder table",
                        g.accession
                    )));
                }
            }
            if !seen.insert(g.accession.clone()) {
                return Err(at(NameError::AccessionRepeated(g.accession)));
            }
            out.push(g);
            Ok(())
        })?;
    }
    for r in &table.rows {
        if !seen.contains(&r.accession) {
            return Err(NameError::Records(format!(
                "founder {} of the table has no record; give the records of every run up to the table",
                r.accession
            )));
        }
    }
    out.sort_by(|a, b| {
        let key = |g: &PublicGenome| snap_index[g.snapshot_id.as_str()];
        order_key(key(a), &a.first_public_date, &a.accession).cmp(&order_key(
            key(b),
            &b.first_public_date,
            &b.accession,
        ))
    });
    Ok(out)
}

fn public_genome(v: &Json) -> Result<PublicGenome, String> {
    if v.get("private").is_some() {
        return Err("a record of a private isolate is not a public genome".into());
    }
    let levels = json_list(v, "levels")?;
    if levels.len() != LADDER.len() {
        return Err(format!("expected {} levels", LADDER.len()));
    }
    check_level_ts(levels)?;
    let mut founders: [String; 8] = Default::default();
    for (i, l) in levels.iter().enumerate() {
        founders[i] = json_string(l, "founder")?;
    }
    Ok(PublicGenome {
        accession: json_string(v, "accession")?,
        profile_hash: json_string(v, "profile_hash")?,
        snapshot_id: json_string(v, "snapshot_id")?,
        first_public_date: json_string(v, "first_public_date")?,
        founders,
    })
}

/// A small JSON value: enough to read the records that `cast` writes.
#[derive(Debug, Clone, PartialEq)]
pub(crate) enum Json {
    Null,
    Bool(bool),
    /// The number as written.
    Num(String),
    Str(String),
    Arr(Vec<Json>),
    Obj(Vec<(String, Json)>),
}

impl Json {
    pub(crate) fn get(&self, key: &str) -> Option<&Json> {
        match self {
            Json::Obj(kv) => kv.iter().find(|(k, _)| k == key).map(|(_, v)| v),
            _ => None,
        }
    }

    pub(crate) fn parse(text: &str) -> Result<Json, String> {
        let b = text.as_bytes();
        let mut at = 0;
        let v = value(b, &mut at, 0)?;
        skip_ws(b, &mut at);
        if at != b.len() {
            return Err(format!("JSON: text after the value at byte {at}"));
        }
        Ok(v)
    }
}

fn skip_ws(b: &[u8], at: &mut usize) {
    while *at < b.len() && matches!(b[*at], b' ' | b'\t' | b'\r' | b'\n') {
        *at += 1;
    }
}

fn expect(b: &[u8], at: &mut usize, c: u8) -> Result<(), String> {
    skip_ws(b, at);
    if b.get(*at) == Some(&c) {
        *at += 1;
        Ok(())
    } else {
        Err(format!("JSON: expected '{}' at byte {}", c as char, *at))
    }
}

/// Nesting deeper than this is refused: the records of `cast` nest 4 deep, and
/// a cap keeps a hostile file from exhausting the stack.
const MAX_DEPTH: usize = 64;

fn value(b: &[u8], at: &mut usize, depth: usize) -> Result<Json, String> {
    if depth >= MAX_DEPTH {
        return Err(format!(
            "JSON: nested more than {MAX_DEPTH} deep at byte {}",
            *at
        ));
    }
    skip_ws(b, at);
    let rest = &b[*at..];
    match rest.first() {
        Some(b'{') => {
            *at += 1;
            let mut kv = Vec::new();
            skip_ws(b, at);
            if b.get(*at) == Some(&b'}') {
                *at += 1;
                return Ok(Json::Obj(kv));
            }
            loop {
                skip_ws(b, at);
                let k = string(b, at)?;
                expect(b, at, b':')?;
                kv.push((k, value(b, at, depth + 1)?));
                skip_ws(b, at);
                match b.get(*at) {
                    Some(b',') => *at += 1,
                    Some(b'}') => {
                        *at += 1;
                        return Ok(Json::Obj(kv));
                    }
                    _ => return Err(format!("JSON: expected ',' or '}}' at byte {}", *at)),
                }
            }
        }
        Some(b'[') => {
            *at += 1;
            let mut v = Vec::new();
            skip_ws(b, at);
            if b.get(*at) == Some(&b']') {
                *at += 1;
                return Ok(Json::Arr(v));
            }
            loop {
                v.push(value(b, at, depth + 1)?);
                skip_ws(b, at);
                match b.get(*at) {
                    Some(b',') => *at += 1,
                    Some(b']') => {
                        *at += 1;
                        return Ok(Json::Arr(v));
                    }
                    _ => return Err(format!("JSON: expected ',' or ']' at byte {}", *at)),
                }
            }
        }
        Some(b'"') => Ok(Json::Str(string(b, at)?)),
        _ if rest.starts_with(b"null") => {
            *at += 4;
            Ok(Json::Null)
        }
        _ if rest.starts_with(b"true") => {
            *at += 4;
            Ok(Json::Bool(true))
        }
        _ if rest.starts_with(b"false") => {
            *at += 5;
            Ok(Json::Bool(false))
        }
        Some(c) if *c == b'-' || c.is_ascii_digit() => {
            let start = *at;
            while *at < b.len() && matches!(b[*at], b'-' | b'+' | b'.' | b'e' | b'E' | b'0'..=b'9')
            {
                *at += 1;
            }
            Ok(Json::Num(
                String::from_utf8_lossy(&b[start..*at]).into_owned(),
            ))
        }
        _ => Err(format!("JSON: no value at byte {}", *at)),
    }
}

fn string(b: &[u8], at: &mut usize) -> Result<String, String> {
    if b.get(*at) != Some(&b'"') {
        return Err(format!("JSON: expected a string at byte {}", *at));
    }
    *at += 1;
    let mut out: Vec<u8> = Vec::new();
    loop {
        match b.get(*at) {
            None => return Err("JSON: string not closed".into()),
            Some(b'"') => {
                *at += 1;
                return String::from_utf8(out).map_err(|_| "JSON: string is not UTF-8".into());
            }
            Some(b'\\') => {
                let c = *b.get(*at + 1).ok_or("JSON: string not closed")?;
                *at += 2;
                match c {
                    b'"' | b'\\' | b'/' => out.push(c),
                    b'n' => out.push(b'\n'),
                    b't' => out.push(b'\t'),
                    b'r' => out.push(b'\r'),
                    b'b' => out.push(8),
                    b'f' => out.push(12),
                    b'u' => {
                        let hex = b.get(*at..*at + 4).ok_or("JSON: short \\u escape")?;
                        let code = std::str::from_utf8(hex)
                            .ok()
                            .and_then(|h| u32::from_str_radix(h, 16).ok())
                            .ok_or("JSON: bad \\u escape")?;
                        let ch =
                            char::from_u32(code).ok_or("JSON: \\u escape is not a character")?;
                        let mut buf = [0u8; 4];
                        out.extend_from_slice(ch.encode_utf8(&mut buf).as_bytes());
                        *at += 4;
                    }
                    _ => return Err(format!("JSON: bad escape at byte {}", *at - 1)),
                }
            }
            Some(&c) => {
                out.push(c);
                *at += 1;
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn json_reads_what_cast_writes() {
        let v = Json::parse(r#"{"a":"x\"\\\u000a","b":[1,-2.5,null,true],"c":{}}"#).unwrap();
        assert_eq!(v.get("a"), Some(&Json::Str("x\"\\\n".into())));
        assert_eq!(
            v.get("b"),
            Some(&Json::Arr(vec![
                Json::Num("1".into()),
                Json::Num("-2.5".into()),
                Json::Null,
                Json::Bool(true)
            ]))
        );
        assert_eq!(v.get("c"), Some(&Json::Obj(vec![])));
        assert!(Json::parse(r#"{"a":1"#).is_err());
        assert!(Json::parse(r#"{"a":1} x"#).is_err());
        assert!(Json::parse(r#"{"a":}"#).is_err());
        assert!(Json::parse(r#"{"a":"x"#).is_err());
    }

    #[test]
    fn json_depth_is_capped() {
        let ok = format!("{}{}", "[".repeat(MAX_DEPTH), "]".repeat(MAX_DEPTH));
        assert!(Json::parse(&ok).is_ok());
        let deep = format!("{}{}", "[".repeat(MAX_DEPTH + 1), "]".repeat(MAX_DEPTH + 1));
        assert!(Json::parse(&deep)
            .unwrap_err()
            .contains("nested more than 64"));
    }

    #[test]
    fn json_u64_reads_digits_only() {
        let v = Json::parse(r#"{"a":250,"b":-1,"c":2.5,"d":"7"}"#).unwrap();
        assert_eq!(json_u64(&v, "a"), Ok(250));
        for k in ["b", "c", "d", "e"] {
            assert!(json_u64(&v, k).is_err(), "{k}");
        }
    }
}
