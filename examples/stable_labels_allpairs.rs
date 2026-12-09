//! All-pairs `d` and `n` (unfiltered, and filtered with one or more parameter
//! sets) over a list of CAST profiles, for the stable-label study
//! (analysis/stable_labels/README.md). Profiles are read in blocks, so memory
//! stays bounded (a Salmonella profile takes about 80 MB).
//!
//! The recombination filter runs only where unfiltered `d` is at most
//! FILTER_MAX (it takes about 1 s per Salmonella pair); elsewhere the filtered
//! columns read NA.
//!
//! Usage:
//!   cargo run --release --example stable_labels_allpairs -- \
//!       LIST.tsv OUT.tsv BLOCK THREADS FILTER_MAX W:ALPHA[,W:ALPHA...]
//! LIST.tsv: name <tab> profile path (no header). OUT.tsv rows are sorted by
//! the positions of a and b in LIST.tsv, so the file is the same for every
//! thread count.

use anyhow::{bail, Context, Result};
use std::io::Write;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::Mutex;

fn main() -> Result<()> {
    let a: Vec<String> = std::env::args().collect();
    if a.len() != 7 {
        bail!("usage: stable_labels_allpairs LIST.tsv OUT.tsv BLOCK THREADS FILTER_MAX W:ALPHA[,W:ALPHA...]");
    }
    let list = std::fs::read_to_string(&a[1]).with_context(|| a[1].clone())?;
    let items: Vec<(String, std::path::PathBuf)> = list
        .lines()
        .filter(|l| !l.is_empty())
        .map(|l| {
            let (x, y) = l.split_once('\t').context("no tab in LIST line")?;
            Ok((x.to_string(), y.into()))
        })
        .collect::<Result<_>>()?;
    let block: usize = a[3].parse()?;
    let threads: usize = a[4].parse()?;
    let fmax: u64 = a[5].parse()?;
    let params: Vec<cast::FilterParams> = a[6]
        .split(',')
        .map(|s| {
            let (w, al) = s.split_once(':').context("parameter set is not W:ALPHA")?;
            Ok(cast::FilterParams::new(w.parse()?, al.parse()?)?)
        })
        .collect::<Result<_>>()?;
    let n = items.len();
    let nb = n.div_ceil(block);
    let rows = Mutex::new(Vec::<(usize, usize, String)>::new());
    let load = |bi: usize| -> Result<Vec<cast::Profile>> {
        items[bi * block..((bi + 1) * block).min(n)]
            .iter()
            .map(|(_, p)| cast::read_profile(p).with_context(|| p.display().to_string()))
            .collect()
    };
    for bi in 0..nb {
        let pa = load(bi)?;
        for bj in bi..nb {
            let pb = if bj == bi { None } else { Some(load(bj)?) };
            let pbr: &Vec<cast::Profile> = pb.as_ref().unwrap_or(&pa);
            let jobs: Vec<(usize, usize)> = (0..pa.len())
                .flat_map(|i| (0..pbr.len()).map(move |j| (i, j)))
                .filter(|&(i, j)| bj != bi || j > i)
                .collect();
            let next = AtomicUsize::new(0);
            std::thread::scope(|s| {
                for _ in 0..threads {
                    s.spawn(|| loop {
                        let k = next.fetch_add(1, Ordering::Relaxed);
                        if k >= jobs.len() {
                            break;
                        }
                        let (i, j) = jobs[k];
                        let (x, y) = (&pa[i], &pbr[j]);
                        let c = cast::distance(x, y).expect("same spec version");
                        let mut line = format!("{}\t{}", c.d, c.n);
                        for p in &params {
                            if c.d <= fmax {
                                let r = cast::filtered_distance(x, y, p).expect("checked above");
                                line += &format!("\t{}\t{}", r.filtered.d, r.filtered.n);
                            } else {
                                line += "\tNA\tNA";
                            }
                        }
                        rows.lock().expect("no panic while held").push((
                            bi * block + i,
                            bj * block + j,
                            line,
                        ));
                    });
                }
            });
            eprintln!("block {bi} x {bj} done");
        }
    }
    let mut rows = rows.into_inner().expect("no panic while held");
    rows.sort();
    let mut out = std::io::BufWriter::new(std::fs::File::create(&a[2])?);
    write!(out, "a\tb\td\tn")?;
    for p in &params {
        let (w, al) = (p.window(), p.alpha());
        write!(out, "\td_f_{w}_{al}\tn_f_{w}_{al}")?;
    }
    writeln!(out)?;
    for (i, j, l) in rows {
        writeln!(out, "{}\t{}\t{}", items[i].0, items[j].0, l)?;
    }
    Ok(())
}
