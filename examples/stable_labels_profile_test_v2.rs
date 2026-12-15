//! Profile one assembly at k with the test-only second spec version, for the
//! migration check of issue 88 (analysis/stable_labels/migrate_check.sh). A
//! released `cast` knows one spec version, so only this example, built with
//! the dev-dependency feature `test-versions`, can make the "v2" profiles that
//! `cast name migrate` reads in a test build.
//!
//! Usage:
//!   cargo run --release --example stable_labels_profile_test_v2 -- ASSEMBLY OUT.castp K

use anyhow::{bail, Context, Result};
use std::path::Path;

fn main() -> Result<()> {
    let a: Vec<String> = std::env::args().collect();
    if a.len() != 4 {
        bail!("usage: stable_labels_profile_test_v2 ASSEMBLY OUT.castp K");
    }
    let k: usize = a[3].parse().context("K must be a whole number")?;
    let seqs: Vec<Vec<u8>> = cast::read_assembly(Path::new(&a[1]))?
        .into_iter()
        .map(|c| c.seq)
        .collect();
    let (p, _) = cast::profile::profile_assembly_test_version(&seqs, k)?;
    cast::write_profile(Path::new(&a[2]), &p)?;
    Ok(())
}
