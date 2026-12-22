//! CAST: context-addressed site typing.
//!
//! A *site* is the middle base of an odd-length k-mer. Its identifier is the two
//! flanks, 2 bits per base, canonicalised over strands (docs/SPEC.md section 2).
//! A *profile* is the set of (site, allele) pairs whose flanks occur once in that
//! genome. The distance between two isolates is the number of shared sites with
//! different alleles, `d`, always given with the number of shared sites, `n`.
//!
//! The 2-bit split k-mer idea follows SKA (Harris 2018) and ska.rust; this crate
//! does not yet depend on ska.rust (milestone 1, ticket 7 compares with it).

pub mod bracket;
pub mod cluster;
pub mod cover;
pub mod cover_bundle;
pub mod distance;
pub mod federation;
pub mod io;
pub mod mask;
pub mod minn;
pub mod name;
pub mod name_assign;
pub mod name_merged;
pub mod name_migrate;
pub mod name_query;
pub mod name_records;
pub mod name_triangle;
pub mod profile;
pub mod recomb;
mod site;
pub mod sketch;
pub mod spoken;
pub mod wcsig;

pub use distance::{distance, Comparison, VersionError};
pub use io::{read_assembly, read_profile, write_profile, CastIoError, Contig};
pub use profile::{
    profile_assembly, profile_assembly_masked, profile_assembly_threads, InputType, Profile,
    ProfileError, Site, SitePosition, WindowCounts,
};
pub use recomb::{
    filtered_distance, threshold, FilterParams, FilteredComparison, ParamError, DEFAULT_ALPHA,
    DEFAULT_WINDOW,
};
pub use sketch::{
    compare_sketches, read_sketch, site_hash, write_sketch, Sketch, SketchComparison,
    SketchIoError, SketchMismatch, SKETCH_SCALE,
};

/// Spec version written into every profile (docs/SPEC.md section 1). Until the
/// first release it is `cast:1-dev.N` (issue 31). Raise N by 1 in the same change
/// as any change that can change a profile: its sites, alleles, hash or layout.
/// The pinned profile hashes in tests/determinism.rs and tests/feedback_m1.rs
/// then fail; record the new values there (the version is part of the hash).
pub const SPEC_VERSION: &str = "cast:1-dev.1";

/// A test-only spec version of a second major version, for the tests of `cast
/// name migrate` (issue 87): profiles made with
/// [`profile::profile_assembly_test_version`] carry it. Only builds with the
/// feature `test-versions` have it, and only the tests switch that on, so no
/// released binary reads two spec versions.
/// The tests tie v1 to [`SPEC_VERSION`]: a bump of N, or a real major
/// version 2, means the migration test files and expected labels change too.
#[cfg(feature = "test-versions")]
pub const TEST_V2_SPEC_VERSION: &str = "cast:2-test.1";

/// Default k-mer length: 15-base flanks either side of the site (docs/SPEC.md 2.1).
pub const DEFAULT_K: usize = 31;
