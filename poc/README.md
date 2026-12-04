# Proof of concept

Python, simulation only. Reference behaviour for the Rust implementation.

- `cast.py` - site IDs (k=31, 60-bit flank pair), profiles, distance, pairwise
  recombination filter, site-keyed sketch, priority-rule and greedy nomenclature.
- `sim.py` - 60 isolates, 3 lineages, 40-isolate outbreak, IS repeats, hypervariable
  loci, accessory gain/loss, indels, two 15 kb recombination imports, fragmented
  assemblies, plus a second "lab" assembly for 10 isolates.
- `refsnp.py` - reference-based comparator (minimap2 asm10, cs-tag base calls,
  multi-alignment masking), emulating a snippy-ctg / CSP2 style pipeline.
- `analyse.py` - runs everything, writes results.json.

Run: `python3 sim.py data && python3 analyse.py data out`. Needs numpy and mappy.

Simplified mutation model. A sanity check, not evidence.
