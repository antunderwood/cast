# Milestone 3 test files: site-keyed sketch (issue 49)

`a.castp`, `b.castp` and `c.castp` are profile files (record 0010) written by
`make_sketch_profiles.py` with plain Python integers. That script shares no code
with `src/sketch.rs`. To write the files and print the values below:

    python3 tests/test-files/m3/make_sketch_profiles.py

With `--check-poc`, the script also computes every hash below with `mix64` in
`poc/cast.py` (numpy) and stops if one differs:

    python3 tests/test-files/m3/make_sketch_profiles.py --check-poc

All files are k = 31, input type assembly, spec version from `src/lib.rs`. A site
is kept in the sketch if `H <= 18446744073709551`, that is `(2^64 - 1) // 1000`,
which is exactly SPEC 5 `H < 2^64 / 1000`.

| id | H | kept | A | B | C |
| --- | --- | --- | --- | --- | --- |
| 1 | 6238072747940578789 | no | A | C | A |
| 2 | 15839785061582574730 | no | T | T | G |
| 3 | 2185194620014831856 | no | G | | |
| 4 | 13232826040865663252 | no | | A | |
| 1187 | 5125182048674490 | yes | A | A | |
| 1600 | 15435432680463397 | yes | C | T | |
| 1990 | 6006659854430939 | yes | G | | |
| 2025 | 18279323766572949 | yes | | C | |

Sketches, by hand from the table: A = {1187 A, 1600 C, 1990 G}, B = {1187 A,
1600 T, 2025 C}, C = {} (empty).

Expected `cast sketch-dist` values (scale 1000):

| pair | a_entries | b_entries | shared | mismatches | site_jaccard | mismatch_rate | est_substitutions |
| --- | --- | --- | --- | --- | --- | --- | --- |
| A, B | 3 | 3 | 2 | 1 | 2 / 4 = 0.500000 | 1 / 2 = 0.500000 | 1000 |
| A, C | 3 | 0 | 0 | 0 | 0 / 3 = 0.000000 | NA (no shared site) | NA (no shared site) |
| C, C | 0 | 0 | 0 | 0 | NA (both empty) | NA | NA |

Check of spec rule 4 (exact on shared sites): on the full profiles, A and B
share ids 1, 2, 1187 and 1600, so `d` = 2 (ids 1 and 1600) and `n` = 4. On the
kept sites only (1187, 1600), `d` = 1 and `n` = 2, the same as `mismatches` and
`shared`.

Hash vectors for the unit test (id, H): (0, 0), (1, 6238072747940578789),
(2^60 - 1 = 1152921504606846975, 14183406112222320647),
(81985529216486895, 12880392674509918508), (1187, 5125182048674490). The keep
rule at its edge: H = 18446744073709551 is kept, H = 18446744073709552 is not.
The identifiers with exactly these hashes, found by inverting the finaliser, are
2515978590580126753 and 15664269394383120989 (wider than 60 bits, so not k = 31
sites; the unit test uses them for the hash and the rule only).
