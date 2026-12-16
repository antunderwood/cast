# Bridge test set (issue 102)

Four hand-built genomes (`make_bridge_genomes.py`) for the bridge marks of the
merged view (`docs/SPEC.md` 7.9, spec issue 101). The m4 set has bridges at t50
and t25 only. This set has one at t5.

Slots as in the m4 set: each substitution adds exactly 1 to d, the
recombination filter removes none. P is 10 slots. X has none, Y has all of P,
Z has 5 of P, W has P without one slot that Z lacks.

| | X | Y | Z |
| --- | --- | --- | --- |
| Y | 10 | | |
| Z | 5 | 5 | |
| W | 9 | 1 | 4 |

(`cast dist` agrees: d 10, 5, 5, 9, 1, 4; every pair has n above 59,000.)

The order is by first public date: X, Y, Z, W. The leader rule gives:

| Genome | t250 to t10 | t5 | t2 | t0 |
| --- | --- | --- | --- | --- |
| X | founds | founds | founds | founds |
| Y (10 from X) | in X (10 <= t10) | founds (10 > 5) | founds | founds |
| Z (5 from X and Y) | in X | in X (5 <= 5) | founds (5 > 2) | founds |
| W (9 from X, 1 from Y) | in X | in Y (first founder within 5 is Y; X is 9) | in Y (1 <= 2) | founds (1 > 0) |

The 90% rule holds for every pair. Lists of genomes within t (filtered d):

- t5: Y lists nothing (X is 10). Z lists X (5) and Y (5). W lists Y (1) and Z (4).
- t2: W lists Y (1). Nothing else.
- t0: nothing.
- t10 and coarser: no link between two clusters (Y, Z and W are in X).

Links between two clusters at t5: Z (cluster X) to Y (cluster Y), and W
(cluster Y) to Z (cluster X). Genomes on the X side: Z only. Genomes on the Y
side: Y and W. So the join X and Y at t5 has 2 links, 1 and 2 genomes, and is a
bridge held by Z alone: `bridge_genomes` is `BR_Z.1`. At t2, t0 and t10 to t250
there is no join, so no bridge. In the merged view, `bridge_joins` is 1 for
cluster X and for cluster Y at t5, and 0 everywhere else.

Why 5 and 5: the issue text asks for a genome 3 SNPs from each of two founders
10 SNPs apart. That cannot exist: d(X,Y) is at most 3 + 3 = 6. With 10 apart,
the nearest equal split is 5 and 5, which is within t5 and above t2.
