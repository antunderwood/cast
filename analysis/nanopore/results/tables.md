## Table 1. Substitution errors per genome against the hybrid truth (d at shared sites)

| Isolate | Species | ONT 100x raw | ONT 30x raw | Illumina raw | ONT 100x masked | ONT 30x masked | Illumina masked (literal rule) | Illumina masked (agreement rule) |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| AJ292 | *Klebsiella variicola* | 0 | 0 | 5 | 0 | 0 | 1 | 0 |
| AMtb-1 | *Mycobacterium tuberculosis* | 0 | 2 | 29 | 0 | 0 | 3 | 0 |
| ATCC-10708 | *Salmonella enterica* | 5 | 8 | 1 | 0 | 0 | 0 | 0 |
| ATCC-17802 | *Vibrio parahaemolyticus* | 5 | 14 | 0 | 0 | 0 | 0 | 0 |
| ATCC-19119 | *Listeria ivanovii* | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| ATCC-25922 | *Escherichia coli* | 22 | 47 | 0 | 0 | 0 | 0 | 0 |
| ATCC-33560 | *Campylobacter jejuni* | 20 | 29 | 0 | 0 | 0 | 0 | 0 |
| ATCC-35221 | *Campylobacter lari* | 20 | 49 | 0 | 0 | 0 | 0 | 0 |
| ATCC-35897 | *Listeria welshimeri* | 0 | 1 | 0 | 0 | 0 | 0 | 0 |
| ATCC-BAA-679 | *Listeria monocytogenes* | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| BPH2947 | *Staphylococcus aureus* | 2 | 1 | NA | 0 | 0 | NA | NA |
| KPC2 | *Klebsiella pneumoniae* | 1 | 7 | 3 | 0 | 0 | 1 | 0 |
| MMC234 | *Streptococcus dysgalactiae* | 7 | 17 | 22 | 0 | 0 | 3 | 0 |
| RDH275 | *Streptococcus pyogenes* | 0 | 0 | 17 | 0 | 0 | 10 | 0 |

## Table 2. Sites kept after the mask (% of truth sites shared), and ONT versus Illumina

| Isolate | ONT 100x sites kept | ONT 30x sites kept | Illumina sites kept | ONT 100x vs Illumina d (literal / agreement) | ONT 30x vs Illumina d (literal / agreement) | ONT 100x vs Illumina shared fraction |
| --- | --- | --- | --- | --- | --- | --- |
| AJ292 | 93.6 | 81.9 | 98.4 | 1 / 0 | 1 / 0 | 98.6 |
| AMtb-1 | 89.5 | 75.7 | 95.0 | 3 / 0 | 2 / 0 | 95.2 |
| ATCC-10708 | 93.9 | 82.7 | 99.2 | 0 / 0 | 0 / 0 | 99.3 |
| ATCC-17802 | 94.2 | 85.7 | 99.4 | 0 / 0 | 0 / 0 | 99.4 |
| ATCC-19119 | 95.8 | 87.7 | 99.4 | 0 / 0 | 0 / 0 | 99.4 |
| ATCC-25922 | 93.5 | 79.0 | 98.8 | 0 / 0 | 0 / 0 | 98.8 |
| ATCC-33560 | 88.8 | 80.6 | 99.7 | 0 / 0 | 0 / 0 | 99.7 |
| ATCC-35221 | 89.0 | 81.1 | 99.6 | 0 / 0 | 0 / 0 | 99.5 |
| ATCC-35897 | 95.0 | 87.2 | 98.3 | 0 / 0 | 0 / 0 | 98.4 |
| ATCC-BAA-679 | 96.0 | 88.4 | 99.3 | 0 / 0 | 0 / 0 | 99.3 |
| BPH2947 | 96.5 | 88.7 | NA | NA / NA | NA / NA | NA |
| KPC2 | 72.5 | 56.6 | 98.4 | 1 / 0 | 1 / 0 | 98.6 |
| MMC234 | 90.4 | 79.4 | 96.9 | 3 / 0 | 3 / 0 | 96.9 |
| RDH275 | 92.8 | 80.5 | 98.7 | 9 / 0 | 10 / 0 | 98.6 |

## Table 3. Effect of mask order (sum of d over isolates)

| Comparison | No mask | Literal order (mask, then single-copy test) | Single-copy test first | Single-copy test first, agreement rule |
| --- | --- | --- | --- | --- |
| ill vs truth | 77 | 19 | 18 | 0 |
| ont100 vs truth | 82 | 0 | 0 | 0 |
| ont30 vs truth | 175 | 0 | 0 | 0 |
| ont100 vs ill | 155 | 36 | 17 | 0 |
| ont30 vs ill | 251 | 57 | 17 | 0 |

## Table 4. Sequence context of unmasked ONT errors (distinct truth sites, 100x and 30x pooled)

| Isolate | Distinct sites | In TTCRGG / CCYGAA (within 5 bp) | In Dcm CCWGG | Homopolymer of 5 or more in 21 bp |
| --- | --- | --- | --- | --- |
| AMtb-1 | 2 | 0 | 0 | 0 |
| ATCC-10708 | 13 | 0 | 1 | 2 |
| ATCC-17802 | 14 | 0 | 0 | 0 |
| ATCC-25922 | 69 | 1 | 0 | 3 |
| ATCC-33560 | 38 | 33 | 0 | 2 |
| ATCC-35221 | 60 | 0 | 0 | 7 |
| ATCC-35897 | 1 | 0 | 0 | 0 |
| BPH2947 | 3 | 1 | 0 | 1 |
| KPC2 | 7 | 0 | 0 | 0 |
| MMC234 | 22 | 0 | 13 | 1 |
