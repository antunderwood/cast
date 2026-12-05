"""Make the report tables from results/comparisons.tsv and results/errors.tsv.
Usage: python3 scripts/tables.py  (run from analysis/nanopore). Prints Markdown."""
import csv, re, collections
SP = {"AJ292": "Klebsiella variicola", "AMtb-1": "Mycobacterium tuberculosis", "ATCC-10708": "Salmonella enterica",
      "ATCC-17802": "Vibrio parahaemolyticus", "ATCC-19119": "Listeria ivanovii", "ATCC-25922": "Escherichia coli",
      "ATCC-33560": "Campylobacter jejuni", "ATCC-35221": "Campylobacter lari", "ATCC-35897": "Listeria welshimeri",
      "ATCC-BAA-679": "Listeria monocytogenes", "BPH2947": "Staphylococcus aureus", "KPC2": "Klebsiella pneumoniae",
      "MMC234": "Streptococcus dysgalactiae", "RDH275": "Streptococcus pyogenes"}
R = {(x["isolate"], x["mask"], x["A"], x["B"]): x for x in csv.DictReader(open("results/comparisons.tsv"), delimiter="\t")}
def g(i, m, a, b, f="d"):
    x = R.get((i, m, a, b)); return "NA" if x is None else (x[f] if f == "d" else f"{100*float(x[f]):.1f}")
print("## Table 1. Substitution errors per genome against the hybrid truth (d at shared sites)\n")
print("| Isolate | Species | ONT 100x raw | ONT 30x raw | Illumina raw | ONT 100x masked | ONT 30x masked | Illumina masked (literal rule) | Illumina masked (agreement rule) |")
print("| --- | --- | --- | --- | --- | --- | --- | --- | --- |")
for i in SP:
    print(f"| {i} | *{SP[i]}* | {g(i,'nomask','ont100','truth')} | {g(i,'nomask','ont30','truth')} | {g(i,'nomask','ill','truth')} | "
          f"{g(i,'uniqfirst','ont100','truth')} | {g(i,'uniqfirst','ont30','truth')} | {g(i,'uniqfirst','ill','truth')} | {g(i,'uniqfirst_ref','ill','truth')} |")
print("\n## Table 2. Sites kept after the mask (% of truth sites shared), and ONT versus Illumina\n")
print("| Isolate | ONT 100x sites kept | ONT 30x sites kept | Illumina sites kept | ONT 100x vs Illumina d (literal / agreement) | ONT 30x vs Illumina d (literal / agreement) | ONT 100x vs Illumina shared fraction |")
print("| --- | --- | --- | --- | --- | --- | --- |")
for i in SP:
    print(f"| {i} | {g(i,'uniqfirst','ont100','truth','recovery_B')} | {g(i,'uniqfirst','ont30','truth','recovery_B')} | {g(i,'uniqfirst','ill','truth','recovery_B')} | "
          f"{g(i,'uniqfirst','ont100','ill')} / {g(i,'uniqfirst_ref','ont100','ill')} | {g(i,'uniqfirst','ont30','ill')} / {g(i,'uniqfirst_ref','ont30','ill')} | {g(i,'uniqfirst','ont100','ill','shared_frac')} |")
print("\n## Table 3. Effect of mask order (sum of d over isolates)\n")
print("| Comparison | No mask | Literal order (mask, then single-copy test) | Single-copy test first | Single-copy test first, agreement rule |")
print("| --- | --- | --- | --- | --- |")
for a, b in [("ill","truth"),("ont100","truth"),("ont30","truth"),("ont100","ill"),("ont30","ill")]:
    s = [sum(int(x["d"]) for k, x in R.items() if k[1]==m and k[2]==a and k[3]==b) for m in ("nomask","mask","uniqfirst","uniqfirst_ref")]
    print(f"| {a} vs {b} | " + " | ".join(map(str, s)) + " |")
E = [x for x in csv.DictReader(open("results/errors.tsv"), delimiter="\t") if x["mask"]=="nomask" and x["A"] in ("ont100","ont30") and x["B"]=="truth"]
print("\n## Table 4. Sequence context of unmasked ONT errors (distinct truth sites, 100x and 30x pooled)\n")
print("| Isolate | Distinct sites | In TTCRGG / CCYGAA (within 5 bp) | In Dcm CCWGG | Homopolymer of 5 or more in 21 bp |")
print("| --- | --- | --- | --- | --- |")
by = collections.defaultdict(dict)
for x in E: by[x["isolate"]][(x["ctg_B"], x["pos_B"])] = x
for i in SP:
    if i not in by: continue
    v = list(by[i].values())
    t = sum(bool(re.search("TTC[AG]GG|CC[CT]GAA", x["context_B_21bp"][5:16])) for x in v)
    d = sum(x["dcm_CCWGG"]=="True" for x in v); h = sum(int(x["max_homopolymer_21bp"])>=5 for x in v)
    print(f"| {i} | {len(v)} | {t} | {d} | {h} |")
