"""Why does the mask remove a base? Reads samtools mpileup (with -f) on stdin for one assembly.
Counts masked bases by cause: low depth, deletion-driven or substitution-driven disagreement,
and how many lie within 5 bp of a homopolymer of 4 or more. Usage: mask_reasons.py assembly.fa
Example (AJ292, ONT 100x): minimap2 -ax map-ont ont100.asm.fa ont100.fq.gz | samtools sort -o a.bam;
samtools index a.bam; samtools mpileup -a -B -q 1 -Q 0 -d 0 -f ont100.asm.fa a.bam | python3 mask_reasons.py ont100.asm.fa
"""
import re, sys
from collections import Counter
STRIP = re.compile(r"\^.|\$"); IND = re.compile(r"[+-](\d+)")
def clean(s):
    s = STRIP.sub("", s); out, i = [], 0
    for m in IND.finditer(s):
        out.append(s[i:m.start()]); i = m.end() + int(m.group(1))
    out.append(s[i:]); return "".join(out)
seqs, cur = {}, None
for l in open(sys.argv[1]):
    if l.startswith(">"): cur = l[1:].split()[0]; seqs[cur] = []
    else: seqs[cur].append(l.strip())
seqs = {k: "".join(v).upper() for k, v in seqs.items()}
C, H = Counter(), Counter()
for line in sys.stdin:
    c, p, r, dp, b = line.split("\t")[:5]
    b = clean(b) if dp != "0" else ""; n = len(b)
    if n < 10: C["low_depth"] += 1; continue
    ref = b.count(".") + b.count(","); dl = b.count("*"); sub = n - ref - dl
    if ref / n >= 0.9: continue
    C["deletions" if dl >= sub else "substitutions"] += 1
    i = int(p) - 1; w = seqs[c][max(0, i - 5):i + 6]
    H["hp4plus" if max(len(x.group(0)) for x in re.finditer(r"(.)\1*", w)) >= 4 else "hp_lt4"] += 1
for k, v in sorted((C + H).items()): print(f"{k}\t{v}")
