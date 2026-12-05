"""SPEC 7.2 per-base mask. Reads samtools mpileup on stdin, writes the masked FASTA.

Literal rule (stdout): a base becomes N if read depth < 10 or major-allele fraction < 0.90.
Assembly-agreement rule (file argv[2]): a base becomes N if depth < 10 or the fraction of reads
that carry the assembly base < 0.90. The literal rule keeps a consensus error that every read contradicts.
Depth counts matches, mismatches and deletions ('*'). Usage: mask.py assembly.fa out_agreement.fa
"""
import re, sys
MIN_DEPTH, MIN_MAF = 10, 0.90
STRIP = re.compile(r"\^.|\$")
INDEL = re.compile(r"[+-](\d+)")

def clean(s):
    s = STRIP.sub("", s)
    out, i = [], 0
    for m in INDEL.finditer(s):
        out.append(s[i:m.start()]); i = m.end() + int(m.group(1))
    out.append(s[i:])
    return "".join(out)

seqs, order, cur = {}, [], None
for line in open(sys.argv[1]):
    if line.startswith(">"):
        cur = line[1:].split()[0]; order.append(cur); seqs[cur] = []
    else:
        seqs[cur].append(line.strip())
seqs = {k: bytearray("".join(v).upper(), "ascii") for k, v in seqs.items()}
seqs2 = {k: bytearray(v) for k, v in seqs.items()}
masked = masked2 = total = 0
for line in sys.stdin:
    ctg, pos, ref, dp, bases = line.split("\t")[:5]
    b = clean(bases) if dp != "0" else ""
    n = len(b); total += 1
    ok = ok2 = False
    if n >= MIN_DEPTH:
        ref_n = b.count(".") + b.count(",")
        counts = [ref_n] + [b.count(c) + b.count(c.lower()) for c in "ACGT"] + [b.count("*")]
        ok = max(counts) / n >= MIN_MAF
        ok2 = ref_n / n >= MIN_MAF
    if not ok:
        seqs[ctg][int(pos) - 1] = ord("N"); masked += 1
    if not ok2:
        seqs2[ctg][int(pos) - 1] = ord("N"); masked2 += 1
def write(fh, d):
    for k in order:
        fh.write(">" + k + "\n")
        s = d[k].decode()
        for i in range(0, len(s), 80):
            fh.write(s[i:i + 80] + "\n")
write(sys.stdout, seqs)
with open(sys.argv[2], "w") as fh:
    write(fh, seqs2)
sys.stderr.write(f"positions\t{total}\nmasked\t{masked}\nmasked_agreement\t{masked2}\n")
