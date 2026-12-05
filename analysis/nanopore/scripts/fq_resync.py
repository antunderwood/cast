"""Keep only well-formed FASTQ records from a damaged stream; resync on '@SRR' headers; drop duplicate read IDs."""
import gzip, sys
src, dst = sys.argv[1], sys.argv[2]
seen = set(); kept = bad = dup = 0
with gzip.open(src, "rt", errors="replace") as f, gzip.open(dst, "wt", compresslevel=1) as o:
    buf = []
    for line in f:
        buf.append(line.rstrip("\n"))
        if len(buf) < 4: continue
        h, s, p, q = buf
        if h.startswith("@SRR") and p.startswith("+") and len(s) == len(q) and s and set(s) <= set("ACGTN"):
            rid = h.split()[0]
            if rid in seen: dup += 1
            else: seen.add(rid); o.write(f"{h}\n{s}\n+\n{q}\n"); kept += 1
            buf = []
        else:
            bad += 1; buf.pop(0)
            while buf and not buf[0].startswith("@SRR"): buf.pop(0)
print(f"kept {kept} dup {dup} dropped_lines {bad}")
