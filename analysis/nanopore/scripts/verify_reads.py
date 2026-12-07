"""Check downloaded reads. ONT: bases >= 97% of min(300x genome, run bases). Illumina: byte size equals ENA.
Writes reads/ISO.ready for each isolate that passes; deletes ONT files that fail."""
import csv, gzip, os, subprocess
R = os.environ.get("ONT_ROOT", "/home/user/ont")
size = {r[0]: r[1] for r in csv.reader(open(f"{R}/meta/bytes.tsv"), delimiter="\t")}
bad = 0
import sys
only = set(sys.argv[1:])
for row in csv.DictReader(open(f"{R}/meta/samples.tsv"), delimiter="\t"):
    if only and row["isolate"] not in only: continue
    iso = row["isolate"]
    if os.path.exists(f"{R}/reads/{iso}.ready"): continue
    g = sum(len(l.strip()) for l in gzip.open(f"{R}/truth/{row['truth']}.fna.gz", "rt") if not l.startswith(">"))
    want = 0.97 * min(300 * g, int(row["ont_bases"]))
    f = f"{R}/reads/{iso}.ont.raw.fq.gz"; ok = True
    if os.path.exists(f):
        nb = int(subprocess.run(f"zcat {f} | awk 'NR%4==2{{t+=length($0)}} END{{print t+0}}'", shell=True, capture_output=True, text=True).stdout or 0)
        if nb < want: os.remove(f); ok = False; print(iso, "ONT short", nb, int(want))
    else: ok = False
    if row["ill_run"] != "NA":
        for i, s in enumerate(size[row["ill_run"]].split(";"), 1):
            p = f"{R}/reads/{iso}.ill_{i}.fq.gz"
            if not os.path.exists(p) or str(os.path.getsize(p)) != s:
                ok = False; print(iso, "ILL bad", i)
                if os.path.exists(p): os.remove(p)
    if ok: open(f"{R}/reads/{iso}.ready", "w").close(); print(iso, "ready")
    else: bad += 1
print("BAD", bad)
