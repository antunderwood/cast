"""Two-node federation demonstration (record 0025) on 146 masked PHE Enteritidis genomes.

Usage: python3 run.py WORKDIR CAST_BINARY ../phe_replay/results/phe525.tsv MASKED_DIR

MASKED_DIR holds <accession>.masked.fa.gz (not in the repository). The sample
date stands in for the INSDC first-public date (a year alone becomes 1 January).
No mask reports are read, so no genome is flagged mixed. Both nodes use profiles
made on one machine, so this run does not test agreement between laboratories.
WORKDIR needs about 11 GB.
"""
import csv, glob, gzip, os, shutil, subprocess, sys, time
from concurrent.futures import ThreadPoolExecutor
W, CAST, META, ASM = sys.argv[1:5]
date = {r["asm_acc"]: r["sample_date"] if len(r["sample_date"]) == 10 else r["sample_date"] + "-01-01" for r in csv.DictReader(open(META), delimiter="\t")}

def cast(*a):
    r = subprocess.run([CAST, *a], capture_output=True, text=True)
    if r.returncode:
        sys.exit(r.stderr[-2000:])
    return r.stdout

def profile(fa):
    acc = os.path.basename(fa)[: -len(".masked.fa.gz")]
    out = cast("profile", fa, "-o", f"{W}/profiles/{acc}.castp")
    return acc, dict(l.split("\t", 1) for l in out.splitlines())["profile_hash"]

os.makedirs(f"{W}/profiles", exist_ok=True)
with ThreadPoolExecutor(4) as ex:
    hashes = dict(ex.map(profile, sorted(glob.glob(f"{ASM}/*.masked.fa.gz"))))

cuts = [("S1", "2014-06-30"), ("S2", "2014-12-31"), ("S3", "2016-12-31")]
def snapshot(path, sid, cutoff, accs):
    with open(path, "w") as f:
        f.write(f"#cast_snapshot\t1\n#spec_version\tcast:1-dev.1\n#species\tSAL\n#snapshot_id\t{sid}\n"
                f"#cutoff_date\t{cutoff}\naccession\tfirst_public_date\tprofile_hash\tread_platform\n")
        for a in accs:
            f.write(f"{a}\t{date[a]}\t{hashes[a]}\tillumina\n")

trust = ["#cast_trust\t1", "lab\tpublic_key"]
for n in (1, 2):
    shutil.rmtree(f"{W}/node{n}", ignore_errors=True)
    os.makedirs(f"{W}/node{n}")
    if os.path.exists(f"{W}/lab{n}.key"):
        os.remove(f"{W}/lab{n}.key")
    trust.append(f"LAB{n}\t" + cast("fed", "keygen", "-o", f"{W}/lab{n}.key").split()[1])
open(f"{W}/trust.tsv", "w").write("\n".join(trust) + "\n")
full, lo = [], ""
for sid, cutoff in cuts:
    accs = sorted(a for a in hashes if lo < date[a] <= cutoff)
    lo = cutoff
    print(sid, cutoff, len(accs), "genomes")
    snapshot(f"{W}/{sid}.tsv", sid, cutoff, accs)
    full.append(f"{W}/{sid}.tsv")
    for n in (1, 2):
        snapshot(f"{W}/node{n}/{sid}.tsv", sid, cutoff, accs[n - 1 :: 2])
        cast("fed", "publish", "--key", f"{W}/lab{n}.key", "--snapshot", f"{W}/node{n}/{sid}.tsv",
             "--published", "2026-12-22T00:00:00Z", "--record-file", f"{W}/node{n}/lab.fed.jsonl")
T = ["--trust", f"{W}/trust.tsv"]
for tag, order in (("12", (1, 2)), ("21", (2, 1))):
    print(cast("fed", "merge", *T, "-o", f"{W}/merged{tag}.jsonl", *[f"{W}/node{n}" for n in order]))
    t0 = time.time()
    cast("fed", "derive", *T, "--species", "SAL", "--profiles", f"{W}/profiles", "-o", f"{W}/table{tag}",
         "--records", f"{W}/records{tag}", "--threads", "4", "--max-profiles-in-memory", "40",
         *[f"{W}/node{n}" for n in order])
    print(f"derive {tag}: {time.time() - t0:.0f} s")
cast("name", "build", "--species", "SAL", "--snapshots", *full, "--profiles", f"{W}/profiles",
     "-o", f"{W}/table_build", "--records", f"{W}/records_build", "--threads", "4",
     "--max-profiles-in-memory", "40")
same = lambda a, b: open(f"{W}/{a}", "rb").read() == open(f"{W}/{b}", "rb").read()
print("merged files identical:", same("merged12.jsonl", "merged21.jsonl"))
print("tables identical (both orders, and plain build):", same("table12", "table21") and same("table12", "table_build"))
print("records identical (both orders, and plain build):", same("records12", "records21") and same("records12", "records_build"))
import json
labels = [json.loads(l)["label"] for l in open(f"{W}/records12")]
print("genomes", len(labels), "distinct labels", len(set(labels)),
      "founders", sum(1 for l in open(f"{W}/table12") if l.startswith("GCA_")))
# One entry checked with a second implementation (OpenSSL Ed25519).
line = open(f"{W}/node1/lab.fed.jsonl").readline().rstrip("\n")
body, sig = line.rsplit(',"signature":"', 1)
open(f"{W}/msg", "wb").write(b"cast-fed-v1\n" + (body + "}").encode())
open(f"{W}/sig", "wb").write(bytes.fromhex(sig[:-2]))
open(f"{W}/pub.der", "wb").write(bytes.fromhex("302a300506032b6570032100" + json.loads(line)["lab_key"]))
r = subprocess.run(["openssl", "pkeyutl", "-verify", "-pubin", "-keyform", "DER", "-inkey", f"{W}/pub.der",
                    "-rawin", "-in", f"{W}/msg", "-sigfile", f"{W}/sig"], capture_output=True, text=True)
print("openssl:", r.stdout.strip() or r.stderr.strip())
# A tampered entry on real data.
f = f"{W}/node2/lab.fed.jsonl"
text = open(f).read()
open(f, "w").write(text.replace('"read_platform":"illumina"', '"read_platform":"nanopore"', 1))
r = subprocess.run([CAST, "fed", "merge", *T, "-o", f"{W}/bad.jsonl", f"{W}/node1", f"{W}/node2"],
                   capture_output=True, text=True)
print("tampered merge exit", r.returncode, r.stderr.strip().replace(W, "W"), "| wrote output:", os.path.exists(f"{W}/bad.jsonl"))
open(f, "w").write(text)
for n in (1, 2):
    print(f"node{n} record file bytes", os.path.getsize(f"{W}/node{n}/lab.fed.jsonl"))
