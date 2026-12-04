"""Independent check: Snippy on the Timme simulated set against the truth VCF.

Pass criteria (frozen in analysis/LOG.md):
  per isolate SNP recall >= 0.95 and <= 2 false-positive SNP sites;
  pairwise distances equal truth for >= 95% of pairs.
Truth positions are on 'contig1', the first record of GCA_000439415.1.

Usage: python 05_check_sim.py WORKDIR OUTDIR
"""

import gzip
import itertools
import json
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent


def main(work: Path, out: Path) -> None:
    out.mkdir(parents=True, exist_ok=True)
    runs = work / "runs/sim_bareilly"
    man = json.load(open(runs / "manifest.json"))
    lines = [l.rstrip("\n").split("\t") for l in gzip.open(HERE / "data/timme/Salmonella_enterica_1203NYJAP-1.simulated.vcf.gz", "rt") if not l.startswith("##")]
    hdr, recs = lines[0], lines[1:]
    samples = hdr[9:]
    # The truth VCF POS is one past the true 1-based position: its REF base matches the
    # reference at POS-1 for all 151 records and at POS for 45 (checked 2026-12-04, LOG.md).
    # GT is 0 (REF), 1 or 2 (index into a multi-allelic ALT): keep the allele, not only the site.
    truth = {s: {int(r[1]) - 1: r[4].split(",")[int(r[9 + i]) - 1] for r in recs if r[9 + i] != "0"}
             for i, s in enumerate(samples)}
    ref_first = next(l[1:].split()[0] for l in open(man["references"]["T0_own"]) if l.startswith(">"))

    rows, called = [], {}
    for name, run in man["isolates"]:
        s = name.replace("SIM_", "")
        vcf = runs / "T0_own" / run / "snps.vcf"
        if not vcf.exists() or s not in truth:
            rows.append({"isolate": s, "run": run, "status": "missing"})
            continue
        # Called SNPs = positions where the Snippy consensus (snps.aligned.fa) has A/C/G/T
        # different from the reference. This is the same definition snp-dists uses, and it
        # includes SNPs inside Snippy MNP and complex records.
        # Snippy writes the records of snps.aligned.fa in varying order: select by name.
        def seq(p):
            recs = {c.splitlines()[0].split()[0]: "".join(c.splitlines()[1:]) for c in open(p).read().split(">")[1:]}
            return recs[ref_first]
        refseq, alnseq = seq(man["references"]["T0_own"]), seq(runs / "T0_own" / run / "snps.aligned.fa")
        snps = {k + 1: y for k, (x, y) in enumerate(zip(refseq, alnseq)) if y in "ACGT" and x.upper() != y}
        called[s] = snps
        t = truth[s]
        tp = sum(snps.get(p) == a for p, a in t.items())
        rows.append({"isolate": s, "run": run, "truth": len(t), "called": len(snps), "tp": tp,
                     "fp": len(snps) - tp, "fn": len(t) - tp,
                     "recall": round(tp / len(t), 4) if t else 1.0})
    ok_iso = all(r.get("recall", 0) >= 0.95 and r.get("fp", 99) <= 2 for r in rows)

    core = out / "core"
    dirs = [str(runs / "T0_own" / run) for _, run in man["isolates"] if (runs / "T0_own" / run / "snps.aligned.fa").exists()]
    subprocess.run(["snippy-core", "--ref", man["references"]["T0_own"], "--prefix", str(core), *dirs], check=True, capture_output=True)
    mat = subprocess.run(["snp-dists", "-q", "-m", f"{core}.full.aln"], check=True, capture_output=True, text=True).stdout
    dist = {}
    for l in mat.splitlines():
        a, b, d = l.split("\t")
        dist[(a, b)] = int(d)
    run2s = {run: name.replace("SIM_", "") for name, run in man["isolates"]}
    pairs = []
    for a, b in itertools.combinations(sorted(called), 2):
        ra = next(r for r, s in run2s.items() if s == a)
        rb = next(r for r, s in run2s.items() if s == b)
        td = sum(truth[a].get(p) != truth[b].get(p) for p in set(truth[a]) | set(truth[b]))
        sd = dist.get((ra, rb), dist.get((rb, ra)))
        pairs.append({"a": a, "b": b, "truth": td, "snippy": sd})
    exact = sum(p["truth"] == p["snippy"] for p in pairs) / len(pairs)
    res = {"isolates": rows, "pairs_exact_fraction": round(exact, 4), "n_pairs": len(pairs),
           "pass_isolates": ok_iso, "pass_pairs": exact >= 0.95, "PASS": ok_iso and exact >= 0.95}
    json.dump(res, open(out / "sim_check.json", "w"), indent=1)
    with open(out / "sim_pairs.tsv", "w") as f:
        f.write("a\tb\ttruth\tsnippy\n" + "".join(f"{p['a']}\t{p['b']}\t{p['truth']}\t{p['snippy']}\n" for p in pairs))
    print(json.dumps({k: v for k, v in res.items() if k != "isolates"}))


if __name__ == "__main__":
    main(Path(sys.argv[1]), Path(sys.argv[2]))
