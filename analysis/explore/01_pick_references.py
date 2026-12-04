"""Pick comparison references for each study set by Mash distance tier.

For each set, list NCBI RefSeq complete genomes of the species, take a seeded
random sample, measure Mash distance to the set's own reference (T0), and pick
one genome per distance band. The bands are logged choices (analysis/LOG.md).

Usage: python 01_pick_references.py OUTDIR
Needs `mash` on PATH (micromamba env `study`).
"""

import csv
import io
import json
import random
import subprocess
import sys
import urllib.request
import zipfile
from pathlib import Path

API = "https://api.ncbi.nlm.nih.gov/datasets/v2"
SEED = 20261204
SAMPLE = 200
# Mash distance bands to T0, and the target inside each band.
BANDS = {
    "T1_near": (0.0002, 0.002, 0.001),
    "T2_mid": (0.004, 0.012, 0.008),
    "T3_far": (0.015, 0.035, 0.025),
}
SETS = {
    "listeria_1408MLGX6": ("Listeria monocytogenes", "GCA_001047715.1"),
    "bareilly_1203NYJAP": ("Salmonella enterica", "GCA_000439415.1"),
    "campylobacter_0810PADBR": ("Campylobacter jejuni", "GCA_001879185.1"),
    "ecoli_1405WAEXK": ("Escherichia coli", "GCA_000703365.1"),
    "enteritidis_sent14b": ("Salmonella enterica", "GCA_000009505.1"),
}


def get_json(url: str) -> dict:
    with urllib.request.urlopen(url, timeout=300) as r:
        return json.load(r)


def list_complete(taxon: str) -> list[str]:
    accs, token = [], ""
    base = (
        f"{API}/genome/taxon/{urllib.parse.quote(taxon)}/dataset_report"
        "?filters.assembly_level=complete_genome&filters.assembly_source=refseq"
        "&filters.exclude_atypical=true&page_size=1000"
    )
    while True:
        d = get_json(base + (f"&page_token={token}" if token else ""))
        accs += [r["accession"] for r in d.get("reports", [])]
        token = d.get("next_page_token")
        if not token:
            return sorted(set(accs))


def download(accs: list[str], outdir: Path) -> dict[str, Path]:
    outdir.mkdir(parents=True, exist_ok=True)
    have = {p.stem: p for p in outdir.glob("*.fna")}
    need = [a for a in accs if a not in have]
    for i in range(0, len(need), 50):
        batch = need[i : i + 50]
        req = urllib.request.Request(
            f"{API}/genome/download",
            data=json.dumps({"accessions": batch, "include_annotation_type": ["GENOME_FASTA"]}).encode(),
            headers={"Content-Type": "application/json"},
        )
        with urllib.request.urlopen(req, timeout=1800) as r:
            z = zipfile.ZipFile(io.BytesIO(r.read()))
        for n in z.namelist():
            if n.endswith(".fna"):
                acc = n.split("/")[-2]
                (outdir / f"{acc}.fna").write_bytes(z.read(n))
    return {p.stem: p for p in outdir.glob("*.fna")}


def mash_dist(ref: Path, others: list[Path]) -> dict[str, float]:
    out = subprocess.run(
        ["mash", "dist", "-s", "10000", "-p", "4", str(ref), *map(str, others)],
        check=True, capture_output=True, text=True,
    ).stdout
    return {Path(line.split("\t")[1]).stem: float(line.split("\t")[2]) for line in out.splitlines()}


def main(outdir: Path) -> None:
    genomes = outdir / "genomes"
    rows = []
    cache: dict[str, list[str]] = {}
    for name, (taxon, t0) in SETS.items():
        if taxon not in cache:
            cache[taxon] = list_complete(taxon)
        pool = [a for a in cache[taxon] if a.split(".")[0][4:] != t0.split(".")[0][4:]]
        sample = sorted(random.Random(f"{SEED}:{taxon}").sample(pool, min(SAMPLE, len(pool))))
        paths = download(sample + [t0], genomes)
        d = mash_dist(paths[t0], [paths[a] for a in sample if a in paths])
        rows.append({"set": name, "tier": "T0_own", "accession": t0, "mash_to_T0": 0.0, "pool": len(pool), "sampled": len(d)})
        for tier, (lo, hi, target) in BANDS.items():
            cand = sorted((abs(v - target), k) for k, v in d.items() if lo <= v <= hi)
            acc = cand[0][1] if cand else "NONE"
            rows.append({"set": name, "tier": tier, "accession": acc,
                         "mash_to_T0": d.get(acc, float("nan")), "pool": len(pool), "sampled": len(d)})
        (outdir / f"{name}.mash.tsv").write_text("".join(f"{k}\t{v}\n" for k, v in sorted(d.items())))
        print(name, [(r["tier"], r["accession"], r["mash_to_T0"]) for r in rows if r["set"] == name], flush=True)
    with open(outdir / "references.tsv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter="\t")
        w.writeheader()
        w.writerows(rows)


if __name__ == "__main__":
    import urllib.parse  # noqa: F401  (used in list_complete)

    main(Path(sys.argv[1]))
