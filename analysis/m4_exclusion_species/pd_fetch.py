"""Fetch NCBI Pathogen Detection metadata for one species, keep a few columns.

Usage: python3 pd_fetch.py ORGANISM PDG OUT.tsv
ORGANISM: the Pathogen Detection folder name (e.g. Klebsiella).
PDG: the release (e.g. PDG000000012.2604).
Writes OUT.tsv with the columns below and OUT.tsv.source (URL and UTC time).
"""
import datetime
import io
import sys
import urllib.request

KEEP = ["target_acc", "asm_acc", "PDS_acc", "scientific_name", "serovar",
        "computed_types", "collection_date", "isolation_source", "geo_loc_name"]


def main(org, pdg, out):
    url = (f"https://ftp.ncbi.nlm.nih.gov/pathogen/Results/{org}/latest_snps/"
           f"Metadata/{pdg}.metadata.tsv")
    with urllib.request.urlopen(url, timeout=600) as r, open(out, "w") as w:
        f = io.TextIOWrapper(r, encoding="utf-8", errors="replace")
        head = f.readline().rstrip("\n").split("\t")
        idx = [head.index(k) if k in head else None for k in KEEP]
        w.write("\t".join(KEEP) + "\n")
        for line in f:
            x = line.rstrip("\n").split("\t")
            w.write("\t".join((x[i] if i is not None and i < len(x) else "")
                              for i in idx) + "\n")
    with open(out + ".source", "w") as s:
        s.write(f"url\t{url}\nretrieved_utc\t"
                f"{datetime.datetime.now(datetime.timezone.utc):%Y-%m-%dT%H:%M:%SZ}\n")


if __name__ == "__main__":
    main(*sys.argv[1:])
