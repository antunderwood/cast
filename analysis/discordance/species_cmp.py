"""Compare NCBI PD pairwise SNP distance with CAST d (raw assemblies, no read mask)
for the exclusion-study genome sets. Usage: python3 -I species_cmp.py OUT_TSV"""
import csv, gzip, statistics, sys, collections
import os
HERE = os.path.dirname(os.path.abspath(__file__))
R = os.environ.get("SETS", os.path.join(HERE, "..", "m4_exclusion_species", "results"))
SETS = {"Campylobacter": ["campy", "heldout_campy"], "Mycobacterium_tuberculosis": ["tb", "heldout_tb"],
        "Staphylococcus_aureus": ["saur", "heldout_saur"], "Klebsiella": ["kleb", "heldout_kleb"],
        "Listeria": ["heldout_list"], "Streptococcus_pneumoniae": ["heldout_pneu"],
        "Salmonella": ["salm", "heldout_salm"]}
out = open(sys.argv[1], "w")
out.write("organism\tpairs\tmedian_cast_minus_ncbi\tcast_higher\tncbi_higher\tt\tboth\tcast_only\tncbi_only\n")
detail = open(sys.argv[1].replace(".tsv", "_pairs.tsv"), "w")
detail.write("organism\tgenome_a\tgenome_b\tncbi_d\tncbi_compat\tcast_d\tcast_n\n")
for org, sets in SETS.items():
    try:
        pd = {(r["genome_a"], r["genome_b"]): r for r in csv.DictReader(open(os.path.join(os.environ.get("SP", "sp"), f"{org}.pd_pairs.tsv")), delimiter="\t")}
    except FileNotFoundError:
        continue
    cast = {}
    for s in sets:
        for r in csv.DictReader(gzip.open(f"{R}/{s}.pairs.tsv.gz", "rt"), delimiter="\t"):
            cast[tuple(sorted((r["a"], r["b"])))] = (int(r["d_f_1000_0.001"] if r["d_f_1000_0.001"] != "NA" else r["d"]), int(r["n"]))
    ps = [p for p in pd if p in cast]
    diffs = [cast[p][0] - int(pd[p]["delta_positions_unambiguous"]) for p in ps]
    for p in ps:
        detail.write(f"{org}\t{p[0]}\t{p[1]}\t{pd[p]['delta_positions_unambiguous']}\t{pd[p]['compatible_distance']}\t{cast[p][0]}\t{cast[p][1]}\n")
    for t in (2, 5, 10):
        c = {p for p in ps if cast[p][0] <= t}
        n = {p for p in ps if int(pd[p]["delta_positions_unambiguous"]) <= t}
        out.write(f"{org}\t{len(ps)}\t{statistics.median(diffs) if diffs else ''}\t{sum(x>0 for x in diffs)}\t{sum(x<0 for x in diffs)}\t{t}\t{len(c&n)}\t{len(c-n)}\t{len(n-c)}\n")
