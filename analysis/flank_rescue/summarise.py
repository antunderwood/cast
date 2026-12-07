"""Summary tables for the flank rescue study, from the result TSVs.

Run: python3 summarise.py results  > results/summary.md
"""
import csv
import json
import os
import sys
from collections import defaultdict

RES = sys.argv[1] if len(sys.argv) > 1 else "results"
METH = [("exact", "Exact CAST"), ("R1", "R1 ungapped brackets"), ("R2", "R2 bracket alignment"),
        ("R3h1", "R3 tolerant names h=1"), ("R3h2", "R3 tolerant names h=2")]


def load(name):
    p = os.path.join(RES, name)
    if not os.path.exists(p):
        return []
    return list(csv.DictReader(open(p), delimiter="\t"))


def pct(x, t):
    return "n/a" if t == 0 else f"{100 * x / t:.1f}%"


def group_rows(rows, pick):
    g = defaultdict(list)
    for r in rows:
        k = pick(r["scenario"])
        if k:
            g[k].append(r)
    return g


def recovery_table(rows, groups, title):
    print(f"\n### {title}\n")
    print("| Scenario | True SNPs (3 seeds) | " + " | ".join(m[1] for m in METH) + " |")
    print("| --- | ---: | " + " | ".join("---:" for _ in METH) + " |")
    for label, names in groups:
        sel = [r for r in rows if r["scenario"] in names]
        if not sel:
            continue
        t = sum(int(r["truth_d"]) for r in sel)
        cells = [pct(sum(int(r[f"{m}_d"]) for r in sel), t) for m, _ in METH]
        print(f"| {label} | {t} | " + " | ".join(cells) + " |")


def false_table(rows, groups, title, events):
    print(f"\n### {title}\n")
    print("| Scenario | Events (3 seeds) | " + " | ".join(m[1] for m in METH) + " |")
    print("| --- | ---: | " + " | ".join("---:" for _ in METH) + " |")
    for label, names in groups:
        sel = [r for r in rows if r["scenario"] in names]
        if not sel:
            continue
        cells = [str(sum(int(r[f"{m}_d"]) for r in sel)) for m, _ in METH]
        print(f"| {label} | {events * len(sel)} | " + " | ".join(cells) + " |")


def scenario_section(rows, tag):
    if not rows:
        return
    print(f"\n## Targeted scenarios ({tag})\n")
    print(f"Rows: {len(rows)}. Symmetric (A,B) = (B,A) for every field: "
          f"{all(r['symmetric'] == 'True' for r in rows)}.")
    sc = {r["scenario"] for r in rows}
    groups = [("Isolated SNPs", ["isolated"])]
    groups += [(f"SNP pair {s} bp apart", [f"pair_s{s}"]) for s in (1, 2, 3, 5, 8, 10, 12, 14, 15, 16, 20, 30)]
    groups += [(f"Adjacent {k}-base change (MNV)", [f"mnv{k}"]) for k in (2, 3, 4)]
    groups += [(f"{m} SNPs within {w} bp", [f"cluster_m{m}_w{w}"])
               for m, w in ((3, 10), (3, 30), (5, 30), (5, 60), (10, 100), (20, 200))]
    for d in (2, 5, 10, 15, 20):
        groups.append((f"SNP {d} bp from an indel (1, 3, 10 bp; ins and del)",
                       [n for n in sc if n.startswith("snp_") and n.endswith(f"_at{d}")]))
    groups += [("SNP pairs 5 bp apart, B in 51 contigs", ["pair_s5_fragB50"])]
    recovery_table(rows, [g for g in groups if any(n in sc for n in g[1])],
                   "Recovered true SNPs (method d / true d)")
    false_table(rows, [("Indels only, 1 to 10 bp", ["indel_only"]),
                       ("Homopolymer length change by 1", ["homopolymer"])],
                "False SNPs from indels (truth 0)", 100)
    false_table(rows, [(f"Insertion and deletion {d} bp apart", [f"compensating_at{d}"])
                       for d in (2, 4, 8, 16)],
                "False SNPs from nearby insertion plus deletion (truth 0)", 80)
    print("\n### Random SNPs and indels (indels at one tenth of the SNP rate)\n")
    print("| SNPs per base | True SNPs (3 seeds) | Exact d | R2 d | R3h2 d | Exact n / genome | R2 n / genome |")
    print("| ---: | ---: | ---: | ---: | ---: | ---: | ---: |")
    for mu in ("0.0001", "0.001", "0.003", "0.01", "0.02", "0.05"):
        sel = [r for r in rows if r["scenario"] == f"density_{mu}"]
        if not sel:
            continue
        t = sum(int(r["truth_d"]) for r in sel)
        ln = sum(int(r["len_A"]) for r in sel)
        print(f"| {mu} | {t} | {pct(sum(int(r['exact_d']) for r in sel), t)} | "
              f"{pct(sum(int(r['R2_d']) for r in sel), t)} | {pct(sum(int(r['R3h2_d']) for r in sel), t)} | "
              f"{pct(sum(int(r['exact_n']) for r in sel), ln)} | {pct(sum(int(r['R2_n']) for r in sel), ln)} |")
    print("\n### 10 kb import into a genome with 10 clonal SNPs (filter: SPEC 4 with record 0002)\n")
    print("| Import divergence | Seed | All true SNPs | Exact d | Exact filtered d | R2 d | R2 filtered d |")
    print("| ---: | ---: | ---: | ---: | ---: | ---: | ---: |")
    for r in rows:
        if r["scenario"].startswith("recomb_"):
            print(f"| {r['scenario'][7:]} | {r['seed']} | {r['truth_d']} | {r['exact_d']} | {r['exact_fd']} | "
                  f"{r['R2_d']} | {r['R2_fd']} |")


def poc_section(rows):
    if not rows:
        return
    print("\n## PoC simulated population (poc/sim.py)\n")
    labA = [r for r in rows if r["lab_pair"] == "labA-labA"]

    def summ(sel, col):
        t = [int(r["truth_pan"]) for r in sel]
        x = [int(r[col]) for r in sel]
        exact = sum(a == b for a, b in zip(x, t)) / len(sel)
        over = max(a - b for a, b in zip(x, t))
        under = max(b - a for a, b in zip(x, t))
        mae = sum(abs(a - b) for a, b in zip(x, t)) / len(sel)
        rec = sum(x) / max(1, sum(t))
        return f"{100 * exact:.1f}% | {mae:.2f} | {over} | {under} | {rec:.3f}"

    sets = [
        ("Clonal pairs, truth <= 50", [r for r in labA if int(r["truth_pan"]) <= 50 and r["recomb"] == "False"]),
        ("Pairs with a recombinant, truth <= 50", [r for r in labA if int(r["truth_pan"]) <= 50 and r["recomb"] == "True"]),
        ("Pairs 51 to 2,000", [r for r in labA if 50 < int(r["truth_pan"]) <= 2000]),
        ("Sample of 60 pairs over 2,000", [r for r in labA if int(r["truth_pan"]) > 2000]),
    ]
    print("| Pair set | Pairs | Method | Exact | Mean abs error | Max over | Max under | d / truth |")
    print("| --- | ---: | --- | ---: | ---: | ---: | ---: | ---: |")
    for label, sel in sets:
        if not sel:
            continue
        cols = [("exact_d", "Exact"), ("exact_fd", "Exact, filtered"), ("R2_d", "R2"), ("R2_fd", "R2, filtered")]
        if "R1_d" in sel[0] and sel[0]["R1_d"] != "":
            cols.insert(2, ("R1_d", "R1"))
        for c, nm in cols:
            print(f"| {label} | {len(sel)} | {nm} | {summ(sel, c)} |")
    # outbreak calls at thresholds
    ob = [r for r in labA if r["a"].startswith("OB") and r["b"].startswith("OB")]
    print(f"\nOutbreak pairs (both OBxx), n = {len(ob)}: pairs whose call at threshold t differs from truth.\n")
    print("| t | Truth <= t | Exact filtered wrong | R2 filtered wrong |")
    print("| ---: | ---: | ---: | ---: |")
    for t in (0, 2, 5, 10, 25):
        tt = [int(r["truth_pan"]) <= t for r in ob]
        e = [int(r["exact_fd"]) <= t for r in ob]
        f = [int(r["R2_fd"]) <= t for r in ob]
        print(f"| {t} | {sum(tt)} | {sum(a != b for a, b in zip(e, tt))} | {sum(a != b for a, b in zip(f, tt))} |")
    print("\nWrong calls at t = 25 (pair, truth, exact filtered d, R2 filtered d):\n")
    for r in ob:
        t, e, f = int(r["truth_pan"]), int(r["exact_fd"]), int(r["R2_fd"])
        if (e <= 25) != (t <= 25) or (f <= 25) != (t <= 25):
            print(f"- {r['a']} {r['b']}: {t}, {e}, {f}")
    rec = [r for r in labA if int(r["truth_pan"]) <= 50 and r["recomb"] == "True"]
    print("\nPairs with a recombinant (truth <= 50) where exact and R2 filtered d differ "
          "(pair, truth, exact filtered d, R2 filtered d):\n")
    for r in rec:
        if r["exact_fd"] != r["R2_fd"]:
            print(f"- {r['a']} {r['b']}: {r['truth_pan']}, {r['exact_fd']}, {r['R2_fd']}")
    xl = [r for r in rows if r["lab_pair"] == "labB-labA"]
    if xl:
        selfp = [r for r in xl if r["a"].split("@")[0] == r["b"].split("@")[0]]
        print(f"\nCross-lab: lab B re-assembly (120 breaks, 2 injected base errors) against lab A, "
              f"{len(xl)} pairs.\n")
        print("| Measure | Exact | R2 |")
        print("| --- | ---: | ---: |")
        print(f"| Self-distance, min to max over {len(selfp)} isolates | "
              f"{min(int(r['exact_d']) for r in selfp)} to {max(int(r['exact_d']) for r in selfp)} | "
              f"{min(int(r['R2_d']) for r in selfp)} to {max(int(r['R2_d']) for r in selfp)} |")
        lab_a = {(r["a"].split("@")[0], r["b"].split("@")[0]): r for r in labA}
        lab_a.update({(k[1], k[0]): v for k, v in list(lab_a.items())})
        for col, nm in (("exact_fd", "exact"), ("R2_fd", "R2")):
            deltas = []
            for r in xl:
                x, y = r["a"].split("@")[0], r["b"].split("@")[0]
                if x == y or (x, y) not in lab_a:
                    continue
                deltas.append(abs(int(r[col]) - int(lab_a[(x, y)][col])))
            if deltas:
                print(f"| Max abs change in filtered d, lab B copy vs lab A copy ({nm}, {len(deltas)} pairs) | "
                      + (f"{max(deltas)} | |" if nm == "exact" else f"| {max(deltas)} |"))
        print("\nChange in filtered d (lab B copy minus lab A copy of the same pair), by truth:\n")
        print("| Truth | Pairs | Exact min to max | R2 min to max | Exact pairs changed by more than 3 | R2 pairs changed by more than 3 |")
        print("| --- | ---: | ---: | ---: | --- | --- |")
        for lo, hi, lab in ((0, 50, "50 or less"), (51, 2000, "51 to 2,000"), (2001, 10 ** 9, "over 2,000")):
            ch = []
            for r in xl:
                x, y = r["a"].split("@")[0], r["b"].split("@")[0]
                if x == y or (x, y) not in lab_a or not lo <= int(lab_a[(x, y)]["truth_pan"]) <= hi:
                    continue
                ch.append((f"{r['a']}|{r['b']}", int(r["exact_fd"]) - int(lab_a[(x, y)]["exact_fd"]),
                           int(r["R2_fd"]) - int(lab_a[(x, y)]["R2_fd"])))
            if not ch:
                continue
            big_e = [c[0] for c in ch if abs(c[1]) > 3]
            big_r = [c[0] for c in ch if abs(c[2]) > 3]
            print(f"| {lab} | {len(ch)} | {min(c[1] for c in ch)} to {max(c[1] for c in ch)} | "
                  f"{min(c[2] for c in ch)} to {max(c[2] for c in ch)} | {len(big_e)}: {', '.join(big_e[:8])} | "
                  f"{len(big_r)}: {', '.join(big_r[:8])} |")


if __name__ == "__main__":
    print("# Flank rescue study: summary tables\n")
    print("Generated by `python3 summarise.py results`. Inputs: results/scenarios.tsv, "
          "results/scenarios_asm5.tsv, results/poc_pairs.tsv.")
    scenario_section(load("scenarios.tsv"), "default costs: mismatch 10, gap open 12, gap extend 3")
    scenario_section(load("scenarios_asm5.tsv"), "sensitivity: minimap2 asm5-like costs 40, 78, 7")
    poc_section(load("poc_pairs.tsv"))
