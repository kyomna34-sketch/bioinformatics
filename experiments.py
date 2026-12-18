"""Controlled experiments -> results/*.csv  (run: python experiments.py)"""
import csv, random
from debruijn import *

def run_k_sweep(name, ref, ks):
    rows = []
    for k in ks:
        if k > len(ref): break
        g, chk, path, seq = assemble(generate_kmers(ref, k))
        alts, complete = enumerate_assemblies(g, chk.start)
        best = min(edit_distance(s, ref) for s in alts)
        rows.append({"reference": name, "length": len(ref), "k": k, "nodes": len(g.nodes), "edges": len(g.edges),
                     "repeated_kmers": sum(1 for c in kmer_counts(generate_kmers(ref, k)).values() if c > 1),
                     "eulerian": chk.kind, "distinct_assemblies": len(alts), "enumeration_complete": complete,
                     "reference_recoverable": ref in alts, "unique": len(alts) == 1,
                     "default_exact": seq == ref, "default_edit_distance": edit_distance(seq, ref),
                     "worst_edit_distance": max(edit_distance(s, ref) for s in alts)})
    return rows

def run_failures(ref, k):
    base = generate_kmers(ref, k); out = []
    def trial(label, kmers):
        g = DeBruijnGraph(kmers); c = check_eulerian(g)
        out.append({"scenario": label, "k": k, "edges": len(kmers), "result": c.kind, "reason": c.reason})
    trial("complete k-mer multiset (control)", base)
    trial("one k-mer missing (coverage gap)", base[:len(base)//2] + base[len(base)//2 + 1:])
    err = list(base); err[len(err)//2] = err[len(err)//2][:-1] + ("A" if err[len(err)//2][-1] != "A" else "C")
    trial("one k-mer with a sequencing error", err)
    trial("one extra duplicate k-mer", base + [base[3]])
    r1, r2 = ref[:len(ref)//2 + k], ref[len(ref)//2 - k:]
    trial("two overlapping reads (multiplicity kept)", kmers_from_reads([r1, r2], k))
    trial("two overlapping reads (distinct k-mers)", kmers_from_reads([r1, r2], k, True))
    return out

def write(path, rows):
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)

if __name__ == "__main__":
    rng = random.Random(2026)
    refs = {"synthetic_unique": read_fasta("data/reference_synthetic.fasta")[0][1],
            "repeat_rich": read_fasta("data/reference_repeats.fasta")[0][1],
            "random_120": "".join(rng.choice("ACGT") for _ in range(120))}
    rows = []
    for n, r in refs.items(): rows += run_k_sweep(n, r, range(3, 13))
    write("results/k_sweep.csv", rows)
    print("| reference | k | repeated k-mers | distinct assemblies | unique | default exact | default ED | worst ED |")
    print("|---|---|---|---|---|---|---|---|")
    for r in rows:
        print(f"| {r['reference']} | {r['k']} | {r['repeated_kmers']} | {r['distinct_assemblies']}{'' if r['enumeration_complete'] else '+'} | {r['unique']} | {r['default_exact']} | {r['default_edit_distance']} | {r['worst_edit_distance']} |")
    fr = run_failures(refs["synthetic_unique"], 5)
    write("results/failure_analysis.csv", fr)
    print(); [print(f"- {r['scenario']}: {r['result']} ({r['reason']})") for r in fr]
