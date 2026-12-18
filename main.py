"""Command line interface. Examples:
  python main.py --ref ACGTTGCA -k 4
  python main.py --ref-fasta data/reference_synthetic.fasta -k 6
  python main.py --kmers data/semibalanced_ref.txt
  python main.py --reads data/reads_overlapping.fasta -k 4 [--distinct]
  python main.py --kmers data/invalid_imbalance.txt        # rejected, exit code 1
Optional: --report results/report.txt   --dot results/graph.dot   --trace
"""
import argparse, sys
from debruijn import *
from debruijn.kmers import clean

def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    src = ap.add_mutually_exclusive_group(required=True)
    src.add_argument("--ref", help="reference sequence string")
    src.add_argument("--ref-fasta", help="FASTA file; first record is the reference")
    src.add_argument("--kmers", help="file with one k-mer per line (multiset)")
    src.add_argument("--reads", help="FASTA of reads (k-mers extracted from each read)")
    ap.add_argument("-k", type=int, default=4, help="k-mer length (ignored for --kmers)")
    ap.add_argument("--distinct", action="store_true", help="with --reads: collapse duplicate k-mers")
    ap.add_argument("--report", help="write the full report to this file too")
    ap.add_argument("--dot", help="write Graphviz DOT file")
    ap.add_argument("--trace", action="store_true", help="print Hierholzer step trace")
    a = ap.parse_args(argv)

    ref = None
    if a.ref:
        ref = clean(a.ref); kmers = generate_kmers(ref, a.k)
    elif a.ref_fasta:
        ref = read_fasta(a.ref_fasta)[0][1]; kmers = generate_kmers(ref, a.k)
    elif a.kmers:
        kmers = read_kmer_file(a.kmers)
    else:
        kmers = kmers_from_reads([s for _, s in read_fasta(a.reads)], a.k, a.distinct)

    out = []
    p = out.append
    cnt = kmer_counts(kmers)
    p(f"== K-mers ==\ntotal={len(kmers)} distinct={len(cnt)} repeated={sum(1 for c in cnt.values() if c > 1)}")
    for km, c in sorted(cnt.items()):
        if c > 1: p(f"  {km} x{c}")
    g = DeBruijnGraph(kmers)
    p("== Graph ==\n" + ", ".join(f"{k}={v}" for k, v in g.summary().items()))
    p("== Adjacency ==\n" + g.adjacency_report())
    p("== Degrees ==\n" + g.degree_report())
    chk = check_eulerian(g)
    p(f"== Eulerian check ==\n{chk.kind.upper()}: {chk.reason}")
    code = 0
    if chk.ok:
        p(f"start={chk.start} end={chk.end}")
        trace = [] if a.trace else None
        _, _, path, seq = assemble(kmers, trace=trace)
        if trace: p("== Hierholzer trace ==\n" + "\n".join(trace))
        p("== Traversal ==\n" + " -> ".join(path))
        p(f"all {len(g.edges)} edges used exactly once: {verify_all_edges_used(g, path)}")
        p(f"== Assembly ==\n{seq}")
        alts, complete = enumerate_assemblies(g, chk.start)
        p(f"== Ambiguity ==\ndistinct valid assemblies: {len(alts)}" + ("" if complete else " (enumeration capped)"))
        if len(alts) > 1:
            for s in sorted(alts)[:10]: p("  " + s)
        if ref:
            p("== Evaluation vs reference ==\n" + str(evaluate(seq, ref)) + f"\nreference among valid assemblies: {ref in alts}")
    else:
        p("RESULT: rejected - no single traversal uses every edge exactly once.")
        code = 1
    text = "\n".join(out)
    print(text)
    if a.report: open(a.report, "w").write(text + "\n")
    if a.dot: open(a.dot, "w").write(g.to_dot() + "\n")
    return code

if __name__ == "__main__":
    sys.exit(main())
