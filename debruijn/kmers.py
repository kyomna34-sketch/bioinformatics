"""K-mer developer: k-mer generation, multiplicity counting, file input."""
from collections import Counter

VALID = set("ACGT")

def clean(seq):
    seq = "".join(seq.split()).upper()
    bad = set(seq) - VALID
    if bad:
        raise ValueError(f"invalid characters in sequence: {sorted(bad)}")
    return seq

def generate_kmers(seq, k):
    """Every k-mer of seq in order. Duplicates are KEPT (they become parallel edges)."""
    seq = clean(seq)
    if k < 2:
        raise ValueError("k must be >= 2 (nodes are (k-1)-mers)")
    if len(seq) < k:
        raise ValueError(f"sequence length {len(seq)} is shorter than k={k}")
    return [seq[i:i + k] for i in range(len(seq) - k + 1)]

def kmer_counts(kmers):
    """Multiplicity of each distinct k-mer."""
    return Counter(kmers)

def read_fasta(path):
    """Return list of (header, sequence)."""
    records, header, parts = [], None, []
    with open(path) as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if header is not None:
                    records.append((header, clean("".join(parts))))
                header, parts = line[1:].strip(), []
            else:
                parts.append(line)
    if header is not None:
        records.append((header, clean("".join(parts))))
    if not records:
        raise ValueError(f"no FASTA records in {path}")
    return records

def read_kmer_file(path):
    """One k-mer per line ('#' comments allowed). Repeated lines = repeated k-mers."""
    kmers = []
    with open(path) as f:
        for line in f:
            line = line.split("#")[0].strip()
            if line:
                kmers.append(clean(line))
    if not kmers:
        raise ValueError(f"no k-mers in {path}")
    return kmers

def kmers_from_reads(reads, k, distinct=False):
    """k-mers from a read set. distinct=True collapses duplicates (loses multiplicity!)."""
    out = [km for r in reads for km in generate_kmers(r, k)]
    return sorted(set(out)) if distinct else out
