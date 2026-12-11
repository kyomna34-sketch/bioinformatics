# Project 15 - De Bruijn Graph Genome Assembler

Python 3.10+, standard library only (the optional web interface `app.py` also needs `pip install streamlit` and runs with `streamlit run app.py`).

## Run (from this folder)
    python -m unittest discover -s tests -v          # 23 tests
    python main.py --ref ACGTTGCA -k 4 --trace       # known-answer example, with Hierholzer trace
    python main.py --ref-fasta data/reference_synthetic.fasta -k 7
    python main.py --kmers data/ambiguous_repeats.txt # semi-balanced but ambiguous (2 assemblies)
    python main.py --kmers data/invalid_imbalance.txt # rejected, exit code 1
    python main.py --reads data/reads_overlapping.fasta -k 4 [--distinct]
    python experiments.py                             # regenerates results/*.csv

Options: `--report FILE` saves the text report, `--dot FILE` saves a Graphviz graph, `--trace` prints every Hierholzer step.

## Layout
| Path | Owner role | Content |
|---|---|---|
| debruijn/kmers.py | K-mer developer | k-mer generation, multiplicity, FASTA / k-mer file input |
| debruijn/graph.py | Graph developer | multigraph, adjacency, in/out degree, summaries, DOT |
| debruijn/eulerian.py | Graph theory lead | circuit / path / invalid conditions, start node |
| debruijn/traversal.py | Traversal developer | Hierholzer, edge-use verification, spelling |
| debruijn/evaluation.py, main.py, tests/, experiments.py | Testing & integration lead | edit distance, ambiguity enumeration, CLI, tests |
| data/ | all | controlled datasets (balanced, semi-balanced, duplicate, ambiguous, invalid) |
| results/ | all | demo outputs, k_sweep.csv, failure_analysis.csv |
| docs/ | all | HAND_WORKED_EXAMPLES, REPORT, WEEKLY_LOG |

## Datasets (data/)
| File | Expected outcome |
|---|---|
| balanced_circuit.txt | Eulerian circuit |
| semibalanced_ref.txt | path ACG -> GCA, unique assembly ACGTTGCA |
| duplicates_AAAAA.txt | 3 parallel self-loops, assembly AAAAA |
| ambiguous_repeats.txt | path TA -> GT, 2 valid assemblies |
| invalid_imbalance.txt | rejected: node AA has out=3, in=0 |
| invalid_disconnected.txt | rejected: balanced but 2 components |
| invalid_missing_kmer.txt | rejected: coverage gap |
| invalid_error_kmer.txt | rejected: sequencing error |
| reads_overlapping.fasta | rejected as multiset; accepted with --distinct |
| reference_synthetic.fasta, reference_repeats.fasta | references for the k sweep |

## Team
| Member | Roles |
|---|---|
| Yomna Khaled Mohamed Mahmoud | K-mer developer, Graph theory lead |
| Farah Mohamed Abdallah Mohamed | Graph developer, Testing lead |
| Hanaa Sameh Mohamed Nagm | Traversal developer, Integration lead |
