# De Bruijn Graph Genome Assembler - Project 15 Report
Team members: Yomna Khaled Mohamed Mahmoud, Farah Mohamed Abdallah Mohamed, Hanaa Sameh Mohamed Nagm  |  Course: Introduction to Bioinformatics  |  Academic year 2026-2027
*Educational simulation only. Not a clinical, forensic or production tool.*

## 1. Aim and question
Can a sequence be rebuilt from the multiset of its k-mers using a De Bruijn graph, and when is the rebuilt sequence not unique?

## 2. Background
A k-mer is a substring of length k. In the De Bruijn graph used here, a node is a (k-1)-mer and each k-mer is a directed edge from its prefix to its suffix. Identical k-mers are parallel edges (multiplicity). A walk that uses every edge exactly once is an Eulerian path (or circuit if it returns to its start). Spelling the path = first node + last letter of each following node.
Eulerian conditions (directed multigraph): all edges connected; for a circuit every node has in = out; for a path exactly one node has out-in = +1 (start) and one has in-out = +1 (end).
Hierholzer's algorithm: walk until stuck, pushing nodes on a stack; when stuck, pop into the answer; the reversed answer is the Eulerian path. Cost O(E).

## 3. Design (see README)
Modules kmers -> graph -> eulerian -> traversal -> evaluation, CLI main.py. Python standard library only. Parallel edges are stored as repeated entries in adjacency lists, and every pop consumes exactly one edge. After traversal, the multiset of consecutive node pairs is compared with the multiset of graph edges (verify_all_edges_used).

## 4. Validation
23 unit tests (python -m unittest discover -s tests) cover: duplicate preservation, degree tables, circuit / path / invalid detection, start-node choice, edge-use verification, 50 random references (assembly always has the same k-mer multiset and length as the reference), edit distance, exact enumeration of alternatives, and CLI exit codes. Five hand-worked examples (docs/HAND_WORKED_EXAMPLES.md) agree with program output.

Controlled datasets:
| Dataset | Result |
|---|---|
| balanced_circuit | circuit |
| semibalanced_ref | path ACG->GCA, ACGTTGCA, unique |
| duplicates_AAAAA | 3 parallel self-loops, AAAAA |
| ambiguous_repeats | path TA->GT, 2 assemblies |
| invalid_imbalance | rejected (|out-in|>1) |
| invalid_disconnected | rejected (balanced but disconnected) |
| invalid_missing_kmer / invalid_error_kmer | rejected (2 start-like and 2 end-like nodes) |

## 5. Experiments
### 5.1 Effect of k on exact reconstruction (results/k_sweep.csv)
Three references: synthetic_unique (59 nt), repeat_rich (32 nt), random_120 (120 nt). For each k from 3 to 12 all distinct Eulerian traversals were enumerated (a "+" means the cap of 5000 was reached) and compared with the reference.
Smallest k giving a UNIQUE assembly (= exact reconstruction):
| Reference | Smallest k with unique assembly | Distinct assemblies at smaller k |
|---|---|---|
| synthetic_unique | 7 | k=3: 5000+, k=4: 5000+, k=5: 34, k=6: 3 |
| repeat_rich | 10 | k=3: 180, k=4: 60, k=5: 10, k=6..9: 2 |
| random_120 | 6 | k=3: 5000+, k=4: 5000+, k=5: 496 |
Observations:
1. In every row the reference is one of the valid assemblies: the k-mer multiset of a real sequence always has an Eulerian path.
2. The default traversal found the reference only when the assembly was unique. Otherwise edit distance to the reference ranged up to 69 (k=3, random_120).
3. For synthetic_unique at k=6 there are NO repeated k-mers, yet 3 assemblies exist. Cause: some 5-mer NODES repeat, and a repeated node lets the walk choose between interleaved loops. Unique k-mers are not sufficient; the graph must have no repeated (k-1)-mers that create interleaved cycles.
4. repeat_rich has a longest repeated substring of length 8. While k-1 <= 8 the repeat appears as repeated nodes, so ambiguity remains; uniqueness appears at k-1 >= 9, i.e. k >= 10, exactly as measured. Rule of thumb: k-1 must exceed the longest repeat (and be long enough that random repeats vanish).

### 5.2 Failure analysis (results/failure_analysis.csv, reference synthetic_unique, k=5)
| Scenario | Result |
|---|---|
| complete k-mer multiset | valid path |
| one k-mer missing | rejected (2 start-like, 2 end-like nodes) |
| one k-mer with a sequencing error | rejected |
| one extra duplicate k-mer | rejected |
| two overlapping reads, multiplicity kept | rejected: overlap k-mers counted twice |
| two overlapping reads, distinct k-mers | rejected (3 start-like, 3 end-like): reads break repeats and counts |
Interpretation: the tool needs a COMPLETE and EXACT k-mer multiset. Any gap, error, or double counting breaks the degree balance, and the tool correctly refuses instead of returning a wrong assembly. Real assemblers handle this with error correction, graph cleaning (tips, bubbles), and coverage-based multiplicity estimation (see Project 16).

## 6. Ambiguity explained
TAATGCCATGGGATGT (k=3) has 2 valid assemblies because nodes TG and AT are visited 3 times. Both assemblies contain exactly the same 14 k-mers, so no k-mer-only method can prefer one. The reference has edit distance 0 to itself and 4 to the other assembly. Extra information resolves it: larger k, longer reads spanning the repeat, or paired-end/long-read data.

## 7. Biological interpretation
A successful assembly shows that the sequence is CONSISTENT with the k-mer evidence; it does not prove it is the true genome. Genomic repeats (transposons, tandem repeats, gene families) create exactly the repeated nodes seen above, so repeat regions are where real assemblies fragment or mis-join. Choosing k is a trade-off: small k connects reads but creates repeat ambiguity; large k resolves repeats but needs high coverage and no errors, because each error destroys k nearby k-mers.

## 8. Limitations
Perfect-data assumption; only A/C/G/T; no reverse-complement handling; enumeration is capped for large ambiguity; Eulerian-path enumeration is exponential in the worst case; small genomes only.

## 9. Conclusion
The assembler meets the minimum criteria: duplicate edges are preserved, each edge is used exactly once (verified on every run), and graphs without a valid traversal are rejected. Exact reconstruction depends on k relative to repeat structure.

## 10. Team contributions and how to run
The five course roles were shared among the three team members so that each member owns code, tests/documentation and part of the report. All members reviewed every module and can explain the whole project.

| Member | Roles | Main files and deliverables |
|---|---|---|
| Yomna Khaled Mohamed Mahmoud | K-mer developer and Graph theory lead | debruijn/kmers.py (k-mer generation, multiplicity, FASTA and k-mer file input, input validation); debruijn/eulerian.py (circuit / path / invalid conditions, start node); docs/HAND_WORKED_EXAMPLES.md; controlled datasets in data/ |
| Farah Mohamed Abdallah Mohamed | Graph developer and Testing lead | debruijn/graph.py (multigraph, adjacency, degree table, summary, DOT export); tests/test_project15.py (23 unit tests, invalid-graph suite); app.py (Streamlit interface); results/*.dot figures |
| Hanaa Sameh Mohamed Nagm | Traversal developer and Integration lead | debruijn/traversal.py (Hierholzer, edge-use verification, spelling); debruijn/evaluation.py (edit distance, ambiguity enumeration); main.py (CLI); experiments.py (k sweep and failure analysis); final clean-folder run |

Shared by all members: this report, the presentation / demonstration, and viva preparation.

Timeline: see docs/WEEKLY_LOG.md. How to run: see README.md (`python -m unittest discover -s tests -v`, then the `main.py` examples).
