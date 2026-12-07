# Project timeline and activity log - Project 15

The course plan assumes 16 weeks (four monthly phases). Our team finished the work in a compressed period, so instead of 16 weekly rows this log records five working stages that follow the same four course phases. Dates come from the file timestamps of the work (code, data, tests and results were completed on 18 November 2026; report and documentation were finalised on 8 December 2026). Commit ids are taken from the Git history.

| Stage | Course phase it covers | Work done | Owner(s) | Output | Date | Commit id (fill in) |
|---|---|---|---|---|---|---|
| 1. Proposal and design | Month 1 (weeks 1-4) | Defined the question (can a sequence be rebuilt from its k-mer multiset, and when is it ambiguous?), roles, success criteria; solved hand-worked graph examples; agreed data structures (node = (k-1)-mer, edge = k-mer, adjacency = dict of lists so duplicates stay duplicates); k-mer generation and counting | Yomna (k-mers, hand examples); Farah and Hanaa (design review) | docs/HAND_WORKED_EXAMPLES.md, debruijn/kmers.py | 2026-11-18 | |
| 2. Graph and degree checks | Month 2 (weeks 5-8) | Built the directed multigraph, in/out degrees, graph summary and DOT export; implemented the Eulerian conditions and start-node choice; demonstrated ACGTTGCA with k=4 | Farah (graph); Yomna (Eulerian check); Hanaa (review) | debruijn/graph.py, debruijn/eulerian.py | 2026-11-18 | |
| 3. Traversal and validation | Month 3 (weeks 9-12) | Hierholzer traversal, edge-use verification, sequence spelling, rejection of invalid graphs, alternative-assembly enumeration, edit distance, CLI | Hanaa (traversal, evaluation, CLI); Farah (invalid-graph tests) | debruijn/traversal.py, debruijn/evaluation.py, main.py, data/invalid_*.txt | 2026-11-18 | |
| 4. Testing and experiments | Month 4 (weeks 13-14) | 23 unit tests, 50 random-reference checks, k sweep (k=3..12), failure analysis, Streamlit interface | Farah (tests, app); Hanaa (experiments) | tests/, experiments.py, app.py, results/k_sweep.csv, results/failure_analysis.csv | 2026-11-18 | |
| 5. Report and presentation | Month 4 (weeks 15-16) | Analysis of ambiguity and errors, report, README, demonstration and viva preparation | All three members | docs/REPORT.md, README.md, slides | 2026-12-08 | |

## Meeting and attendance notes
(Add real meeting dates and who attended, if your instructor requires them.)
