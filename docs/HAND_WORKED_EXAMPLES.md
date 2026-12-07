# Hand-worked validation examples (Graph theory lead)

Method: (1) list k-mers, (2) draw prefix -> suffix edges, (3) tabulate in/out, (4) apply the Eulerian rule, (5) run Hierholzer by hand, (6) spell, (7) compare with `python main.py`.

## Rule
- Circuit: every node in = out, and all edges in one connected component.
- Path: exactly one node with out-in = +1 (START), exactly one with in-out = +1 (END), all others balanced, connected.
- Anything else: reject.

## Example 1 - semi-balanced, unique (reference ACGTTGCA, k = 4)
3-mer nodes. k-mers: ACGT, CGTT, GTTG, TTGC, TGCA.
Edges: ACG->CGT, CGT->GTT, GTT->TTG, TTG->TGC, TGC->GCA.
| node | in | out | out-in |
|---|---|---|---|
| ACG | 0 | 1 | +1 (start) |
| CGT, GTT, TTG, TGC | 1 | 1 | 0 |
| GCA | 1 | 0 | -1 (end) |
Valid path. Hierholzer from ACG walks to GCA (stuck), then pops nodes into the answer in reverse order: ACG, CGT, GTT, TTG, TGC, GCA.
Spell: ACG + T + T + G + C + A = **ACGTTGCA** (= reference, only one possible path). Full machine trace: results/demo_semibalanced.txt.

## Example 2 - duplicates (reference AAAAA, k = 3)
k-mers AAA, AAA, AAA -> three parallel edges AA->AA (self-loops). AA has in = 3, out = 3: circuit. Path AA->AA->AA->AA (4 nodes, 3 edges). Spell: AA + A + A + A = **AAAAA**. If duplicates were collapsed, we would get AAA only: this is why multiplicity must be preserved.

## Example 3 - ambiguous (reference TAATGCCATGGGATGT, k = 3)
Nodes TA, AA, AT, TG, GC, CC, CA, GG, GA, GT. 14 edges.
TA: out-in = +1 (start). GT: in-out = +1 (end). AT: in 3 = out 3. TG: in 3 = out 3. GG: has a self-loop, in 2 = out 2. Others balanced.
Valid path, but TG and AT are visited three times each, so there are choices at those nodes:
- TAATGCCATGGGATGT (reference)
- TAATGGGATGCCATGT (swap of the two loops through TG)
Both use exactly the same 14 k-mers. Edit distance between them = 4. Trace: results/demo_ambiguous.txt.

## Example 4 - invalid (AAC, AAG, AAT)
Edges AA->AC, AA->AG, AA->AT. AA: out 3, in 0 -> out-in = +3. Rejected (|out-in| > 1): no single walk can leave AA three times without returning.

## Example 5 - invalid but balanced (ACG, CGT, GTA, TAC, TTT)
Circuit AC->CG->GT->TA->AC plus self-loop TT->TT. Every node is balanced, but the edges form 2 components, so no single walk covers all. This is why degree checks alone are NOT enough - connectivity must be checked too.

Exercise for each student: draw Example 3 on paper, mark the three visits of TG and AT, and find both traversals.
