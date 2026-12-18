| reference | k | repeated k-mers | distinct assemblies | unique | default exact | default ED | worst ED |
|---|---|---|---|---|---|---|---|
| synthetic_unique | 3 | 16 | 5000+ | False | False | 24 | 30 |
| synthetic_unique | 4 | 10 | 5000+ | False | False | 24 | 26 |
| synthetic_unique | 5 | 3 | 34 | False | False | 19 | 21 |
| synthetic_unique | 6 | 0 | 3 | False | False | 6 | 14 |
| synthetic_unique | 7 | 0 | 1 | True | True | 0 | 0 |
| synthetic_unique | 8 | 0 | 1 | True | True | 0 | 0 |
| synthetic_unique | 9 | 0 | 1 | True | True | 0 | 0 |
| synthetic_unique | 10 | 0 | 1 | True | True | 0 | 0 |
| synthetic_unique | 11 | 0 | 1 | True | True | 0 | 0 |
| synthetic_unique | 12 | 0 | 1 | True | True | 0 | 0 |
| repeat_rich | 3 | 10 | 180 | False | False | 7 | 13 |
| repeat_rich | 4 | 10 | 60 | False | False | 5 | 12 |
| repeat_rich | 5 | 8 | 10 | False | False | 12 | 12 |
| repeat_rich | 6 | 6 | 2 | False | False | 2 | 2 |
| repeat_rich | 7 | 4 | 2 | False | False | 2 | 2 |
| repeat_rich | 8 | 2 | 2 | False | False | 2 | 2 |
| repeat_rich | 9 | 0 | 2 | False | False | 2 | 2 |
| repeat_rich | 10 | 0 | 1 | True | True | 0 | 0 |
| repeat_rich | 11 | 0 | 1 | True | True | 0 | 0 |
| repeat_rich | 12 | 0 | 1 | True | True | 0 | 0 |
| random_120 | 3 | 34 | 5000+ | False | False | 61 | 69 |
| random_120 | 4 | 17 | 5000+ | False | False | 65 | 60 |
| random_120 | 5 | 4 | 496 | False | False | 53 | 57 |
| random_120 | 6 | 1 | 1 | True | True | 0 | 0 |
| random_120 | 7 | 0 | 1 | True | True | 0 | 0 |
| random_120 | 8 | 0 | 1 | True | True | 0 | 0 |
| random_120 | 9 | 0 | 1 | True | True | 0 | 0 |
| random_120 | 10 | 0 | 1 | True | True | 0 | 0 |
| random_120 | 11 | 0 | 1 | True | True | 0 | 0 |
| random_120 | 12 | 0 | 1 | True | True | 0 | 0 |

- complete k-mer multiset (control): path (semi-balanced: one start, one end)
- one k-mer missing (coverage gap): invalid (2 start-like and 2 end-like nodes (need 0/0 or 1/1))
- one k-mer with a sequencing error: invalid (2 start-like and 2 end-like nodes (need 0/0 or 1/1))
- one extra duplicate k-mer: invalid (2 start-like and 2 end-like nodes (need 0/0 or 1/1))
- two overlapping reads (multiplicity kept): invalid (2 start-like and 2 end-like nodes (need 0/0 or 1/1))
- two overlapping reads (distinct k-mers): invalid (3 start-like and 3 end-like nodes (need 0/0 or 1/1))
