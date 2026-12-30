# Independent checks for A(18,6,5) = 69

These are the programs behind the independent verification of the reduction for
A(18,6,5) = 69, and behind the review of the supplement of 30 December 2026.
They were written from the technical report and from the statements in the
supplement, not by adapting the author's programs, and they are published so
that the numbers in the review can be recomputed directly.

Nothing here claims the result. The result, the reduction, the classification
into 23 types and the search design are Luca Franco's. What is here is a second
implementation of the finite steps, plus proofs and checks of the steps that
were only computed.

## Inputs

Two small files are needed by several programs, and both are copied here
unchanged from the supplement package (`supplement-2026-12-30/A18-Supplement/starts/`):

- `roots` — the 65 start rows: type, branch, a third column that the global
  search ignores, then fifteen four-element masks on the points 0..15. The five
  further blocks through the second centre are the triples on 0..14.
- `masks` — one line per row: type, branch, and the exclusion mask of the row.
- `links.txt` — the 23 representative 20-block links, from `coverage/data/` in the same package.

`allroots` is the same start list in the format the search program reads.

## The programs

- `indep.py` — the classification, from scratch: the two forms of the R1 core
  (5-cycle and triangle with a double edge), the counts of compatible
  quadruples (95 and 96), the absence of a ten-clique, the 225 candidates and
  the 6690 rooted 20-block links, and that no 20-block link extends to 21.
  Prints its numbers and writes `indep.log`.
- `s2b.py` — the rooted-form coverage: the rooting procedure applied to the 23
  representatives generates exactly the 6690 rooted links.
- `cov.py` — coverage of the partner positions. For each of the 23
  representatives it computes the orbit closure of the supplied partner
  positions under the automorphism group of the link, by testing for each
  candidate position whether an automorphism of the block system sends the
  supplied position to it. It reports the number of distinct positions reached
  per type and their total (279), and flags any type below eleven. It does not
  read `coverage.json`; that file is not part of the package. Needs `roots`,
  `allroots` and `links.txt`. It takes several minutes, because the isomorphism
  test is written for clarity rather than speed.
- `pairchk2.py` — the local bound `b(v) <= c(e,t)` of K221.md, which the
  supplement delegates to `pairs.cpp`: both 5x5 patterns, the pool of compatible
  quadruples, and every pairwise-compatible family of size 17, 18 and 19, with
  the ten anchor blocks counted in every degree. It reports the family counts
  per size and checks the restrictions on the number of leaf-leaf edges.
  Takes about 80 seconds.
- `k221c.py` — the deficit pattern of every start row, the distribution of K
  over the 65 rows, and the table of maxima of `3t+3+c-n` under the feasibility
  constraint `(17-t)(16-t)/2 >= max(6r-6t, 5r-4t)`. Needs `roots`.
- `masks.py` — checks, for every row, that each masked position is a leaf of
  that row's link, and that the mask sizes grow in file order. Needs `roots`
  and `masks`.
- `orbits.py` — computes, for every row, the automorphism group of the 20-block
  link (by colour refinement and backtracking) and the orbit of the second
  centre position under it. Writes `orbits.json`. `indep.py` compares its K
  values against a `logs` directory when one is present, and says so and skips
  that comparison when there is none, which is the case in this repository.
- `setmask.py` — the strongest mask check: an isomorphism from each row to the
  first row of its type, and then the comparison of each mask with the union of
  the earlier rows' orbits, as a set. Needs `roots`, `masks` and the output of
  `orbits.py`.
- `mys70b.c` — the independent implementation of the search over the 65 roots.
  Build with `gcc -O3 -std=c11 -o mys70b mys70b.c` and run
  `./mys70b allroots` (all roots) or `./mys70b allroots 23 0` (one root).
  Each line is one root: type, branch, K, second links, second links after the
  K rule, third-link options, third-link options kept, rest sum, search nodes,
  seconds. A `FOUND` line would be a 70-word code.

## A correction in the search program

An earlier version of `mys70b.c` read `W[qlist[q][a]]` in the class bound of
the terminal phase, where the stored indices refer to `D`. That bound was too
strong and discarded cases the correct bound keeps. The version here reads
`D[qlist[q][a]]`.

What the correction changes, and what it does not: the second-link count, the
count after the K rule, the third-link option count and the rest sum are all
counted before that step, so they are identical in both versions. The number of
search nodes, the second to last field of each output line, does change, because
the bound decides how much of the search is entered; on root 3-2, over the first
twenty second links, 382,435 with the error against 677,608 with the fix. The
search result itself is only trustworthy in the corrected version: run this
file, not the earlier one.

## What the numbers are

- R1: 95 candidates and 430 nine-block families for the 5-cycle, 96 and 944 for
  the triangle with a double edge, no ten in either.
- Classification: 225 candidates, 6690 rooted links, 23 types, and no 20-block
  link extending to 21 blocks.
- Coverage: 279 partner positions over the 65 rows, at least 11 per type.
- Local bound: 415130 / 31690 / 430 / 0 families for the 5-cycle and
  575616 / 63600 / 944 / 0 for the triangle with a double edge, at sizes
  17 / 18 / 19 / 20, with no exception to `b <= c(e,t)`.
- 56 starts: K is 1, 2, 3, 4, 5 for 1, 3, 10, 27, 24 rows; types 17 and 20 carry
  the pattern (3,1,1), types 14 and 18 the pattern (2,2,1), and 21, 22, 23 give
  (3,2), (4,1), (5).
- Masks: every masked position is a leaf, and every mask is exactly the
  pre-image of the union of the earlier rows' orbits; the orbit sizes per type
  sum to 279.
- Search: root 23-0 gives 41076 / 6 / 165150 / 110100 / 10504200 / 110100 and
  root 22-0 gives 29298 second links and 1068 kept, both matching the published
  counters.

Python 3.10 or later, standard library only. The C program needs gcc or clang.
