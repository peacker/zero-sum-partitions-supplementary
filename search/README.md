# search/: the 78-bit linear structure of Xoodoo (Section 7.2)

A linear structure of Xoodoo with one backward and one forward affine round sits at the input S of a round j. On a
3-bit column chi (= chi^-1) is affine iff all varying bits of the column carry the same linear form (Lemma 13). So the
condition is checked on the two sides of L = rho_west o theta o rho_east around S:

    T = rho_east^-1(S)        the chi output of round j-1 (backward side)
    X = rho_west(theta(S))    the chi input of round j (forward side, without the round constant)

The search chooses one 3-bit mask per column on each side (2 x 128 masks, bit y = plane y). A mask gives the bits of
the column that may carry the one form of that column. For fixed masks the largest structure is

    V = S_T cap S_X,   dim V = n_T + n_X - rank[S_T ; S_X]

(S_T, S_X: the directions at S whose image on that side lies on the masks; n_T, n_X: the numbers of non-zero masks).
So one choice of masks costs one rank computation.

## Files

    masks_check.py           independent check: recomputes V from the masks with the Xoodoo of ../check.py only
                             (two ways: from the linear equations, and n_T + n_X - rank), checks dim 78, and checks
                             that the basis of ../cells/XOODOO-St-78.json lies in V and has rank 78
    XOODOO-St-78-masks.json  the masks of the 78-bit structure (masks_T, masks_X)
    state-75.json            masks of the 75-bit state (search_1b1f.py, seed 4, from the 64-bit pairs structure)
    state-77.json            masks of the 77-bit state (search_tabu.py, seed 3, from state-75.json)
    search_1b1f.py           random local search: one random mask of one column is changed at a time; a worse change
                             is kept with a probability that shrinks over time
    search_tabu.py           tabu search: each step tries all 2 x 128 x 7 = 1792 single-mask changes and takes the best
                             one that is not tabu (a changed column stays tabu for 25 steps)
    xlin.py                  Xoodoo on 384-bit integers and GF(2) linear algebra (self-test against ../check.py:
                             python3 xlin.py)
    structure64.py           the 64-bit pairs structure (start of the searches, from ../cells/XOODOO-St-64.json) and
                             the exact test for products of chi

Some columns have a non-zero mask but stay constant on V: on each side 104 columns carry a form and 24 are constant
(masks_check.py prints this).

## How to run

    python3 masks_check.py                           # about 5 seconds; prints ALL OK
    python3 search_1b1f.py SECONDS SEED [sym|gen] [start.json]
    python3 search_tabu.py SECONDS SEED [start.json] [sym]

Seed: search_1b1f.py starts from the 64-bit pairs structure for an even seed and from random single-bit masks for an
odd seed (or from start.json). Results go to results/ (created on the first run): the log, and every improved
structure as results/struct_seed{SEED}.json (search_tabu.py: struct_seed{SEED + 1000}.json) with its masks and basis.

The runs stop after SECONDS. For a given seed and start the path is deterministic (the moves come from a seeded
generator, and that probability depends on the number of moves, not on the time), so a slower machine needs a longer
time limit to reach the same step.

## The chain 64 -> 75 -> 77 -> 78

    64   the pairs structure (MILP optimum of the pairs model)
    75   search_1b1f.py 900 4          (seed 4, from the pairs structure)       -> state-75.json
    77   search_tabu.py 700 3 state-75.json                                     -> state-77.json
    78   search_tabu.py 1000 9 state-77.json   (78 at step 366)                 -> XOODOO-St-78-masks.json
         search_tabu.py 900 11 (from the 78 masks): no improvement

The last step is quick to reproduce:

    python3 search_tabu.py 200 9 state-77.json

reaches 78 at step 366 (about 3 minutes on a laptop) with exactly the masks of XOODOO-St-78-masks.json
(log: ../logs/search_tabu_77_to_78.out). Short runs of both programs: ../logs/search_smoke.out. The output of
masks_check.py: ../logs/search_masks_check.out.

78 is the best structure found in this model, not a proven maximum; the only known upper bound is 128.
