# Supplementary data: Counting Across Free Layers

Supplementary data of the paper "Counting Across Free Layers: Smaller Zero-Sum Partitions for Keccak-f, Ascon-p,
Xoodoo and Gaston".

Every cell, set and structure of Tables 1 to 5 and of the numbered statements has a file in `cells/`.

For a partition, the file gives a basis of the space U and the state where the cells lie (field `position.cell`, for
example the chi output of round 5). The cells are all cosets a + U of U at that state, so no point a is needed, and the
checks depend only on U. A single set, a forward set and some linear structures also give their point a (field
`space.base_hex`) and, where needed, the round constants. The two Ascon-p partitions at 11 rounds (2^57 of Proposition
12 and 2^61 of known methods) give a space V of column coefficients and the rule of their cells (field `space.note`).

The programs below recompute every value from these files. They need Python 3.10 or later and nothing else. The
programs of `optimality/` behind two optimality claims need a C compiler, and its MILP also needs Gurobi.

## Quick check

    python3 verify.py

This takes about one minute. It runs all programs below and prints PASS or FAIL for every value of the paper. The
outputs go to `out/`. Our own outputs are in `logs/`.

`python3 verify.py --all` also runs the real sums of 2^21 to 2^28 points per coset (about 10 minutes more). The large
real sums are optional. They are extra evidence for the mechanisms. The claims follow from the propositions whose
conditions `check.py` verifies.

## Programs

| command | what it does | time |
|---|---|---|
| `python3 check.py` | validates the permutations on official test vectors, then checks every file of `cells/` exactly: dimensions, containments, the conditions of the propositions, the certificates of the weighted round, and compares with the values of the paper | 5 s |
| `python3 check.py cells/K1600-17R-P-730.json` | one file, with every detail | 1 s |
| `python3 check.py --negative` | altered copies of some cells (a row moved, a vector dropped, one round more, a changed paper value, ...) must fail | 2 s |
| `python3 weighted_round.py` | for every weighted round, computes nu and the best score W* = D - nu/2 by matroid intersection (Proposition 5), without the stored certificate | 5 s |
| `python3 algorithm1.py --sums` | Algorithm 1 step by step for Ascon-p and Gaston (12 rounds) and Xoodoo (16 rounds), and zero sums over small cells that it builds | 1 s |
| `python3 realsums.py --small` | runs the permutation on every point of small cells and of controls, and XORs the results (`--list` shows all experiments; `--medium` and `--large` run the larger ones) | 25 s |
| `cd search; python3 masks_check.py` | recomputes the 78-bit structure of Xoodoo (Section 7.2) from its masks (see `search/README.md`) | 5 s |
| `cd optimality; sh run_all.sh` | not run by `verify.py`: the exhaustive programs (C) for k_max in Section 6.2 (see `optimality/README.md`) | 20 min |
| `cd optimality/xoodoo_milp; python3 milp.py` | not run by `verify.py`: the MILP of the pairs model of Xoodoo (Section 7.2). **Needs Gurobi**. Its models are also in `model/*.lp` for any MILP solver | 1 min |

The programs run by `verify.py` print `PASS` or `FAIL` and exit with code 0 only if everything passes.

## Folder

    cells/       one JSON file per cell, set or structure of the paper (75 files), and 23 test files
    testsets/    sets of the reduced-round tests and controls of Appendix E
    vectors/     official test vectors
    search/      the search for the 78-bit structure of Xoodoo
    optimality/  the programs behind k_max in Section 6.2 (C) and the Xoodoo MILP (Gurobi), with their README
    logs/        the outputs of our runs of the programs above, and in logs/other_checks/ the logs of
                 checks that verify.py does not rerun (see its INDEX.txt)
    MANIFEST.txt SHA-256 of every file

The field `paper.where` of each cell file names the place where the paper prints the value. `verify.py` prints this
list. Files whose `paper.where` starts with "not a value of the paper" test a mechanism on further sets.

The 9 Ascon-p files of `testsets/` also store the sums computed by a separate C program (field `sums_of_c_program`).
`realsums.py` recomputes them in Python and stops if they differ.

## Main values

| paper | value | file in `cells/` |
|---|---|---|
| Theorem 10, Keccak-f[1600] 17 rounds | 2^730 | K1600-17R-P-730 |
| Table 2, Keccak-f[1600] 12, 13, 14, 16, 18, 19, 20 rounds | 2^75, 2^124, 2^175, 2^420, 2^1027, 2^1258, 2^1394 | K1600-12R-P-75, ... |
| Table 2, Keccak-f[800] 14 to 18 rounds | 2^184, 2^318, 2^450, 2^620, 2^686 | K800-14R-P-184, ... |
| Proposition 12, Ascon-p 11 rounds | 2^57 | ASCON-11R-P-57 |
| Section 6.2, Ascon-p 12 rounds | 2^82, 2^100 | ASCON-12R-P-82, ASCON-12R-P-100 |
| Proposition 17, Ascon-p 12 rounds, single set | 2^48 | ASCON-12R-S-48 |
| Section 7.1, Xoodoo 16 rounds | 2^160 | XOODOO-16R-P-160 |
| Proposition 19, Xoodoo 14 rounds | 2^65 | XOODOO-14R-P-65 |
| Section 8.1, Gaston 12 and 13 rounds | 2^104, 2^152 | GASTON-12R-P-104, GASTON-13R-P-152 |
| Proposition 20, Gaston 7, 8, 9, 11 rounds | 2^10, 2^17, 2^32, 2^65 | GASTON-7R-P-10-linecells, ... |
| Table 3, linear structures | 64 and 78 (Xoodoo), 65, 66, 67 (Gaston) | XOODOO-St-64, ... |

The values of known methods in Table 1 (after the slash) have files ending in `-knownmethods`. The column "best
published" gives values of other papers and is not checked here.

## Conventions

A state of b bits is a Python integer, and bit i of the integer is bit i of the state. In the JSON files a vector is a
hexadecimal string, so that `int(h, 16)` gives the state.

| permutation | bit i of the state | S-box k |
|---|---|---|
| Keccak-f[25w] | bit z of lane (x, y): i = w(x + 5y) + z, as in FIPS 202 | row (y, z), k = 5z + y |
| Ascon-p | bit j of word x_k: i = 64k + j | column j (bit j of the five words) |
| Gaston | bit z of row A_k: i = 64k + z | column z |
| Xoodoo | bit z of lane (x, y): i = z + 32(x + 4y) | column (x, z), k = 32x + z |

In the files, rows of Keccak-f are `[y, z]` and single bits `[x, y, z]`. Ascon-p directions such as `01100` are
written word 0 first.

Rounds are numbered 0 to R-1. As in the paper, T_m is the S-box output of round m-1, X_m the S-box input of round m,
and L the linear map from T_m to X_m. The R-round versions use the last R round constants. A partition holds for any
round constants unless the file gives explicit ones.

A cell file has the fields `id`, `permutation`, `rounds`, `kind` (P partition, S single set, F forward set, St linear
structure), `paper` (value, place and statement), `mechanism` (which check applies), `position`, `space` (the basis
of U, and the point a where needed), `structure` (rows, columns, single bits), `certificate` (bases of S_0 and
S_0 + S_1/2, and nu oriented edges, for the weighted round) and `claimed` (the values of the paper that the checks
compare with).

## What is not rerun here

- Sums over sets of more than 2^28 points. For these the zero sums follow from the proposition named in the file,
  whose conditions `check.py` verifies exactly. `realsums.py` tests the same mechanisms at fewer rounds. The 2^32
  cell of Gaston was summed by a C program (`logs/other_checks/gaston_9R_2p32_realsum.out`).
- The programs of `optimality/` are included with their commands but `verify.py` does not run them (about 20
  minutes in C, and the MILP needs Gurobi). Our outputs are in `logs/optimality_*.out`.
- The structure searches of Gaston (Section 8.2). Their logs are in `logs/other_checks/`.
- The searches that found the cells of Keccak-f, except the search for the 78-bit structure of Xoodoo in `search/`.
  So a cell is checked as a cell, not as the best one.
