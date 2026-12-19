# Optimality programs

These programs give the two computational optimality claims of the paper. `verify.py` does not run them. Our outputs
are in `../logs/optimality_*.out`, and further logs in `../logs/other_checks/` (see its `INDEX.txt`).

| claim of the paper | programs | needs | time |
|---|---|---|---|
| k_max = 5 for Ascon-p, the largest overlap of 15 and 6 columns (Section 6.2, paragraph "Optimality" (iv), and Appendix C) | `kmax_check.c` and `lightenum.c`, two independent programs | C compiler | 20 s and 3 min |
| k_max = 1 for Gaston (same places) | `gproof.c` and `lightenum.c`, two independent programs | C compiler | 15 min and 2 min |
| 64 free bits are the most in the pairs model of Xoodoo (Section 7.2, Table 3) | `xoodoo_milp/milp.py`, and the models `xoodoo_milp/model/*.lp` for any MILP solver | **Gurobi** (Python package `gurobipy` and a license) for `milp.py` | 1 min |

Only `xoodoo_milp/milp.py` needs Gurobi. The C programs need a C compiler and nothing else. Each source file starts
with a comment that explains its method.

## Run

    python3 make_inputs.py     # writes inputs/ from the validated permutations of ../check.py
    sh run_all.sh              # compiles the three C programs and runs them one at a time (about 20 minutes)

`run_all.sh` writes `out/*.out`. By hand:

    cc -O2 -o bin/kmax_check kmax_check.c -lm
    cc -O2 -o bin/lightenum lightenum.c -lpthread
    cc -O2 -o bin/gproof gproof.c -lm
    ./bin/kmax_check 6 15 5 $(cat inputs/ascon_tinv.txt)    # last line:  => kmax(15,6) = 5
    ./bin/lightenum inputs/ascon_Linv.txt 15 all 2          # line:  kmax(g=15, f=6) = 5
    ./bin/lightenum inputs/gaston_Linv.txt 15 all 2         # line:  kmax(g=15, f=6) = 1
    ./bin/gproof inputs/gaston_Linv.txt 15                  # last line:  => kmax_Gaston(15,6) <= 1

The last argument of `lightenum` is the number of threads. It also writes the light vectors it finds to
`lightlist_t*.txt`, one file per thread. The Xoodoo MILP:

    cd xoodoo_milp
    python3 milp.py            # last line:  atoms chosen: 64 (optimal; bound 64.0)
    python3 milp.py 600 sym    # the same with atoms invariant under z -> z + 16: 64

`milp.py` first checks its Xoodoo footprints against `../check.py`, then solves the model with Gurobi and writes the
model (`results/*.lp`) and the chosen atoms (`results/*.json`). The two models are also given in `xoodoo_milp/model/`.
Without Gurobi, any MILP solver that reads LP files can solve them, for example the free solver CBC:

    cbc xoodoo_milp/model/milp.lp solve        # Objective value: 64
    cbc xoodoo_milp/model/milp_sym.lp solve    # Objective value: 64

## Files

    make_inputs.py   inputs of the C programs: L^-1 of Ascon-p and Gaston on the 320 unit vectors, and the 5 words
                     t_i of Ascon-p; also checks that L^-1 commutes with the rotation of all words
    kmax_check.c     Ascon-p: every set F of 6 columns, with a filter and a depth-first search over the sets G
    lightenum.c      any linear layer given by L^-1: all light vectors of span F, found block by block
    gproof.c         Gaston: every F, with a pruned search over the theta part
    run_all.sh       compiles and runs the three programs
    xoodoo_milp/     the MILP of the pairs model of Xoodoo (milp.py) and its two models in LP format (model/)
