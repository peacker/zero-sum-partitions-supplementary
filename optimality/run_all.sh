#!/bin/sh
# Compiles the three C programs of this folder and runs them one after the other (about 20 minutes in all).
# Outputs go to out/; compare their last lines with ../logs/optimality_*.out.
set -e
cd "$(dirname "$0")"
python3 make_inputs.py
mkdir -p bin out
cc -O2 -o bin/kmax_check kmax_check.c -lm
cc -O2 -o bin/lightenum lightenum.c -lpthread
cc -O2 -o bin/gproof gproof.c -lm
run() {   # run <output name> <command ...>
  name=$1; shift
  start=$(date +%s)
  "$@" > "out/$name.out" 2>&1
  echo "time: $(( $(date +%s) - start )) s" >> "out/$name.out"
  echo "== $name"; tail -3 "out/$name.out"
}
run kmax_check_ascon   ./bin/kmax_check 6 15 5 $(cat inputs/ascon_tinv.txt)
run lightenum_ascon    ./bin/lightenum inputs/ascon_Linv.txt 15 all 2
run lightenum_gaston   ./bin/lightenum inputs/gaston_Linv.txt 15 all 2
run gproof_gaston      ./bin/gproof inputs/gaston_Linv.txt 15
