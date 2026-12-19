"""Second search method for large Xoodoo 1B+1F structures (general model of search_1b1f.py): tabu search.

Each step evaluates all 2 x 128 x 7 single-mask changes (exact dimension, search_1b1f.dim_of), takes the best one
that is not tabu (a changed column stays tabu for `tenure` steps; a tabu move is allowed if it beats the best so far),
and records the best structure.  This checks whether the values of search_1b1f.py (75, tau-closed 74) are robust.
Usage: python3 search_tabu.py seconds seed [start.json] [sym]  (sym: masks of z and z + 16 tied, tau-closed V)     Log: results/search_tabu.txt, best: results/struct_seed{seed + 1000}.json
"""
import json
import os
import random
import sys
import time

import search_1b1f as S

HERE = os.path.dirname(os.path.abspath(__file__))


SYM = False


def main():
    global SYM
    SYM = "sym" in sys.argv
    S.SYM = SYM
    sys.argv = [a for a in sys.argv if a != "sym"]
    seconds = float(sys.argv[1])
    seed = int(sys.argv[2])
    rng = random.Random(seed)
    if len(sys.argv) > 3:
        St = json.load(open(sys.argv[3]))
        mT, mX = list(St["masks_T"]), list(St["masks_X"])
        start = sys.argv[3]
    else:
        mT, mX = S.masks_of_structure()
        start = "64-bit pairs optimum"
    log = open(os.path.join(S.RESULTS, "search_tabu.txt"), "a")

    def rec(s):
        print(s, flush=True)
        log.write(s + "\n")
        log.flush()
    cur = S.dim_of(mT, mX)
    best = cur
    rec(f"=== search_tabu.py ({seconds:.0f} s, seed {seed}, tau-symmetric {SYM}), "
        f"start {start}: dim {cur}")
    tabu = {}
    tenure = 25
    t0, step = time.time(), 0
    while time.time() - t0 < seconds:
        step += 1
        cand = []
        for side in (0, 1):
            arr = mT if side == 0 else mX
            for c in range(128):
                if SYM and c % 32 >= 16:
                    continue
                c2 = c - c % 32 + (c % 32 + 16) % 32
                old, old2 = arr[c], arr[c2]
                for m in range(8):
                    if m == old:
                        continue
                    arr[c] = m
                    if SYM:
                        arr[c2] = m
                    d = S.dim_of(mT, mX)
                    arr[c], arr[c2] = old, old2
                    is_tabu = tabu.get((side, c), -1) >= step
                    if not is_tabu or d > best:
                        cand.append((d, rng.random(), side, c, m))
        d, _, side, c, m = max(cand)
        (mT if side == 0 else mX)[c] = m
        if SYM:
            (mT if side == 0 else mX)[c - c % 32 + (c % 32 + 16) % 32] = m
        tabu[(side, c)] = step + tenure
        cur = d
        if cur > best:
            best = cur
            rec(f"    step {step} ({time.time() - t0:.0f} s): new best {best}")
            S.save(seed + 1000, best, (mT, mX))
    B = S.basis_of(mT, mX)
    rec(f"  seed {seed}: {step} steps, best dim {best} (final dim {cur}; exact check of the final basis "
        f"{S.verify(B) if B else True})")


if __name__ == "__main__":
    main()
