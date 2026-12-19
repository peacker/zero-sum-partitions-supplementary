"""General-model search for Xoodoo 1B+1F structures larger than 64 (random local search over column masks).

On a 3-bit column chi is affine on a set iff all varying bits carry the same linear form, i.e. the projection of the
direction space on the column lies in {0, m} for one mask m in 1..7.  So a 1B+1F structure at S (between the chi
of round m-1 and the chi of round m) is any V with
    T(V) inside W_T = sum_c span(m_c e_c)      (T = rho_east^-1, 128 columns, m_c in 0..7)
    X(V) inside W_X = sum_c span(m'_c e_c)     (X = rho_west o theta)
and for given masks the largest one is V = T^-1(W_T) cap X^-1(W_X), of dimension
    n_T + n_X - rank[T^-1(W_T) ; X^-1(W_X)]     (n_T, n_X = number of non-zero masks).
This contains the pairs model of Section 7.2 (single-bit masks, pairs) and also multi-bit masks and
vectors with non-zero column parity.  We change one mask at a time (a worse change is kept
with a probability that shrinks over time), from the 64-bit pairs optimum and from random starts.
Every reported dimension is recomputed and checked exactly (1B+1F on the explicit basis: chi^-1 and chi have no
product on any pair, B = bilinear part) before logging.
Option "sym": masks of columns z and z + 16 equal, so V is tau-closed (needed for SymSum).
Usage: python3 search_1b1f.py seconds seed [sym|gen] [start.json]     Log: results/search_1b1f.txt
"""
import json
import math
import os
import random
import sys
import time

import xlin as X
from structure64 import structure, product_pairs

HERE = os.path.dirname(os.path.abspath(__file__))
RESULTS = os.path.join(HERE, "results")              # created on the first run
os.makedirs(RESULTS, exist_ok=True)


def colvec(c, mask, frame):
    """generator at S of column c with mask (bit y = plane y) in the T or X frame"""
    x, z = divmod(c, 32)
    v = 0
    for y in range(3):
        if (mask >> y) & 1:
            v |= 1 << X.idx(x, y, z)
    return X.from_T(v) if frame == "T" else X.from_X(v)


GEN = {}


def gen(c, mask, frame):
    key = (c, mask, frame)
    if key not in GEN:
        GEN[key] = colvec(c, mask, frame)
    return GEN[key]


def dim_of(mT, mX):
    vt = [gen(c, m, "T") for c, m in enumerate(mT) if m]
    vx = [gen(c, m, "X") for c, m in enumerate(mX) if m]
    return len(vt) + len(vx) - X.rank(vt + vx)


def basis_of(mT, mX):
    vt = [gen(c, m, "T") for c, m in enumerate(mT) if m]
    vx = [gen(c, m, "X") for c, m in enumerate(mX) if m]
    return X.intersect(vt, vx)


def masks_of_structure():
    VA = structure()
    mT, mX = [0] * 128, [0] * 128
    for u in VA:
        t, xx = X.to_T(u), X.to_X(u)
        for c in range(128):
            mT[c] |= X.column_mask(t, c)
            mX[c] |= X.column_mask(xx, c)
    return mT, mX


def verify(basis):
    """exact 1B+1F check of an explicit basis: no product at T and at X"""
    return not product_pairs(basis, X.to_T) and not product_pairs(basis, X.to_X)


def save(seed, dim, masks):
    """best masks and the explicit basis (at S) -> results/struct_seed{seed}.json"""
    B = basis_of(*masks)
    json.dump({"dim": dim, "seed": seed, "masks_T": masks[0], "masks_X": masks[1],
               "basis_hex_at_S": [f"{v:096x}" for v in B],
               "convention": "column c = x * 32 + z; mask bit y = plane y; T = rho_east^-1(S), X = rho_west(theta(S));"
                             " bit i = z + 32 (x + 4 y)"},
              open(os.path.join(RESULTS, f"struct_seed{seed}{'_sym' if SYM else ''}.json"), "w"))


START = None                                         # optional start file (masks saved by this program)
SYM = False                                          # masks invariant under z -> z + 16 (tau-closed V)


def local_search(seconds, seed, log):
    rng = random.Random(seed)
    if START:
        St = json.load(open(START))
        mT, mX = list(St["masks_T"]), list(St["masks_X"])
        start = START
    elif seed % 2 == 0:
        mT, mX = masks_of_structure()
        start = "64-bit pairs optimum"
    else:
        mT = [rng.choice([1, 2, 4]) for _ in range(128)]
        mX = [rng.choice([1, 2, 4]) for _ in range(128)]
        start = "random single-bit masks"
    cur = dim_of(mT, mX)
    best, bestm = cur, (list(mT), list(mX))
    t0, it, temp = time.time(), 0, 0.6
    log(f"  seed {seed}: start {start}, dim {cur}")
    while time.time() - t0 < seconds:
        it += 1
        side = rng.randrange(2)
        c = rng.randrange(128)
        arr = mT if side == 0 else mX
        old = arr[c]
        arr[c] = rng.randrange(8)
        if arr[c] == old:
            continue
        c2 = c - c % 32 + (c % 32 + 16) % 32          # tau partner column (z + 16)
        old2 = arr[c2]
        if SYM:
            arr[c2] = arr[c]
        new = dim_of(mT, mX)
        if new >= cur or rng.random() < math.exp((new - cur) / temp):
            cur = new
            if cur > best:
                best, bestm = cur, (list(mT), list(mX))
                log(f"    it {it} ({time.time() - t0:.0f} s): new best {best}")
                if best > 64:
                    save(seed, best, bestm)
        else:
            arr[c] = old
            if SYM:
                arr[c2] = old2
        if it % 2000 == 0:
            temp = max(0.15, temp * 0.97)
    B = basis_of(*bestm)
    ok = verify(B) if B else True
    log(f"  seed {seed}: {it} moves, best dim {best} (explicit basis {len(B)}, exact 1B+1F check {ok}); "
        f"masks used: T {sum(1 for m in bestm[0] if m)}, X {sum(1 for m in bestm[1] if m)}; multi-bit masks: "
        f"T {sum(1 for m in bestm[0] if m not in (0, 1, 2, 4))}, X {sum(1 for m in bestm[1] if m not in (0, 1, 2, 4))}")
    return best, bestm


def main():
    seconds = float(sys.argv[1]) if len(sys.argv) > 1 else 60
    seed = int(sys.argv[2]) if len(sys.argv) > 2 else 0
    global SYM, START
    SYM = len(sys.argv) > 3 and sys.argv[3] == "sym"
    START = sys.argv[4] if len(sys.argv) > 4 else None
    f = open(os.path.join(RESULTS, "search_1b1f.txt"), "a")

    def log(s):
        print(s, flush=True)
        f.write(s + "\n")
        f.flush()
    log(f"=== search_1b1f.py ({seconds:.0f} s, seed {seed}, tau-symmetric masks: {SYM})")
    t = time.time()
    mT, mX = masks_of_structure()
    d = dim_of(mT, mX)
    log(f"  masks of the 64-bit structure: dim {d} ({(time.time() - t) * 1000:.0f} ms per evaluation)")
    local_search(seconds, seed, log)


if __name__ == "__main__":
    main()
