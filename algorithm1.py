#!/usr/bin/env python3
"""
algorithm1.py - Algorithm 1 of the paper (a cell of Proposition 3), step by step.

  D_min(m, g, f, k) = max( n(g+f) - k,  d_b^m - (d_b - 1) n g + 1,  2^(R-m) - n f + 1 )

  step 1  (m, g, f) = argmin D_min(m, g, f, 0) over 1 <= m <= R-1 and 0 <= g, f <= N
  step 2  if D_min > b: failure
  step 3  G = any g S-boxes at T_m, F = any f S-boxes at X_m          (here: the first g and the first f)
  step 4  (optional) sets with a large overlap k                       (here: the sets of the cell file)
  step 5  V = span G + L^-1(span F), k = n(|G| + |F|) - dim V
  step 6  D = D_min(m, |G|, |F|, k), U = V extended by D - dim V further vectors (here: unit vectors)

For every U it then checks the two counts of Proposition 3 (equation (4)):
  W_b = n|G| + (D - n|G|)/d_b > d_b^(m-1)   and   W_f = n|F| + (D - n|F|)/2 > 2^(R-m-1).
Step 4 is a search. This program does not repeat the search: it takes the sets G and F that our search found from
the cell file of the paper and recomputes everything else.

With --sums it also runs the algorithm (steps 1, 3, 5, 6) at 7 and 8 rounds, where a cell is small, and sums over all
points of three random cosets of U with random round constants: inputs and outputs must sum to 0.

Python 3.10 or later, standard library only. The permutations come from check.py, which validates them.

Usage
  python3 algorithm1.py           Ascon-p and Gaston at 12 rounds, Xoodoo at 16 rounds
  python3 algorithm1.py --sums    the same, and real sums at 7 and 8 rounds
"""
import json
import os
import random
import sys
from fractions import Fraction

from check import Basis, fr, generic_split, get_perm, greedy, rank
import realsums

HERE = os.path.dirname(os.path.abspath(__file__))
CASES = [("Ascon-p", 12, "ASCON-12R-P-100"), ("Gaston", 12, "GASTON-12R-P-104"), ("Xoodoo", 16, "XOODOO-16R-P-160")]
SMALL = [("Ascon-p", 7), ("Gaston", 7), ("Xoodoo", 8)]


def d_min(perm, R, m, g, f, k):
    n, db = perm.n, perm.deg_inv
    return max(n * (g + f) - k, db ** m - (db - 1) * n * g + 1, 2 ** (R - m) - n * f + 1)


def step1(perm, R):
    """the smallest D_min(m, g, f, 0); among the minimisers, the one with the smallest dim V = n(g + f)"""
    N = len(perm.boxes)
    best = None
    for m in range(1, R):
        for g in range(N + 1):
            for f in range(N + 1):
                key = (d_min(perm, R, m, g, f, 0), g + f, m, g)
                if best is None or key < best[0]:
                    best = (key, m, g, f)
    return best[1:]


def steps5_6(perm, R, m, G, F):
    """V, its dimension and the overlap k, then D and the space U"""
    n = perm.n
    gG = [1 << p for k in G for p in perm.boxes[k]]
    gF = [perm.Linv(1 << p) for k in F for p in perm.boxes[k]]
    V = greedy(gG + gF)
    k = n * (len(G) + len(F)) - len(V)
    D = d_min(perm, R, m, len(G), len(F), k)
    B = Basis(V)
    U = list(V)
    for p in range(perm.b):                          # extend V by unit vectors outside the span
        if len(U) == D:
            break
        if B.add(1 << p):
            U.append(1 << p)
    return gG, gF, V, k, D, U


def check_counts(perm, R, m, G, F, gG, gF, U, out):
    """the conditions of Proposition 3 on U, recomputed from U itself"""
    n, db = perm.n, perm.deg_inv
    BU = Basis(U)
    D = BU.dim()
    contains = all(BU.contains(v) for v in gG + gF)
    Wb = Fraction(n * len(G)) + Fraction(D - n * len(G), db)
    Wf = Fraction(n * len(F)) + Fraction(D - n * len(F), 2)
    Tb, Tf = db ** (m - 1), 2 ** (R - m - 1)
    ok = contains and D == len(U) and Wb > Tb and Wf > Tf
    out.append(f"      U contains span G and L^-1(span F): {contains}; dim U = {D}")
    out.append(f"      W_b = {n}*{len(G)} + ({D} - {n * len(G)})/{db} = {fr(Wb)} > {Tb} = {db}^{m - 1}: {Wb > Tb}")
    out.append(f"      W_f = {n}*{len(F)} + ({D} - {n * len(F)})/2 = {fr(Wf)} > {Tf} = 2^{R - m - 1}: {Wf > Tf}")
    return ok


def run_case(name, R, fid, out):
    perm = get_perm(name)
    n, db, N, b = perm.n, perm.deg_inv, len(perm.boxes), perm.b
    ok = True
    out.append(f"{name}, {R} rounds: n = {n}, d_b = {db}, N = {N} S-boxes, b = {b}, generic split {generic_split(b, R)}")
    m, g, f = step1(perm, R)
    Dm = d_min(perm, R, m, g, f, 0)
    out.append(f"  step 1: D_min(m, g, f, 0) is smallest at m = {m}, g = {g}, f = {f}: max({n * (g + f)}, "
               f"{db ** m - (db - 1) * n * g + 1}, {2 ** (R - m) - n * f + 1}) = {Dm}")
    out.append(f"  step 2: D_min = {Dm} {'<=' if Dm <= b else '>'} b = {b}: {'no failure' if Dm <= b else 'FAILURE'}")
    ok &= Dm <= b
    G, F = list(range(g)), list(range(f))
    gG, gF, V, k, D, U = steps5_6(perm, R, m, G, F)
    out.append(f"  step 3: G = S-boxes 0..{g - 1}, F = S-boxes 0..{f - 1}")
    out.append(f"  steps 5, 6: dim V = {len(V)}, overlap k = {k}, D = D_min(m, {g}, {f}, {k}) = {D}, "
               f"U = V + {D - len(V)} unit vectors")
    ok &= check_counts(perm, R, m, G, F, gG, gF, U, out) and D <= Dm
    out.append(f"    -> cells of 2^{D} for any choice of S-boxes")
    if fid:
        d = json.load(open(os.path.join(HERE, "cells", fid + ".json")))
        G2, F2 = d["structure"]["G"], d["structure"]["F"]
        m2 = d["position"]["m"]
        gG, gF, V, k, D, U = steps5_6(perm, R, m2, G2, F2)
        same = Basis(U).dim() == rank(U + [int(h, 16) for h in d["space"]["basis_hex"]]) == len(d["space"]["basis_hex"])
        out.append(f"  step 4: the sets of cells/{fid}.json: m = {m2}, |G| = {len(G2)}, |F| = {len(F2)}")
        out.append(f"  steps 5, 6: dim V = {len(V)}, overlap k = {k}, D = D_min(m, {len(G2)}, {len(F2)}, {k}) = "
                   f"max({n * (len(G2) + len(F2)) - k}, {db ** m2 - (db - 1) * n * len(G2) + 1}, "
                   f"{2 ** (R - m2) - n * len(F2) + 1}) = {D}")
        ok &= check_counts(perm, R, m2, G2, F2, gG, gF, U, out)
        out.append(f"      U is the space of the cell file: {same}")
        ok &= same and D == d["paper"]["value"]
        out.append(f"    -> cells of 2^{D}, the value {d['paper']['value']} of the paper")
    return ok


def run_small(name, R, out, seed=1):
    """steps 1, 3, 5, 6 at a small number of rounds, then sums over three random cosets of U"""
    perm = get_perm(name)
    m, g, f = step1(perm, R)
    G, F = list(range(g)), list(range(f))
    gG, gF, V, k, D, U = steps5_6(perm, R, m, G, F)
    ok = check_counts(perm, R, m, G, F, gG, gF, U, [])
    rng = random.Random(seed)
    res = []
    for _ in range(3):
        consts = realsums.rand_consts(rng, perm, R)
        sin, sout = realsums.sums(perm, R, consts, rng.getrandbits(perm.b), U, "T", m)
        res.append((bin(sin).count("1"), bin(sout).count("1")))
    zero = all(a == 0 and c == 0 for a, c in res)
    out.append(f"  {name}, {R} rounds: m = {m}, |G| = {g}, |F| = {f}, k = {k}, D = {D}; non-zero bits of the input and "
               f"output sums over 3 cosets of 2^{D} points: {res} -> {'all 0' if zero else 'NOT 0'}")
    return ok and zero


def main(argv):
    ok = True
    for name, R, fid in CASES:
        out = []
        ok &= run_case(name, R, fid, out)
        print("\n".join(out))
        print()
    if "--sums" in argv:
        print("real sums (cells of Algorithm 1 with any S-boxes, random round constants):")
        for name, R in SMALL:
            out = []
            ok &= run_small(name, R, out)
            print("\n".join(out), flush=True)
    print(f"{'PASS' if ok else 'FAIL'} algorithm1.py")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
