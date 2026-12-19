"""masks_check.py: the 78-bit structure of Xoodoo (Section 7.2) recomputed from its masks.

Independent of the search programs: it uses only the Xoodoo implementation of ../check.py (validated there on
published test vectors) and its own GF(2) linear algebra.

A structure sits at the input S of a round j. Its two sides are
    T = rho_east^-1(S)         the chi output of round j-1 (chi^-1 = chi on 3 bits must be affine there),
    X = rho_west(theta(S))     the chi input of round j (without the constant; chi must be affine there).
For every column c = 32 x + z, a mask m_T[c] (and m_X[c]) in 0..7 gives the bits of the column (bit y = plane y) that
may carry the one linear form of that column. So the largest structure for given masks is
    V = { v at S :  every column of T(v) is 0 or m_T[c],  every column of X(v) is 0 or m_X[c] },
a linear space (each condition is 2 or 3 linear equations per column). By Lemma 13 (case n = 3), chi of both
rounds is then affine on every coset of V, for any round constants.

The program
  1. computes dim V from the masks in two ways:
       (a) 384 minus the rank of all the linear equations,
       (b) n_T + n_X - rank[S_T ; S_X], with S_T = rho_east(span of the T masks), S_X = (rho_west theta)^-1(span
           of the X masks), the formula used by the search;
  2. checks that the basis of ../cells/XOODOO-St-78.json lies in V and has rank dim V (so it is a basis of V);
  3. prints the shape of V on both sides (columns carrying a form, constant columns, mask weights).
Usage: python3 masks_check.py [masks.json ...]     (default: XOODOO-St-78-masks.json, state-77.json, state-75.json)
"""
import ast
import json
import os
import sys
from collections import Counter

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, ".."))
import check  # noqa: E402  (the archive's validated implementations)

P = check.get_perm("Xoodoo")
B = 384


def T(v):
    return check.from_bits(P.post_lin_inv(check.to_bits(v, B)))      # rho_east^-1


def X(v):
    return check.from_bits(P.pre_lin(check.to_bits(v, B)))           # rho_west o theta


def Sfrom_T(t):
    return check.from_bits(P.post_lin(check.to_bits(t, B)))          # rho_east


def Sfrom_X(x):
    return check.from_bits(P.pre_lin_inv(check.to_bits(x, B)))       # (rho_west o theta)^-1


def rank(vecs):
    piv = {}
    for v in vecs:
        while v:
            h = v.bit_length() - 1
            if h in piv:
                v ^= piv[h]
            else:
                piv[h] = v
                break
    return len(piv)


def col_bits(c):
    x, z = divmod(c, 32)
    return [P.bit(x, y, z) for y in range(3)]


def mask_vector(c, m):
    return sum(1 << p for y, p in enumerate(col_bits(c)) if m >> y & 1)


def equations(images, masks):
    """linear functionals (as ints over the 384 coordinates at S) that say: column c of the image is 0 or m"""
    eqs = []
    for c, m in enumerate(masks):
        pos = col_bits(c)
        if m == 0:
            groups = [[0], [1], [2]]
        else:
            ones = [y for y in range(3) if m >> y & 1]
            zeros = [y for y in range(3) if not m >> y & 1]
            groups = [[y] for y in zeros] + [[ones[0], y] for y in ones[1:]]
        for g in groups:
            f = 0
            for i in range(B):
                s = 0
                for y in g:
                    s ^= (images[i] >> pos[y]) & 1
                if s:
                    f |= 1 << i
            eqs.append(f)
    return eqs


def shape(basis, side):
    """columns carrying a form, constant columns, and the mask weights of the carrying columns"""
    im = [side(v) for v in basis]
    carrying, weights = 0, Counter()
    for c in range(128):
        pos = col_bits(c)
        patterns = [sum(((u >> p) & 1) << y for y, p in enumerate(pos)) for u in im]
        nz = [q for q in patterns if q]
        if nz:
            carrying += 1
            assert rank(nz) == 1, f"column {c} carries two forms"
            weights[bin(nz[0]).count("1")] += 1
    return carrying, 128 - carrying, dict(sorted(weights.items()))


TE = [T(1 << i) for i in range(B)]
XE = [X(1 << i) for i in range(B)]


def check_masks(fn, basis=None):
    d = json.load(open(fn))
    mT, mX = d["masks_T"], d["masks_X"]
    eqs = equations(TE, mT) + equations(XE, mX)
    dim_a = B - rank(eqs)
    ST = [Sfrom_T(mask_vector(c, m)) for c, m in enumerate(mT) if m]
    SX = [Sfrom_X(mask_vector(c, m)) for c, m in enumerate(mX) if m]
    dim_b = len(ST) + len(SX) - rank(ST + SX)
    ok = dim_a == dim_b == d["dim"]
    print(f"{os.path.basename(fn)}: stored dim {d['dim']}; dim V from the equations {dim_a}; "
          f"n_T + n_X - rank = {len(ST)} + {len(SX)} - {rank(ST + SX)} = {dim_b}  -> {'ok' if ok else 'FAIL'}")
    if basis is not None:
        inside = all(bin(f & v).count("1") % 2 == 0 for f in eqs for v in basis)
        r = rank(basis)
        ok2 = inside and r == dim_a
        print(f"  basis of ../cells/XOODOO-St-78.json: {len(basis)} vectors, rank {r}, all in V: {inside}"
              f"  -> {'ok, it is a basis of V' if ok2 else 'FAIL'}")
        ok &= ok2
        for name, side in (("backward side (chi output of round j-1)", T), ("forward side (chi input of round j)", X)):
            car, const, w = shape(basis, side)
            print(f"  {name}: {car} columns carry one form, {const} constant; mask weights of the carrying columns {w}")
    return ok


def main():
    files = sys.argv[1:] or [os.path.join(HERE, f) for f in ("XOODOO-St-78-masks.json", "state-77.json", "state-75.json")]
    cell = json.load(open(os.path.join(HERE, "..", "cells", "XOODOO-St-78.json")))
    sp = cell["space"]
    if isinstance(sp, str):
        sp = ast.literal_eval(sp)
    basis = [int(h, 16) for h in sp["basis_hex"]]
    ok = True
    for fn in files:
        ok &= check_masks(fn, basis if os.path.basename(fn) == "XOODOO-St-78-masks.json" else None)
    print("ALL OK" if ok else "FAILED")
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
