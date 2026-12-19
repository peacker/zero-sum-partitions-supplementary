"""The 64-bit pairs structure of Xoodoo (start of the searches) and the exact test for products of chi.

structure() reads the pairs of ../cells/XOODOO-St-64.json (the MILP optimum of the pairs model, Section 7.2):
every pair is one direction at the input S of a round, two equal bits in one column.
product_pairs(vecs, side) lists the pairs (i, j) of directions whose images (side = xlin.to_T or xlin.to_X) are
multiplied by chi, i.e. the bilinear part B of chi is non-zero on them.
"""
import json
import os

import xlin as X

HERE = os.path.dirname(os.path.abspath(__file__))
STRUCT = os.path.join(HERE, "..", "cells", "XOODOO-St-64.json")


def bits_of(s):
    out, i = [], 0
    while s:
        if s & 1:
            out.append(i)
        s >>= 1
        i += 1
    return out


def structure():
    """the 64 pair vectors at S"""
    st = json.load(open(STRUCT))["structure"]
    if isinstance(st, str):
        import ast
        st = ast.literal_eval(st)
    return [sum(1 << p for p in a) for a in st["pairs"]]


def product_pairs(vecs, side):
    """set of index pairs (i, j), i < j, with B(side(u_i), side(u_j)) != 0"""
    im = [side(u) for u in vecs]
    out = set()
    for i in range(len(vecs)):
        for j in range(i + 1, len(vecs)):
            if X.chi_bilinear(im[i], im[j]):
                out.add((i, j))
    return out
