#!/usr/bin/env python3
"""
weighted_round.py - the best weights of the weighted round (Propositions 4 and 5), computed from scratch.

For every cell file that uses the weighted round, this program
  1. builds the linear forms lambda_p(u) = (L u)_p at the input of the weighted round and the graph Gamma whose
     edges are the pairs of distinct non-zero forms that chi (or the S-box) multiplies (Proposition 4),
  2. computes nu, the largest number of oriented edges with independent tails and independent heads, by matroid
     intersection with augmenting paths (Proposition 5(ii)),
  3. takes X and Y from the last search, sets S_0 = X cap Y and S_0 + S_1/2 = X + Y, and checks the edge condition
     (every edge has an end in S_0 or both ends in S_0 + S_1/2),
  4. computes the score W = D - dim S_0 - (dim(S_0 + S_1/2) - dim S_0)/2, checks W = D - nu/2 (by Proposition 5(i)
     no score is larger, so W is the best score W*) and W > 2^r, and compares W with the value of the paper.

It does not read the certificate stored in the cell file. Python 3.10 or later, standard library only. The
permutations and the linear algebra come from check.py, which validates them on the official test vectors.

Usage
  python3 weighted_round.py                               all cells with the weighted round
  python3 weighted_round.py cells/K1600-17R-P-730.json    one cell
"""
import glob
import json
import os
import sys
import time
from fractions import Fraction

from check import (Basis, bits_of, fr, get_perm, keccak_forms, keccak_graph, parse_fr, rank, sbox_pairs,
                   spn_graph)

HERE = os.path.dirname(os.path.abspath(__file__))
MECHANISMS = ("keccak_twofree", "keccak_chiout", "spn_chiout")


# ---------------------------------------------------------------------------------------------------------------
# Matroid intersection: the largest set of oriented edges whose tails are independent and whose heads are
# independent. The ground set is the list E of oriented edges (tail, head); tails and heads are linear forms (ints).
# ---------------------------------------------------------------------------------------------------------------
class Echelon:
    """echelon basis of the vectors vecs[0], vecs[1], ...; reduce(v) also says which of them sum to v"""

    def __init__(self, vecs):
        self.piv = {}
        for i, v in enumerate(vecs):
            r, comb = self.reduce(v)
            if r:
                self.piv[r.bit_length() - 1] = (r, comb ^ (1 << i))

    def reduce(self, v):
        comb = 0
        while v:
            e = self.piv.get(v.bit_length() - 1)
            if e is None:
                return v, comb               # v is independent of the stored vectors
            v ^= e[0]
            comb ^= e[1]
        return 0, comb                       # v = sum of the stored vectors marked in comb


def max_common_independent(E):
    """returns (I, reach): I a largest common independent set, reach the oriented edges reached in the last search"""
    I = []
    while True:
        tails = Echelon([E[i][0] for i in I])
        heads = Echelon([E[i][1] for i in I])
        in_I = set(I)
        arcs = {j: [] for j in range(len(E))}
        sources, sinks = [], set()
        for y in range(len(E)):
            if y in in_I:
                continue
            r, comb = tails.reduce(E[y][0])
            if r:
                sources.append(y)            # I + y has independent tails
            else:
                for pos in bits_of(comb):    # I - x + y has independent tails
                    arcs[I[pos]].append(y)
            r, comb = heads.reduce(E[y][1])
            if r:
                sinks.add(y)                 # I + y has independent heads
            else:
                for pos in bits_of(comb):    # I - x + y has independent heads
                    arcs[y].append(I[pos])
        # breadth-first search for a shortest path from a source to a sink
        prev = {y: None for y in sources}
        end = next((y for y in sources if y in sinks), None)
        queue, k = list(sources), 0
        while end is None and k < len(queue):
            u = queue[k]
            k += 1
            for v in arcs[u]:
                if v not in prev:
                    prev[v] = u
                    if v in sinks:
                        end = v
                        break
                    queue.append(v)
        if end is None:
            return I, set(prev)
        path = []
        while end is not None:
            path.append(end)
            end = prev[end]
        I = sorted(in_I ^ set(path))         # augment along the path


# ---------------------------------------------------------------------------------------------------------------
# The forms and the graph of a cell file
# ---------------------------------------------------------------------------------------------------------------
def forms_and_graph(d):
    perm = get_perm(d["permutation"])
    st = d["structure"]
    if d["mechanism"] == "keccak_twofree":           # Proposition 7: the forward space is span(R_f)
        coord = sorted(perm.bit(x, y, z) for (y, z) in st["rows_f"] for x in range(5))
        form = keccak_forms(perm, coord)
        E = keccak_graph(perm, form)
    elif d["mechanism"] == "keccak_chiout":          # Proposition 8, Theorem 10: K = full rows + single bits
        gens = [1 << perm.bit(x, y, z) for (y, z) in st["rows"] for x in range(5)] + \
               [1 << perm.bit(x, y, z) for (x, y, z) in st["bits"]]
        coord = sorted(bits_of(sum(gens)))
        form = keccak_forms(perm, coord)
        E = keccak_graph(perm, form)
    else:                                            # Proposition 8 on the columns of Ascon-p
        gens = [1 << p for k in st["G"] for p in perm.boxes[k]] + \
               [1 << perm.boxes[k][j] for k, j in st["singles"]]
        coord = sorted(bits_of(sum(gens)))
        form = keccak_forms(perm, coord)             # (L u)_p, generic in the linear layer
        pairs, _ = sbox_pairs(perm.sbox_table, perm.n)
        E = spn_graph(perm, form, pairs)
    return len(coord), E


def best_weights(path):
    d = json.load(open(path))
    t0 = time.time()
    D, E = forms_and_graph(d)
    oriented = [(a, b) for a, b in E] + [(b, a) for a, b in E]
    I, reach = max_common_independent(oriented)
    nu = len(I)
    ok_I = rank([oriented[i][0] for i in I]) == nu and rank([oriented[i][1] for i in I]) == nu
    # Proposition 5(ii): X = tails of the oriented edges not reached, Y = heads of the reached ones
    X = [oriented[j][0] for j in range(len(oriented)) if j not in reach]
    Y = [oriented[j][1] for j in range(len(oriented)) if j in reach]
    BX, BY, B01 = Basis(X), Basis(Y), Basis(X + Y)
    s01 = B01.dim()
    s0 = BX.dim() + BY.dim() - s01                   # dim(X cap Y)

    def in_S0(v):
        return BX.contains(v) and BY.contains(v)

    edge_ok = all(in_S0(a) or in_S0(b) or (B01.contains(a) and B01.contains(b)) for a, b in E)
    W = Fraction(D) - s0 - Fraction(s01 - s0, 2)
    r = d["position"]["r"]
    paper_W = d["claimed"].get("W")
    checks = [
        (ok_I, f"{nu} oriented edges with independent tails and independent heads: nu = {nu}"),
        (BX.dim() + BY.dim() == nu, f"dim X + dim Y = {BX.dim()} + {BY.dim()} = nu"),
        (edge_ok, f"edge condition: each of the {len(E)} edges has an end in S_0 or both ends in S_0 + S_1/2"),
        (W == Fraction(D) - Fraction(nu, 2), f"W = {D} - {s0} - ({s01} - {s0})/2 = {fr(W)} = D - nu/2, the best score W*"),
        (W > 2 ** r, f"W* = {fr(W)} > 2^{r} = {2 ** r}"),
    ]
    in_paper = not d["paper"]["where"].startswith("not a value of the paper")
    if d["claimed"].get("nu") is not None:
        checks.append((nu == int(d["claimed"]["nu"]), f"nu equals the value {d['claimed']['nu']} claimed in the file"))
    if paper_W is not None:
        source = "of the paper" if in_paper else "claimed in the file"
        checks.append((W == parse_fr(paper_W), f"W* equals the value {paper_W} {source}"))
    return d, D, E, checks, time.time() - t0


def main(argv):
    paths = argv or sorted(p for p in glob.glob(os.path.join(HERE, "cells", "*.json"))
                           if json.load(open(p))["mechanism"] in MECHANISMS)
    fails = 0
    for path in paths:
        d, D, E, checks, dt = best_weights(path)
        bad = [t for ok, t in checks if not ok]
        fails += bool(bad)
        note = "  (not a value of the paper)" if d["paper"]["where"].startswith("not a value") else ""
        print(f"{'PASS' if not bad else 'FAIL'} {d['id']}: forward space of dimension {D}, {len(E)} edges of Gamma"
              f"{note} [{dt:.1f} s]")
        for ok, text in checks:
            print(f"      {'ok  ' if ok else 'FAIL'} {text}")
    print(f"{'PASS' if not fails else 'FAIL'} weighted_round.py: {len(paths) - fails} of {len(paths)} cells")
    return 1 if fails else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
