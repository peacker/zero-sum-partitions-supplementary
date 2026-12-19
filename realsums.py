#!/usr/bin/env python3
"""
realsums.py - real sums: run the permutation (or the rounds on both sides of a cell) on EVERY point of a set and
XOR the results. Python 3.10 or later (int.bit_count), standard library only; uses the permutations of
check.py (validated there).

Usage
  python3 realsums.py --list          list the experiments with their sizes
  python3 realsums.py NAME [NAME ...] run some experiments
  python3 realsums.py --small         every experiment of at most 2^20 points per coset (about 20 seconds)
  python3 realsums.py --medium        2^21 to 2^25 points per coset (a few minutes)
  python3 realsums.py --large         2^26 points and more per coset (several minutes each; see README.md)
  python3 realsums.py --all           all of them, smallest first

How the sums are computed
  A set is an affine space base + span(g_1, ..., g_D) at some state of the permutation. Its 2^D points are processed
  in chunks of 2^c points (c <= 20): every state bit is a Python int whose bit k is that state bit for point k of
  the chunk (bit slicing over the points). The rounds of check.py work unchanged on such ints (one = 2^(2^c) - 1).
  The sum over a chunk of state bit p is the parity of the number of ones of its int; the chunks are XORed together.
  Every experiment prints the number of non-zero bits of the input sum and of the output sum for each coset.

What a result means
  'claim' experiments are sets for which the propositions of the paper predict sums 0: a non-zero bit there would
  contradict them.
  'control' experiments are sets just below a bound: non-zero sums show that the bound is not vacuous there; a control
  that gives 0 is not informative (the bound is sufficient, not necessary) and is reported as such, never as a failure.
"""
import glob
import json
import os
import random
import sys
import time
import zlib

import check as C

HERE = os.path.dirname(os.path.abspath(__file__))
CHUNK = 20                     # at most 2^20 points per chunk


# =====================================================================================================
# 1. The engine
# =====================================================================================================
def pattern(l, low):
    """int of 2^low bits whose bit k is bit l of k"""
    N = 1 << low
    block = 1 << (l + 1)
    unit = ((1 << (1 << l)) - 1) << (1 << l)           # 2^l zeros then 2^l ones (in bit order)
    return unit * (((1 << N) - 1) // ((1 << block) - 1))


def chunk_states(perm, base, dirs):
    """yield (bit list, one) for every chunk of the affine space base + span(dirs)"""
    D = len(dirs)
    low = min(D, CHUNK)
    N = 1 << low
    one = (1 << N) - 1
    lowpart = [0] * perm.b
    for l in range(low):
        P = pattern(l, low)
        for p in C.bits_of(dirs[l]):
            lowpart[p] ^= P
    for h in range(1 << (D - low)):
        off = base
        for i in range(D - low):
            if h >> i & 1:
                off ^= dirs[low + i]
        A = [lowpart[p] ^ (one if (off >> p) & 1 else 0) for p in range(perm.b)]
        yield A, one


def parity_vector(A):
    v = 0
    for p, a in enumerate(A):
        if a.bit_count() & 1:
            v |= 1 << p
    return v


def forward_from_T(perm, A, m, R, consts, one):
    """from T_m (S-box output of round m-1) to the output of round R-1"""
    A = perm.post_lin(A)
    if perm.const_where == "post":
        A = perm.add_const(A, consts[m - 1], one)
    for i in range(m, R):
        A = perm.round(A, consts[i], one)
    return A


def backward_from_T(perm, A, m, consts, one):
    """from T_m back to the input of round 0"""
    A = perm.sbox_inv(A, one)
    if perm.const_where == "pre":
        A = perm.add_const(A, consts[m - 1], one)
    A = perm.pre_lin_inv(A)
    for i in range(m - 2, -1, -1):
        A = perm.round_inv(A, consts[i], one)
    return A


def x_to_t(perm, A, m, consts, one):
    """from X_m (S-box input of round m) back to T_m"""
    if perm.const_where == "pre":
        A = perm.add_const(A, consts[m], one)
    A = perm.pre_lin_inv(A)
    if perm.const_where == "post":
        A = perm.add_const(A, consts[m - 1], one)
    return perm.post_lin_inv(A)


def sums(perm, R, consts, base, dirs, where, m, inputs=True, outputs=True):
    """XOR of the inputs of the permutation and of the outputs after round R-1 over all points of base + span(dirs),
    placed at: 'T' (S-box output of round m-1), 'X' (S-box input of round m) or 'in' (input of round m)"""
    sin = sout = 0
    for A, one in chunk_states(perm, base, dirs):
        if where == "X":
            B = perm.sbox(A, one)
            B = perm.post_lin(B)
            if perm.const_where == "post":
                B = perm.add_const(B, consts[m], one)
            if outputs:
                for i in range(m + 1, R):
                    B = perm.round(B, consts[i], one)
                sout ^= parity_vector(B)
            if inputs:
                sin ^= parity_vector(backward_from_T(perm, x_to_t(perm, A, m, consts, one), m, consts, one))
        elif where == "T":
            if outputs:
                sout ^= parity_vector(forward_from_T(perm, A, m, R, consts, one))
            if inputs:
                sin ^= parity_vector(backward_from_T(perm, A, m, consts, one))
        else:
            if outputs:
                B = A
                for i in range(m, R):
                    B = perm.round(B, consts[i], one)
                sout ^= parity_vector(B)
            if inputs:
                B = A
                for i in range(m - 1, -1, -1):
                    B = perm.round_inv(B, consts[i], one)
                sin ^= parity_vector(B)
    return (sin if inputs else None), (sout if outputs else None)


# =====================================================================================================
# 2. Sets
# =====================================================================================================
def cell(fid):
    return json.load(open(os.path.join(HERE, "cells", fid + ".json")))


def cell_dirs(fid, D=None):
    d = cell(fid)
    v = C.hexes(d["space"]["basis_hex"])
    return v[:D] if D else v


def cross_set(perm, G, F, further=(), singles=()):
    """span G (full S-boxes at T) + single bits + L^-1(span F) + further bits, as a list of independent vectors at T"""
    gens = [1 << p for k in G for p in perm.boxes[k]] + [1 << perm.boxes[k][j] for k, j in singles] + \
           [perm.Linv(1 << p) for k in F for p in perm.boxes[k]] + [1 << p for p in further]
    return C.greedy(gens)


def rand_consts(rng, perm, R):
    return [rng.getrandbits(8 if perm.name != "Xoodoo" else 32) for _ in range(R)]


# =====================================================================================================
# 3. The experiments: (name, permutation, rounds, size exponent, kind 'claim'/'control', what, runner)
#    A runner returns a list of (input non-zero bits, output non-zero bits) for its cosets.
# =====================================================================================================
EXP = []


def exp(name, perm, R, D, kind, what, expect):
    """expect: which sums the paper proves to be 0: 'in', 'out', 'both' (claims) or the sums a control tests"""
    def deco(f):
        EXP.append(dict(name=name, perm=perm, R=R, D=D, kind=kind, what=what, expect=expect, run=f))
        return f
    return deco


def cosets_T(perm, R, m, dirs, n, seed, where="T", designers=True, inputs=True, outputs=True):
    """n random cosets; the first with the designers' constants of the R-round version, the others with random ones"""
    rng = random.Random(seed)
    res = []
    for i in range(n):
        consts = perm.constants(R) if (designers and i == 0 and R <= 12) else rand_consts(rng, perm, R)
        res.append(counts(sums(perm, R, consts, rng.getrandbits(perm.b), dirs, where, m, inputs, outputs)))
    return res


def counts(pair):
    return tuple(None if v is None else C.popcount(v) for v in pair)


def seed_of(name):
    return zlib.crc32(name.encode())


# ---------------------------------------------------------------- explicit cells of the paper (Table 1 and text)
G_, A_, X_ = C.get_perm("Gaston"), C.get_perm("Ascon-p"), C.get_perm("Xoodoo")
for fid, R, m, D in (("GASTON-7R-P-10-linecells", 7, 3, 10), ("GASTON-8R-P-17-linecells", 8, 3, 17),
                     ("GASTON-7R-P-15-knownmethods", 7, 3, 15), ("GASTON-7R-P-15-prop4", 7, 3, 15),
                     ("GASTON-8R-P-19-structurecells", 8, 3, 19), ("GASTON-8R-P-20-prop4", 8, 3, 20),
                     ("GASTON-8R-P-23-knownmethods", 8, 3, 23),
                     ("ASCON-7R-P-10-linecells", 7, 3, 10), ("ASCON-8R-P-17-linecells", 8, 3, 17)):
    perm = G_ if fid.startswith("GASTON") else A_

    def runner(fid=fid, R=R, m=m, perm=perm):
        return cosets_T(perm, R, m, cell_dirs(fid), 3, seed_of(fid))
    exp(fid, perm.name, R, D, "claim", f"the cell file {fid} itself, 3 random cosets (constants: the designers' "
        f"for the first, random for the others)", "both")(runner)

for fid, R, m, D, why, expect in (
        ("GASTON-7R-P-10-linecells", 7, 3, 9, "D = 9 = 3^(m-1): backward bound not exceeded", "in"),
        ("GASTON-8R-P-17-linecells", 8, 3, 16, "D = 16 = 2^(R-m-1): forward bound not exceeded", "out"),
        ("GASTON-8R-P-19-structurecells", 8, 3, 18, "D = 18 = 2*3^(m-1): backward bound not exceeded", "in")):
    perm = G_

    def runner(fid=fid, R=R, m=m, D=D):
        return cosets_T(G_, R, m, cell_dirs(fid, D), 3, 77 + D)
    exp(fid + "-control-D" + str(D), "Gaston", R, D, "control", f"the first {D} directions of {fid}: {why}",
        expect)(runner)


# ---------------------------------------------------------------- Ascon-p: the sets of Corollary 18 (cell files)
# (the sets of ASCON-8R-F-25 and ASCON-11R-S-28-b are run below as TEST-ASCON-fwd8_D25 and TEST-ASCON-io11_D28, where
#  the sum vectors are also compared with the sums of the C program stored in the file)
def v0_runner(fid, D=None):
    def run():
        d = cell(fid)
        cs = [int(c, 16) for c in d["constants"]]
        kk = d["position"]["k"]
        dd = C.hexes(d["space"]["basis_hex"])[:D]
        return [counts(sums(A_, d["rounds"], cs, int(d["space"]["base_hex"], 16), dd, "in", kk, inputs=kk > 0))]
    return run


exp("ASCON-7R-F-13", "Ascon-p", 7, 13, "claim", "Corollary 18(ii): the cell file, output after 7 rounds", "out")(
    v0_runner("ASCON-7R-F-13"))
exp("ASCON-7R-F-17-X64", "Ascon-p", 7, 17, "claim", "the baseline on X_64 (17 directions)", "out")(
    v0_runner("ASCON-7R-F-17-X64"))
exp("ASCON-11R-S-28-a", "Ascon-p", 11, 28, "claim", "Corollary 18(i), first set: inputs (3 inverse rounds) and "
    "outputs (rounds 3 to 10 of Ascon-p[12])", "both")(v0_runner("ASCON-11R-S-28-a"))


# ---------------------------------------------------------------- test sets and controls (testsets/)
def testset_runner(path):
    def run():
        d = json.load(open(path))
        perm = C.get_perm(d["permutation"])
        R, where, m = d["rounds"], d["position"]["where"], d["position"]["m"]
        dirs = C.hexes(d["basis_hex"])
        inputs = not (where == "in" and m == 0)
        if d["constants"] == "random":
            rng = random.Random(seed_of(d["id"]))
            return [counts(sums(perm, R, rand_consts(rng, perm, R), rng.getrandbits(perm.b), dirs, where, m, inputs))
                    for _ in range(3)]
        cs = [int(c, 16) for c in d["constants"]]
        sin, sout = sums(perm, R, cs, int(d["base_hex"], 16), dirs, where, m, inputs)
        exp_ = d.get("sums_of_c_program")
        if exp_:
            same_out = sout == int(exp_["output_sum_hex"], 16)
            same_in = (not inputs) or sin == int(exp_["input_sum_hex"], 16)
            print(f"    sum vectors equal to the sums of the C program (stored in the file): input "
                  f"{'yes' if same_in else 'NO'}, output {'yes' if same_out else 'NO'}", flush=True)
            if not (same_in and same_out):
                raise AssertionError("sum vectors differ from the sums of the C program")
        return [counts((sin, sout))]
    return run


for path in sorted(glob.glob(os.path.join(HERE, "testsets", "*.json"))):
    d = json.load(open(path))
    exp("TEST-" + d["id"], d["permutation"], d["rounds"], len(d["basis_hex"]), d["kind"], d["what"],
        d["expect_zero"])(testset_runner(path))


# ---------------------------------------------------------------- Proposition 12 at 7 rounds (Appendix E)
def rule_cells(R, m, D, rule, ncells, seed, expect_in=True, expect_out=True):
    def run():
        rng = random.Random(seed)
        res = []
        for _ in range(ncells):
            V = C.greedy([rng.getrandbits(64) for _ in range(2 * D)])[:D]
            c = rng.getrandbits(320)
            consts = rand_consts(rng, A_, R)
            dirs = []
            for v in V:
                g = 0
                for j in C.bits_of(v):
                    key = f"{(c >> (128 + j)) & 1}{(c >> (192 + j)) & 1}"
                    a = C.w5(rule[key])
                    for i in range(5):
                        if a >> i & 1:
                            g |= 1 << (64 * i + j)
                dirs.append(g)
            res.append(counts(sums(A_, R, consts, c, dirs, "X", m, inputs=expect_in, outputs=expect_out)))
        return res
    return run


RULE = {"00": "01001", "10": "11001", "01": "10001", "11": "10001"}
R01100 = {k: "01100" for k in RULE}
exp("ASCON-rule-7R-m2-D15", "Ascon-p", 7, 15, "claim", "Proposition 12 rule, cells at the S-box input of round 2 "
    "(backward bound 6, forward 14), 3 random cells", "both")(rule_cells(7, 2, 15, RULE, 3, 11))
exp("ASCON-rule-7R-m2-D14", "Ascon-p", 7, 14, "control", "the same with D = 14 (forward bound 14)",
    "out")(rule_cells(7, 2, 14, RULE, 3, 12, expect_in=False))
exp("ASCON-rule-7R-m2-D15-01100", "Ascon-p", 7, 15, "control", "direction 01100 in every column, D = 15 (its forward "
    "bound is 15)", "out")(rule_cells(7, 2, 15, R01100, 3, 13, expect_in=False))
exp("ASCON-rule-7R-m3-D19", "Ascon-p", 7, 19, "claim", "Proposition 12 rule, cells at the S-box input of round 3 "
    "(backward bound 18, forward 7), input sums", "in")(rule_cells(7, 3, 19, RULE, 3, 14, expect_out=False))
exp("ASCON-rule-7R-m3-D18", "Ascon-p", 7, 18, "control", "the same with D = 18 (backward bound 18)",
    "in")(rule_cells(7, 3, 18, RULE, 3, 15, expect_out=False))


# ---------------------------------------------------------------- Proposition 3 at reduced rounds (Appendix E)
def cross_runner(perm, R, m, G, F, seed, n=3):
    def run():
        return cosets_T(perm, R, m, cross_set(perm, G, F), n, seed, designers=False)
    return run


def wcount(perm, R, m, G, F):
    D = len(cross_set(perm, G, F))
    n, db = perm.n, perm.deg_inv
    Wb = C.Fraction(n * len(G)) + C.Fraction(D - n * len(G), db)
    Wf = C.Fraction(n * len(F)) + C.Fraction(D - n * len(F), 2)
    return D, Wb, Wf, db ** (m - 1), 2 ** (R - m - 1)


# the test lists of Appendix E (the column choices of Appendix E; Xoodoo columns as (x, z))
CROSS_TESTS = [
    ("Ascon-p", 7, 3, [0, 20], [40]), ("Ascon-p", 7, 3, [5, 33], [17]), ("Ascon-p", 7, 3, [0], [40]),
    ("Ascon-p", 7, 3, [0, 20], []), ("Ascon-p", 7, 3, [0], [40, 10]), ("Ascon-p", 8, 3, [0], [10, 30, 50]),
    ("Ascon-p", 8, 3, [0], [10, 30]), ("Ascon-p", 8, 3, [7, 44], [10, 30, 50]),
    ("Gaston", 7, 3, [0, 20], [40]), ("Gaston", 7, 3, [3, 50], [11]), ("Gaston", 7, 3, [0], [40]),
    ("Gaston", 7, 3, [0, 20], []), ("Gaston", 7, 3, [0], [40, 10]), ("Gaston", 8, 3, [0], [10, 30, 50]),
    ("Gaston", 8, 3, [0], [10, 30]),
    ("Xoodoo", 8, 4, [(0, 0), (0, 1)], [(0, 1), (1, 1)]), ("Xoodoo", 8, 4, [(0, 0), (2, 5)], [(1, 9), (3, 20)]),
    ("Xoodoo", 8, 4, [(0, 0), (2, 5)], [(1, 9)]), ("Xoodoo", 8, 4, [(0, 0)], [(1, 9), (3, 20), (2, 27)]),
    ("Xoodoo", 9, 4, [(0, 0)], [(1, 3), (3, 20), (0, 25), (2, 9), (1, 17)]),
    ("Xoodoo", 9, 4, [(0, 0)], [(1, 3), (3, 20), (0, 25), (2, 9)]),
    ("Xoodoo", 10, 5, [(0, 0), (0, 1), (0, 2), (1, 1)], [(0, 1), (1, 1), (0, 2), (1, 2)]),
    ("Xoodoo", 10, 5, [(0, 0), (1, 0), (2, 0)], [(0, 1), (1, 1), (2, 1)]),
]
for i, (pn, R, m, G, F) in enumerate(CROSS_TESTS):
    perm = C.get_perm(pn)
    if pn == "Xoodoo":
        G = [32 * x + z for x, z in G]
        F = [32 * x + z for x, z in F]
    D, Wb, Wf, Tb, Tf = wcount(perm, R, m, G, F)
    okb, okf = Wb > Tb, Wf > Tf
    kind = "claim" if (okb and okf) else "control"
    expect = "both" if kind == "claim" else ("in" if not okb else "out")
    exp(f"PROP4-{pn.split('-')[0].upper()}-{R}R-{i:02d}", pn, R, D, kind,
        f"Proposition 3 at {R} rounds, m = {m}, |G| = {len(G)}, |F| = {len(F)}, D = {D}: W_b = {C.fr(Wb)} vs {Tb}, "
        f"W_f = {C.fr(Wf)} vs {Tf}", expect)(cross_runner(perm, R, m, G, F, 100 + i))


# ---------------------------------------------------------------- Remark 1 (Todo's rule per S-box) at 7, 8 rounds
def perbox_set(R, m, nsb, nx, claim):
    """single bits (word 0) in columns 0..nsb-1 at T; unit vectors at X (word 2) in columns that no other direction
    touches (claim) or in touched columns (control)"""
    perm = A_
    Sb = [(c, 0) for c in range(nsb)]
    touched = set()
    for c, j in Sb:
        for p in C.bits_of(perm.L(1 << perm.boxes[c][j])):
            touched.add(perm.box_of[p][0])
    free = [c for c in range(64) if c not in touched]
    X = [(c, 2) for c in free[:nx]] if claim else [(c, 1) for c in sorted(touched)[:nx]]
    gens = [1 << perm.boxes[c][j] for c, j in Sb] + [perm.Linv(1 << perm.boxes[c][j]) for c, j in X]
    B = C.greedy(gens)
    LU = [perm.L(v) for v in B]
    s = len(C.remark1_s(perm, LU, len(B), set()))
    return B, s


for R, m, nsb, nx in ((7, 3, 10, 5), (8, 3, 10, 12)):
    for claim in (True, False):
        B, s = perbox_set(R, m, nsb, nx, claim)
        D = len(B)
        Wp = C.Fraction(s) + C.Fraction(D - s, 2)
        pred = Wp > 2 ** (R - m - 1)

        def runner(B=B, R=R, m=m):
            return cosets_T(A_, R, m, B, 3, 300 + R, designers=False)
        exp(f"REMARK1-ASCON-{R}R-{'claim' if claim else 'control'}", "Ascon-p", R, D, "claim" if pred else "control",
            f"Remark 1 at {R} rounds: {nsb} single bits at T (plain {nsb} > {3 ** (m - 1)}), {nx} unit vectors at X; "
            f"s = {s}, W_f per S-box = {C.fr(Wp)} vs {2 ** (R - m - 1)} (closed form {C.fr(C.Fraction(D, 2))})",
            "both" if pred else "out")(runner)


# ---------------------------------------------------------------- Proposition 19 mechanism on Xoodoo[8] and Xoodoo[10]
def xoodoo_struct_cells(R, D, seed):
    def run():
        S75 = C.hexes(cell("XOODOO-St-75")["space"]["basis_hex"])
        dirs = S75[:D]
        m = R // 2
        rng = random.Random(seed)
        res = []
        for i in range(3):
            consts = X_.constants(R) if i == 0 else rand_consts(rng, X_, R)
            res.append(counts(sums(X_, R, consts, rng.getrandbits(384), dirs, "in", m)))
        return res
    return run


exp("XOODOO-8R-struct-D9", "Xoodoo", 8, 9, "claim", "Proposition 19 mechanism: 9 directions of the 75-bit structure at the "
    "input of round 4 of Xoodoo[8] (3 + 3 rounds of degree 8 < 9 around the two affine rounds)", "both")(
    xoodoo_struct_cells(8, 9, 21))
exp("XOODOO-8R-struct-D8", "Xoodoo", 8, 8, "control", "the same with D = 8", "both")(xoodoo_struct_cells(8, 8, 22))
exp("XOODOO-10R-struct-D17", "Xoodoo", 10, 17, "claim", "Proposition 19 mechanism: 17 directions at the input of round 5 "
    "of Xoodoo[10] (4 + 4 rounds of degree 16 < 17)", "both")(xoodoo_struct_cells(10, 17, 23))


# ---------------------------------------------------------------- the weighted round on Ascon-p (Section 6.2, cell of 2^82)
def w82_set(ncols, nbits, word=0):
    """Proposition 8 on columns: full columns (those of ASCON-12R-P-82) and the bit of `word` in nbits other columns"""
    d = cell("ASCON-12R-P-82")
    G = d["structure"]["G"][:ncols]
    others = [k for k, j in d["structure"]["singles"]][:nbits]
    return [1 << p for k in G for p in A_.boxes[k]] + [1 << A_.boxes[k][word] for k in others]


for name, R, t, ncols, nbits, word, kind, why in (
        ("W82-ASCON-7R-claim", 7, 2, 1, 7, 0, "claim", "D = 12 > 3^2, W = 12 - 3 = 9 > 2^3 (D/2 = 6 and the plain bound "
         "2^4 = 16 do not suffice)"),
        ("W82-ASCON-7R-control-D11", 7, 2, 1, 6, 0, "control", "6 single bits: D = 11, W = 8 = 2^3"),
        ("W82-ASCON-8R-claim", 8, 2, 1, 15, 0, "claim", "D = 20 > 3^2, W = 20 - 3 = 17 > 2^4"),
        ("W82-ASCON-8R-control-D19", 8, 2, 1, 14, 0, "control", "14 single bits: D = 19, W = 16 = 2^4")):
    dirs = w82_set(ncols, nbits, word)

    def runner(R=R, t=t, dirs=dirs, name=name):
        return cosets_T(A_, R, t + 1, dirs, 3, seed_of(name))
    exp(name, "Ascon-p", R, len(dirs), kind, f"Proposition 8 on columns (split {t}+2+{R - t - 2}), {ncols} full column "
        f"and {nbits} bits of word {word} at the S-box output of round {t}: {why}",
        "both" if kind == "claim" else "out")(runner)


# ---------------------------------------------------------------- list / run
def describe(e):
    return (f"{e['name']:42s} {e['perm']:8s} {e['R']:2d} rounds  2^{e['D']:<3d} {e['kind']:8s} expect 0: "
            f"{e['expect']:5s} {e['what']}")


def run_exp(e):
    print(f"{e['name']}: {e['perm']}, {e['R']} rounds, 2^{e['D']} points per coset, {e['kind']}: {e['what']}", flush=True)
    t0 = time.time()
    res = e["run"]()
    dt = time.time() - t0
    need_in, need_out = e["expect"] in ("in", "both"), e["expect"] in ("out", "both")
    if e["kind"] == "claim":
        # a predicted sum passes only if it was computed (None = not computed) and is 0
        ok = ((not need_in or all(a == 0 for a, b in res)) and (not need_out or all(b == 0 for a, b in res)))
        verdict = "PASS (all predicted sums are 0)" if ok else "FAIL (a predicted zero sum is not computed or NOT zero)"
    else:
        nz_in = any(a not in (0, None) for a, b in res)
        nz_out = any(b not in (0, None) for a, b in res)
        tested = nz_in if e["expect"] == "in" else nz_out if e["expect"] == "out" else (nz_in or nz_out)
        ok = True
        verdict = ("control informative (non-zero sum)" if tested else "control NOT informative (sum 0; the bound is "
                   "sufficient, not necessary)")
    print(f"    non-zero bits (input sum, output sum) per coset: {res}   [{dt:.1f} s]   -> {verdict}", flush=True)
    return ok


def main(argv):
    if "--list" in argv or not argv:
        for e in EXP:
            print(describe(e))
        return 0
    if "--all" in argv:
        sel = sorted(EXP, key=lambda e: e["D"])
    elif "--small" in argv:
        sel = sorted([e for e in EXP if e["D"] <= 20], key=lambda e: e["D"])
    elif "--medium" in argv:
        sel = sorted([e for e in EXP if 20 < e["D"] <= 25], key=lambda e: e["D"])
    elif "--large" in argv:
        sel = sorted([e for e in EXP if e["D"] > 25], key=lambda e: e["D"])
    else:
        names = [a for a in argv if not a.startswith("--")]
        known = {e["name"] for e in EXP}
        unknown = [a for a in names if a not in known]
        if unknown:
            print(f"ERROR unknown experiment name(s): {' '.join(unknown)} (see python3 realsums.py --list)")
            return 1
        sel = [e for e in EXP if e["name"] in names]
    if not sel:
        print("ERROR no experiment selected (see python3 realsums.py --list)")
        return 1
    print(f"realsums.py: {len(sel)} experiments (smallest first)", flush=True)
    t0 = time.time()
    oks = [run_exp(e) for e in sel]
    print(f"SUMMARY: {sum(oks)} of {len(oks)} experiments as predicted (claims: all predicted sums 0); "
          f"total {time.time() - t0:.0f} s")
    return 0 if all(oks) else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
