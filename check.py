#!/usr/bin/env python3
"""
check.py - checker for the supplementary data of the paper
  "Counting Across Free Layers: Smaller Zero-Sum Partitions for Keccak-f, Ascon-p, Xoodoo and Gaston".

Python 3 standard library only.

Usage
  python3 check.py                     validate the permutations, then check every file of cells/
  python3 check.py cells/X.json ...    check only the given files (after the validation)
  python3 check.py --selftest          only validate the permutations and the helper functions
  python3 check.py --lemmas            only the checks that belong to no single file (degree bounds, ...)
  python3 check.py --negative          mutation tests: altered copies of some cells must FAIL
  python3 check.py --quiet             print only one line per file (and the details of failures)

What it does
  1. Validates its own implementations of Keccak-f[1600], Keccak-f[800], Ascon-p, Gaston and Xoodoo against
     hashlib (SHA3) and published test vectors (vectors/).
  2. For every file of cells/, recomputes every number from the EXPLICIT basis of the space and from the
     structured description (rows, columns, bits), never from stored results: dimensions as GF(2) ranks,
     containments, the counts of the paper, the weighted-round certificate, the degree bounds. Only then the
     recomputed values are compared with the values claimed in the file (those printed in the paper, except the
     keys listed in claimed_not_in_paper, whose values the paper does not print).
  3. Prints PASS or FAIL for every file, and a summary.

Conventions (see README.md for details)
  A state of b bits is a Python int; bit i of the int is bit i of the state.
    Keccak-f[25w]: bit (x, y, z) has index w*(x + 5y) + z  (lane (x,y), bit z of the lane, as in FIPS 202).
    Ascon-p:       bit j of word S_i (x_i) has index 64*i + j  (j = 0 is the least significant bit).
    Gaston:        bit z of row A_i has index 64*i + z.
    Xoodoo:        bit z of lane (x, y) has index z + 32*(x + 4y).
  Rounds are numbered 0..R-1. Every round is  pre (linear part and maybe a constant) -> S-box layer ->
  post (linear part and maybe a constant). T_m is the S-box OUTPUT of round m-1, X_m the S-box INPUT of round m,
  and L is the linear part of the map from T_m to X_m (the round constants go to the base point):
    Keccak-f: L = pi o rho o theta;  Ascon-p: L = p_L;  Gaston and Xoodoo: L = rho_west o theta o rho_east.
"""
import glob
import hashlib
import json
import os
import random
import re
import sys
import time
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))


# =====================================================================================================
# 1. Linear algebra over GF(2). A vector is a Python int (bit i = coordinate i).
# =====================================================================================================
class Basis:
    """Echelon basis of a subspace. reduce(v) is 0 iff v lies in the span."""

    def __init__(self, vectors=()):
        self.piv = {}                      # leading bit -> stored vector
        for v in vectors:
            self.add(v)

    def reduce(self, v):
        piv = self.piv
        while v:
            p = piv.get(v.bit_length() - 1)
            if p is None:
                return v
            v ^= p
        return 0

    def add(self, v):
        v = self.reduce(v)
        if v:
            self.piv[v.bit_length() - 1] = v
            return True
        return False

    def contains(self, v):
        return self.reduce(v) == 0

    def dim(self):
        return len(self.piv)


def rank(vectors):
    return Basis(vectors).dim()


def greedy(vectors):
    """the vectors that are independent of the previous ones (a basis of their span)"""
    B, out = Basis(), []
    for v in vectors:
        if B.add(v):
            out.append(v)
    return out


def bits_of(v):
    """indices of the set bits of v, in increasing order"""
    out = []
    while v:
        low = v & -v
        out.append(low.bit_length() - 1)
        v ^= low
    return out


def popcount(v):
    return bin(v).count("1")


def kernel_combinations(vectors):
    """basis of {a : XOR of vectors[k] over the set bits k of a is 0} (a as an int over the indices)"""
    piv = {}
    kernel = []
    for k, v in enumerate(vectors):
        comb = 1 << k
        while v:
            h = v.bit_length() - 1
            if h not in piv:
                piv[h] = (v, comb)
                break
            pv, pc = piv[h]
            v ^= pv
            comb ^= pc
        if v == 0:
            kernel.append(comb)
    return kernel


def intersection(basis_a, basis_b):
    """basis of span(basis_a) intersected with span(basis_b)"""
    combs = kernel_combinations(list(basis_a) + list(basis_b))
    out = Basis()
    for c in combs:
        v = 0
        for k in bits_of(c):
            if k < len(basis_a):
                v ^= basis_a[k]
        out.add(v)
    return list(out.piv.values())


def anf(table, nbits):
    """algebraic normal form of each output bit of a table on nbits bits: list of sets of monomials (bitmasks)"""
    out = []
    for j in range(nbits):
        a = [(table[v] >> j) & 1 for v in range(1 << nbits)]
        for k in range(nbits):
            for v in range(1 << nbits):
                if v >> k & 1:
                    a[v] ^= a[v ^ (1 << k)]
        out.append([v for v in range(1 << nbits) if a[v]])
    return out


def degree_of_table(table, nbits):
    return max((popcount(m) for monos in anf(table, nbits) for m in monos), default=0)


def fr(x):
    """a Fraction written as in the paper: 28 1/3, 512.5 is written 512 1/2"""
    x = Fraction(x)
    if x.denominator == 1:
        return str(x.numerator)
    whole = x.numerator // x.denominator
    rest = x - whole
    return f"{whole} {rest.numerator}/{rest.denominator}" if whole else f"{rest.numerator}/{rest.denominator}"


def parse_fr(s):
    """inverse of fr(): '28 1/3' -> Fraction(85, 3); also accepts '512.5' and plain integers"""
    s = str(s).strip()
    if " " in s:
        a, b = s.split()
        return Fraction(int(a)) + Fraction(b)
    return Fraction(s)


# =====================================================================================================
# 2. The permutations.
#    A state is handled as a LIST of b "bit values". A bit value is a Python int that is used bitwise: for
#    one state every bit value is 0 or 1 and one = 1; for real sums every bit value holds that bit for many
#    states at once (bit k = state k) and one = 2^N - 1. Linear steps use only XOR and moves of positions,
#    so they also work on affine forms (section 3). Each round is  pre -> S-box layer -> post.
# =====================================================================================================
def to_bits(v, b):
    return [(v >> i) & 1 for i in range(b)]


def from_bits(A):
    v = 0
    for i, a in enumerate(A):
        if a & 1:
            v |= 1 << i
    return v


def rows_of_linear(fn, b):
    """matrix of a linear bit-list function: rows[q] = set of inputs (as an int) whose XOR is output q"""
    return fn([1 << p for p in range(b)])


def cols_from_rows(rows, b):
    cols = [0] * b
    for q, r in enumerate(rows):
        for p in bits_of(r):
            cols[p] |= 1 << q
    return cols


def apply_rows(rows, A):
    """apply a linear map given by its rows to a bit list A"""
    out = []
    for r in rows:
        acc = 0
        for p in bits_of(r):
            acc ^= A[p]
        out.append(acc)
    return out


def invert_cols(cols, b):
    """columns of the inverse of a linear map given by its columns (cols[p] = L(e_p))"""
    piv = {}
    for p, v in enumerate(cols):
        comb = 1 << p
        while v:
            h = v.bit_length() - 1
            if h not in piv:
                piv[h] = (v, comb)
                break
            pv, pc = piv[h]
            v ^= pv
            comb ^= pc
        if v == 0:
            raise ValueError("linear map not invertible")
    inv = []
    for q in range(b):
        v, comb = 1 << q, 0
        while v:
            pv, pc = piv[v.bit_length() - 1]
            v ^= pv
            comb ^= pc
        inv.append(comb)
    return inv


class Perm:
    """common part of the five permutations; subclasses define the steps"""
    name = ""
    b = 0
    n = 0                 # bits per S-box
    const_where = "pre"   # the round constant is added at the end of 'pre' or at the end of 'post'

    def __init__(self):
        # the S-box table (bit j of the index = input bit j of the S-box) from the bit-sliced layer itself
        self.sbox_table = []
        for v in range(1 << self.n):
            A = [0] * self.b
            for j, p in enumerate(self.boxes[0]):
                A[p] = (v >> j) & 1
            B = self.sbox(A, 1)
            self.sbox_table.append(sum(B[p] << j for j, p in enumerate(self.boxes[0])))
        assert sorted(self.sbox_table) == list(range(1 << self.n)), "S-box is not a permutation"
        self.sbox_inv_table = [self.sbox_table.index(v) for v in range(1 << self.n)]
        self.anf_inv = anf(self.sbox_inv_table, self.n)
        self.anf_fwd = anf(self.sbox_table, self.n)
        self.deg_fwd = degree_of_table(self.sbox_table, self.n)
        self.deg_inv = degree_of_table(self.sbox_inv_table, self.n)
        self.box_of = {}
        for k, bx in enumerate(self.boxes):
            for j, p in enumerate(bx):
                self.box_of[p] = (k, j)
        self._cache = {}

    # ---- linear algebra helpers (cached)
    def _mat(self, key, fn):
        if key not in self._cache:
            rows = rows_of_linear(fn, self.b)
            cols = cols_from_rows(rows, self.b)
            icols = invert_cols(cols, self.b)
            irows = cols_from_rows(icols, self.b)        # rows of the inverse = transpose of its columns
            self._cache[key] = (rows, cols, irows, icols)
        return self._cache[key]

    def L_cols(self):
        return self._mat("L", self.linear)[1]

    def Linv_cols(self):
        return self._mat("L", self.linear)[3]

    def L(self, v):
        """L applied to a state given as an int"""
        cols, acc = self.L_cols(), 0
        for p in bits_of(v):
            acc ^= cols[p]
        return acc

    def Linv(self, v):
        cols, acc = self.Linv_cols(), 0
        for p in bits_of(v):
            acc ^= cols[p]
        return acc

    def box_mask(self, k):
        return sum(1 << p for p in self.boxes[k])

    def box_value(self, v, k):
        """the n-bit value of S-box k in the state v"""
        return sum(((v >> p) & 1) << j for j, p in enumerate(self.boxes[k]))

    # ---- rounds on bit lists
    def add_const(self, A, c, one):
        A = list(A)
        for j in range(c.bit_length()):
            if c >> j & 1:
                A[self.const_offset + j] ^= one
        return A

    def round(self, A, c, one=1):
        A = self.pre_lin(A)
        if self.const_where == "pre":
            A = self.add_const(A, c, one)
        A = self.sbox(A, one)
        A = self.post_lin(A)
        if self.const_where == "post":
            A = self.add_const(A, c, one)
        return A

    def sbox_inv(self, A, one):
        """inverse S-box layer from the algebraic normal form of the inverse table"""
        out = [0] * self.b
        for bx in self.boxes:
            ins = [A[p] for p in bx]
            for j, p in enumerate(bx):
                acc = 0
                for m in self.anf_inv[j]:
                    t = one
                    for k in range(self.n):
                        if m >> k & 1:
                            t &= ins[k]
                    acc ^= t
                out[p] = acc
        return out

    def pre_lin_inv(self, A):
        return apply_rows(self._mat("pre", self.pre_lin)[2], A)

    def post_lin_inv(self, A):
        return apply_rows(self._mat("post", self.post_lin)[2], A)

    def round_inv(self, A, c, one=1):
        if self.const_where == "post":
            A = self.add_const(A, c, one)
        A = self.post_lin_inv(A)
        A = self.sbox_inv(A, one)
        if self.const_where == "pre":
            A = self.add_const(A, c, one)
        return self.pre_lin_inv(A)

    def permute(self, v, consts):
        A = to_bits(v, self.b)
        for c in consts:
            A = self.round(A, c)
        return from_bits(A)


# ----------------------------------------------------------------------------------------------- Keccak-f
def keccak_rc_bit(t):
    """the LFSR of FIPS 202, Algorithm 5"""
    if t % 255 == 0:
        return 1
    R = 1
    for _ in range(t % 255):
        R <<= 1
        if R & 0x100:
            R ^= 0x171
    return R & 1


class Keccak(Perm):
    n = 5
    const_where = "post"          # iota comes after chi
    const_offset = 0              # lane (0,0) starts at bit 0

    def __init__(self, b):
        self.b, self.w = b, b // 25
        self.name = f"Keccak-f[{b}]"
        w = self.w
        l = w.bit_length() - 1
        self.nr = 12 + 2 * l
        self.RC = []
        for i in range(self.nr):
            c = 0
            for j in range(l + 1):
                if keccak_rc_bit(j + 7 * i):
                    c |= 1 << ((1 << j) - 1)
            self.RC.append(c)
        self.rho = [[0] * 5 for _ in range(5)]
        x, y = 1, 0
        for t in range(24):
            self.rho[x][y] = ((t + 1) * (t + 2) // 2) % w
            x, y = y, (2 * x + 3 * y) % 5
        # S-boxes = rows (y, z), input bit j = x = j
        self.boxes = [[self.bit(x, y, z) for x in range(5)] for z in range(w) for y in range(5)]
        super().__init__()

    def bit(self, x, y, z):
        return self.w * (x % 5 + 5 * (y % 5)) + z % self.w

    def row_index(self, y, z):
        """index of the S-box (row) (y, z) in self.boxes"""
        return 5 * z + y

    def constants(self, R):
        """the last R rounds of Keccak-f (Keccak-p[b, R] of FIPS 202), 0 <= R <= nr"""
        if not 0 <= R <= self.nr:
            raise ValueError(f"Keccak-f[{self.b}] has {self.nr} round constants; give explicit constants for R = {R}")
        return self.RC[self.nr - R:]

    def theta(self, A):
        w, bit = self.w, self.bit
        C = [[A[bit(x, 0, z)] ^ A[bit(x, 1, z)] ^ A[bit(x, 2, z)] ^ A[bit(x, 3, z)] ^ A[bit(x, 4, z)]
              for z in range(w)] for x in range(5)]
        out = list(A)
        for x in range(5):
            for z in range(w):
                d = C[(x - 1) % 5][z] ^ C[(x + 1) % 5][(z - 1) % w]
                for y in range(5):
                    out[bit(x, y, z)] ^= d
        return out

    def rho_pi(self, A):
        """output lane (X, Y) is input lane (x, y) = ((X + 3Y) mod 5, X) rotated left by rho[x][y]"""
        w, bit = self.w, self.bit
        out = [0] * self.b
        for X in range(5):
            for Y in range(5):
                x, y = (X + 3 * Y) % 5, X
                r = self.rho[x][y]
                for z in range(w):
                    out[bit(X, Y, z)] = A[bit(x, y, (z - r) % w)]
        return out

    def pre_lin(self, A):
        return self.rho_pi(self.theta(A))

    def rho_pi_inv(self, A):
        w, bit = self.w, self.bit
        out = [0] * self.b
        for X in range(5):
            for Y in range(5):
                x, y = (X + 3 * Y) % 5, X
                r = self.rho[x][y]
                for z in range(w):
                    out[bit(x, y, (z - r) % w)] = A[bit(X, Y, z)]
        return out

    def theta_inv(self, A):
        """theta adds D(C) to every bit, where C are the column parities; the parities of the output are (I + D)(C),
        so theta^-1(A) = A + D((I + D)^-1 parity(A)); (I + D)^-1 is computed once by elimination"""
        w, bit = self.w, self.bit
        if "par_inv" not in self._cache:
            cols = []
            for x in range(5):
                for z in range(w):              # (I + D) applied to the unit parity vector of column (x, z)
                    v = 1 << (w * x + z)
                    v |= 1 << (w * ((x + 1) % 5) + z)              # C[x'-1][z'] with x' = x + 1
                    v |= 1 << (w * ((x - 1) % 5) + (z + 1) % w)    # C[x'+1][z'-1] with x' = x - 1, z' = z + 1
                    cols.append(v)
            self._cache["par_inv"] = cols_from_rows(invert_cols(cols, 5 * w), 5 * w)
        rows = self._cache["par_inv"]
        P = [A[bit(x, 0, z)] ^ A[bit(x, 1, z)] ^ A[bit(x, 2, z)] ^ A[bit(x, 3, z)] ^ A[bit(x, 4, z)]
             for x in range(5) for z in range(w)]
        Cc = apply_rows(rows, P)
        out = list(A)
        for x in range(5):
            for z in range(w):
                d = Cc[w * ((x - 1) % 5) + z] ^ Cc[w * ((x + 1) % 5) + (z - 1) % w]
                for y in range(5):
                    out[bit(x, y, z)] ^= d
        return out

    def pre_lin_inv(self, A):
        return self.theta_inv(self.rho_pi_inv(A))

    def post_lin(self, A):
        return list(A)

    def linear(self, A):
        return self.rho_pi(self.theta(A))

    def sbox(self, A, one):
        w, bit = self.w, self.bit
        out = [0] * self.b
        for y in range(5):
            for z in range(w):
                a = [A[bit(x, y, z)] for x in range(5)]
                for x in range(5):
                    out[bit(x, y, z)] = a[x] ^ ((a[(x + 1) % 5] ^ one) & a[(x + 2) % 5])
        return out

    def tau(self, v):
        """rotate every lane by w/2"""
        h, out = self.w // 2, 0
        for p in bits_of(v):
            q = p - p % self.w + (p % self.w + h) % self.w
            out |= 1 << q
        return out


# ----------------------------------------------------------------------------------------------- Ascon-p
class Ascon(Perm):
    name = "Ascon-p"
    b, n = 320, 5
    const_where = "pre"           # p_C comes first
    const_offset = 128            # word 2
    ROT = ((19, 28), (61, 39), (1, 6), (10, 17), (7, 41))
    CONST16 = (0x3c, 0x2d, 0x1e, 0x0f, 0xf0, 0xe1, 0xd2, 0xc3, 0xb4, 0xa5, 0x96, 0x87, 0x78, 0x69, 0x5a, 0x4b)
    # the S-box table of the specification (input and output with word 0 as the MOST significant bit)
    SPEC_TABLE = (0x04, 0x0B, 0x1F, 0x14, 0x1A, 0x15, 0x09, 0x02, 0x1B, 0x05, 0x08, 0x12, 0x1D, 0x03, 0x06, 0x1C,
                  0x1E, 0x13, 0x07, 0x0E, 0x00, 0x0D, 0x11, 0x18, 0x10, 0x0C, 0x01, 0x19, 0x16, 0x0A, 0x0F, 0x17)

    def __init__(self):
        self.boxes = [[64 * i + j for i in range(5)] for j in range(64)]     # column j, input bit i = word i
        super().__init__()

    def constants(self, R):
        """Ascon-p[R] uses the last R of the 16 constants of SP 800-232 (0 <= R <= 16)"""
        if not 0 <= R <= 16:
            raise ValueError(f"Ascon-p has 16 round constants; give explicit constants for R = {R}")
        return list(self.CONST16[16 - R:])

    def pre_lin(self, A):
        return list(A)

    def p_L(self, A):
        out = [0] * 320
        for i in range(5):
            a, b2 = self.ROT[i]
            for j in range(64):        # x_i ^= (x_i >>> a) ^ (x_i >>> b): bit j gets bits j + a and j + b
                out[64 * i + j] = A[64 * i + j] ^ A[64 * i + (j + a) % 64] ^ A[64 * i + (j + b2) % 64]
        return out

    def post_lin(self, A):
        return self.p_L(A)

    def linear(self, A):
        return self.p_L(A)

    def sbox(self, A, one):
        """p_S, bit-sliced exactly as in the specification"""
        out = [0] * 320
        for j in range(64):
            x = [A[64 * i + j] for i in range(5)]
            x[0] ^= x[4]; x[4] ^= x[3]; x[2] ^= x[1]
            t = [(x[i] ^ one) & x[(i + 1) % 5] for i in range(5)]
            x = [x[i] ^ t[(i + 1) % 5] for i in range(5)]
            x[1] ^= x[0]; x[0] ^= x[4]; x[3] ^= x[2]; x[2] ^= one
            for i in range(5):
                out[64 * i + j] = x[i]
        return out

    def tau(self, v):
        out = 0
        for p in bits_of(v):
            out |= 1 << (p - p % 64 + (p % 64 + 32) % 64)
        return out


# ----------------------------------------------------------------------------------------------- Gaston
class Gaston(Perm):
    name = "Gaston"
    b, n = 320, 5
    const_where = "pre"           # round = chi o iota o (rho_west o theta o rho_east)
    const_offset = 0              # row 0
    EAST = (0, 60, 22, 27, 4)
    WEST = (0, 56, 31, 46, 43)
    T_ = (25, 32, 52, 60, 63)
    R_, S_, U_ = 1, 18, 23
    RC = (0xf0, 0xe1, 0xd2, 0xc3, 0xb4, 0xa5, 0x96, 0x87, 0x78, 0x69, 0x5a, 0x4b)

    def __init__(self):
        self.boxes = [[64 * i + z for i in range(5)] for z in range(64)]     # column z, input bit i = row i
        super().__init__()

    def constants(self, R):
        """the last R of the 12 round constants (0 <= R <= 12)"""
        if not 0 <= R <= 12:
            raise ValueError(f"{self.name} has 12 round constants; give explicit constants for R = {R}")
        return list(self.RC[12 - R:])

    @staticmethod
    def rotl_word(w, r):
        """rotate a 64-entry word (list) left by r: output bit z = input bit z - r"""
        return [w[(z - r) % 64] for z in range(64)]

    def lin(self, A):
        rows = [self.rotl_word(A[64 * i:64 * i + 64], self.EAST[i]) for i in range(5)]
        P = [rows[0][z] ^ rows[1][z] ^ rows[2][z] ^ rows[3][z] ^ rows[4][z] for z in range(64)]
        Pr = self.rotl_word(P, self.R_)
        P = [P[z] ^ Pr[z] for z in range(64)]
        Q = [0] * 64
        for i in range(5):
            Ri = self.rotl_word(rows[i], self.T_[i])
            Q = [Q[z] ^ Ri[z] for z in range(64)]
        Qs = self.rotl_word(Q, self.S_)
        Q = [Q[z] ^ Qs[z] for z in range(64)]
        E = self.rotl_word([P[z] ^ Q[z] for z in range(64)], self.U_)
        out = []
        for i in range(5):
            out += self.rotl_word([rows[i][z] ^ E[z] for z in range(64)], self.WEST[i])
        return out

    def pre_lin(self, A):
        return self.lin(A)

    def post_lin(self, A):
        return list(A)

    def linear(self, A):
        return self.lin(A)

    def sbox(self, A, one):
        out = [0] * 320
        for z in range(64):
            a = [A[64 * i + z] for i in range(5)]
            for i in range(5):
                out[64 * i + z] = a[i] ^ ((a[(i + 1) % 5] ^ one) & a[(i + 2) % 5])
        return out

    def tau(self, v):
        out = 0
        for p in bits_of(v):
            out |= 1 << (p - p % 64 + (p % 64 + 32) % 64)
        return out


# ----------------------------------------------------------------------------------------------- Xoodoo
class Xoodoo(Perm):
    name = "Xoodoo"
    b, n = 384, 3
    const_where = "pre"           # round = rho_east o chi o iota o rho_west o theta
    const_offset = 0              # lane (0, 0)
    RC = (0x58, 0x38, 0x3C0, 0xD0, 0x120, 0x14, 0x60, 0x2C, 0x380, 0xF0, 0x1A0, 0x12)

    def __init__(self):
        # S-boxes = columns (x, z), S-box index 32 x + z, input bit j = plane y = j
        self.boxes = [[self.bit(x, y, z) for y in range(3)] for x in range(4) for z in range(32)]
        super().__init__()

    @staticmethod
    def bit(x, y, z):
        return z % 32 + 32 * (x % 4 + 4 * y)

    @staticmethod
    def col_index(x, z):
        return 32 * x + z

    def constants(self, R):
        """the last R of the 12 round constants (0 <= R <= 12)"""
        if not 0 <= R <= 12:
            raise ValueError(f"{self.name} has 12 round constants; give explicit constants for R = {R}")
        return list(self.RC[12 - R:])

    def lane(self, A, x, y):
        return A[32 * (x % 4 + 4 * y):32 * (x % 4 + 4 * y) + 32]

    @staticmethod
    def rotl(w, r):
        return [w[(z - r) % 32] for z in range(32)]

    def from_lanes(self, lanes):        # lanes[y][x]
        out = []
        for y in range(3):
            for x in range(4):
                out += lanes[y][x]
        return out

    def theta(self, A):
        P = [[self.lane(A, x, 0)[z] ^ self.lane(A, x, 1)[z] ^ self.lane(A, x, 2)[z] for z in range(32)] for x in range(4)]
        E = []
        for x in range(4):
            p5, p14 = self.rotl(P[(x - 1) % 4], 5), self.rotl(P[(x - 1) % 4], 14)
            E.append([p5[z] ^ p14[z] for z in range(32)])
        return self.from_lanes([[[self.lane(A, x, y)[z] ^ E[x][z] for z in range(32)] for x in range(4)]
                                for y in range(3)])

    def rho_west(self, A):
        return self.from_lanes([[self.lane(A, x, 0) for x in range(4)],
                                [self.lane(A, x - 1, 1) for x in range(4)],
                                [self.rotl(self.lane(A, x, 2), 11) for x in range(4)]])

    def rho_east(self, A):
        return self.from_lanes([[self.lane(A, x, 0) for x in range(4)],
                                [self.rotl(self.lane(A, x, 1), 1) for x in range(4)],
                                [self.rotl(self.lane(A, x - 2, 2), 8) for x in range(4)]])

    def pre_lin(self, A):
        return self.rho_west(self.theta(A))

    def post_lin(self, A):
        return self.rho_east(A)

    def linear(self, A):
        return self.rho_west(self.theta(self.rho_east(A)))

    def sbox(self, A, one):
        out = [0] * 384
        for x in range(4):
            for z in range(32):
                a = [A[self.bit(x, y, z)] for y in range(3)]
                for y in range(3):
                    out[self.bit(x, y, z)] = a[y] ^ ((a[(y + 1) % 3] ^ one) & a[(y + 2) % 3])
        return out

    def tau(self, v):
        out = 0
        for p in bits_of(v):
            out |= 1 << (p - p % 32 + (p % 32 + 16) % 32)
        return out


PERMS = {}


def get_perm(name):
    if name not in PERMS:
        PERMS[name] = {"Keccak-f[1600]": lambda: Keccak(1600), "Keccak-f[800]": lambda: Keccak(800),
                       "Keccak-f[400]": lambda: Keccak(400), "Keccak-f[200]": lambda: Keccak(200),
                       "Ascon-p": Ascon, "Gaston": Gaston, "Xoodoo": Xoodoo}[name]()
    return PERMS[name]


# =====================================================================================================
# 3. Exact symbolic evaluation on affine sets.
#    An affine form in variables t_0, t_1, ... is an int: bit 0 is the constant, bit k+1 the coefficient of t_k.
#    The linear steps of section 2 work on such forms unchanged (with one = 1). An S-box is applied to a box of
#    forms only if it is affine on the affine space that the forms describe; otherwise NotAffine is raised.
# =====================================================================================================
class NotAffine(Exception):
    pass


def sbox_on_forms(table, n, forms):
    """apply an S-box (table, n bits) to n affine forms; return the n output forms, or None if not affine"""
    base = sum((f & 1) << j for j, f in enumerate(forms))
    lins = [f >> 1 for f in forms]
    # choose independent linear parts m_0..m_{k-1} among the inputs, and write every input in them
    piv, chosen = {}, []
    coords = []                                  # coords[j] = bit mask over the chosen m_i of input j
    for f in lins:
        v, comb = f, 0
        while v:
            h = v.bit_length() - 1
            if h not in piv:
                break
            pv, pc = piv[h]
            v ^= pv
            comb ^= pc
        if v:
            piv[v.bit_length() - 1] = (v, comb ^ (1 << len(chosen)))
            chosen.append(f)
    for f in lins:                               # second pass: every input as a combination of the chosen ones
        v, comb = f, 0
        while v:
            pv, pc = piv[v.bit_length() - 1]
            v ^= pv
            comb ^= pc
        coords.append(comb)
    k = len(chosen)
    dirs = [sum(((coords[j] >> i) & 1) << j for j in range(n)) for i in range(k)]    # a_i in F_2^n
    vals = []
    for t in range(1 << k):
        x = base
        for i in range(k):
            if t >> i & 1:
                x ^= dirs[i]
        vals.append(table[x])
    out = []
    for s in range(n):
        a = [(vals[t] >> s) & 1 for t in range(1 << k)]
        for i in range(k):                       # Moebius transform over the k variables t_i
            for t in range(1 << k):
                if t >> i & 1:
                    a[t] ^= a[t ^ (1 << i)]
        if any(a[t] for t in range(1 << k) if popcount(t) > 1):
            return None
        lin = 0
        for i in range(k):
            if a[1 << i]:
                lin ^= chosen[i]
        out.append((lin << 1) | a[0])
    return out


def sbox_layer_on_forms(perm, A, inverse=False, where=""):
    table = perm.sbox_inv_table if inverse else perm.sbox_table
    out = list(A)
    for k, bx in enumerate(perm.boxes):
        res = sbox_on_forms(table, perm.n, [A[p] for p in bx])
        if res is None:
            raise NotAffine(f"{'inverse ' if inverse else ''}S-box {k} not affine {where}")
        for p, f in zip(bx, res):
            out[p] = f
    return out


def forms_of_affine_space(perm, base, basis):
    """the affine space base + span(basis) as a bit list of affine forms in t_0..t_{D-1}"""
    A = [(base >> p) & 1 for p in range(perm.b)]
    for k, g in enumerate(basis):
        for p in bits_of(g):
            A[p] ^= 1 << (k + 1)
    return A


def affine_on_all_cosets(table, n, P):
    """True iff the S-box (table) is affine on every coset c + span(P) (P: list of n-bit vectors): every second
    derivative along two basis vectors of span(P) vanishes everywhere"""
    Pb = list(Basis(P).piv.values())
    for i in range(len(Pb)):
        for j in range(i + 1, len(Pb)):
            a, b2 = Pb[i], Pb[j]
            for x in range(1 << n):
                if table[x] ^ table[x ^ a] ^ table[x ^ b2] ^ table[x ^ a ^ b2]:
                    return False
    return True


def projections(perm, basis):
    """for every S-box: the projections (n-bit values) of the basis vectors that meet it"""
    proj = [{} for _ in perm.boxes]
    for idx, g in enumerate(basis):
        for p in bits_of(g):
            k, j = perm.box_of[p]
            proj[k][idx] = proj[k].get(idx, 0) | (1 << j)
    return [list(dct.values()) for dct in proj]



# =====================================================================================================
# 4. Validation of the permutations
# =====================================================================================================
def keccak_sponge(perm, msg, rate, suffix, outlen):
    """SHA-3 / SHAKE with the bit-list Keccak-f[1600] of this file (state as an int, little-endian bytes)"""
    m = bytearray(msg) + bytes([suffix]) + b"\x00" * ((-len(msg) - 1) % rate)
    m[-1] |= 0x80
    s = 0
    for off in range(0, len(m), rate):
        s ^= int.from_bytes(bytes(m[off:off + rate]), "little")
        s = perm.permute(s, perm.RC)
    out = b""
    while len(out) < outlen:
        out += s.to_bytes(200, "little")[:rate]
        if len(out) < outlen:
            s = perm.permute(s, perm.RC)
    return out[:outlen]


def read_vectors():
    out = []
    for line in open(os.path.join(HERE, "vectors", "official_vectors.txt")):
        line = line.strip()
        if line and not line.startswith("#"):
            out.append(line.split())
    return out


def words_to_int(words, wbits):
    return sum(int(w, 16) << (wbits * i) for i, w in enumerate(words))


def validate(verbose=True):
    """returns a list of (name, ok, text)"""
    res = []
    rng = random.Random(1)
    # Keccak-f[1600] against hashlib
    k1600 = get_perm("Keccak-f[1600]")
    msgs = [b"", b"abc", bytes(range(200))]
    ok = all(keccak_sponge(k1600, m, 136, 0x06, 32) == hashlib.sha3_256(m).digest() and
             keccak_sponge(k1600, m, 72, 0x06, 64) == hashlib.sha3_512(m).digest() and
             keccak_sponge(k1600, m, 168, 0x1F, 200) == hashlib.shake_128(m).digest(200) for m in msgs)
    res.append(("Keccak-f[1600]", ok, "SHA3-256, SHA3-512 and SHAKE128 (200 output bytes, two blocks) equal "
                "hashlib on 3 messages (one of 200 bytes, two blocks)"))
    # Keccak-f[800] against the official intermediate values of the Keccak team
    k800 = get_perm("Keccak-f[800]")
    txt = open(os.path.join(HERE, "vectors", "KeccakF-800-IntermediateValues.txt")).read()
    rcs = [int(h, 16) for h in re.findall(r"RC\[\d+\]\[0\]\[0\] = ([0-9A-F]+)", txt)]
    offs = {(int(x), int(y)): int(v) for x, y, v in re.findall(r"RhoOffset\[(\d)\]\[(\d)\] = +(\d+)", txt)}
    ok = rcs == k800.RC and all(offs[(x, y)] == k800.rho[x][y] for x in range(5) for y in range(5))
    pairs = re.findall(r"Input of permutation:\n([0-9A-F ]+)\n.*?State after permutation:\n([0-9A-F ]+)\n", txt, re.S)
    for a, b2 in pairs:
        vin = int.from_bytes(bytes(int(h, 16) for h in a.split()), "little")
        vout = int.from_bytes(bytes(int(h, 16) for h in b2.split()), "little")
        ok = ok and k800.permute(vin, k800.RC) == vout
    res.append(("Keccak-f[800]", ok and len(pairs) == 2, f"round constants, rho offsets and the {len(pairs)} "
                "input/output pairs of the official KeccakF-800-IntermediateValues.txt"))
    # Ascon-p, Gaston, Xoodoo against the vectors file
    vec = read_vectors()
    asc = get_perm("Ascon-p")
    spec = [int(f"{v:05b}"[::-1], 2) for v in Ascon.SPEC_TABLE]
    mine = [asc.sbox_table[int(f"{v:05b}"[::-1], 2)] for v in range(32)]
    ok_tab = mine == spec
    av = [v for v in vec if v[0] == "ascon"]
    ok = ok_tab and all(asc.permute(words_to_int(v[4:9], 64), asc.constants(int(v[2]))) == words_to_int(v[10:15], 64)
                        for v in av)
    res.append(("Ascon-p", ok, f"S-box equals the table of the specification; {len(av)} official Ascon-p[12] pairs "
                "(SP 800-232 Table 12, Ascon v1.2 Section 2.5.1, NIST intermediate values)"))
    gas = get_perm("Gaston")
    gv = [v for v in vec if v[0] == "gaston"]
    ok = all(gas.permute(words_to_int(v[4:9], 64), gas.constants(12)) == words_to_int(v[10:15], 64) for v in gv)
    res.append(("Gaston", ok, f"{len(gv)} official 12-round vectors (ePrint 2023/799, Table 7)"))
    xoo = get_perm("Xoodoo")

    def xoodyak_hash(msg):
        f = lambda s: bytearray(xoo.permute(int.from_bytes(bytes(s), "little"), xoo.constants(12)).to_bytes(48, "little"))
        s, first = bytearray(48), True
        blocks = [msg[i:i + 16] for i in range(0, len(msg), 16)] or [b""]
        for i, blk in enumerate(blocks):
            if not first:
                s = f(s)
            for j, c in enumerate(blk):
                s[j] ^= c
            s[len(blk)] ^= 0x01
            s[47] ^= (0x03 if i == 0 else 0x00) & 1
            first = False
        s = f(s)
        y = bytes(s[:16])
        s[0] ^= 1
        s = f(s)
        return (y + bytes(s[:16])).hex().upper()
    kv = [v for v in vec if v[0] == "xoodyak-hash"]
    ok = all(xoodyak_hash(b"" if v[2] == "-" else bytes.fromhex(v[2])) == v[3] for v in kv)
    gov = [v for v in vec if v[0] == "xoodoo"]
    ok2 = all(xoo.permute(int.from_bytes(bytes.fromhex(v[4]), "little"), xoo.constants(int(v[2]))) ==
              int.from_bytes(bytes.fromhex(v[6]), "little") for v in gov)
    res.append(("Xoodoo", ok and ok2, f"{len(kv)} official Xoodyak-Hash KAT digests (Xoodoo[12]); {len(gov)} "
                "third-party vectors of Xoodoo[12] and Xoodoo[6]"))
    # every permutation: inverse rounds, the matrix of L, the S-box degrees
    for name in ("Keccak-f[1600]", "Keccak-f[800]", "Ascon-p", "Gaston", "Xoodoo"):
        P = get_perm(name)
        ok = True
        for _ in range(3):
            v, c = rng.getrandbits(P.b), rng.getrandbits(8)
            A = to_bits(v, P.b)
            ok = ok and from_bits(P.round_inv(P.round(A, c), c)) == v
            # L is the linear part of 'post' of one round followed by 'pre' of the next
            ok = ok and from_bits(P.pre_lin(P.post_lin(A))) == P.L(v) and P.Linv(P.L(v)) == v
        exp = (2, 3) if P.n == 5 else (2, 2)
        ok = ok and (P.deg_fwd, P.deg_inv) == exp
        res.append((name + " (inverse, L, degrees)", ok, f"inverse round, L and L^-1 on random states; degree of "
                    f"the S-box {P.deg_fwd}, of its inverse {P.deg_inv}"))
    if verbose:
        for name, ok, text in res:
            print(f"{'PASS' if ok else 'FAIL'}  validation {name}: {text}", flush=True)
    return res


# =====================================================================================================
# 5. Degree bounds of the paper
# =====================================================================================================
def bwd(b, t):
    """Equation (1): bwd(t) = min(3^t, floor(b - (b - bwd(t-1))/2)), bwd(0) = 1; for Xoodoo (b = 384) 2^t"""
    if b == 384:
        return min(2 ** t, b - 1)
    v = 1
    for k in range(1, t + 1):
        v = min(3 ** k, (b + v) // 2)
    return v


def fwd(b, r):
    """Equation (2): fwd(r) = min(2^r, floor(b - (b - fwd(r-1))/3)), fwd(0) = 1; for Xoodoo 2^r"""
    if b == 384:
        return min(2 ** r, b - 1)       # the paper uses 2^r up to r = 8; beyond, only the trivial bound b - 1
    v = 1
    for k in range(1, r + 1):
        v = min(2 ** k, (2 * b + v) // 3)
    return v


def generic_split(b, R):
    """Equation (3)"""
    return min(max(bwd(b, t), fwd(b, R - 1 - t)) for t in range(R)) + 1


def conventional_backward(perm, D):
    """the conventional division property of a set of dimension D at an S-box output, pushed through ONE layer of
    inverse S-boxes (Todo's rule with the exact table of the inverse S-box): min over k_1 + ... + k_N = D,
    0 <= k_i <= n, of the sum of f(k_i), where f(k) = least weight of an output monomial of degree >= k"""
    n, N = perm.n, len(perm.boxes)
    degs = {}
    for v in range(1 << n):                       # degree of the product of the inverse S-box outputs in v
        prod = [1] * (1 << n)
        for j in range(n):
            if v >> j & 1:
                prod = [prod[x] & ((perm.sbox_inv_table[x] >> j) & 1) for x in range(1 << n)]
        degs[v] = degree_of_table(prod, n) if any(prod) else -1
    f = [0] + [min(popcount(v) for v in range(1 << n) if degs[v] >= k) for k in range(1, n + 1)]
    # dynamic programme over the S-boxes: best[d] = least cost of d dimensions on the S-boxes seen so far
    INF = float("inf")
    best = [0] + [INF] * D
    for _ in range(N):
        best = [min(best[d - k] + f[k] for k in range(min(n, d) + 1)) for d in range(D + 1)]
    return best[D], f


# =====================================================================================================
# 6. Reports
# =====================================================================================================
class Report:
    def __init__(self, fid):
        self.fid, self.lines, self.fails = fid, [], []

    def check(self, cond, text):
        self.lines.append(("ok  " if cond else "FAIL") + " " + text)
        if not cond:
            self.fails.append(text)
        return cond

    def info(self, text):
        self.lines.append("    " + text)

    def compare(self, name, value, claimed):
        """value recomputed here against the value claimed in the file (from the paper, or listed in claimed_not_in_paper)"""
        if claimed is None:
            self.info(f"{name} = {value}")
            return True
        num = r"-?\d+( \d+/\d+)?|-?\d+/\d+|-?\d+\.\d+"
        if re.fullmatch(num, str(value).strip()) and re.fullmatch(num, str(claimed).strip()):
            same = parse_fr(value) == parse_fr(claimed)
        else:
            same = str(value).strip() == str(claimed).strip()
        return self.check(same, f"{name} = {value} (claimed {claimed})")


def hexes(lst):
    return [int(h, 16) for h in lst]


def basis_report(rep, perm, basis, claimed_dim):
    D = rank(basis)
    rep.check(D == len(basis), f"the {len(basis)} basis vectors are linearly independent (rank {D})")
    rep.compare("D = dim U", D, claimed_dim)
    return D, Basis(basis)


# =====================================================================================================
# 7. Keccak-f: the weighted round (Propositions 4, 5, 7, 8, Corollary 9) and two free layers without it
# =====================================================================================================
def keccak_forms(perm, coord_bits):
    """forms lambda_p(u) = (L u)_p on the space spanned by the unit vectors of coord_bits (coordinate k = the k-th
    bit of coord_bits); returns a dict p -> form (int over the coordinates)"""
    form = {}
    for k, q in enumerate(coord_bits):
        for p in bits_of(perm.L(1 << q)):
            form[p] = form.get(p, 0) | (1 << k)
    return form


def keccak_graph(perm, form):
    """edges of the graph Gamma of Proposition 4: distinct non-zero forms of row neighbours"""
    E = set()
    for y in range(5):
        for z in range(perm.w):
            for x in range(5):
                u, v = form.get(perm.bit(x, y, z), 0), form.get(perm.bit(x + 1, y, z), 0)
                if u and v and u != v:
                    E.add((min(u, v), max(u, v)))
    return sorted(E)


def check_weighted_score(rep, perm, coord_bits, cert, r, claimed):
    """the score of Proposition 4 from the explicit certificate S0, S0 + S1/2, and the upper certificate of
    Proposition 5(i) (nu oriented edges with independent tails and independent heads)"""
    Df = len(coord_bits)
    form = keccak_forms(perm, coord_bits)
    E = keccak_graph(perm, form)
    S0 = hexes(cert["S0_hex"])
    S01 = hexes(cert["S01_hex"])
    B0, B01 = Basis(S0), Basis(S01)
    r0, r01 = B0.dim(), B01.dim()
    rep.check(all(B01.contains(v) for v in S0), "S0 is contained in S0 + S1/2")
    bad = [e for e in E if not (B0.contains(e[0]) or B0.contains(e[1]) or (B01.contains(e[0]) and B01.contains(e[1])))]
    rep.check(not bad, f"certificate: each of the {len(E)} edges of Gamma has an end in S0 or both ends in S0 + S1/2"
              + (f" ({len(bad)} edges violate it)" if bad else ""))
    W = Fraction(Df) - r0 - Fraction(r01 - r0, 2)
    rep.compare("rank S0", r0, claimed.get("rank_S0"))
    rep.compare("rank(S0 + S1/2)", r01, claimed.get("rank_S01"))
    rep.compare("number of edges of Gamma", len(E), claimed.get("edges"))
    rep.check(W > 2 ** r, f"score W = {Df} - {r0} - ({r01} - {r0})/2 = {fr(W)} > 2^{r} = {2 ** r}")
    rep.compare("score W", fr(W), claimed.get("W"))
    # upper certificate
    pairs = cert.get("nu_pairs")
    if pairs is not None:
        okp = True
        for p, q in pairs:
            (kp, jp), (kq, jq) = perm.box_of[p], perm.box_of[q]
            lp, lq = form.get(p, 0), form.get(q, 0)
            okp = okp and kp == kq and (jp - jq) % 5 in (1, 4) and lp and lq and lp != lq
        tails = rank([form[p] for p, q in pairs])
        heads = rank([form[q] for p, q in pairs])
        nu = len(pairs)
        rep.check(okp and tails == nu and heads == nu,
                  f"upper certificate: {nu} oriented edges of row neighbours with independent tails and heads")
        Wstar = Fraction(Df) - Fraction(nu, 2)
        rep.check(W == Wstar, f"W = D_f - nu/2 = {Df} - {nu}/2 = {fr(Wstar)}: the score is the best one, W* "
                  "(Proposition 5)")
        rep.compare("nu", nu, claimed.get("nu"))
    return W


def check_cover_certificate(rep, perm, coord_bits, cert, claimed):
    """the score given by the cover of Remark 2 (a second certificate, for the remark after Proposition 5)"""
    Df = len(coord_bits)
    E = keccak_graph(perm, keccak_forms(perm, coord_bits))
    B0, B01 = Basis(hexes(cert["S0_hex"])), Basis(hexes(cert["S01_hex"]))
    r0, r01 = B0.dim(), B01.dim()
    ok = all(B0.contains(u) or B0.contains(v) or (B01.contains(u) and B01.contains(v)) for u, v in E)
    Wc = Fraction(Df) - r0 - Fraction(r01 - r0, 2)
    rep.check(ok, f"cover certificate (Remark 2): every edge covered; rank S0 = {r0}, rank(S0 + S1/2) = {r01}, "
              f"W = {fr(Wc)}")
    rep.compare("score of the cover of Remark 2", fr(Wc), claimed.get("W_cover"))


def keccak_free_layer(rep, perm, rows, bits):
    """unit vectors of full rows and single bits; checks at most one single bit per row outside the rows"""
    gens = [1 << perm.bit(x, y, z) for (y, z) in rows for x in range(5)] + [1 << perm.bit(x, y, z) for (x, y, z) in bits]
    srows = [(y % 5, z % perm.w) for (x, y, z) in bits]
    one_per_row = len(set(srows)) == len(srows) and not (set(srows) & set(map(tuple, rows)))
    return gens, one_per_row


def keccak_backward_info(rep, perm, D, nrows_full, t):
    conv, f = conventional_backward(perm, D)
    rep.info(f"conventional division property of the whole cell after the inverse chi layer: {conv} "
             f"(table f = {f}); compared with 3^{t} = {3 ** t}: {'enough' if conv > 3 ** t else 'not enough'}")
    return conv


def check_keccak_twofree(rep, d):
    """Proposition 7 (two free layers and the weighted round), with Corollary 9 if backward = count;
    and the cells of Boura-Canteaut's theorem with the counts of Proposition 3 (no weighted round, 'keccak_bc')"""
    perm = get_perm(d["permutation"])
    pos, st, cl = d["position"], d["structure"], d["claimed"]
    t, r, R = pos["t"], pos["r"], d["rounds"]
    weighted = d["mechanism"] == "keccak_twofree"
    rep.check(R == t + (3 if weighted else 2) + r, f"R = {R} = t + {3 if weighted else 2} + r with t = {t}, r = {r}")
    basis = hexes(d["space"]["basis_hex"])
    D, BU = basis_report(rep, perm, basis, cl.get("D"))
    rows_b = [tuple(x) for x in st["rows_b"]]
    bits_b = [tuple(x) for x in st["bits_b"]]
    rows_f = [tuple(x) for x in st["rows_f"]]
    further = [1 << perm.bit(*x) for x in st.get("further_bits", [])]
    gB, one_per_row = keccak_free_layer(rep, perm, rows_b, bits_b)
    fbits = sorted(perm.bit(x, y, z) for (y, z) in rows_f for x in range(5))
    gF = [perm.Linv(1 << p) for p in fbits]
    rep.check(len(set(rows_b)) == len(rows_b) and len(set(rows_f)) == len(rows_f), "rows listed once")
    rep.check(all(BU.contains(g) for g in gB), f"span(R_b) + span(S_b) is contained in U ({len(rows_b)} rows, "
              f"{len(bits_b)} single bits)")
    rep.check(all(BU.contains(g) for g in gF), f"L^-1(span R_f) is contained in U ({len(rows_f)} rows)")
    rep.check(all(BU.contains(g) for g in further), f"the {len(further)} further bits are in U")
    d1 = rank(gB + gF + further)
    LgB = [perm.L(g) for g in gB + further]
    d2 = rank(LgB + [1 << p for p in fbits])
    fmask = sum(1 << p for p in fbits)
    d3 = 5 * len(rows_f) + rank([v & ~fmask for v in LgB])
    rep.check(d1 == d2 == d3 == D, f"U = span(B_b) + L^-1(span R_f){' + further bits' if further else ''}: dimension {d1} "
              f"(at the chi_t output), {d2} (at the chi_(t+1) input), {d3} (= 5|R_f| + rank of L(B_b) off R_f)")
    if further:
        rep.check(rank(gB + gF) + len(further) == D, "the further bits are independent of span(B_b) + L^-1(span R_f)")
        rep.info(f"overlap of span(B_b) and L^-1(span R_f): {rank(gB) + 5 * len(rows_f) - rank(gB + gF)}")
    dimBb = rank(gB)
    Wb = Fraction(5 * len(rows_b)) + Fraction(D - 5 * len(rows_b), 3)
    plain_ok = one_per_row and dimBb == 5 * len(rows_b) + len(bits_b) and dimBb > bwd(perm.b, t)
    if st["backward"] == "plain":
        rep.check(one_per_row, "single bits: at most one in each row outside R_b (Proposition 6)")
        rep.check(plain_ok, f"plain backward condition: dim B_b = {dimBb} > bwd({t}) = {bwd(perm.b, t)}")
        rep.compare("dim B_b", dimBb, cl.get("dim_Bb"))
    else:
        rep.check(Wb > 3 ** t, f"backward count (Corollary 9 / Proposition 3): W_b = 5*{len(rows_b)} + "
                  f"({D} - {5 * len(rows_b)})/3 = {fr(Wb)} > 3^{t} = {3 ** t}")
        rep.compare("W_b", fr(Wb), cl.get("W_b"))
        conv = keccak_backward_info(rep, perm, D, len(rows_b), t)
        text = (f"neither known backward condition holds: plain condition (dim B_b = {dimBb}, one bit per row: "
                f"{one_per_row}, bwd({t}) = {bwd(perm.b, t)}): {plain_ok}; conventional division property {conv} > "
                f"3^{t}: {conv > 3 ** t}")
        if cl.get("known_backward_fails"):          # claimed in Appendix E, paragraph 'Backward counts'
            rep.check(not plain_ok and conv <= 3 ** t, text)
        else:
            rep.info(text)
    rep.compare("|R_b|", len(rows_b), cl.get("R_b"))
    rep.compare("|S_b|", len(bits_b), cl.get("S_b"))
    rep.compare("5|R_f|", 5 * len(rows_f), cl.get("5R_f"))
    if weighted:
        check_weighted_score(rep, perm, fbits, d["certificate"], r, cl)
        if "cover_certificate" in d:
            check_cover_certificate(rep, perm, fbits, d["cover_certificate"], cl)
    else:
        Wf = Fraction(5 * len(rows_f)) + Fraction(D - 5 * len(rows_f), 2)
        if st["forward"] == "plain":
            rep.check(5 * len(rows_f) > fwd(perm.b, r), f"plain forward condition: 5|R_f| = {5 * len(rows_f)} > "
                      f"fwd({r}) = {fwd(perm.b, r)}")
        else:
            rep.check(Wf > 2 ** r, f"forward count (Proposition 3): W_f = {5 * len(rows_f)} + ({D} - "
                      f"{5 * len(rows_f)})/2 = {fr(Wf)} > 2^{r} = {2 ** r}")
            rep.compare("W_f", fr(Wf), cl.get("W_f"))
    G = generic_split(perm.b, R)
    rep.compare("generic split G_b(R)", G, cl.get("generic_split"))
    rep.info(f"cell 2^{D} {'below' if D < G else 'NOT below'} the generic split 2^{G}")


def check_keccak_chiout(rep, d):
    """Proposition 8 (the weighted round on a subspace K at a chi output), Theorem 10"""
    perm = get_perm(d["permutation"])
    pos, st, cl = d["position"], d["structure"], d["claimed"]
    t, r, R = pos["t"], pos["r"], d["rounds"]
    rep.check(R == t + 2 + r, f"R = {R} = t + 2 + r with t = {t}, r = {r}")
    basis = hexes(d["space"]["basis_hex"])
    D, BU = basis_report(rep, perm, basis, cl.get("D"))
    rows = [tuple(x) for x in st["rows"]]
    bits = [tuple(x) for x in st["bits"]]
    gK, one_per_row = keccak_free_layer(rep, perm, rows, bits)
    rep.check(one_per_row and len(set(rows)) == len(rows), "rows distinct; single bits: one in each row outside the rows")
    rep.check(rank(gK) == D and all(BU.contains(g) for g in gK), f"K = B_b = span({len(rows)} full rows, "
              f"{len(bits)} single bits), dimension {rank(gK)}")
    rep.check(D > bwd(perm.b, t), f"dim B_b = {D} > bwd({t}) = {bwd(perm.b, t)} (Proposition 6)")
    kbits = sorted(bits_of(sum(gK)))
    check_weighted_score(rep, perm, kbits, d["certificate"], r, cl)
    floor = min(max(bwd(perm.b, tt) + 1, 2 ** (R - 2 - tt) + 1) for tt in range(R - 1))
    rep.compare("smallest cell of Proposition 8 for these rounds (proof of Theorem 10)", floor, cl.get("floor"))
    G = generic_split(perm.b, R)
    rep.compare("generic split G_b(R)", G, cl.get("generic_split"))


def check_keccak_gls15(rep, d):
    """Section 5.2: 2^257 at 15 rounds inside the structure of Guo, Liu and Song (a baseline of known techniques)"""
    perm = get_perm(d["permutation"])
    cl, pos = d["claimed"], d["position"]
    basis = hexes(d["space"]["basis_hex"])
    D, BU = basis_report(rep, perm, basis, cl.get("D"))
    S0 = hexes(d["structure"]["S0_hex"])
    s = int(d["structure"]["s_hex"], 16)
    rep.check(rank(S0) == 256 and all(BU.contains(v) for v in S0) and BU.contains(s) and rank(S0 + [s]) == D,
              "U = S0 + <s>, dim S0 = 256")
    lanes0 = sum(1 << perm.bit(0, y, z) for y in range(5) for z in range(perm.w))
    lanes2 = sum(1 << perm.bit(2, y, z) for y in range(5) for z in range(perm.w))
    rep.check(all(v & ~lanes0 == 0 for v in S0) and s & ~lanes2 == 0, "S0 on the lanes x = 0, s on the lanes x = 2")
    # every vector of U has even column parities: theta adds nothing
    par = lambda v: [sum((v >> perm.bit(x, y, z)) & 1 for y in range(5)) & 1 for x in range(5) for z in range(perm.w)]
    rep.check(all(not any(par(v)) for v in basis), "every column parity is 0 on U, so theta adds nothing")
    # forward: the next chi is affine on every coset (Lemma 13 on the linear parts of L(U))
    LU = [perm.L(v) for v in basis]
    ok = all(affine_on_all_cosets(perm.sbox_table, 5, P) for P in projections(perm, LU))
    rep.check(ok, "chi of the next round is affine on every coset of L(U)")
    # backward: on every coset of S0 one varying bit per row, so chi^-1 is affine there
    rows_ok = all(len(P) == 0 or rank(P) <= 1 for P in projections(perm, S0))
    rep.check(rows_ok, "S0 has at most one varying bit per row (chi^-1 affine on every coset of S0)")
    t, r = pos["t_more"], pos["r_more"]
    rep.check(bwd(perm.b, t) < 256 and fwd(perm.b, r) < D, f"bwd({t}) = {bwd(perm.b, t)} < 256 and fwd({r}) = "
              f"{fwd(perm.b, r)} < {D}; rounds: {t} + 1 + 1 + {r} = {t + 2 + r} = {d['rounds']}")
    rep.check(t + 2 + r == d["rounds"], "round count")


# =====================================================================================================
# 8. Ascon-p, Gaston, Xoodoo: two free layers with the counts of Proposition 3 (and known methods)
# =====================================================================================================
def box_unit_vectors(perm, k):
    return [1 << p for p in perm.boxes[k]]


def remark1_s(perm, LU, D, F):
    """Remark 1: S-boxes outside F on which L(U) has a projection of dimension 1 and which carry a non-zero vector of
    L(U) supported on them alone"""
    s = []
    proj = projections(perm, LU)
    for k in range(len(perm.boxes)):
        if k in F or rank(proj[k]) != 1:
            continue
        m = perm.box_mask(k)
        if rank([v & ~m for v in LU]) < D:
            s.append(k)
    return s


def plain_free_layer_inside(perm, BU):
    """the largest free layer of full S-boxes and single bits contained in U: (number of full S-boxes,
    number of other S-boxes with a unit vector in U)"""
    full = single = 0
    for k in range(len(perm.boxes)):
        inside = [BU.contains(u) for u in box_unit_vectors(perm, k)]
        if all(inside):
            full += 1
        elif any(inside):
            single += 1
    return full, single


def check_spn_cross(rep, d):
    perm = get_perm(d["permutation"])
    st, cl = d["structure"], d["claimed"]
    R, m = d["rounds"], d["position"]["m"]
    n, db = perm.n, perm.deg_inv
    basis = hexes(d["space"]["basis_hex"])
    D, BU = basis_report(rep, perm, basis, cl.get("D"))
    G, F = st["G"], st["F"]
    singles = [tuple(x) for x in st.get("singles", [])]
    further = [1 << p for p in st.get("further_bits", [])]
    gG = [u for k in G for u in box_unit_vectors(perm, k)]
    gS = [1 << perm.boxes[k][j] for (k, j) in singles]
    fbits = sorted(p for k in F for p in perm.boxes[k])
    gF = [perm.Linv(1 << p) for p in fbits]
    rep.check(len(set(G)) == len(G) and len(set(F)) == len(F), "S-boxes listed once")
    rep.check(all(BU.contains(g) for g in gG + gS), f"span G{' + single bits' if gS else ''} is contained in U")
    rep.check(all(BU.contains(g) for g in gF), "L^-1(span F) is contained in U")
    rep.check(all(BU.contains(g) for g in further), f"the {len(further)} further bits are in U")
    d1 = rank(gG + gS + gF + further)
    LgB = [perm.L(g) for g in gG + gS + further]
    d2 = rank(LgB + [1 << p for p in fbits])
    fmask = sum(1 << p for p in fbits)
    d3 = n * len(F) + rank([v & ~fmask for v in LgB])
    rep.check(d1 == d2 == d3 == D, f"U = span G{' + singles' if gS else ''} + L^-1(span F){' + further bits' if further else ''}: "
              f"dimension {d1} (at T), {d2} (at X), {d3} (= n|F| + rank off F)")
    if further:
        rep.check(rank(gG + gS + gF) + len(further) == D, "the further bits are independent")
    overlap = rank(gG + gS) + n * len(F) - rank(gG + gS + gF)
    rep.compare("overlap dim(span G' and L^-1(span F))", overlap, cl.get("overlap"))
    rep.compare("|G|", len(G), cl.get("G"))
    rep.compare("|F|", len(F), cl.get("F"))
    Tb, Tf = db ** (m - 1), 2 ** (R - m - 1)
    rep.compare("backward bound d_b^(m-1)", Tb, cl.get("bound_b"))
    rep.compare("forward bound 2^(R-m-1)", Tf, cl.get("bound_f"))
    if st["backward"] == "count":
        rep.check(not singles, "backward count: no single bits are needed")
        Wb = Fraction(n * len(G)) + Fraction(D - n * len(G), db)
        rep.check(Wb > Tb, f"backward count W_b = {n}*{len(G)} + ({D} - {n * len(G)})/{db} = {fr(Wb)} > {Tb}")
        rep.compare("W_b", fr(Wb), cl.get("W_b"))
        full, sing = plain_free_layer_inside(perm, BU)
        plain = n * full + sing
        conv, f = conventional_backward(perm, D)
        text = (f"known backward conditions: largest free layer of full S-boxes and single bits inside U: {full} full "
                f"+ {sing} single = {plain} (needs > {Tb}); conventional division property of the whole cell: {conv} "
                f"(needs > {Tb})")
        if cl.get("known_backward_fails"):          # claimed in Appendix E, paragraph 'Backward counts'
            rep.check(plain <= Tb and conv <= Tb, "neither holds: " + text)
        else:
            rep.info(text)
        rep.compare("plain backward value", plain, cl.get("plain_b"))
        rep.compare("conventional backward value", conv, cl.get("conventional_b"))
    else:
        cols = [k for k, j in singles]
        okf = len(set(cols)) == len(cols) and not set(cols) & set(G)
        dimBb = rank(gG + gS)
        rep.check(okf and dimBb == n * len(G) + len(singles), f"free layer B_b: {len(G)} full S-boxes and "
                  f"{len(singles)} single bits, at most one in each other S-box")
        rep.check(dimBb > Tb, f"plain backward condition: dim B_b = {dimBb} > {Tb}")
        rep.compare("dim B_b", dimBb, cl.get("dim_Bb"))
    LU = [perm.L(g) for g in basis]
    s = remark1_s(perm, LU, D, set(F))
    Wf0 = Fraction(n * len(F)) + Fraction(D - n * len(F), 2)
    Wf1 = Fraction(n * len(F) + len(s)) + Fraction(D - n * len(F) - len(s), 2)
    rep.compare("s of Remark 1", len(s), cl.get("s"))
    if st["forward"] == "count_single":
        rep.check(Wf1 > Tf, f"forward count with Remark 1: W_f = {n}*{len(F)} + {len(s)} + ({D} - {n * len(F)} - "
                  f"{len(s)})/2 = {fr(Wf1)} > {Tf}")
        rep.compare("W_f", fr(Wf1), cl.get("W_f"))
        rep.info(f"closed form of Proposition 3 alone: W_f = {fr(Wf0)}")
    else:
        rep.check(Wf0 > Tf, f"forward count W_f = {n}*{len(F)} + ({D} - {n * len(F)})/2 = {fr(Wf0)} > {Tf}")
        rep.compare("W_f", fr(Wf0), cl.get("W_f"))
    G_b = generic_split(perm.b, R)
    rep.compare("generic split", G_b, cl.get("generic_split"))


# =====================================================================================================
# 8b. Proposition 8 for an S-box layer on columns (Ascon-p, Section 6.2 'The weighted round'): the edges join the
#     forms of two bits of one S-box whose input bits the S-box multiplies
# =====================================================================================================
def sbox_pairs(table, n):
    """the pairs of input bits that the S-box multiplies (its monomials of degree 2) and its degree"""
    pairs, deg = set(), 0
    for monos in anf(table, n):
        for m in monos:
            deg = max(deg, popcount(m))
            if popcount(m) == 2:
                pairs.add(tuple(bits_of(m)))
    return sorted(pairs), deg


def spn_graph(perm, form, pairs):
    """edges of the graph of Proposition 4 with S-boxes in place of rows: distinct non-zero forms of two bits of one
    S-box whose input bits the S-box multiplies"""
    E = set()
    for bx in perm.boxes:
        for i, j in pairs:
            u, v = form.get(bx[i], 0), form.get(bx[j], 0)
            if u and v and u != v:
                E.add((min(u, v), max(u, v)))
    return sorted(E)


def span_values(vectors):
    vals = {0}
    for v in vectors:
        vals |= {x ^ v for x in vals}
    return sorted(vals)


def check_spn_chiout(rep, d):
    """Proposition 8 on columns (Ascon-p): K = B_b, free inverse layer, the score of the forms at X with the graph of
    the pairs that the S-box multiplies, both certificates, and two independent checks of the forward claim"""
    perm = get_perm(d["permutation"])
    pos, st, cl, cert = d["position"], d["structure"], d["claimed"], d["certificate"]
    t, r, R, n = pos["t"], pos["r"], d["rounds"], perm.n
    rep.check(R == t + 2 + r, f"R = {R} = t + 2 + r with t = {t}, r = {r}")
    # the S-box: degree 2, the pairs it multiplies (from the bit-sliced S-box and from the table of the specification)
    pairs, deg = sbox_pairs(perm.sbox_table, n)
    rep.check(deg == 2, f"the S-box has degree {deg}")
    if hasattr(perm, "SPEC_TABLE"):
        spec = [int(f"{perm.SPEC_TABLE[int(f'{v:05b}'[::-1], 2)]:05b}"[::-1], 2) for v in range(32)]
        rep.check(sbox_pairs(spec, n)[0] == pairs, "the same pairs from the S-box table of the specification")
    rep.compare("pairs of input bits (words) that the S-box multiplies", " ".join(f"{i}{j}" for i, j in pairs),
                st.get("pairs"))
    # K = B_b (Proposition 6 with columns): full S-boxes and one single bit in each other S-box
    basis = hexes(d["space"]["basis_hex"])
    D, BU = basis_report(rep, perm, basis, cl.get("D"))
    G, singles = st["G"], [tuple(x) for x in st["singles"]]
    gens = [1 << p for k in G for p in perm.boxes[k]] + [1 << perm.boxes[k][j] for k, j in singles]
    cols = [k for k, j in singles]
    okf = len(set(G)) == len(G) and len(set(cols)) == len(cols) and not set(cols) & set(G)
    rep.check(okf and rank(gens) == D and all(BU.contains(g) for g in gens),
              f"K = B_b = span({len(G)} full S-boxes, {len(singles)} single bits, one in each other S-box), dimension "
              f"{rank(gens)}")
    proj = projections(perm, basis)
    free = True
    for k in range(len(perm.boxes)):
        vals = span_values(list(Basis(proj[k]).piv.values()))
        for c in range(1 << n):
            img = [perm.sbox_inv_table[c ^ v] for v in vals]
            S = {x ^ img[0] for x in img}
            free = free and len(S) == len(vals) and all((a ^ b) in S for a in S for b in S)
    rep.check(free, f"free inverse layer (exhaustive): on each of the {len(perm.boxes)} S-boxes and for each of its "
              f"{1 << n} offsets, S^-1 maps the coset onto an affine space of the same dimension")
    rep.check(D > bwd(perm.b, t), f"dim B_b = {D} > bwd({t}) = {bwd(perm.b, t)} (Proposition 6)")
    rep.compare("dim B_b", rank(gens), cl.get("dim_Bb"))
    # the forms at X, the graph, the certificate of the edge condition and the upper certificate (nu)
    kbits = sorted(bits_of(sum(gens)))
    form = keccak_forms(perm, kbits)            # (L u)_p on the unit-vector coordinates of K (generic)
    E = spn_graph(perm, form, pairs)
    B0, B01 = Basis(hexes(cert["S0_hex"])), Basis(hexes(cert["S01_hex"]))
    r0, r01 = B0.dim(), B01.dim()
    rep.check(all(B01.contains(v) for v in hexes(cert["S0_hex"])), "S0 is contained in S0 + S1/2")
    bad = [e for e in E if not (B0.contains(e[0]) or B0.contains(e[1]) or (B01.contains(e[0]) and B01.contains(e[1])))]
    rep.check(not bad, f"certificate: each of the {len(E)} edges has an end in S0 or both ends in S0 + S1/2"
              + (f" ({len(bad)} edges violate it)" if bad else ""))
    W = Fraction(D) - r0 - Fraction(r01 - r0, 2)
    rep.compare("rank S0", r0, cl.get("rank_S0"))
    rep.compare("rank(S0 + S1/2)", r01, cl.get("rank_S01"))
    rep.compare("number of edges", len(E), cl.get("edges"))
    rep.check(W > 2 ** r, f"score W = {D} - {r0} - ({r01} - {r0})/2 = {fr(W)} > 2^{r} = {2 ** r}")
    rep.compare("score W", fr(W), cl.get("W"))
    nup = cert.get("nu_pairs")
    if nup is not None:
        okp = True
        for p, q in nup:
            (kp, jp), (kq, jq) = perm.box_of[p], perm.box_of[q]
            lp, lq = form.get(p, 0), form.get(q, 0)
            okp = okp and kp == kq and tuple(sorted((jp, jq))) in pairs and lp and lq and lp != lq
        nu = len(nup)
        tails, heads = rank([form[p] for p, q in nup]), rank([form[q] for p, q in nup])
        rep.check(okp and tails == nu and heads == nu,
                  f"upper certificate: {nu} oriented edges (bits that the S-box multiplies) with independent tails and heads")
        rep.check(W == Fraction(D) - Fraction(nu, 2), f"W = D - nu/2 = {D} - {nu}/2: the score is the best one, W* "
                  "(Proposition 5)")
        rep.compare("nu", nu, cl.get("nu"))
    # independent check 1: S0 spanned by coordinates; weight 0 on them, 1 on the others; every product of two forms
    # after the S-box layer of round t+1 has weighted degree <= 1 (exact expansion with the real L)
    S0v = hexes(cert["S0_hex"])
    unit = all(popcount(v) == 1 for v in S0v) and r01 == r0
    w0 = {k for v in S0v for k in bits_of(v)}
    maxw = 0
    for bx in perm.boxes:
        lam = [form.get(p, 0) for p in bx]
        for i, j in pairs:
            for a in bits_of(lam[i]):
                for b in bits_of(lam[j]):
                    if a != b:
                        maxw = max(maxw, (a not in w0) + (b not in w0))
    rep.check(unit and maxw <= 1, f"weights 0 on the {len(w0)} coordinates of S0 and 1 on the {D - len(w0)} others: every "
              f"monomial of degree 2 after the S-box layer of round {t + 1} has weighted degree <= 1 (largest {maxw})")
    # independent check 2: round t+1 is affine on cosets of the directions of weight 1 (exact symbolic computation)
    K0 = [1 << kbits[k] for k in range(len(kbits)) if k not in w0]
    rng = random.Random(D)
    aff = True
    for _ in range(3):
        A = forms_of_affine_space(perm, rng.getrandbits(perm.b), K0)
        A = perm.post_lin(A)
        if perm.const_where == "pre":
            A = perm.add_const(A, rng.getrandbits(8), 1)
        try:
            sbox_layer_on_forms(perm, A, where=f"in round {t + 1}")
        except NotAffine:
            aff = False
    rep.check(aff, f"round {t + 1} is affine on a coset of the {len(K0)} directions of weight 1 (exact symbolic "
              "computation, 3 random base points and constants)")
    # the counts of the paper alone do not prove the output sum
    LU = [perm.L(g) for g in basis]
    s = remark1_s(perm, LU, D, set())
    Wf0, Wf1 = Fraction(D, 2), Fraction(len(s)) + Fraction(D - len(s), 2)
    rep.check(Wf0 <= 2 ** r and Wf1 <= 2 ** r, f"without the weighted round: Proposition 3 gives W_f = {fr(Wf0)} and "
              f"Remark 1 (s = {len(s)}) W_f = {fr(Wf1)}, both <= 2^{r}")
    rep.compare("s of Remark 1", len(s), cl.get("s"))
    floor = min(max(bwd(perm.b, tt) + 1, 2 ** (R - 2 - tt) + 1) for tt in range(R - 1))
    rep.compare("smallest cell of Proposition 8 for these rounds", floor, cl.get("floor"))
    rep.compare("generic split G_b(R)", generic_split(perm.b, R), cl.get("generic_split"))


# =====================================================================================================
# 9. Cells on which the rounds next to the cell are affine (Proposition 15, line cells, Proposition 19, ...)
# =====================================================================================================
def check_affine_middle(rep, d):
    perm = get_perm(d["permutation"])
    cl, st = d["claimed"], d["structure"]
    R, m = d["rounds"], d["position"]["m"]
    basis = hexes(d["space"]["basis_hex"])
    D, BU = basis_report(rep, perm, basis, cl.get("D"))
    if d["space"].get("state") == "input of round m":       # Xoodoo: the cell is given at the input of round m
        Tbasis = [from_bits(perm.post_lin_inv(to_bits(v, perm.b))) for v in basis]
        rep.info("the space at T_m (S-box output of round m-1) is post^-1 of the given space (rho_east^-1 for Xoodoo)")
    else:
        Tbasis = basis
    projT = projections(perm, Tbasis)
    LU = [perm.L(v) for v in Tbasis]
    projX = projections(perm, LU)
    db = perm.deg_inv
    if st["backward"] == "affine":
        ok = all(affine_on_all_cosets(perm.sbox_inv_table, perm.n, P) for P in projT)
        rep.check(ok, "the inverse S-box layer of round m-1 is affine on every coset (every S-box at T)")
        Tb = db ** (m - 1)
    else:
        mx = max(rank(P) for P in projT)
        rep.check(mx <= 2, f"every S-box at T carries at most 2 dimensions of U (max {mx}), so the inverse S-box "
                  "layer has degree at most 2 on every coset")
        Tb = 2 * db ** (m - 1)
    ok = all(affine_on_all_cosets(perm.sbox_table, perm.n, P) for P in projX)
    rep.check(ok, "the S-box layer of round m is affine on every coset of L(U) (every S-box at X)")
    Tf = 2 ** (R - m - 1)
    rep.check(D > Tb and D > Tf, f"D = {D} > backward bound {Tb} and > forward bound 2^(R-m-1) = {Tf}")
    rep.compare("backward bound", Tb, cl.get("bound_b"))
    rep.compare("forward bound", Tf, cl.get("bound_f"))
    for key, rows in (("rows_only", st.get("rows_only")),):
        if rows is not None:
            mask = sum(1 << (64 * i + z) for i in rows for z in range(64))
            rep.check(all(v & ~mask == 0 for v in basis) and all(v & ~mask == 0 for v in LU),
                      f"U and L(U) lie in the rows {rows}")
    if "superspace_hex" in d["space"]:
        sup = hexes(d["space"]["superspace_hex"])
        Bsup = Basis(sup)
        rep.check(all(Bsup.contains(v) for v in basis), f"U is a subspace of the stated larger space "
                  f"(dimension {rank(sup)})")
        rep.compare("dimension of the larger space", rank(sup), cl.get("superspace_dim"))
    G_b = generic_split(perm.b, R)
    rep.compare("generic split", G_b, cl.get("generic_split"))


# =====================================================================================================
# 10. Gaston: weighted lines (9 rounds, Proposition 20) and mixed weights backward (10 rounds, a test file)
# =====================================================================================================
def bilinear_box(perm, a, b2):
    """bilinear part of a quadratic S-box: S(0) + S(a) + S(b) + S(a + b)"""
    T = perm.sbox_table
    return T[0] ^ T[a] ^ T[b2] ^ T[a ^ b2]


def check_gaston_weighted_lines(rep, d):
    perm = get_perm(d["permutation"])
    cl = d["claimed"]
    R, j = d["rounds"], d["position"]["j"]
    basis = hexes(d["space"]["basis_hex"])
    D, BU = basis_report(rep, perm, basis, cl.get("D"))
    lines = [tuple(x) for x in d["structure"]["lines"]]
    gens = [sum(((a >> i) & 1) << perm.boxes[z][i] for i in range(perm.n)) for (z, a) in lines]
    rep.check(len({z for z, a in lines}) == len(lines) and all(0 < a < 32 for z, a in lines),
              f"{len(lines)} lines in distinct columns")
    rep.check(rank(gens) == D and all(BU.contains(g) for g in gens), "U = span of the lines")
    projT = projections(perm, basis)
    rep.check(all(rank(P) <= 1 for P in projT) and all(affine_on_all_cosets(perm.sbox_inv_table, 5, P) for P in projT),
              "one direction per column at the chi output of round j: chi^-1 of round j is affine on every coset")
    LU = [perm.L(g) for g in basis]
    pv = [[perm.box_value(v, z) for z in range(64)] for v in LU]
    M = []
    for k in range(D):
        acc = 0
        for l in range(D):
            for z in range(64):
                acc = (acc << 5) | bilinear_box(perm, pv[k][z], pv[l][z])
        M.append(acc)
    rad = D - rank(M)
    rep.compare("dim U_1 (radical of B(L., L.) on U)", rad, cl.get("dim_U1"))
    rep.check(D + rad > 2 ** (R - j - 1), f"output: D + dim U_1 = {D} + {rad} = {D + rad} > 2^(R-j-1) = {2 ** (R - j - 1)}")
    rep.check(D > 3 ** j, f"input: D = {D} > 3^j = {3 ** j}")


def check_gaston_mixed(rep, d):
    perm = get_perm(d["permutation"])
    cl = d["claimed"]
    R, m = d["rounds"], d["position"]["m"]
    basis = hexes(d["space"]["basis_hex"])
    D, BU = basis_report(rep, perm, basis, cl.get("D"))
    w1 = hexes(d["structure"]["weight1_hex"])
    projT = projections(perm, basis)
    dims = [rank(P) for P in projT]
    rep.check(max(dims) <= 2, f"every column of U at T has dimension at most 2 (max {max(dims)})")
    flat = [z for z in range(64) if dims[z] == 2]
    line = [z for z in range(64) if dims[z] == 1]
    fmask = sum(perm.box_mask(z) for z in flat)
    D1 = D - rank([v & fmask for v in basis])
    rep.compare("D_1 (directions of U supported on the line columns only)", D1, cl.get("D1"))
    rep.check(rank(w1) == len(w1) == D1 and all(BU.contains(v) and v & fmask == 0 for v in w1),
              f"the {len(w1)} weight-1 vectors span these directions")
    supp = {perm.box_of[p][0] for v in w1 for p in bits_of(v)}
    rep.compare("columns of the weight-1 vectors", len(supp), cl.get("weight1_columns"))
    rep.info(f"{len(line)} line columns, {len(flat)} columns with a 2-flat")
    LU = [perm.L(v) for v in basis]
    ok = all(affine_on_all_cosets(perm.sbox_table, 5, P) for P in projections(perm, LU))
    rep.check(ok, "chi of round m is affine on every coset of L(U)")
    rows = d["structure"].get("rows")
    if rows is not None:
        mask = sum(1 << (64 * i + z) for i in rows for z in range(64))
        rep.check(all(v & ~mask == 0 for v in basis + LU), f"U and L(U) lie in the rows {rows}")
    Tb = 2 * 3 ** (m - 1)
    rep.check(D + D1 > Tb, f"input: D + D_1 = {D} + {D1} = {D + D1} > 2*3^(m-1) = {Tb}")
    rep.check(D > 2 ** (R - m - 1), f"output: D = {D} > 2^(R-m-1) = {2 ** (R - m - 1)}")


# =====================================================================================================
# 11. Ascon-p: directions chosen by the column (Proposition 12) and the sets X_64, V_0 (Section 6.3 and Appendix C)
# =====================================================================================================
def word_degrees(perm, start, layers):
    """the word-level degree evaluation of Hu et al. (proof of Proposition 16): after an S-box layer, word j has
    degree at most the largest, over the monomials of the algebraic normal form of output bit j, of the sum of the
    degrees of the input words in the monomial; p_C and p_L keep the word degrees"""
    out, deg = [], list(start)
    for _ in range(layers):
        deg = [max((sum(deg[i] for i in range(5) if mono >> i & 1) for mono in perm.anf_fwd[j]), default=0)
               for j in range(5)]
        out.append(tuple(deg))
    return out


def w5(s):
    """a 5-bit column written word 0 first, e.g. '01100' -> words 1 and 2"""
    return sum(int(c) << i for i, c in enumerate(s))


def check_ascon_rule(rep, d):
    perm = get_perm("Ascon-p")
    cl, st = d["claimed"], d["structure"]
    R, m = d["rounds"], d["position"]["m"]
    V = hexes(d["space"]["V_hex"])
    D = rank(V)
    rep.check(D == len(V), f"the {len(V)} vectors of V (one coordinate per column) are independent")
    rep.compare("D = dim V", D, cl.get("D"))
    rule = {k: w5(v) for k, v in st["rule"].items()}          # key: 'w2w3' bits of words 2 and 3
    if len(set(rule.values())) == 1:
        rep.info("one direction for every column value: the cells are the cosets of one linear space")
    else:
        rep.check(all((a >> 2) & 3 == 0 for a in rule.values()),
                  "no direction moves words 2 and 3, so all states of a cell select the same directions: the cells "
                  "partition the state")
    diffs, varying = set(), 0
    for z in range(32):
        a = rule[f"{(z >> 2) & 1}{(z >> 3) & 1}"]
        dd = perm.sbox_table[z] ^ perm.sbox_table[z ^ a]
        diffs.add(dd)
        varying |= dd
    shown = sorted(f"{x:05b}"[::-1] for x in diffs)
    rep.compare("set of S(z) + S(z + a) over the 32 column values", " ".join(shown), st.get("claimed_differences"))
    start = [(varying >> i) & 1 for i in range(5)]
    rep.compare("word degrees after the S-box layer of round m", str(tuple(start)), st.get("start_degrees"))
    degs = word_degrees(perm, start, R - m - 1)
    fwd_max = [max(x) for x in degs]
    rep.compare("forward bounds after 1.. S-box layers", " ".join(map(str, fwd_max)), cl.get("forward_list"))
    # backward: the variables lie in the words where the directions are non-zero; the inverse S-box of round m-1
    # has degree at most the largest number of these words in one of its monomials
    vw = 0
    for a in rule.values():
        vw |= a
    words = [i for i in range(5) if vw >> i & 1]
    first = max(popcount(mono & vw) for monos in perm.anf_inv for mono in monos)
    Tb = first * 3 ** (m - 1)
    rep.info(f"variables in the words {words}; the inverse S-box has degree {first} in them, so the inverse "
              f"rounds have degree at most {first}*3^{m - 1} = {Tb}")
    rep.compare("backward bound", Tb, cl.get("bound_b"))
    rep.compare("forward bound", fwd_max[-1], cl.get("bound_f"))
    rep.check(D > Tb and D > fwd_max[-1], f"D = {D} > {Tb} and > {fwd_max[-1]}")


def ascon_forms_round(perm, A, c, where):
    A = perm.pre_lin(A)
    A = perm.add_const(A, c, 1)
    A = sbox_layer_on_forms(perm, A, where=where)
    return perm.post_lin(A)


def check_ascon_v0(rep, d):
    """Proposition 17 and Corollary 18 (sets in X_64 and V_0), and the baselines on X_64 itself"""
    perm = get_perm("Ascon-p")
    cl, pos = d["claimed"], d["position"]
    consts = [int(c, 16) for c in d["constants"]]
    R, k = d["rounds"], pos["k"]
    rep.check(len(consts) == R, f"{R} round constants given")
    base = int(d["space"]["base_hex"], 16)
    dirs = hexes(d["space"]["basis_hex"])
    D = rank(dirs)
    rep.check(D == len(dirs), f"the {len(dirs)} directions are independent")
    rep.compare("D", D, cl.get("D"))
    A = forms_of_affine_space(perm, base, dirs)
    try:
        A = ascon_forms_round(perm, A, consts[k], f"in round {k}")
        # the set of Hu et al. at the S-box input of round k+1: every column is Xbar + x_j * Dbar
        B = perm.add_const(perm.pre_lin(A), consts[k + 1], 1)
        hu = all(B[64 * 1 + j] == B[64 * 2 + j] and B[j] == 0 and B[64 * 3 + j] == 0 and B[64 * 4 + j] == 1
                 for j in range(64))
        rep.check(hu, "at the S-box input of round k+1 every column is Xbar + x_j Dbar with Xbar = 00001, "
                  "Dbar = 01100 (the set lies in X_64)")
        A = ascon_forms_round(perm, A, consts[k + 1], f"in round {k + 1}")
        A = ascon_forms_round(perm, A, consts[k + 2], f"in round {k + 2}")
        rep.check(True, f"rounds {k}, {k + 1}, {k + 2} are affine on the set (exact symbolic computation)")
        const_words = [i for i in range(5) if all(A[64 * i + j] >> 1 == 0 for j in range(64))]
        rk = [rank([A[64 * i + j] >> 1 for j in range(64)]) for i in range(5)]
        rep.info(f"after round {k + 2}: rank of the linear parts of the words: {rk}")
    except NotAffine as e:
        rep.check(False, f"three affine rounds: {e}")
        return
    rule = d["structure"]["degree_rule"]
    r = R - (k + 3)
    if rule == "word":
        rep.check(const_words == [0, 1, 4], f"after round {k + 2} only words 2 and 3 vary (constant words "
                  f"{const_words}): the set lies in V_0")
        degs = word_degrees(perm, (0, 0, 1, 1, 0), 6)
        rep.compare("Proposition 16 list (r = 1..6)", " ".join(str(x).replace(" ", "") for x in degs),
                    cl.get("prop20_list"))
        fdeg = max(word_degrees(perm, (0, 0, 1, 1, 0), r)[-1]) if r > 0 else 1
    else:
        fdeg = 2 ** r                                        # every word has degree 1 after the affine rounds
        rep.info("degree rule on X_64: degree 1 after the three affine rounds, then at most 2^r")
    rep.check(fdeg < D, f"forward: {r} rounds after the affine ones, degree at most {fdeg} < D = {D}")
    rep.compare("forward degree bound", fdeg, cl.get("bound_f"))
    if k > 0:
        rep.check(3 ** k < D, f"backward: {k} inverse rounds of degree at most 3^{k} = {3 ** k} < D = {D}")
        rep.compare("backward degree bound", 3 ** k, cl.get("bound_b"))
    else:
        rep.info("forward-only set at the input (k = 0): the inputs are an affine space and sum to 0 as D >= 2")


# =====================================================================================================
# 12. Linear structures (Appendix B): one backward and one forward affine round
# =====================================================================================================
def check_structure(rep, d):
    perm = get_perm(d["permutation"])
    cl, st = d["claimed"], d["structure"]
    basis = hexes(d["space"]["basis_hex"])
    D, BU = basis_report(rep, perm, basis, cl.get("free_bits"))
    # the space at T (S-box output of round j-1) and at X (S-box input of round j)
    Tb = [from_bits(perm.post_lin_inv(to_bits(v, perm.b))) for v in basis]
    if st["backward"] == "with_base":
        base = int(d["space"]["base_hex"], 16)
        bT = from_bits(perm.post_lin_inv(to_bits(base, perm.b)))
        try:
            sbox_layer_on_forms(perm, forms_of_affine_space(perm, bT, Tb), inverse=True, where="(backward round)")
            rep.check(True, "backward round: the inverse S-box layer is affine on base + U (exact, every S-box)")
        except NotAffine as e:
            rep.check(False, f"backward round: {e}")
    else:
        ok = all(affine_on_all_cosets(perm.sbox_inv_table, perm.n, P) for P in projections(perm, Tb))
        rep.check(ok, "backward round: the inverse S-box layer is affine on every coset of U")
    LU = [perm.L(v) for v in Tb]
    ok = all(affine_on_all_cosets(perm.sbox_table, perm.n, P) for P in projections(perm, LU))
    rep.check(ok, "forward round: the S-box layer of round j is affine on every coset of L(U), for any constants")
    if st.get("tau_closed"):
        rep.check(rank(basis + [perm.tau(v) for v in basis]) == D, "the direction space is tau-closed")
    if st.get("tau_closed_image"):
        # the linear part of the image after the forward round j (symbolic; the constant of round j does not change
        # the linear parts here, it is taken as 0), and its largest tau-closed subspace U cap tau(U)
        base = int(d["space"]["base_hex"], 16)
        A = forms_of_affine_space(perm, base, basis)
        A = perm.pre_lin(A)
        A = sbox_layer_on_forms(perm, A, where="(forward round)")
        A = perm.post_lin(A)
        img = [sum(((A[p] >> (k + 1)) & 1) << p for p in range(perm.b)) for k in range(D)]
        taudim = len(intersection(greedy(img), greedy([perm.tau(v) for v in img])))
        rep.compare("tau-closed dimension of the image after the forward round (tau-symmetric base point)", taudim,
                    cl.get("tau_closed_dim"))
    if "pairs" in st:
        prs = st["pairs"]
        okp = all(perm.box_of[p][0] == perm.box_of[q][0] and p != q for p, q in prs)
        rep.check(okp and rank([(1 << p) | (1 << q) for p, q in prs]) == D == len(prs),
                  f"U is spanned by {len(prs)} pairs of bits in one column")


def check_symsum_cell(rep, d):
    """not in this paper: one free middle layer and SymSum; full S-boxes G in U at T_m, the other directions of U on other
    S-boxes; backward: for each value of the other directions the full S-boxes take every value, so the inputs have
    degree <= d_b^(m-1) in the n|G| variables of G (the backward count of Proposition 3 with weight 0 for the rest);
    forward: R - m rounds of degree <= 2^(R-m) = D, and U tau-closed, so the output sum is symmetric (a SymSum statement not in this paper)"""
    perm = get_perm(d["permutation"])
    cl = d["claimed"]
    R, m = d["rounds"], d["position"]["m"]
    basis = hexes(d["space"]["basis_hex"])
    D, BU = basis_report(rep, perm, basis, cl.get("D"))
    full = [k for k in range(len(perm.boxes)) if all(BU.contains(1 << p) for p in perm.boxes[k])]
    fmask = sum(perm.box_mask(k) for k in full)
    rest = rank([v & ~fmask for v in basis])
    rep.check(perm.n * len(full) + rest == D, f"U = span of {len(full)} full S-boxes + {rest} directions on other S-boxes")
    rep.check(perm.n * len(full) > perm.deg_inv ** (m - 1), f"backward: {perm.n}*{len(full)} = {perm.n * len(full)} "
              f"> d_b^(m-1) = {perm.deg_inv ** (m - 1)}")
    rep.check(rank(basis + [perm.tau(v) for v in basis]) == D, "U is tau-closed")
    rep.check(D == 2 ** (R - m), f"forward: R - m = {R - m} rounds of degree <= 2^{R - m} = {2 ** (R - m)} = D, so by "
              "a SymSum statement not in this paper, every cell has a symmetric output sum (SymSum)")
    rep.compare("number of full S-boxes", len(full), cl.get("full_boxes"))


def check_placed_structure(rep, d):
    """the placement of a linear structure (not in this paper): a structure placed after the first round; X = x0 + span(basis) at the input of the permutation,
    rounds 0 .. l-1 affine on X (exact, with the given constants); the image after them and its tau-closed part"""
    perm = get_perm(d["permutation"])
    cl = d["claimed"]
    consts = [int(c, 16) for c in d["constants"]]
    basis = hexes(d["space"]["basis_hex"])
    D, BU = basis_report(rep, perm, basis, cl.get("free_bits"))
    x0 = int(d["space"]["base_hex"], 16)
    A = forms_of_affine_space(perm, x0, basis)
    ell = d["position"]["affine_rounds"]
    try:
        for i in range(ell):
            A = perm.pre_lin(A)
            if perm.const_where == "pre":
                A = perm.add_const(A, consts[i], 1)
            A = sbox_layer_on_forms(perm, A, where=f"in round {i}")
            A = perm.post_lin(A)
            if perm.const_where == "post":
                A = perm.add_const(A, consts[i], 1)
        rep.check(True, f"rounds 0..{ell - 1} are affine on X (exact symbolic computation with the given constants)")
    except NotAffine as e:
        rep.check(False, f"affine rounds: {e}")
        return
    img = [sum(((A[p] >> (k + 1)) & 1) << p for p in range(perm.b)) for k in range(D)]
    rep.check(rank(img) == D, f"the image after {ell} rounds has dimension {D}")
    taudim = len(intersection(greedy(img), greedy([perm.tau(v) for v in img])))
    rep.compare("tau-closed dimension of the image (U_tau)", taudim, cl.get("tau_closed_dim"))
    r = 0
    while 2 ** (r + 1) <= taudim:
        r += 1
    rep.info(f"a corollary not in this paper: SymSum over {ell} + {r} = {ell + r} rounds with 2^{2 ** r} queries (2^r <= {taudim}); "
             f"zero-sum with 2^{2 ** r + 1} queries if 2^r + 1 <= {D}")
    if "symsum_rounds" in cl:
        rep.check(ell + r >= cl["symsum_rounds"] and 2 ** r <= taudim, f"SymSum reaches {cl['symsum_rounds']} rounds "
                  f"with 2^{2 ** (cl['symsum_rounds'] - ell)} queries")


# =====================================================================================================
# 13. Checks that belong to no single file
# =====================================================================================================
def check_lemmas():
    rep = Report("lemmas")
    # degree bounds quoted in Section 2.3
    rep.compare("bwd(6), bwd(7), bwd(8) for b = 1600", " ".join(str(bwd(1600, t)) for t in (6, 7, 8)), "729 1164 1382")
    rep.compare("fwd(9), fwd(10), fwd(11) for b = 1600", " ".join(str(fwd(1600, r)) for r in (9, 10, 11)), "512 1024 1408")
    rep.compare("bwd(5), bwd(6), bwd(7) for b = 800", " ".join(str(bwd(800, t)) for t in (5, 6, 7)), "243 521 660")
    rep.compare("fwd(9), fwd(10) for b = 800", " ".join(str(fwd(800, r)) for r in (9, 10)), "512 704")
    rep.compare("bwd(5) for b = 320", bwd(320, 5), 200)
    rep.check(all(bwd(320, t) == 3 ** t for t in range(5)) and all(fwd(320, r) == 2 ** r for r in range(9)),
              "for b = 320 only 3^t and 2^r matter up to 12 rounds (t <= 4, r <= 8)")
    # generic splits, Equation (3)
    for b, Rs, exp in ((1600, range(12, 21), "129 244 257 513 730 1025 1165 1383 1409"),
                       (1600, (21, 23, 24), "1492 1546 1573"),
                       (800, range(14, 20), "257 513 522 661 705 731"),
                       (320, range(7, 15), "17 28 33 65 82 129 201 257"),
                       (384, range(13, 18), "65 129 129 257 257")):
        rep.compare(f"generic split for b = {b} at {list(Rs)[0]}..{list(Rs)[-1]} rounds",
                    " ".join(str(generic_split(b, R)) for R in Rs), exp)
    # Proposition 11
    nw = lambda b, R: min(max(bwd(b, t), fwd(b, R - 2 - t)) for t in range(R - 1)) + 1
    rep.compare("Proposition 11(i) for b = 1600 at 12, 13, 14, 16 rounds", " ".join(str(nw(1600, R)) for R in (12, 13, 14, 16)),
                "82 129 244 513")
    rep.compare("Proposition 11(i) for b = 800 at 14, 16 rounds", " ".join(str(nw(800, R)) for R in (14, 16)), "244 513")
    # the column 'bound' of Table 2 (the same formula; at 17 rounds Proposition 11(ii) raises 730 to 731, see below)
    rep.compare("Table 2, column 'bound', Keccak-f[1600] at 12, 13, 14, 16, 18, 19, 20 rounds",
                " ".join(str(nw(1600, R)) for R in (12, 13, 14, 16, 18, 19, 20)), "82 129 244 513 1025 1165 1383")
    rep.compare("Table 2, column 'bound', Keccak-f[800] at 14 to 18 rounds",
                " ".join(str(nw(800, R)) for R in (14, 15, 16, 17, 18)), "244 257 513 522 661")
    rep.compare("Proposition 11(i) at 17 rounds of Keccak-f[1600] (before part (ii))", nw(1600, 17), 730)
    k = get_perm("Keccak-f[1600]")
    weights = {popcount(k.Linv(1 << p)) for p in range(1600)}
    rep.compare("weight of L^-1(e_p) for all 1600 bits of Keccak-f[1600] (proof of Proposition 11(ii))",
                " ".join(map(str, sorted(weights))), "851")
    # Proposition 11(ii): with t = 6 a cell of dimension 730 would be spanned by 730 bits; 851 > 730
    rep.check(min(weights) > 730, "every L^-1(e_p) has more non-zero bits than the 730 bits that span V")
    # Ascon S-box facts (Section 6.2, Appendix C, Proposition 12)
    a = get_perm("Ascon-p")
    monos = {mm for monos in a.anf_fwd for mm in monos}
    rep.check((0b00101 not in monos) and (0b10100 not in monos),
              "the Ascon S-box has no product x0 x2 (Section 6.2 and Appendix C) and none x2 x4")
    imonos = {mm for monos in a.anf_inv for mm in monos}
    rep.check(0b10011 not in imonos, "the inverse Ascon S-box has no monomial x0 x1 x4 (proof of Proposition 12)")
    # the 155 linear subspaces of dimension 3 of F_2^5, each with its 4 cosets
    subs = set()
    for v1 in range(1, 32):
        for v2 in range(v1 + 1, 32):
            for v3 in range(v2 + 1, 32):
                if rank([v1, v2, v3]) == 3:
                    sp = {0}
                    for v in (v1, v2, v3):
                        sp |= {x ^ v for x in sp}
                    subs.add(frozenset(sp))
    affine3 = 0
    for sp in subs:
        P = sorted(sp)
        Pb = list(Basis(P).piv.values())
        for c in {min(c ^ x for x in sp) for c in range(32)}:       # one representative per coset
            if all(a.sbox_inv_table[c ^ x] ^ a.sbox_inv_table[c ^ x ^ u] ^ a.sbox_inv_table[c ^ x ^ v] ^
                   a.sbox_inv_table[c ^ x ^ u ^ v] == 0 for x in P for u in Pb for v in Pb):
                affine3 += 1
    rep.check(len(subs) == 155 and affine3 == 0, f"the inverse Ascon S-box is affine on none of the "
              f"{4 * len(subs)} affine subspaces of dimension 3 of F_2^5 (a supporting fact, not stated in the paper)")
    rep.compare("Proposition 16: word degrees after r = 1..6 rounds from (0,0,1,1,0)",
                " ".join(str(x).replace(" ", "") for x in word_degrees(a, (0, 0, 1, 1, 0), 6)),
                "(1,2,1,1,1) (3,3,2,2,3) (6,5,5,6,6) (11,11,12,12,11) (23,24,23,23,22) (47,47,45,46,47)")
    # Gaston: the 65-dimensional spaces of two rows {i, i+2} (theta adds nothing) and the 22-dimensional space of the line cells (Proposition 20)
    g = get_perm("Gaston")
    for i in range(5):
        rows = (i, (i + 2) % 5)
        gens = [1 << (64 * rr + z) for rr in rows for z in range(64)]
        # theta adds nothing on u iff L(u) = rho_west rho_east (u), i.e. iff L(u) stays in the rotated rows
        # theta adds nothing on u iff L(u) = rho_west rho_east (u): dim V = dim of the kernel of the difference
        diffs = [g.L(v) ^ gaston_rho(g, v) for v in gens]
        Vdim = len(gens) - rank(diffs)
        rep.compare(f"Gaston: dim of the space of rows {rows} (theta adds nothing), Proposition 20 and Section 8.2", Vdim, 65)
    gens = [1 << (64 * (4 if z % 16 < 7 else 1) + z) for z in range(64)]
    Uldim = len(gens) - rank([g.L(v) ^ gaston_rho(g, v) for v in gens])
    rep.compare("Gaston: dim of the space of the line cells (one bit per column in row 4 or 1, theta adds nothing), Proposition 20 and Table 5", Uldim, 22)
    return rep


def gaston_rho(g, v):
    """rho_west o rho_east of Gaston on a state int (the linear layer without theta)"""
    A = to_bits(v, 320)
    rows = [g.rotl_word(A[64 * i:64 * i + 64], g.EAST[i]) for i in range(5)]
    out = []
    for i in range(5):
        out += g.rotl_word(rows[i], g.WEST[i])
    return from_bits(out)


# =====================================================================================================
# 14. Main
# =====================================================================================================
CHECKERS = {
    "keccak_twofree": check_keccak_twofree,
    "keccak_bc": check_keccak_twofree,
    "keccak_chiout": check_keccak_chiout,
    "keccak_gls15": check_keccak_gls15,
    "spn_cross": check_spn_cross,
    "spn_chiout": check_spn_chiout,
    "affine_middle": check_affine_middle,
    "gaston_weighted_lines": check_gaston_weighted_lines,
    "gaston_mixed": check_gaston_mixed,
    "ascon_rule": check_ascon_rule,
    "ascon_v0": check_ascon_v0,
    "structure": check_structure,
    "placed_structure": check_placed_structure,
    "symsum_cell": check_symsum_cell,
}


def run_checks(d):
    """all checks of one cell file (given as a dict); returns the report"""
    rep = Report(d["id"])
    try:
        CHECKERS[d["mechanism"]](rep, d)
    except Exception as e:                                   # a crash is a failure, never a pass
        rep.check(False, f"checker raised {type(e).__name__}: {e}")
    # the value printed for the paper must be the dimension recomputed above and found equal to the claimed one
    v = str(d["paper"]["value"])
    recomputed = re.compile(r"ok\s+(D = dim U|D = dim V|D) = " + re.escape(v) + r" \(claimed " + re.escape(v) + r"\)$")
    rep.check(any(recomputed.match(line) for line in rep.lines),
              f"the paper value {v} is the recomputed dimension (a line 'D ... = {v} (claimed {v})' above)")
    return rep


def check_file(path, verbose=True):
    d = json.load(open(path))
    t0 = time.time()
    rep = run_checks(d)
    status = "PASS" if not rep.fails else "FAIL"
    head = (f"{status} {d['id']}: {d['permutation']}, {d['rounds'] or '-'} rounds, kind {d['kind']}, "
            f"paper value {d['paper']['value']} ({d['paper']['where']}) [{time.time() - t0:.1f} s]")
    print(head, flush=True)
    if verbose or rep.fails:
        for line in rep.lines:
            print("      " + line, flush=True)
    return status, d, time.time() - t0


def negative_tests():
    """mutation tests: every mutated copy of a cell file must FAIL (shows that the checks are not vacuous)"""
    import copy
    mutations = [
        ("K1600-12R-P-75", "a row of R_f moved", lambda d: d["structure"]["rows_f"].__setitem__(0, [0, 5])),
        ("K1600-12R-P-75", "one basis vector dropped", lambda d: d["space"]["basis_hex"].pop()),
        ("K1600-12R-P-75", "one vector of S0 + S1/2 removed", lambda d: d["certificate"]["S01_hex"].pop()),
        ("K1600-12R-P-75", "one round more", lambda d: d.__setitem__("rounds", 13)),
        ("K1600-17R-P-730", "a single bit moved to a full row", lambda d: d["structure"]["bits"].__setitem__(0, [0, 0, 0])),
        ("K1600-17R-P-730", "one oriented edge removed from the upper certificate", lambda d: d["certificate"]["nu_pairs"].pop()),
        ("GASTON-12R-P-104", "a column of G removed", lambda d: d["structure"]["G"].pop()),
        ("GASTON-12R-P-104", "one round more", lambda d: d.__setitem__("rounds", 13)),
        ("XOODOO-16R-P-160", "a column of F removed", lambda d: d["structure"]["F"].pop()),
        ("ASCON-12R-P-88-knownmethods", "the forward count without Remark 1",
         lambda d: d["structure"].__setitem__("forward", "count")),
        ("ASCON-11R-P-57", "rule with a direction that moves word 2", lambda d: d["structure"]["rule"].__setitem__("00", "01100")),
        ("ASCON-12R-S-48", "base point moved out of X_64", lambda d: d["space"].__setitem__("base_hex",
                                                                                             format(int(d["space"]["base_hex"], 16) ^ (1 << 64), "080x"))),
        ("GASTON-9R-P-32-weightedlines", "one line dropped (D = 31)", lambda d: d["space"]["basis_hex"].pop()),
        ("XOODOO-14R-P-65", "a direction outside the structure", lambda d: d["space"]["basis_hex"].__setitem__(
            0, format(1, "096x"))),
        ("GASTON-St-65", "base point with row 4 = 0", lambda d: d["space"].__setitem__("base_hex", format(0, "080x"))),
        ("ASCON-12R-P-82", "one single bit dropped (D = 81)",
         lambda d: (d["space"]["basis_hex"].pop(), d["structure"]["singles"].pop())),
        ("ASCON-12R-P-82", "one coordinate removed from S0", lambda d: (d["certificate"]["S0_hex"].pop(),
                                                                         d["certificate"]["S01_hex"].pop())),
        ("ASCON-12R-P-82", "a single bit moved from word 0 to word 1",
         lambda d: (d["structure"]["singles"].__setitem__(0, [d["structure"]["singles"][0][0], 1]),
                    d["space"]["basis_hex"].__setitem__(25, format(1 << (64 + d["structure"]["singles"][0][0]), "080x")))),
        ("ASCON-12R-P-82", "one round more", lambda d: d.__setitem__("rounds", 13)),
        ("K1600-17R-P-730", "paper value changed to 729", lambda d: d["paper"].__setitem__("value", 729)),
        ("XOODOO-St-78", "paper value changed to 79", lambda d: d["paper"].__setitem__("value", 79)),
    ]
    detected = 0
    for fid, what, mut in mutations:
        d = json.load(open(os.path.join(HERE, "cells", fid + ".json")))
        d = copy.deepcopy(d)
        mut(d)
        rep = run_checks(d)
        ok = bool(rep.fails)
        detected += ok
        print(f"{'PASS' if ok else 'FAIL'}  mutation of {fid} ({what}): "
              + (f"detected, first failure: {rep.fails[0]}" if ok else "NOT detected"), flush=True)
    print(f"{'PASS' if detected == len(mutations) else 'FAIL'}  negative tests: {detected} of {len(mutations)} "
          "mutations detected")
    return detected == len(mutations)


def main(argv):
    t0 = time.time()
    verbose = "--quiet" not in argv
    args = [a for a in argv if not a.startswith("--")]
    print("=" * 100)
    print("check.py: validation of the permutations")
    print("=" * 100)
    val = validate()
    nval = sum(1 for _, ok, _ in val if not ok)
    if "--selftest" in argv:
        return 1 if nval else 0
    if "--negative" in argv:
        neg = negative_tests()
        if nval:
            print(f"FAIL  validation of the permutations: {nval} FAIL, so the negative tests do not count")
        return 0 if (neg and nval == 0) else 1
    print("=" * 100)
    print("checks that belong to no single file")
    print("=" * 100)
    lem = check_lemmas()
    print(("PASS" if not lem.fails else "FAIL") + " lemmas")
    for line in lem.lines:
        print("      " + line)
    if "--lemmas" in argv:
        return 1 if (nval or lem.fails) else 0
    files = args or sorted(glob.glob(os.path.join(HERE, "cells", "*.json")))
    print("=" * 100)
    print(f"cells: {len(files)} files")
    print("=" * 100)
    results = [check_file(f, verbose) for f in files]
    npass = sum(1 for s, _, _ in results if s == "PASS")
    print("=" * 100)
    print("SUMMARY")
    print(f"  validation of the permutations: {len(val) - nval} PASS, {nval} FAIL")
    print(f"  checks that belong to no file:   {'PASS' if not lem.fails else 'FAIL'} ({len(lem.lines)} items)")
    print(f"  cell files: {npass} PASS, {len(results) - npass} FAIL")
    for s, d, dt in results:
        if s != "PASS":
            print(f"    FAIL {d['id']}")
    print(f"  total time {time.time() - t0:.0f} s")
    return 0 if (nval == 0 and not lem.fails and npass == len(results)) else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
