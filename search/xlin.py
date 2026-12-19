"""Xoodoo on 384-bit Python integers, for linear algebra (bit i = z + 32 (x + 4 y), as in ../check.py).

Round R_k = rho_east o chi o iota_k o rho_west o theta.  Names used everywhere in this folder:
  S_m  = input of round m (= output of round m-1); no chi acts on S_m;
  T    = rho_east^-1(S_m)        : output of chi of round m-1 (the backward chi layer);
  X    = rho_west(theta(S_m))    : input of chi of round m (the forward chi layer), iota ignored (a constant).
All functions act on ints; linear maps are exact GF(2) maps.  The module checks itself against the Xoodoo of
../check.py (round, inverse round, linear maps) when run as a script.
"""
import os
import random
import sys

M32 = 0xFFFFFFFF
B = 384
RC = (0x058, 0x038, 0x3C0, 0x0D0, 0x120, 0x014, 0x060, 0x02C, 0x380, 0x0F0, 0x1A0, 0x012)


def idx(x, y, z):
    return z + 32 * (x + 4 * y)


def rotl(w, r):
    r %= 32
    return ((w << r) | (w >> (32 - r))) & M32 if r else w


def lanes(s):
    """int -> lanes L[y][x]"""
    return [[(s >> (32 * (x + 4 * y))) & M32 for x in range(4)] for y in range(3)]


def from_lanes(L):
    s = 0
    for y in range(3):
        for x in range(4):
            s |= L[y][x] << (32 * (x + 4 * y))
    return s


def theta(s):
    L = lanes(s)
    P = [L[0][x] ^ L[1][x] ^ L[2][x] for x in range(4)]
    E = [rotl(P[(x - 1) % 4], 5) ^ rotl(P[(x - 1) % 4], 14) for x in range(4)]
    return from_lanes([[L[y][x] ^ E[x] for x in range(4)] for y in range(3)])


def theta_inv(s):
    for _ in range(31):                     # theta has order 32
        s = theta(s)
    return s


def rho_west(s):
    L = lanes(s)
    return from_lanes([L[0], [L[1][(x - 1) % 4] for x in range(4)], [rotl(L[2][x], 11) for x in range(4)]])


def rho_west_inv(s):
    L = lanes(s)
    return from_lanes([L[0], [L[1][(x + 1) % 4] for x in range(4)], [rotl(L[2][x], 21) for x in range(4)]])


def rho_east(s):
    L = lanes(s)
    return from_lanes([L[0], [rotl(L[1][x], 1) for x in range(4)], [rotl(L[2][(x - 2) % 4], 8) for x in range(4)]])


def rho_east_inv(s):
    L = lanes(s)
    return from_lanes([L[0], [rotl(L[1][x], 31) for x in range(4)], [rotl(L[2][(x + 2) % 4], 24) for x in range(4)]])


def chi(s):
    L = lanes(s)
    return from_lanes([[L[y][x] ^ (~L[(y + 1) % 3][x] & M32 & L[(y + 2) % 3][x]) for x in range(4)] for y in range(3)])


def rnd(s, c):
    s = rho_west(theta(s)) ^ c
    return rho_east(chi(s))


def rnd_inv(s, c):
    s = chi(rho_east_inv(s)) ^ c
    return theta_inv(rho_west_inv(s))


def to_X(s):
    """S_m -> chi input of round m, without the constant"""
    return rho_west(theta(s))


def from_X(v):
    return theta_inv(rho_west_inv(v))


def to_T(s):
    """S_m -> chi output of round m-1"""
    return rho_east_inv(s)


def from_T(t):
    return rho_east(t)


# ------------------------------------------------------------------ columns and the bilinear part of chi
def col_of(i):
    """bit index -> column number x * 32 + z"""
    z, k = i % 32, i // 32
    return (k % 4) * 32 + z


def column_mask(s, c):
    """3-bit pattern (bit y) of state s in column c"""
    x, z = divmod(c, 32)
    return sum(((s >> idx(x, y, z)) & 1) << y for y in range(3))


def chi_bilinear(u, v):
    """B(u, v) = chi(a + u + v) + chi(a + u) + chi(a + v) + chi(a): independent of a (chi is quadratic).
    Bit y of a column: u_{y+1} v_{y+2} + u_{y+2} v_{y+1}."""
    U, V = lanes(u), lanes(v)
    out = [[(U[(y + 1) % 3][x] & V[(y + 2) % 3][x]) ^ (U[(y + 2) % 3][x] & V[(y + 1) % 3][x]) for x in range(4)]
           for y in range(3)]
    return from_lanes(out)


# ------------------------------------------------------------------ GF(2) linear algebra on ints
def reduce_basis(vecs):
    """echelon basis (dict pivot -> vector) of the span"""
    piv = {}
    for v in vecs:
        while v:
            h = v.bit_length() - 1
            if h in piv:
                v ^= piv[h]
            else:
                piv[h] = v
                break
    return piv


def rank(vecs):
    return len(reduce_basis(vecs))


def in_span(piv, v):
    while v:
        h = v.bit_length() - 1
        if h not in piv:
            return False
        v ^= piv[h]
    return True


def intersect(A, Bv):
    """basis of span(A) cap span(Bv) (Zassenhaus)"""
    n = B
    rows = [(a << n) | a for a in A] + [(b << n) for b in Bv]
    piv = reduce_basis(rows)
    out = []
    for h, v in piv.items():
        if h < n:                            # left half zero -> right half is in the intersection
            out.append(v & ((1 << n) - 1))
    return out


def rand_state(rng):
    return rng.getrandbits(B)


def selftest():
    """compare with the Xoodoo implementation of ../check.py (validated there on published test vectors)"""
    sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
    import check
    P = check.get_perm("Xoodoo")
    rng = random.Random(1)
    ok = True
    for _ in range(5):
        s = rng.getrandbits(B)
        c = RC[rng.randrange(12)]
        ok &= check.from_bits(P.round(check.to_bits(s, B), c)) == rnd(s, c)
        ok &= rnd_inv(rnd(s, c), c) == s
        ok &= check.from_bits(P.pre_lin(check.to_bits(s, B))) == to_X(s)
        ok &= check.from_bits(P.post_lin(check.to_bits(s, B))) == from_T(s)
        ok &= from_X(to_X(s)) == s and from_T(to_T(s)) == s
        a, u, v = (rng.getrandbits(B) for _ in range(3))
        ok &= chi(a ^ u ^ v) ^ chi(a ^ u) ^ chi(a ^ v) ^ chi(a) == chi_bilinear(u, v)
    return ok


if __name__ == "__main__":
    print("xlin self-test against ../check.py (round, inverse, linear maps, bilinear part of chi):", selftest())
