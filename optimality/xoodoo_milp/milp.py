#!/usr/bin/env python3
"""
milp.py - the pairs model of Section 7.2 (Table 3, Xoodoo, 64 free bits) as a packing MILP.

NEEDS GUROBI: the Python package gurobipy and a Gurobi license (free academic licenses exist). It is the only program
of the supplementary data that needs anything beyond Python 3.

Model. Atoms are footprints of one free variable placed at S, the input of round 1:
  * a single bit of S, or
  * two bits of the same column of S with equal values (the column parity does not change, so theta adds nothing).
For each atom we compute the columns it touches at T = rho_east^-1(S) (after chi of round 0) and at the chi input of
round 1 (after theta and rho_west). With independent variables, chi of round 1 is affine if no column receives bits of
two different atoms, and chi^-1 of round 0 is affine if no column of T receives bits of two different atoms (Lemma 13:
on a 3-bit column all varying bits must carry the same linear form). The MILP maximises the number of atoms.
With the argument sym, atoms must be invariant under z -> z + 16.

Before solving, the footprints are checked against the validated Xoodoo of ../../check.py on all 384 unit vectors.

Usage: python3 milp.py [time_limit_seconds (default 600)] [sym]
Expected last line: atoms chosen: 64 (optimal; bound 64.0), for both variants. The chosen atoms are written to
results/milp.json (results/milp_sym.json), and the model to results/milp.lp (results/milp_sym.lp) for other solvers.
"""
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
NC, B = 128, 384


# ---------------------------------------------------------------- Xoodoo on lists of 384 bits (bit z + 32(x + 4y))
def idx(x, y, z):
    return z + 32 * (x + 4 * y)


def shift_bits(bits, y, t, v):
    """plane y of a bit list, shifted: new (x, z) = old (x - t, z - v)"""
    return [bits[idx((x - t) % 4, y, (z - v) % 32)] for x in range(4) for z in range(32)]


def set_plane(bits, y, plane):
    for x in range(4):
        for z in range(32):
            bits[idx(x, y, z)] = plane[x * 32 + z]


def linear_bits(A):
    """theta then rho_west (the linear part before iota and chi)"""
    A = list(A)
    P = [A[idx(x, 0, z)] ^ A[idx(x, 1, z)] ^ A[idx(x, 2, z)] for x in range(4) for z in range(32)]
    E = [P[((x - 1) % 4) * 32 + (z - 5) % 32] ^ P[((x - 1) % 4) * 32 + (z - 14) % 32] for x in range(4) for z in range(32)]
    for y in range(3):
        for x in range(4):
            for z in range(32):
                A[idx(x, y, z)] ^= E[x * 32 + z]
    set_plane(A, 1, shift_bits(A, 1, 1, 0))
    set_plane(A, 2, shift_bits(A, 2, 0, 11))
    return A


def rho_east_inv_bits(A):
    A = list(A)
    set_plane(A, 1, shift_bits(A, 1, 0, -1))
    set_plane(A, 2, shift_bits(A, 2, -2, -8))
    return A


def to_int(bits):
    return sum(b << i for i, b in enumerate(bits))


def self_check():
    """linear_bits(S) = L(rho_east^-1(S)) with L = rho_west o theta o rho_east of check.py, on all unit vectors"""
    sys.path.insert(0, os.path.join(HERE, "..", ".."))
    from check import get_perm
    xoo = get_perm("Xoodoo")
    for p in range(B):
        S = [0] * B
        S[p] = 1
        if xoo.L(to_int(rho_east_inv_bits(S))) != to_int(linear_bits(S)):
            return False
    return True


def column_of(p):
    z, k = p % 32, p // 32
    return (k % 4) * 32 + z


def footprint(S_bits):
    """columns hit at T and at the chi input of round 1 by the atom with these S bits"""
    S = [0] * B
    for p in S_bits:
        S[p] = 1
    T, H = rho_east_inv_bits(S), linear_bits(S)
    return {column_of(p) for p in range(B) if T[p]}, {column_of(p) for p in range(B) if H[p]}


def main(argv):
    time_limit = float(argv[0]) if argv and argv[0] != "sym" else 600
    symmetric = "sym" in argv
    ok = self_check()
    print(f"{'ok  ' if ok else 'FAIL'} footprints agree with the Xoodoo of check.py on all {B} unit vectors")
    if not ok:
        return 1
    atoms = [[p] for p in range(B)]
    for c in range(NC):
        x, z = divmod(c, 32)
        bits = [idx(x, y, z) for y in range(3)]
        atoms += [[bits[i], bits[j]] for i in range(3) for j in range(i + 1, 3)]
    foot = [footprint(a) for a in atoms]
    try:
        import gurobipy as gp
        from gurobipy import GRB
    except ImportError:
        print("this program needs gurobipy and a Gurobi license (see the docstring)")
        return 2
    env = gp.Env(empty=True)
    env.setParam("OutputFlag", 0)                    # no solver or license output
    env.start()
    m = gp.Model("xoodoo_pairs", env=env)
    m.Params.TimeLimit = time_limit
    xv = m.addVars(len(atoms), vtype=GRB.BINARY)
    for c in range(NC):
        m.addConstr(gp.quicksum(xv[a] for a in range(len(atoms)) if c in foot[a][0]) <= 1)
        m.addConstr(gp.quicksum(xv[a] for a in range(len(atoms)) if c in foot[a][1]) <= 1)
    if symmetric:
        index = {tuple(sorted(a)): k for k, a in enumerate(atoms)}

        def tau_bit(p):
            return p - p % 32 + (p % 32 + 16) % 32
        for k, a in enumerate(atoms):
            m.addConstr(xv[k] == xv[index[tuple(sorted(tau_bit(p) for p in a))]])
    m.setObjective(gp.quicksum(xv[a] for a in range(len(atoms))), GRB.MAXIMIZE)
    name = "milp_sym" if symmetric else "milp"
    os.makedirs(os.path.join(HERE, "results"), exist_ok=True)
    m.write(os.path.join(HERE, "results", name + ".lp"))
    m.optimize()
    chosen = [atoms[a] for a in range(len(atoms)) if xv[a].X > 0.5]
    status = {GRB.OPTIMAL: "optimal", GRB.TIME_LIMIT: "time limit"}.get(m.Status, m.Status)
    print(f"model: {len(atoms)} binary variables ({B} single bits, {3 * NC} pairs), {m.NumConstrs} constraints"
          f"{', atoms invariant under z -> z + 16' if symmetric else ''}")
    print(f"atoms chosen: {len(chosen)} ({status}; bound {m.ObjBound:.1f})")
    with open(os.path.join(HERE, "results", name + ".json"), "w") as f:
        json.dump({"atoms": chosen, "status": str(status), "bound": m.ObjBound}, f)
    return 0 if status == "optimal" else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
