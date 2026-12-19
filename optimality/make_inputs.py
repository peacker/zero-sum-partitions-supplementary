#!/usr/bin/env python3
"""
make_inputs.py - writes the input files of the three C programs of this folder, from the permutations of ../check.py
(which validates them on official test vectors).

  inputs/ascon_Linv.txt    320 lines, line 64*r + z = L^-1 e_(r,z) of Ascon-p as 5 hexadecimal words, word 0 first
  inputs/gaston_Linv.txt   the same for Gaston
  inputs/ascon_tinv.txt    the 5 words t_i = word i of L^-1 e_(i,0) of Ascon-p (L acts on each word separately)

L is the linear map from the S-box output T_m to the S-box input X_m, as in the paper. The script also checks that L
and L^-1 are inverse to each other and that both commute with the rotation of all five words by the same amount, which
the programs use to take the first column of F as column 0.

Usage: python3 make_inputs.py
"""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, ".."))
from check import get_perm  # noqa: E402

M64 = (1 << 64) - 1


def words(v):
    return [(v >> (64 * i)) & M64 for i in range(5)]


def rot_all(v, r):
    """rotate each of the five words left by r"""
    return sum((((w << r) | (w >> (64 - r))) & M64) << (64 * i) for i, w in enumerate(words(v)))


def linv_lines(perm):
    ok = True
    lines = []
    for p in range(320):
        e = 1 << p
        u = perm.Linv(e)
        ok &= perm.L(u) == e
        for r in (1, 7, 31):
            ok &= perm.Linv(rot_all(e, r)) == rot_all(u, r)
        lines.append(" ".join("%016x" % w for w in words(u)))
    return lines, ok


def main():
    os.makedirs(os.path.join(HERE, "inputs"), exist_ok=True)
    allok = True
    for name, fn in (("Ascon-p", "ascon_Linv.txt"), ("Gaston", "gaston_Linv.txt")):
        lines, ok = linv_lines(get_perm(name))
        with open(os.path.join(HERE, "inputs", fn), "w") as f:
            f.write("\n".join(lines) + "\n")
        print(f"{'ok  ' if ok else 'FAIL'} inputs/{fn}: L^-1 of {name} on the 320 unit vectors; L L^-1 = id and "
              f"L^-1 commutes with the rotation of all words: {ok}")
        allok &= ok
    asc = get_perm("Ascon-p")
    t = [words(asc.Linv(1 << (64 * i)))[i] for i in range(5)]
    single_word = all(words(asc.Linv(1 << (64 * i)))[j] == 0 for i in range(5) for j in range(5) if j != i)
    with open(os.path.join(HERE, "inputs", "ascon_tinv.txt"), "w") as f:
        f.write(" ".join("%016x" % w for w in t) + "\n")
    print(f"{'ok  ' if single_word else 'FAIL'} inputs/ascon_tinv.txt: t_i = word i of L^-1 e_(i,0) of Ascon-p "
          f"(L^-1 keeps each word in place: {single_word})")
    allok &= single_word
    print("PASS make_inputs.py" if allok else "FAIL make_inputs.py")
    return 0 if allok else 1


if __name__ == "__main__":
    sys.exit(main())
