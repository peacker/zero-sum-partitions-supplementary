#!/usr/bin/env python3
"""
verify.py - run all checks of the supplementary data with one command and print a summary.

Usage
  python3 verify.py          about one minute: the six programs below
  python3 verify.py --all    also the real sums of 2^21 to 2^28 points per coset (about 10 minutes more)

Programs
  check.py                 validates the permutations on official test vectors, checks every cell file exactly
                           (dimensions, containments, the conditions of the propositions, the certificates of the
                           weighted round) and the facts that belong to no single file (degree bounds, generic splits)
  check.py --negative      altered copies of some cells must fail
  weighted_round.py        nu and the best score W* of every weighted round, by matroid intersection from scratch
  algorithm1.py --sums     Algorithm 1 step by step, and real sums over small cells that it builds
  realsums.py --small      runs the permutations on every point of small cells and controls
  search/masks_check.py    recomputes the 78-bit structure of Xoodoo from its masks

The full output of every program is written to out/ (our own runs are in logs/). The summary lists every value of
the paper that has a cell file, with the place where the paper prints it.
"""
import glob
import json
import os
import re
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "out")
STEPS = [
    ("check", ["check.py"], ""),
    ("check_negative", ["check.py", "--negative"], ""),
    ("weighted_round", ["weighted_round.py"], ""),
    ("algorithm1", ["algorithm1.py", "--sums"], ""),
    ("realsums_small", ["realsums.py", "--small"], ""),
    ("search_masks_check", ["masks_check.py"], "search"),
]
LARGE = [
    ("realsums_medium", ["realsums.py", "--medium"], ""),
    ("realsums_large", ["realsums.py", "--large"], ""),
]
GROUPS = [("K1600", "Keccak-f[1600]"), ("K800", "Keccak-f[800]"), ("ASCON", "Ascon-p"), ("XOODOO", "Xoodoo"),
          ("GASTON", "Gaston")]


def run(name, cmd, sub):
    os.makedirs(OUT, exist_ok=True)
    t0 = time.time()
    p = subprocess.run([sys.executable] + cmd, cwd=os.path.join(HERE, sub), capture_output=True, text=True)
    text = p.stdout + p.stderr
    with open(os.path.join(OUT, name + ".out"), "w") as f:
        f.write(text)
    lines = [l.strip() for l in text.splitlines() if l.strip()]
    summary = [l for l in lines if l.startswith("cell files:")] or lines[-1:]
    print(f"{'PASS' if p.returncode == 0 else 'FAIL'}  {' '.join(cmd):28s} {time.time() - t0:6.1f} s   "
          f"{summary[0][:70] if summary else ''}", flush=True)
    return p.returncode == 0, text


def rounds_key(fid):
    m = re.match(r"[A-Z0-9]+-(\d+)R", fid)
    return (int(m.group(1)) if m else 99, fid)


def main(argv):
    print("verify.py: every check of the supplementary data (outputs in out/)\n")
    steps = STEPS + (LARGE if "--all" in argv else [])
    results = {name: run(name, cmd, sub) for name, cmd, sub in steps}
    status = {m[1]: m[0] for m in re.findall(r"^(PASS|FAIL) ([\w-]+):", results["check"][1], re.M)}
    wstar = {m[1]: m[0] for m in re.findall(r"^(PASS|FAIL) ([\w-]+): forward space", results["weighted_round"][1], re.M)}

    print("\nValues of the paper, each checked by check.py from its cell file (W*: also recomputed by weighted_round.py)")
    files = sorted(glob.glob(os.path.join(HERE, "cells", "*.json")))
    cells = [json.load(open(p)) for p in files]
    shown = bad = 0
    for prefix, title in GROUPS:
        group = sorted((d for d in cells if d["id"].split("-")[0] == prefix
                        and not d["paper"]["where"].startswith("not a value")), key=lambda d: rounds_key(d["id"]))
        print(f"\n  {title}")
        for d in group:
            st = status.get(d["id"], "MISSING")
            if d["id"] in wstar:
                st = st if wstar[d["id"]] == "PASS" else "FAIL"
            shown += 1
            bad += st != "PASS"
            v = d["paper"]["value"]
            size = f"2^{v}" if d["kind"] != "St" else f"{v} bits"
            print(f"    {st}  {size:>7s}  {d['id']:31s} {d['paper']['where'][:80]}"
                  + (" ..." if len(d['paper']['where']) > 80 else "") + ("  [W*]" if d["id"] in wstar else ""))
    others = len(cells) - shown
    print(f"\n  {shown} values of the paper: {shown - bad} PASS, {bad} not PASS. The other {others} files are tests of "
          "the mechanisms (also checked).")
    ok = all(r[0] for r in results.values()) and bad == 0
    print(f"\n{'PASS' if ok else 'FAIL'}  verify.py: "
          + ("all checks passed" if ok else "see out/ for the failing program"))
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
