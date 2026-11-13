#!/usr/bin/env python3
"""Independent checks of the degree survey (data/degrees/per_polynomial.csv).

1. For n = 4 and n = 5, enumerate ALL rows of nonzero elements without pruning,
   test all 69 minors by Laplace expansion, and compare the exact minimum and
   the number of identity coefficients of the minimizers with the survey.
2. Compare the degree-eight rows of the survey with the census (fields.csv).

Usage: python3 code/degree_survey_check.py [data-directory]
"""
import csv
import itertools
import sys
from pathlib import Path

DATA = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).resolve().parents[1] / "data"


def make_mul(n, f):
    q = 1 << n

    def mul(a, b):
        r = 0
        while b:
            if b & 1:
                r ^= a
            b >>= 1
            a <<= 1
            if a & q:
                a ^= f
        return r
    return mul


def cost(n, f, u):
    q, w, v = 1 << n, 0, u
    for _ in range(n):
        w += bin(v).count("1")
        v <<= 1
        if v & q:
            v ^= f
    return w - n


def det(m, mul):
    if len(m) == 1:
        return m[0][0]
    r = 0
    for j in range(len(m)):
        r ^= mul(m[0][j], det([row[:j] + row[j + 1:] for row in m[1:]], mul))
    return r


def is_mds(u, mul):
    c = [[u[(j - i) % 4] for j in range(4)] for i in range(4)]
    for k in range(1, 5):
        for rows in itertools.combinations(range(4), k):
            for cols in itertools.combinations(range(4), k):
                if det([[c[i][j] for j in cols] for i in rows], mul) == 0:
                    return False
    return True


survey = {(int(r["n"]), int(r["polynomial"], 16)): r
          for r in csv.DictReader(open(DATA / "degrees" / "per_polynomial.csv"))}

for (n, f), r in sorted(survey.items()):
    if n > 5:
        continue
    mul = make_mul(n, f)
    c = [0] + [cost(n, f, u) for u in range(1, 1 << n)]
    best, ones = None, set()
    for u in itertools.product(range(1, 1 << n), repeat=4):
        s = c[u[0]] + c[u[1]] + c[u[2]] + c[u[3]]
        if best is not None and s > best:
            continue
        if is_mds(u, mul):
            if best is None or s < best:
                best, ones = s, set()
            ones.add(u.count(1))
    assert best == int(r["sigma_min"]) and ones == {2}, (n, hex(f), best, ones)
    print(f"n={n} f={f:#x}: unpruned minimum {best}, all minimizers have two identity coefficients")

census = {r["polynomial"]: r for r in csv.DictReader(open(DATA / "census" / "fields.csv"))}
rows8 = [r for (n, _), r in survey.items() if n == 8]
assert len(rows8) == len(census) == 30
for r in rows8:
    g = census[r["polynomial"]]
    assert (g["sigma_min"], g["c_two"], g["c_star"], g["L_f"]) == (r["sigma_min"], r["c2"], r["cstar"], r["L"]), r
print("n=8: survey agrees with the census in all 30 bases")
