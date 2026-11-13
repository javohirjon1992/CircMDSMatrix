#!/usr/bin/env python3
"""Check of the 4x4 Toeplitz MDS matrix of Sarkar and Syed (ToSC 2016) over
x^8+x^7+x^6+x+1 (0x1C3): MDS property and direct XOR count (27 + 96 = 123).
This matrix is not circulant; it is used only to delimit the circulant class."""
import itertools

F = 0x1C3


def mul(a, b):
    r = 0
    while b:
        if b & 1:
            r ^= a
        b >>= 1
        a <<= 1
        if a & 0x100:
            a ^= F
    return r


def cost(u):
    w, v = 0, u
    for _ in range(8):
        w += bin(v).count("1")
        v <<= 1
        if v & 0x100:
            v ^= F
    return w - 8


def det(m):
    if len(m) == 1:
        return m[0][0]
    r = 0
    for j in range(len(m)):
        r ^= mul(m[0][j], det([row[:j] + row[j + 1:] for row in m[1:]]))
    return r


al = 0x02
ai = next(b for b in range(1, 256) if mul(al, b) == 1)
ai2 = mul(ai, ai)
T = [[1, 1, al, ai],
     [ai2, 1, 1, al],
     [1, ai2, 1, 1],
     [ai, 1, ai2, 1]]
mds = all(det([[T[i][j] for j in cols] for i in rows])
          for k in range(1, 5)
          for rows in itertools.combinations(range(4), k)
          for cols in itertools.combinations(range(4), k))
coef = sum(cost(x) for row in T for x in row)
print(f"alpha^-1={ai:#04x} alpha^-2={ai2:#04x} MDS={mds} coefficient cost={coef} direct XOR={coef + 96}")
assert mds and coef == 27
