#!/usr/bin/env python3
"""Related differentials of the selected 4x4 linear layers.

A nonzero pair (x, y = A x) over GF(2^8)^4 is a related differential if, for
every coordinate i, x_i = 0 or y_i = 0 or x_i = y_i.  For each of the 3^4
coordinate patterns the condition is a homogeneous linear system B x = 0 whose
rows are e_i, A_i or A_i + e_i.  The set of related differentials is the union
of the kernels minus {0}; it is enumerated exactly (each kernel is computed by
Gaussian elimination and expanded).
"""
import itertools
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
from linmap import SELECTED, build, gmul, ginv  # noqa


def kernel(B, f):
    """Basis of {x : B x = 0} over GF(2^8)."""
    m = [list(r) for r in B]
    n = 4
    piv_cols, r = [], 0
    for c in range(n):
        p = next((i for i in range(r, len(m)) if m[i][c]), None)
        if p is None:
            continue
        m[r], m[p] = m[p], m[r]
        iv = ginv(m[r][c], f)
        m[r] = [gmul(iv, v, f) for v in m[r]]
        for i in range(len(m)):
            if i != r and m[i][c]:
                fac = m[i][c]
                m[i] = [v ^ gmul(fac, w, f) for v, w in zip(m[i], m[r])]
        piv_cols.append(c)
        r += 1
    free = [c for c in range(n) if c not in piv_cols]
    basis = []
    for fc in free:
        x = [0] * n
        x[fc] = 1
        for i, pc in enumerate(piv_cols):
            x[pc] = m[i][fc]          # characteristic two: -v = v
        basis.append(tuple(x))
    return basis


def span(basis, f):
    pts = {(0, 0, 0, 0)}
    for b in basis:
        new = set()
        for p in pts:
            for c in range(256):
                new.add(tuple(pi ^ gmul(c, bi, f) for pi, bi in zip(p, b)))
        pts = new
    return pts


out = {}
for name, (f, fam, row) in SELECTED.items():
    A = build(fam, row)
    found = set()
    patterns_nontrivial = 0
    for pat in itertools.product(range(3), repeat=4):
        B = []
        for i, t in enumerate(pat):
            e = [int(j == i) for j in range(4)]
            if t == 0:
                B.append(e)
            elif t == 1:
                B.append(list(A[i]))
            else:
                B.append([a ^ b for a, b in zip(A[i], e)])
        K = kernel(B, f)
        if K:
            patterns_nontrivial += 1
            found |= span(K, f)
    found.discard((0, 0, 0, 0))
    # double-check every element directly
    for x in found:
        y = [0] * 4
        for i in range(4):
            for j in range(4):
                y[i] ^= gmul(A[i][j], x[j], f)
        assert all(xi == 0 or yi == 0 or xi == yi for xi, yi in zip(x, y))
    ex = min(found, key=lambda v: (sum(1 for t in v if t), v)) if found else None
    out[name] = dict(polynomial=f"0x{f:03X}", family=fam,
                     related_differentials=len(found),
                     patterns_with_solutions=patterns_nontrivial,
                     example=" ".join(f"{v:02X}" for v in ex) if ex else None)
    print(name, out[name])
Path(sys.argv[1]).write_text(json.dumps(out, indent=1))
