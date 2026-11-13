#!/usr/bin/env python3
"""Symbolic 69-minor certificate for circ(1,1,a,b) over F2[a,b].

Independent of the original scripts.  Determinants are computed by sympy's
Berkowitz algorithm and reduced modulo 2; each minor is factored over GF(2).
Also checks:
  * the adjugate of circ(1,1,a,b) is circulant (explains the 4x4 = 16 minors
    collapsing to four forms Q1..Q4, each with multiplicity four);
  * orbit structure of the 36 two-by-two minors under the simultaneous
    cyclic shift (i,j) -> (i+1,j+1);
  * the transpose symmetry a <-> b, which maps Q1 <-> Q3 and Q2 <-> Q4.
Outputs results/minors_69.csv and results/minors_summary.json.
"""
import csv
import itertools
import json
import sys
from collections import Counter, defaultdict
from pathlib import Path

import sympy as sp

OUT = Path(sys.argv[1] if len(sys.argv) > 1 else "results")
OUT.mkdir(parents=True, exist_ok=True)

a, b = sp.symbols("a b")
GF2 = sp.GF(2)


def circ(row):
    m = len(row)
    return sp.Matrix(m, m, lambda i, j: row[(j - i) % m])


def red(expr):
    return sp.Poly(sp.expand(expr), a, b, modulus=2)


# sympy cannot factor multivariate polynomials over GF(2); total degrees here
# are at most four, so exhaustive trial division by every polynomial of total
# degree <= 2 yields the complete factorisation into irreducibles.
_MONOS = [a**i * b**j for i in range(3) for j in range(3) if i + j <= 2]
_TRIAL = []
for mask in range(1, 1 << len(_MONOS)):
    t = red(sum(m for k, m in enumerate(_MONOS) if mask >> k & 1))
    if t.total_degree() >= 1:
        _TRIAL.append(t)
_TRIAL.sort(key=lambda t: (t.total_degree(), len(t.terms())))


def gf2_factor(p):
    """Return list of (irreducible factor, exponent) over GF(2)[a,b]."""
    out = Counter()
    p = red(p.as_expr())
    changed = True
    while p.total_degree() >= 1 and changed:
        changed = False
        for t in _TRIAL:
            if t.total_degree() > p.total_degree():
                break
            q, r = sp.div(p, t)
            if r.is_zero:
                out[sp.sstr(t.as_expr())] += 1
                p = red(q.as_expr())
                changed = True
                break
    if p.total_degree() >= 1:
        out[sp.sstr(p.as_expr())] += 1
    return list(out.items())


A = circ([1, 1, a, b])
Q = {
    "Q1": red(a**2 + a*b**2 + a + 1),
    "Q2": red(a**2 + b**3 + b + 1),
    "Q3": red(a**2*b + b**2 + b + 1),
    "Q4": red(a**3 + a + b**2 + 1),
}

rows = []
for k in range(1, 5):
    for rr in itertools.combinations(range(4), k):
        for cc in itertools.combinations(range(4), k):
            sub = A.extract(list(rr), list(cc))
            p = red(sub.det(method="berkowitz"))
            fac = gf2_factor(p)
            fac_str = " * ".join(
                f"({f})" + (f"^{e}" if e > 1 else "") for f, e in fac
            ) or "1"
            name = next((n for n, q in Q.items() if q == p), "")
            rows.append(dict(order=k, rows="".join(map(str, rr)),
                             cols="".join(map(str, cc)),
                             minor=sp.sstr(p.as_expr()), factorization=fac_str,
                             named=name))

assert len(rows) == 69
counts = Counter(r["order"] for r in rows)
assert counts == {1: 16, 2: 36, 3: 16, 4: 1}, counts

# Distinct forms and multiplicities per order.
forms = {k: Counter(r["minor"] for r in rows if r["order"] == k) for k in range(1, 5)}

# Determinant.
det = red(A.det(method="berkowitz"))
assert det == red((a + b)**4) == red(a**4 + b**4)

# Third-order minors: four copies of each Q_i.
third = Counter(r["named"] for r in rows if r["order"] == 3)
assert third == {"Q1": 4, "Q2": 4, "Q3": 4, "Q4": 4}, third

# Adjugate is circulant: cofactor (i,j) depends only on (j - i) mod 4.
cof = {}
for i in range(4):
    for j in range(4):
        rr = [r for r in range(4) if r != i]
        cc = [c for c in range(4) if c != j]
        cof[(i, j)] = red(A.extract(rr, cc).det(method="berkowitz"))
offset_form = {}
for (i, j), p in cof.items():
    d = (j - i) % 4
    if d in offset_form:
        assert offset_form[d] == p
    else:
        offset_form[d] = p
offset_names = {d: next(n for n, q in Q.items() if q == p) for d, p in offset_form.items()}

# Orbits of 2x2 minors under the simultaneous cyclic shift.
orbits = []
seen = set()
for rr in itertools.combinations(range(4), 2):
    for cc in itertools.combinations(range(4), 2):
        key = (rr, cc)
        if key in seen:
            continue
        orb = []
        for s in range(4):
            r2 = tuple(sorted((x + s) % 4 for x in rr))
            c2 = tuple(sorted((x + s) % 4 for x in cc))
            if (r2, c2) not in orb:
                orb.append((r2, c2))
        seen.update(orb)
        p = red(A.extract(list(rr), list(cc)).det())
        # All members of an orbit must give the same minor.
        for r2, c2 in orb:
            assert red(A.extract(list(r2), list(c2)).det()) == p
        orbits.append(dict(representative=[list(rr), list(cc)], size=len(orb),
                           minor=sp.sstr(p.as_expr())))
assert sum(o["size"] for o in orbits) == 36

# Transpose symmetry a <-> b.
swap = {a: b, b: a}
sym = {n: next(m for m, q2 in Q.items() if q2 == red(q.as_expr().subs(swap, simultaneous=True)))
       for n, q in Q.items()}
assert sym == {"Q1": "Q3", "Q3": "Q1", "Q2": "Q4", "Q4": "Q2"}, sym

# Irreducibility of Q_i over GF(2)[a,b].
irr = {n: len(gf2_factor(q)) == 1 and gf2_factor(q)[0][1] == 1 for n, q in Q.items()}

with (OUT / "minors_69.csv").open("w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
    w.writeheader()
    w.writerows(rows)

summary = dict(
    total_minors=69,
    by_order={str(k): v for k, v in counts.items()},
    distinct_forms={str(k): dict(v) for k, v in forms.items()},
    determinant=sp.sstr(det.as_expr()),
    adjugate_offset_to_Q={str(d): n for d, n in sorted(offset_names.items())},
    two_by_two_orbits=orbits,
    transpose_symmetry=sym,
    Q_irreducible_over_GF2=irr,
)
(OUT / "minors_summary.json").write_text(json.dumps(summary, indent=2))
print(json.dumps({k: summary[k] for k in ("by_order", "distinct_forms", "determinant",
                                          "adjugate_offset_to_Q", "transpose_symmetry",
                                          "Q_irreducible_over_GF2")}, indent=1))
for o in orbits:
    print(o)
