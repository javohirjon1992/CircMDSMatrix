#!/usr/bin/env python3
"""Binary expansions of 4x4 field matrices and an SLP verifier.

Conventions (used consistently by every tool in this package):
  input bit index  k = 8*j + t   (word j, bit t of the polynomial-basis encoding)
  output bit index r = 8*i + s
  row r of the 32x32 binary matrix has bit k set iff bit s of A[i][j]*x^t is 1,
  i.e. y = A x with column vectors of words.

The verifier accepts three SLP dialects and checks the program on all 32 unit
vectors (sufficient for a linear map), counting two-input XOR instructions and
computing the logical depth from the actual dependencies.
"""
import json
import re
import sys
from pathlib import Path

SELECTED = {
    # name: (polynomial, family, first row)
    "AES": (0x11B, "circulant", [0x02, 0x03, 0x01, 0x01]),
    "YM-C4": (0x14D, "circulant", [0x01, 0x01, 0x02, 0xA4]),
    "YM-C4d": (0x187, "circulant", [0x01, 0x01, 0x04, 0xC3]),
    "LS16": (0x1C3, "circulant", [0x01, 0x01, 0x02, 0x91]),
    "YM-C4s": (0x1C3, "circulant", [0x01, 0x02, 0x02, 0x03]),
    "HAD-I": (0x165, "hadamard", [0x01, 0x02, 0xB2, 0xB0]),
}


def gmul(a, b, f):
    r = 0
    while b:
        if b & 1:
            r ^= a
        b >>= 1
        a <<= 1
        if a & 0x100:
            a ^= f
    return r


def ginv(a, f):
    for b in range(1, 256):
        if gmul(a, b, f) == 1:
            return b
    raise ZeroDivisionError


def build(family, row):
    m = len(row)
    if family == "circulant":
        return [[row[(j - i) % m] for j in range(m)] for i in range(m)]
    if family == "hadamard":
        return [[row[i ^ j] for j in range(m)] for i in range(m)]
    raise ValueError(family)


def mat_inverse(A, f):
    m = len(A)
    M = [list(r) + [int(i == j) for j in range(m)] for i, r in enumerate(A)]
    for c in range(m):
        p = next(i for i in range(c, m) if M[i][c])
        M[c], M[p] = M[p], M[c]
        iv = ginv(M[c][c], f)
        M[c] = [gmul(iv, v, f) for v in M[c]]
        for r in range(m):
            if r != c and M[r][c]:
                fac = M[r][c]
                M[r] = [v ^ gmul(fac, w, f) for v, w in zip(M[r], M[c])]
    return [r[m:] for r in M]


def binary_rows(A, f):
    """List of 32 row masks (int, bit k = input k)."""
    m = len(A)
    rows = [0] * (8 * m)
    for i in range(m):
        for j in range(m):
            for t in range(8):
                col = gmul(A[i][j], 1 << t, f)
                for s in range(8):
                    if col >> s & 1:
                        rows[8 * i + s] |= 1 << (8 * j + t)
    return rows


def direct_xor(rows):
    return sum(bin(r).count("1") - 1 for r in rows)


def write_bp_format(rows, path, n=32):
    with open(path, "w") as fh:
        fh.write(f"1\n{len(rows)} {n}\n")
        for r in rows:
            fh.write(" ".join(str(r >> k & 1) for k in range(n)) + "\n")


# ---------------------------------------------------------------- verifier
def verify_program(instrs, outputs, rows, n=32):
    """instrs: list of (dst, src1, src2) symbolic names; inputs are 'x<k>'.
    outputs: dict output index -> signal name.  Returns (xor_count, depth)."""
    val = {f"x{k}": 1 << k for k in range(n)}
    dep = {f"x{k}": 0 for k in range(n)}
    for dst, a, b in instrs:
        if a not in val or b not in val:
            raise ValueError(f"undefined operand in {dst} = {a} + {b}")
        val[dst] = val[a] ^ val[b]
        dep[dst] = 1 + max(dep[a], dep[b])
    for r, sig in outputs.items():
        if val[sig] != rows[r]:
            raise AssertionError(f"output {r} wrong")
    assert sorted(outputs) == list(range(len(rows)))
    return len(instrs), max(dep[s] for s in outputs.values())


def parse_kranz(text, rows):
    """Lines 'name = a + b'; outputs are names 'y<r>' (Boyar-Peralta style)."""
    instrs, outputs = [], {}
    for line in text.splitlines():
        line = line.strip()
        m = re.match(r"^(\w+)\s*=\s*(\w+)\s*\+\s*(\w+)", line)
        if not m:
            continue
        instrs.append(m.groups())
        y = re.match(r"^y(\d+)$", m.group(1))
        if y:
            outputs[int(y.group(1))] = m.group(1)
    # Targets that are single inputs (weight-1 rows) need no gate.
    for r, mask in enumerate(rows):
        if r not in outputs and bin(mask).count("1") == 1:
            outputs[r] = f"x{mask.bit_length() - 1}"
    return instrs, outputs


def parse_xiang(text, rows):
    """In-place program 'x[i] = x[i] ^ x[j]   y[k]' (Xiang et al. 2020).
    Converted to SSA form; the final value of each register is matched to rows."""
    cur = {k: f"x{k}" for k in range(32)}
    instrs, cnt = [], 0
    for line in text.splitlines():
        m = re.match(r"^x\[\s*(\d+)\s*\]\s*=\s*x\[\s*(\d+)\s*\]\s*\^\s*x\[\s*(\d+)\s*\]", line.strip())
        if not m:
            continue
        d, a, b = map(int, m.groups())
        name = f"g{cnt}"
        cnt += 1
        instrs.append((name, cur[a], cur[b]))
        cur[d] = name
    # map outputs by value
    val = {f"x{k}": 1 << k for k in range(32)}
    for dst, a, b in instrs:
        val[dst] = val[a] ^ val[b]
    by_val = {}
    for name, v in val.items():
        by_val.setdefault(v, name)
    outputs = {r: by_val[mask] for r, mask in enumerate(rows)}
    return instrs, outputs


def parse_json(obj):
    """Original manuscript format: internal_gates [dst,a,b] with integer node ids
    (0..31 inputs) and output_operands lists combined by balanced trees."""
    instrs = []
    nm = lambda i: f"x{i}" if i < 32 else f"t{i}"
    depth = {f"x{k}": 0 for k in range(32)}
    for d, a, b in obj["internal_gates"]:
        instrs.append((nm(d), nm(a), nm(b)))
        depth[nm(d)] = 1 + max(depth[nm(a)], depth[nm(b)])
    outputs = {}
    cnt = 0
    for r, ops in enumerate(obj["output_operands"]):
        q = sorted((depth[nm(i)], nm(i)) for i in ops)
        while len(q) > 1:
            (d1, s1), (d2, s2) = q[0], q[1]
            q = q[2:]
            name = f"o{r}_{cnt}"
            cnt += 1
            instrs.append((name, s1, s2))
            depth[name] = 1 + max(d1, d2)
            q.append((depth[name], name))
            q.sort()
        outputs[r] = q[0][1]
    return instrs, outputs


def parse_verilog(text):
    instrs, outputs = [], {}
    sig = lambda s: (f"x{s[2:-1]}" if s.startswith("x[") else s)
    for line in text.splitlines():
        m = re.match(r"\s*wire\s+(\w+)\s*=\s*([\w\[\]]+)\s*\^\s*([\w\[\]]+)\s*;", line)
        if m:
            instrs.append((m.group(1), sig(m.group(2)), sig(m.group(3))))
            continue
        m = re.match(r"\s*assign\s+y\[(\d+)\]\s*=\s*([\w\[\]]+)\s*;", line)
        if m:
            outputs[int(m.group(1))] = sig(m.group(2))
    return instrs, outputs


if __name__ == "__main__":
    out = Path(sys.argv[1] if len(sys.argv) > 1 else "results/matrices")
    out.mkdir(parents=True, exist_ok=True)
    summary = {}
    for name, (f, fam, row) in SELECTED.items():
        A = build(fam, row)
        Ai = mat_inverse(A, f)
        rows = binary_rows(A, f)
        irows = binary_rows(Ai, f)
        write_bp_format(rows, out / f"{name}.txt")
        write_bp_format(irows, out / f"{name}_inv.txt")
        summary[name] = dict(polynomial=f"0x{f:03X}", family=fam,
                             first_row=" ".join(f"{v:02X}" for v in row),
                             inverse=[" ".join(f"{v:02X}" for v in r) for r in Ai],
                             direct_xor=direct_xor(rows), inverse_direct_xor=direct_xor(irows),
                             max_row_weight=max(bin(r).count("1") for r in rows),
                             rows=[f"{r:08X}" for r in rows], inv_rows=[f"{r:08X}" for r in irows])
        print(name, summary[name]["direct_xor"], summary[name]["inverse_direct_xor"],
              summary[name]["inverse"])
    (out / "selected_matrices.json").write_text(json.dumps(summary, indent=1))
