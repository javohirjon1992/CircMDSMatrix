#!/usr/bin/env python3
"""Generate combinational Verilog for the selected diffusion matrices and
self-checking Icarus Verilog testbenches.

Designs per matrix M (32-bit input x, 32-bit output y):
  M_fwd_eq    y = A x, written as 32 XOR equations of input bits (no sharing)
  M_inv_eq    y = A^{-1} x
  M_bidir_eq  y = dec ? A^{-1} x : A x   (one module, mode input 'dec')
  M_fwd_slp   structural netlist of a supplied two-input XOR SLP (optional)
Bit convention: x[8*j+t] is bit t of input word j (see linmap.py).
"""
import json
import random
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
from linmap import SELECTED, build, mat_inverse, binary_rows, parse_kranz, verify_program  # noqa

OUT = Path(sys.argv[1] if len(sys.argv) > 1 else "rtl")
SLPDIR = Path(sys.argv[2]) if len(sys.argv) > 2 else None
OUT.mkdir(parents=True, exist_ok=True)


def ident(name):
    return name.lower().replace("-", "_")


def eq_terms(mask):
    return " ^ ".join(f"x[{k}]" for k in range(32) if mask >> k & 1)


def module_eq(mod, rows):
    lines = [f"module {mod}(input wire [31:0] x, output wire [31:0] y);"]
    for r, m in enumerate(rows):
        lines.append(f"  assign y[{r}] = {eq_terms(m)};")
    lines.append("endmodule\n")
    return "\n".join(lines)


def module_bidir(mod, rows, irows):
    lines = [f"module {mod}(input wire dec, input wire [31:0] x, output wire [31:0] y);",
             "  wire [31:0] f, g;"]
    for r, m in enumerate(rows):
        lines.append(f"  assign f[{r}] = {eq_terms(m)};")
    for r, m in enumerate(irows):
        lines.append(f"  assign g[{r}] = {eq_terms(m)};")
    lines.append("  assign y = dec ? g : f;")
    lines.append("endmodule\n")
    return "\n".join(lines)


def module_slp(mod, instrs, outputs):
    sig = lambda s: f"x[{s[1:]}]" if s.startswith("x") else s
    lines = [f"module {mod}(input wire [31:0] x, output wire [31:0] y);"]
    for d, a, b in instrs:
        lines.append(f"  wire {d} = {sig(a)} ^ {sig(b)};")
    for r in range(32):
        lines.append(f"  assign y[{r}] = {sig(outputs[r])};")
    lines.append("endmodule\n")
    return "\n".join(lines)


def apply(rows, v):
    return sum(((bin(m & v).count("1") & 1) << r) for r, m in enumerate(rows))


def testbench(mod, vectors, bidir=False):
    n = len(vectors)
    lines = ["`timescale 1ns/1ps", f"module tb_{mod};",
             "  reg [31:0] x; wire [31:0] y; integer i, errors;",
             "  reg dec;" if bidir else "",
             f"  reg [{32 + (1 if bidir else 0) + 31}:0] mem [0:{n - 1}];",
             f"  {mod} dut({'.dec(dec), ' if bidir else ''}.x(x), .y(y));",
             "  initial begin",
             f'    $readmemh("{mod}.vec", mem);',
             "    errors = 0;",
             f"    for (i = 0; i < {n}; i = i + 1) begin"]
    if bidir:
        lines += ["      dec = mem[i][64]; x = mem[i][63:32]; #1;",
                  "      if (y !== mem[i][31:0]) errors = errors + 1;"]
    else:
        lines += ["      x = mem[i][63:32]; #1;",
                  "      if (y !== mem[i][31:0]) errors = errors + 1;"]
    lines += ["    end",
              f'    if (errors == 0) $display("PASS {mod} {n} vectors");',
              f'    else $display("FAIL {mod} %0d errors", errors);',
              "    $finish;", "  end", "endmodule\n"]
    return "\n".join(l for l in lines if l != "")


rng = random.Random(20261108)
manifest = {}
for name, (f, fam, row) in SELECTED.items():
    A = build(fam, row)
    rows = binary_rows(A, f)
    irows = binary_rows(mat_inverse(A, f), f)
    base = ident(name)
    vecs_in = [1 << k for k in range(32)] + [rng.getrandbits(32) for _ in range(2000)]
    designs = {
        f"{base}_fwd_eq": (module_eq(f"{base}_fwd_eq", rows), [(v, apply(rows, v)) for v in vecs_in], False),
        f"{base}_inv_eq": (module_eq(f"{base}_inv_eq", irows), [(v, apply(irows, v)) for v in vecs_in], False),
    }
    bid = [(0, v, apply(rows, v)) for v in vecs_in] + [(1, v, apply(irows, v)) for v in vecs_in]
    designs[f"{base}_bidir_eq"] = (module_bidir(f"{base}_bidir_eq", rows, irows), bid, True)
    if SLPDIR and (SLPDIR / f"{name}.slp").exists():
        instrs, outputs = parse_kranz((SLPDIR / f"{name}.slp").read_text(), rows)
        xc, dp = verify_program(instrs, outputs, rows)
        designs[f"{base}_fwd_slp"] = (module_slp(f"{base}_fwd_slp", instrs, outputs),
                                      [(v, apply(rows, v)) for v in vecs_in], False)
        manifest[f"{base}_fwd_slp"] = dict(xor=xc, depth=dp)
    for mod, (text, vecs, bidir) in designs.items():
        (OUT / f"{mod}.v").write_text(text)
        with open(OUT / f"{mod}.vec", "w") as fh:
            for t in vecs:
                if bidir:
                    fh.write(f"{t[0]:01X}{t[1]:08X}{t[2]:08X}\n")
                else:
                    fh.write(f"{t[0]:08X}{t[1]:08X}\n")
        (OUT / f"tb_{mod}.v").write_text(testbench(mod, vecs, bidir))
        manifest.setdefault(mod, {})["vectors"] = len(vecs)
(OUT / "manifest.json").write_text(json.dumps(manifest, indent=1))
print(json.dumps(manifest, indent=1))
