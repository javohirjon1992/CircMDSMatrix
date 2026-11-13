#!/usr/bin/env python3
"""Verify published SLPs (Kranz et al. 2017 repository, Xiang et al. 2020
repository) and the original manuscript's circuits against our binary matrices."""
import json, sys
sys.path.insert(0, __import__('os').path.dirname(__file__))
from linmap import parse_kranz, parse_xiang, parse_json, parse_verilog, verify_program

K, X, O, MAT, OUT = sys.argv[1:6]
sel = json.load(open(f"{MAT}/selected_matrices.json"))
rows = {k: [int(r, 16) for r in v["rows"]] for k, v in sel.items()}
res = {}

def by_value(ins, target_rows):
    val = {f"x{k}": 1 << k for k in range(32)}
    for d, a, b in ins:
        val[d] = val[a] ^ val[b]
    bv = {}
    for n_, v in val.items():
        bv.setdefault(v, n_)
    return {r: bv[m] for r, m in enumerate(target_rows)}

for nm, fn in [("AES", "AES.txt"), ("LS16", "FSE_LiuSim16_4x4_8.txt")]:
    ins, _ = parse_kranz(open(K + fn).read(), rows[nm])
    res[f"Kranz2017:{nm}"] = verify_program(ins, by_value(ins, rows[nm]), rows[nm])
    ins, outs = parse_xiang(open(X + fn).read(), rows[nm])
    res[f"Xiang2020:{nm}"] = verify_program(ins, outs, rows[nm])
for nm, fn in [("AES", "aes_mixcolumns"), ("YM-C4", "ym_c4"), ("YM-C4d", "ym_c4d"),
               ("YM-C4s", "ym_c4s"), ("HAD-I", "known_involutory_hadamard")]:
    obj = json.load(open(O + f"reproducibility/results/circuit_{fn}.json"))
    ins, outs = parse_json(obj)
    res[f"original_json:{nm}"] = verify_program(ins, outs, rows[nm])
    ins, outs = parse_verilog(open(O + f"supplementary/rtl/{fn}.v").read())
    res[f"original_verilog:{nm}"] = verify_program(ins, outs, rows[nm])
for k, v in res.items():
    print(f"{k:28s} xor={v[0]:4d} depth={v[1]}")
json.dump({k: dict(xor=v[0], depth=v[1]) for k, v in res.items()}, open(OUT, "w"), indent=1)
