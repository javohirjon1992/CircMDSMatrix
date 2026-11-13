#!/usr/bin/env python3
"""Collect every verified forward SLP of the six matrices, write the XOR--depth
points for the Pareto figure, and export the best program per matrix (fewest
gates, then smallest depth) in 'name = a + b' form with outputs y<r>."""
import glob
import json
import re
import subprocess
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
from linmap import parse_kranz, parse_xiang, verify_program, write_bp_format  # noqa

W = Path(sys.argv[1])
R = W / "data"
EXT = Path(sys.argv[2]) if len(sys.argv) > 2 else W / "external"
sel = json.loads((R / "matrices" / "selected_matrices.json").read_text())
best_dir = R / "slp" / "best"
best_dir.mkdir(parents=True, exist_ok=True)
TOOL = str(W / "code" / "slp_tools")

points = {}
progs = {}


def add(name, alg, instrs, outs, tag):
    rows = [int(r, 16) for r in sel[name]["rows"]]
    x, d = verify_program(instrs, outs, rows)
    points.setdefault(name, {}).setdefault(alg, []).append((x, d))
    progs.setdefault(name, []).append((x, d, tag, instrs, outs))
    return x, d


xiang_ver = {}
for name in sel:
    rows = [int(r, 16) for r in sel[name]["rows"]]
    # Paar: Pareto sweep (re-run deterministically to recover programs), best 60-seed program
    for cap in (0, 2, 3, 4, 5, 6):
        for s in range(1, 101):
            p = subprocess.run([TOOL, "paar", str(s), str(cap)], stdin=open(R / "matrices" / f"{name}.txt"),
                               capture_output=True, text=True, check=True).stdout
            ins, outs = parse_kranz(p, rows)
            add(name, "Paar (greedy)", ins, outs, f"paar seed={s} cap={cap}")
    for f in glob.glob(str(R / "slp" / "bp" / f"{name}_s*.txt")):
        ins, outs = parse_kranz(open(f).read(), rows)
        add(name, "Boyar--Peralta", ins, outs, f"bp {Path(f).stem}")
    xf = R / "slp" / "xiang" / f"{name}.out"
    if xf.exists():
        ins, outs = parse_xiang(xf.read_text(), rows)
        xiang_ver[name] = dict(zip(("xor", "depth"), add(name, "Xiang et al. tool", ins, outs, "xiang 600s")))
pub = {"AES": ["AES.txt"], "LS16": ["FSE_LiuSim16_4x4_8.txt"]}
for name, files in pub.items():
    rows = [int(r, 16) for r in sel[name]["rows"]]
    for fn in files:
        t = (EXT / "shorter_linear_slps_for_mds_matrices" / "matrices_slp_implementations" / fn).read_text()
        ins, _ = parse_kranz(t, rows)
        val = {f"x{k}": 1 << k for k in range(32)}
        for d_, a, b in ins:
            val[d_] = val[a] ^ val[b]
        bv = {}
        for n_, v in val.items():
            bv.setdefault(v, n_)
        add(name, "published SLP", ins, {r: bv[m] for r, m in enumerate(rows)}, "kranz2017")
        ins, outs = parse_xiang((EXT / "Optimizing_Implementations_of_Linear_Layers" / "Implementations" / fn).read_text(), rows)
        add(name, "published SLP", ins, outs, "xiang2020")

# Pareto filtering per algorithm for the figure
fig = {}
for name, d in points.items():
    fig[name] = {}
    for alg, pts in d.items():
        pts = sorted(set(pts))
        front = [p for p in pts if not any(q[0] <= p[0] and q[1] <= p[1] and q != p for q in pts)]
        fig[name][alg] = front if alg == "Paar (greedy)" else pts
(R / "slp" / "pareto_points.json").write_text(json.dumps(fig, indent=1))
(R / "slp" / "xiang_verified.json").write_text(json.dumps(xiang_ver, indent=1))

summary = {}
for name, lst in progs.items():
    own = [p for p in lst if p[2] not in ("kranz2017", "xiang2020")]
    x, d, tag, ins, outs = min(own, key=lambda p: (p[0], p[1]))
    lines = [f"# best program found in this study for {name}: xor={x} depth={d} source={tag}"]
    ren = {}
    for r, s in outs.items():
        if not s.startswith("x"):
            ren.setdefault(s, f"y{r}")
    nm = lambda s: ren.get(s, s)
    for dst, a, b in ins:
        lines.append(f"{nm(dst)} = {nm(a)} + {nm(b)}")
    for r, s in outs.items():
        if s.startswith("x"):
            lines.append(f"# y{r} = {s}")
    text = "\n".join(lines) + "\n"
    # outputs that alias the same signal as another output need explicit names
    rows = [int(rr, 16) for rr in sel[name]["rows"]]
    ins2, outs2 = parse_kranz(text, rows)
    val = {f"x{k}": 1 << k for k in range(32)}
    for dd, a, b in ins2:
        val[dd] = val[a] ^ val[b]
    bv = {}
    for n_, v in val.items():
        bv.setdefault(v, n_)
    outs2 = {r: bv[m] for r, m in enumerate(rows)}
    assert verify_program(ins2, outs2, rows) == (x, d)
    (best_dir / f"{name}.slp").write_text(text)
    pareto_all = sorted(set((p[0], p[1]) for p in lst))
    front = [p for p in pareto_all if not any(q[0] <= p[0] and q[1] <= p[1] and q != p for q in pareto_all)]
    summary[name] = dict(best_xor=x, best_depth=d, source=tag, pareto_front_all=front,
                         min_depth=min(p[1] for p in lst))
    print(name, summary[name])
(R / "slp" / "best_summary.json").write_text(json.dumps(summary, indent=1))
