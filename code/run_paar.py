#!/usr/bin/env python3
"""Paar-style greedy SLP experiments.

1. Census: deterministic greedy on all 2540 canonical candidates, plus the
   best of R randomized restarts (seeds 1..R); Pearson correlation with the
   direct XOR count is computed from these data.
2. Selected matrices: 60 randomized restarts (seeds 1..60) for forward and
   inverse maps; best, mean, population SD, depth at best.
3. Depth-capped sweeps (cap 2..6, seeds 1..S) for the (XOR, depth) Pareto
   analysis of the selected forward maps.
All produced programs are checked by slp_tools itself; the best programs are
re-verified with linmap.verify_program.
"""
import csv
import json
import statistics
import subprocess
import sys
import tempfile
from multiprocessing import Pool
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
from linmap import SELECTED, build, mat_inverse, binary_rows, write_bp_format, direct_xor, \
    parse_kranz, verify_program  # noqa

TOOL = str(Path(__file__).parent / "slp_tools")
OUT = Path(sys.argv[1])
CENSUS = Path(sys.argv[2])
R = int(sys.argv[3]) if len(sys.argv) > 3 else 10
OUT.mkdir(parents=True, exist_ok=True)


def run_tool(rows, alg, seed, cap):
    with tempfile.NamedTemporaryFile("w", suffix=".txt", delete=False) as fh:
        name = fh.name
    write_bp_format(rows, name)
    p = subprocess.run([TOOL, alg, str(seed), str(cap)], stdin=open(name), capture_output=True,
                       text=True, check=True)
    Path(name).unlink()
    head = p.stdout.splitlines()[0].split()
    xor = int(head[1].split("=")[1])
    depth = int(head[2].split("=")[1])
    return xor, depth, p.stdout


def census_job(rec):
    f, row = rec
    rows = binary_rows(build("circulant", row), f)
    d = direct_xor(rows)
    x0, d0, _ = run_tool(rows, "paar", 0, 0)
    best = (x0, d0)
    for s in range(1, R + 1):
        x, dp, _ = run_tool(rows, "paar", s, 0)
        if (x, dp) < best:
            best = (x, dp)
    return dict(polynomial=f"0x{f:03X}", first_row=" ".join(f"{v:02X}" for v in row),
                direct_xor=d, paar_det=x0, paar_det_depth=d0,
                rpaar_best=best[0], rpaar_best_depth=best[1])


def pearson(xs, ys):
    mx, my = statistics.fmean(xs), statistics.fmean(ys)
    sxy = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    sxx = sum((x - mx) ** 2 for x in xs)
    syy = sum((y - my) ** 2 for y in ys)
    return sxy / (sxx * syy) ** 0.5


if __name__ == "__main__":
    recs = []
    with open(CENSUS / "candidates.csv") as fh:
        for r in csv.DictReader(fh):
            recs.append((int(r["polynomial"], 16), [int(r[f"u{i}"], 16) for i in range(4)]))
    with Pool(int(sys.argv[4]) if len(sys.argv) > 4 else 1) as pool:
        census = pool.map(census_job, recs, chunksize=20)
    with open(OUT / "census_slp.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(census[0].keys()))
        w.writeheader()
        w.writerows(census)
    xs = [c["direct_xor"] for c in census]
    summary = dict(candidates=len(census), restarts=R,
                   pearson_direct_vs_paar_det=pearson(xs, [c["paar_det"] for c in census]),
                   pearson_direct_vs_rpaar=pearson(xs, [c["rpaar_best"] for c in census]))
    aes = binary_rows(build("circulant", [2, 3, 1, 1]), 0x11B)
    aes_det = run_tool(aes, "paar", 0, 0)[0]
    aes_r = min(run_tool(aes, "paar", s, 0)[0] for s in range(0, R + 1))
    summary["aes_paar_det"] = aes_det
    summary["aes_rpaar_best"] = aes_r
    summary["better_than_aes_both_det"] = sum(c["direct_xor"] < 152 and c["paar_det"] < aes_det for c in census)
    summary["better_than_aes_both_rpaar"] = sum(c["direct_xor"] < 152 and c["rpaar_best"] < aes_r for c in census)
    summary["min_rpaar"] = min(c["rpaar_best"] for c in census)
    summary["argmin_rpaar"] = [c for c in census if c["rpaar_best"] == summary["min_rpaar"]][:10]
    print(json.dumps(summary, indent=1), flush=True)

    # Selected matrices: 60 seeds, forward and inverse.
    sel = {}
    best_progs = {}
    for name, (f, fam, row) in SELECTED.items():
        A = build(fam, row)
        for direction, M in (("fwd", A), ("inv", mat_inverse(A, f))):
            rows = binary_rows(M, f)
            res = [run_tool(rows, "paar", s, 0) for s in range(1, 61)]
            xs_ = [r[0] for r in res]
            b = min(range(60), key=lambda i: (res[i][0], res[i][1]))
            instrs, outs = parse_kranz(res[b][2], rows)
            assert verify_program(instrs, outs, rows) == (res[b][0], res[b][1])
            sel[f"{name}:{direction}"] = dict(direct_xor=direct_xor(rows), best=res[b][0],
                                             depth_at_best=res[b][1], mean=statistics.fmean(xs_),
                                             sd=statistics.pstdev(xs_), min_depth=min(r[1] for r in res),
                                             det=run_tool(rows, "paar", 0, 0)[:2])
            best_progs[f"{name}:{direction}"] = res[b][2]
            print(name, direction, sel[f"{name}:{direction}"], flush=True)
    # Depth-capped sweeps (forward only).
    pareto = {}
    for name, (f, fam, row) in SELECTED.items():
        rows = binary_rows(build(fam, row), f)
        pts = set()
        for cap in (0, 2, 3, 4, 5, 6):
            for s in range(1, 101):
                x, dp, _ = run_tool(rows, "paar", s, cap)
                pts.add((x, dp))
        front = sorted(p for p in pts if not any(q[0] <= p[0] and q[1] <= p[1] and q != p for q in pts))
        pareto[name] = front
        print(name, "pareto", front, flush=True)
    (OUT / "paar_summary.json").write_text(json.dumps(dict(census=summary, selected=sel,
                                                            pareto=pareto), indent=1))
    for k, v in best_progs.items():
        (OUT / f"paar_best_{k.replace(':', '_')}.slp").write_text(v)
