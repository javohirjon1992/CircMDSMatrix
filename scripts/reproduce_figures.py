#!/usr/bin/env python3
"""Regenerate census and matched graphs and the original generic exact-minimum plot."""
import argparse, shutil, subprocess, sys
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
p=argparse.ArgumentParser(description=__doc__)
p.add_argument('--results',type=Path,default=ROOT/'results')
p.add_argument('--output',type=Path,default=ROOT/'reproduced_figures')
args=p.parse_args()
out=args.output.resolve()
if out in [(ROOT/'results').resolve(),(ROOT/'figures').resolve(),(ROOT/'archived_windows_results').resolve()]:
    raise SystemExit('Choose a separate output directory; never overwrite captured figures.')
out.mkdir(parents=True,exist_ok=True)
subprocess.run([sys.executable,str(ROOT/'figure_reproduction/recreate_figures.py'),str(ROOT/'figure_reproduction'),str(out)],check=True)
subprocess.run([sys.executable,str(ROOT/'figure_reproduction/matched_figures.py'),str(args.results.resolve()),str(out)],check=True)
# The generic original plot uses a differently styled routine; isolate it and preserve exact final art.
original=out/'original_style_bounds'
original.mkdir(exist_ok=True)
shutil.copyfile(ROOT/'source/reference/original_per_basis_minima_4_16.csv',original/'per_basis_minima.csv')
sys.path.insert(0,str(ROOT/'source/src'))
from plots import make_plots
assert make_plots(original)=='generated'
print(f'Figures written to {out}. Original-style bounds in {original}.')
