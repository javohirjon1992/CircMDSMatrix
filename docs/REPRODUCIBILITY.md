# Reproduction guide

## 1. Validate the supplied artifact

From the repository root, run `python scripts/verify_release.py`. This pure-Python
test requires no network or external dependencies. It evaluates every saved SLP,
reconstructing the expected 32-bit output masks and computing gate dependency depths.
It also verifies recorded field witnesses, pair-bound record consistency, and RD line
validity/counts. It is not a substitute for exhaustive field-table/census recomputation
or an exhaustive RD completeness check.

## 2. Full computation in a dedicated environment

Use Linux or Ubuntu under WSL2 on Windows. Install Python 3.12 including venv and a
C++17 compiler, and use the command below in the repository root. The script creates
a dedicated .venv and installs requirements.txt.

```bash
bash run_reproduction.sh
```

To select a Python or compiler binary:

```bash
PYTHON=python3.12 CXX=g++ bash run_reproduction.sh
```

If the pinned packages are already installed in an activated isolated environment,
you may skip creating another one with `CIRCMDS_USE_CURRENT_ENV=1`. Versions are
checked. This option is useful for offline reproduction only when packages already
exist. Do not use an untrusted global Python environment.

The script writes all fresh outputs to reproduced_results/. Do not compare timing
or RSS byte-for-byte across machines. It records the environment and validates the
fresh pair-cost and circuit data. Compiler flags are -O3 -std=c++17.

## 3. Figures

```bash
# in the same environment
python scripts/reproduce_figures.py
```

This uses the recorded census input and current matched results; it regenerates
the Figure 2 and Figure 3 plots and inverse Pareto plot. The original-style
generic Figure 1 chart is also generated from the exact recorded minima; for
the exact appearance used in the manuscript refer to figures/fig_bounds.pdf.
Specify --results reproduced_results to use fresh matched data. Historical census
SLP inputs are preserved because they were measured in the original Windows run.

## 4. Optional HDL

Install Icarus Verilog to run the basis-vector testbenches and Yosys for generic
synthesis. The source contains the optional scripts; these measurements were not
executed in the recorded audit and are not used as hardware claims. A technological
hardware comparison needs a specific target, library and constraints.

## 5. Interpreting the archive

The revised results/ folder supersedes the old Windows archive for direct certificates,
matched SLP results and RD counts. Old Windows files are retained separately to
document provenance. The old one-input statistic labelled RD is not a related
differential. See archived_windows_results/README.md.
