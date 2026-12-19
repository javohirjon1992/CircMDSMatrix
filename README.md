# CircMDSMatrix

**Algebraic Construction and Exact Direct-XOR Minima of Four-Word Circulant MDS Matrices**

Reproducibility artifact for the revised research manuscript. The prepared artifact version
is **2.0.0-revised**. It contains the mathematical certificates, actual computational results,
source code, reproducible circuit experiments and figure data.

## Verified results

| Quantity | Recorded result |
| --- | ---: |
| Polynomial bases, degrees 4–16 | 8,795 |
| Certified direct-XOR minima | 8,795 |
| Bases attaining admissible-pair bound | 8,794 |
| Irreducible trinomial bases | 31 |
| Degree-eight polynomial representations | 30 |
| Parametric pairs independently checked | 1,966,080 |
| First-row MDS rotation classes at coefficient-cost cutoff 16 | 2,540 |
| Matched SLP configurations per matrix and direction | 667 |
| Verified SLP records | 8,004 |

An exact direct-XOR minimum applies within the stated field-circulant, polynomial-basis
cost model; it is not a lower bound for unrestricted circuits with shared XORs.
For irreducible trinomials of degree n ≥ 4, the exact direct minimum is 12n + 12.
Published circuit benchmarks and the prior 128-XOR optimum are distinguished from
new experimental results.

## Quick verification (Windows, Linux or WSL)

Python 3.12 is recommended. No third-party Python packages or compiler are needed
for this offline validation of the captured certificates:

```bash
python scripts/verify_release.py
```

The verifier independently recomputes the recorded witness costs and the twelve MDS
conditions; checks pair-bound and census records for consistency; reconstructs the
binary maps from the six matrix definitions and evaluates all 8,004 gate lists;
checks actual dependency depth, best/direct certificates and the validity and count
arithmetic of normalized RD lines. It verifies recorded certificates; exhaustive
lower-bound/census computation and exhaustive RD completeness require full reproduction
below. The GitHub Actions workflow runs the offline verifier on push and pull request.

## Reproduce all experiments (Linux / WSL2 Ubuntu)

Requirements: Python 3.12, its venv module, pip, a C++17-capable GCC compiler, and
network access to install the pinned dependencies. Linux/WSL is required for the
separate child-process RSS measurement. Liberation Serif is recommended for figure
typography. Start at the repository root:

```bash
bash run_reproduction.sh
```

The script creates a dedicated .venv, compiles the C++ programs, reproduces the
independent field enumeration, certificate and SLP/RD experiments, saves the fresh
environment and generates plots in **reproduced_results/**. Captured results/ remain
untouched. Runtime varies; the full search can take several minutes or longer.
On Windows, the quick offline check works natively; run full reproduction from WSL
instead of directly in PowerShell. See [full setup instructions](docs/REPRODUCIBILITY.md).

To regenerate figures from the **captured** numerical data without repeating searches:

```bash
# After installing requirements.txt in an isolated Python environment:
python scripts/reproduce_figures.py
```

Outputs go to reproduced_figures/. Exact final manuscript figure artwork is supplied
in [figures/](figures/README.md), and the original generic Figure 1 plotting routine
is provided separately; regenerated typography and PDF metadata may differ.

## Source and evidence

| Path | Contents |
| --- | --- |
| source/src/core.cpp | Field arithmetic, original sorted joint certificate, exact census and validation |
| source/linear_certificate.cpp | Two-pass admissible pair cost and monomial-first certificate |
| source/pair_audit.cpp | Matched pair-kernel measurements; not end-to-end speedup |
| source/independent_audit.py | Independent polynomial sieve, cost table, minor and census audit |
| source/symbolic_audit.py | Symbolic 69 minors, 16 distinct polynomials, cubic checks |
| source/matched_slp.py | Six matrices, identical forward/inverse schedules, circuit and RD verification |
| results/linear_certificates.csv | Per-basis exact certificates |
| results/independent_audit.json | Independent verification summary |
| results/matched_slp_runs.csv | 8,004 run records |
| results/matched_matrix_summary.csv | Best counts/depths, RD pairs and triples |
| results/certificates/ | Compressed gate lists, direct/best circuits, RD lines, Verilog and testbenches |
| figure_reproduction/ | Plotted data, literature benchmark input, plotting scripts |
| archived_windows_results/ | Earlier experiments; provenance only |
| Supplementary_Notes_S1_S2.pdf | Minor orbits and evidence classes (LaTeX source included) |

The independent Python implementation verifies reference witnesses and explicitly excludes
cheaper feasible pairs in the exceptional basis; the new C++ algorithm constructs
witnesses independently of the reference. The two-pass pair cost takes O(2^n) comparisons
after element-cost preprocessing and one inversion; the full feasibility search is not
claimed linear. Timing and process peak RSS depend on the machine and environment.
No physical hardware timing or area claim is made.

## Matched circuit results

Best recorded two-input XOR instruction counts (heuristic SLP results, not exact
unrestricted circuit minima):

| Matrix | Forward | Inverse |
| --- | ---: | ---: |
| AES | 108 | 165 |
| YM-C4 | 100 | 194 |
| YM-C4d | 116 | 207 |
| LS16 | 116 | 206 |
| YM-C4s | 98 | 158 |
| HAD-I | 101 | 101 |

See the actual CSV and per-gate certificates for depth, configurations, and RD counts.
Older Windows output contains a one-input statistic formerly labelled RD. It is retained
for provenance only and must not be interpreted as related differentials; consult
the revised results/ instead.

## Optional HDL

- bash run_hdl_tests.sh: Icarus Verilog basis-vector testbenches.
- bash run_generic_synthesis.sh: generic Yosys logical synthesis statistics.

These optional tools were not available during the recorded audit, so no HDL simulation or
ASIC/FPGA synthesis measurements are claimed. Target-specific comparisons require a
specified device/library and identical timing constraints.

## Figures

![Matched forward XOR-count versus logic-depth results](figures/fig_pareto.png)

The original figure designs and numerical coordinates are retained.

## Citation and version

Cite this software with the metadata in [CITATION.cff](CITATION.cff), and cite the
associated revised manuscript under the title above once publication details are
available. No publication DOI is assigned here. The release tag proposed for this
artifact is v2.0-revised. See [CHANGELOG.md](CHANGELOG.md).

Repository destination: https://github.com/javohirjon1992/CircMDSMatrix

No new public reuse license has been assigned in this package; the authors should
confirm the applicable license before public release. Publication and release status
are not asserted by the prepared files.
