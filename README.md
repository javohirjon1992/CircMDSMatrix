# Supplementary material

**Algebraic Construction and Exact Direct-XOR Minima of Four-Word Circulant MDS Matrices**

This package accompanies the article. There is no ASIC/FPGA synthesis workflow or physical area, delay, or power result. Verilog is included only as a functional specification of the binary linear maps.

## Verification

Requirements: Python 3 with NumPy and SymPy; GCC for full verification. Matplotlib is needed only for figures. No external optimizer is needed to verify the supplied SLPs.

From this directory:

```bash
python3 code/verify_package.py
python3 code/verify_package.py --full
python3 code/construct_minima.py
gcc -O3 -std=c11 -o degree_survey code/degree_survey.c
./degree_survey 4 16 per_polynomial.csv summary.csv
python3 code/degree_survey_check.py
python3 code/toeplitz_check.py
```

The first command verifies stored Paar, Boyar--Peralta, Xiang, and selected best SLPs and six SLP-form Verilog maps using symbolic binary row masks (equivalent to checking all 32 basis vectors). It also regenerates all 69 symbolic minors. The full command additionally compiles and reruns the C census, independently repeats the Python arithmetic checks, runs the active-S-box and AES-like functional programs, and reproduces the related-differential counts. Assertions fail on a discrepancy. Outputs are written to `verification_run/`, without overwriting `data/`. Full verification may take several minutes.

The construction command implements the cost-ordered algorithm in the article and writes `constructed_minima.csv` (30 certified witnesses) and `element_costs.csv` (7650 nonzero-element costs).

`degree_survey.c` computes the exact minimum for every polynomial basis of degrees 4 to 16 (8795 bases, under one minute on one core); its output is stored in `data/degrees/`. `degree_survey_check.py` repeats degrees 4 and 5 by an unpruned enumeration of all rows and compares degree 8 with the census. `toeplitz_check.py` confirms that the Toeplitz matrix of Sarkar and Syed over 0x1C3 is MDS with 123 direct XORs.

## Data and provenance

- `data/census/`: five CSV files, including 2540 candidate rows, 92 canonical minimum witnesses, all 30 field minima, and criterion comparisons.
- `data/degrees/`: per-polynomial and per-degree results of the survey of degrees 4 to 16.
- `data/symbolic/`: all 69 minors, their multiplicities, and orbit representatives.
- `data/field_checks.json`: independent multiplication-matrix arithmetic certificate.
- `data/matrices/`: six binary maps and their inverses, with an explicit bit convention.
- `data/slp/`: supplied optimization outputs, seed summaries, best programs, and Pareto data. These are heuristic upper bounds, never exact SLP minima.
- `data/rtl/`: equation and SLP Verilog, inverse and bidirectional functional maps, testbenches, and deterministic vectors. The files are reproduced byte-for-byte by `gen_rtl.py`; the six SLP designs are also interpreted independently as binary linear programs by the verification driver.
- `data/security/`: supplied active-S-box, related-differential, and functional AES-like outputs.
- `verification_run/`: logs and certificates written by the verification driver. Executable binaries are not distributed; the driver rebuilds them.
- `auxiliary/`: C sources and data of a table-based software experiment. They are not used in the article and support no runtime claim.
- `figures/`: the three vector figures used in the paper.

The outputs of the Xiang et al. tool (600-second runs in `data/slp/xiang/`, 40-iteration runs in `data/slp/xiang/iter40/`) and of the greedy seed sweeps are stored as produced; the verification driver checks every stored program but does not repeat the timed searches. Iteration counts within a time budget depend on the machine. The article reports the Xiang et al. tool only where it produced a circuit below the direct count; the remaining outputs are kept for completeness. Subsequent methods such as Yuan et al. (2024) are discussed in the article but are not benchmarked here.

## Repeating optimization

```bash
gcc -O3 -std=c11 -o code/slp_tools code/slp_tools.c
python3 code/linmap.py data/matrices
python3 code/run_paar.py data/slp/paar data/census 10 1
bash code/run_bp.sh
```

These commands overwrite optimization data. Use a copy of the package when experimenting. BP uses deterministic seed 0 and randomized seeds 1 to 5, as stated in the article.

Xiang upstream: https://github.com/xiangzejun/Optimizing_Implementations_of_Linear_Layers

The supplied driver patch records upstream commit `e44d48c09365214157b261111fc65e0523349a89`. Apply it to a separately obtained upstream checkout and build with `-DCHOICE=999 -DSEED=1 -DTHREAD_NUM=1`. Configure its input/output files for the matrix under test. `bash code/run_xiang.sh /absolute/path/to/xiang_build` expects six preconfigured binaries named `xiang_AES`, `xiang_YM-C4`, etc.; it allows 600 seconds for each. Original time budgets do not guarantee the same number of iterations on another machine.

Published SLP source: https://github.com/rub-hgi/shorter_linear_slps_for_mds_matrices (commit `1de21b4ea01676c1bb8fb6632a7358884911e952`). `verify_external_slps.py` is an optional historical importer requiring the external repositories and original JSON circuits explicitly as arguments. `select_best_slp.py <supplementary-directory> <external-root>` is likewise optional and requires both upstream repositories; it is not part of the self-contained verification path. Third-party code is not silently bundled or relicensed.

## Functional Verilog

```bash
python3 code/gen_rtl.py data/rtl data/slp/best
cd data/rtl
iverilog -g2012 -o sim aes_fwd_slp.v tb_aes_fwd_slp.v
vvp sim
```

A successful simulation prints `PASS`. Each map has 32 unit vectors and 2000 pseudorandom vectors; the bidirectional maps include both modes. Simulation is optional and is not synthesis.

## Figures and conventions

```bash
python3 code/make_figures.py data figures
```

Field element bit i is the coefficient of x^i. Circulant convention: `C[i][j] = u[(j-i) % 4]`. Binary input bit `8j+t` is bit t of word j. Direct cost is `wt(binary_matrix) - 32`; SLP cost counts two-input XOR instructions. Depth counts dependencies, not nanoseconds.

No figure or table should be regenerated from changed data without checking the corresponding statement in the article.
