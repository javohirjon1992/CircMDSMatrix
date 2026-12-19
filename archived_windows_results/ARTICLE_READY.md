# Actual experiment parameters for the manuscript

Run status: **PASS**  
Manuscript baseline complete (exact experiments and newly implemented heuristics): **True**  
Original Boyar–Peralta and Xiang executions reproduced: **NO**  
Project: Access-2026-59258  
Researcher:   
Institution:   

## Hardware and software
- CPU: Intel(R) Core(TM) Ultra 7 256V
- Physical cores: 8; logical processors: 8
- Reported nominal maximum clock: 2200 MHz (not a fixed measured runtime frequency)
- RAM: 15.64 GiB
- OS: Windows-11-10.0.26100-SP0
- Architecture: AMD64
- GPU: {'Name': 'Intel(R) Arc(TM) 140V GPU (8GB)', 'DriverVersion': '32.0.101.7026', 'AdapterRAM': 2147479552}
- Python: 3.12.10; isolated virtual environment: True
- NumPy: 2.3.5; Matplotlib: 3.10.8; psutil: 7.2.2
- C++ compiler: g++.exe (MinGW-W64 x86_64-ucrt-posix-seh, built by Brecht Sanders, r3) 14.2.0
- C++ target: x86_64-w64-mingw32
- Exact compilation flags: -O3 -std=c++17
- Python package versions: pip_freeze.txt.

## Experimental parameters
- Degree range: 4–16; census cutoff: 16
- Seed (functional tests): 20261218; selected Paar random restarts: 60
- Depth caps: [2, 3, 4, 5, 6, None]; repetitions per cap: 100
- Distance-guided restarts: 5; census Paar restarts: 10
- AES-like round-trip tests per eight-bit matrix: 10000
- Exact RD patterns: 6561; all three coordinate conditions at input and output.
- For measured stage durations see timing_by_stage.csv. No device throughput, ASIC area or power is inferred.

## Paper material
Use methods_en.txt for a description of the new run, paper_tables.tex for actual tables, article_parameters.csv for all settings, and the figure files for the results. See verification_report.json for each audit check.

The original BP/Xiang tools and historical results are outside the scope of this automatic run. Report the actual reimplemented optimizers; use source-backed external executions and verified SLP artifacts if the original comparison is retained.
