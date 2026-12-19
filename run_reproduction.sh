#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
PYTHON=${PYTHON:-python3}
CXX=${CXX:-g++}
command -v "$PYTHON" >/dev/null || { echo 'Python 3.12 is required'; exit 2; }
command -v "$CXX" >/dev/null || { echo 'A C++17 compiler is required'; exit 2; }
if [[ "$(uname -s)" != Linux ]]; then
  echo 'Full reproduction requires Linux/WSL; use python scripts/verify_release.py on Windows.'
  exit 2
fi
if [[ "${CIRCMDS_USE_CURRENT_ENV:-0}" != 1 ]]; then
  "$PYTHON" -m venv .venv
  source .venv/bin/activate
  PYTHON=python
  "$PYTHON" -m pip install -r requirements.txt
fi
"$PYTHON" - <<'PY'
import sys, numpy, matplotlib, psutil
assert sys.version_info[:2] == (3,12), 'Use Python 3.12.'
assert (numpy.__version__,matplotlib.__version__,psutil.__version__)==('2.3.5','3.10.8','7.2.2'), 'Install pinned requirements.txt.'
PY
export MPLBACKEND=Agg
mkdir -p reproduced_results build
"$PYTHON" scripts/record_environment.py reproduced_results "$CXX"
"$CXX" -O3 -std=c++17 source/src/core.cpp -o build/core
"$CXX" -O3 -std=c++17 source/pair_audit.cpp -o build/pair_audit
"$CXX" -O3 -std=c++17 source/linear_certificate.cpp -o build/linear_certificate
"$CXX" -O3 -std=c++17 source/memory_probe.cpp -o build/memory_probe
build/core validation reproduced_results 16 1 | tee reproduced_results/cpp_validation.log
build/pair_audit reproduced_results 2>&1 | tee reproduced_results/pair_benchmark.log
"$PYTHON" source/run_memory_probe.py reproduced_results
build/linear_certificate reproduced_results 2>&1 | tee reproduced_results/linear_certificates.log
"$PYTHON" source/independent_audit.py reproduced_results | tee reproduced_results/independent.log
"$PYTHON" source/symbolic_audit.py reproduced_results
"$PYTHON" source/matched_slp.py reproduced_results | tee reproduced_results/matched.log
"$PYTHON" scripts/reproduce_figures.py --results reproduced_results --output reproduced_results/figures
"$PYTHON" source/compare_results.py reproduced_results | tee reproduced_results/compare_results.log
"$PYTHON" scripts/verify_release.py --results reproduced_results | tee reproduced_results/release_verification.log
