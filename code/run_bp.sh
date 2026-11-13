#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
mkdir -p data/slp/bp
for seed in 0 1 2 3 4 5; do
  for matrix in AES YM-C4 YM-C4d LS16 YM-C4s HAD-I; do
    output="data/slp/bp/${matrix}_s${seed}.txt"
    ./code/slp_tools bp "$seed" 0 < "data/matrices/$matrix.txt" > "$output"
  done
done
