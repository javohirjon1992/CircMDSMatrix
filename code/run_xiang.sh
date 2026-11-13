#!/usr/bin/env bash
# Pass the directory containing upstream binaries xiang_AES, xiang_YM-C4, ...
set -uo pipefail
binary_dir="${1:?Usage: run_xiang.sh /absolute/path/to/xiang_build}"
cd "$(dirname "$0")/.."
mkdir -p data/slp/xiang
for matrix in AES YM-C4 YM-C4d LS16 YM-C4s HAD-I; do
  timeout 600 stdbuf -oL "$binary_dir/xiang_$matrix" > "data/slp/xiang/$matrix.trace" 2>&1
  status=$?
  if [ "$status" -ne 0 ] && [ "$status" -ne 124 ]; then exit "$status"; fi
done
