#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
command -v yosys >/dev/null || { echo 'Install Yosys first.'; exit 2; }
mkdir -p synthesis_logs
for rtl in results/certificates/mds*.v; do
 name=$(basename "$rtl" .v)
 yosys -Q -p "read_verilog $rtl; synth -top $name; stat" > "synthesis_logs/$name.txt"
done
# Generic logical synthesis only; ASIC or FPGA mapping needs a specific library/device
# and place-and-route, timing constraints, and power-analysis tools.
