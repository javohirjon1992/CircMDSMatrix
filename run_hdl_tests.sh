#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
command -v iverilog >/dev/null && command -v vvp >/dev/null || { echo 'Install Icarus Verilog (iverilog and vvp) first.'; exit 2; }
tmp=$(mktemp -d); trap 'rm -rf "$tmp"' EXIT
for tb in results/certificates/tb_mds*.v; do
 name=$(basename "$tb" .v); rtl="results/certificates/${name#tb_}.v"
 iverilog -g2012 -s testbench -o "$tmp/test" "$rtl" "$tb"
 vvp "$tmp/test"
done
