#!/usr/bin/env bash
# Case 1 of PROTOCOL.md (sp = 4.0 mm, t_end = 0.30 s). Usage: run_case1.sh <name> <np> <u_jet>
set -uo pipefail
cd "$(dirname "$0")/../../.."
OUT=examples/bench_metzger_scour/invariance_v2/out; mkdir -p "$OUT"
name=$1 np=$2 u=$3
mpirun --oversubscribe -np "$np" ./target/release/examples/bench_metzger_scour \
  --g 9.81 --u-jet "$u" --nx 32 --nz 36 --spacing 0.004 --dt-sph 4e-5 \
  --couple-dt 0.005 --cfd-init-substeps 600 --cfd-substeps 20 --t-end 0.30 \
  --half-window --subgrid-shields --partial-porosity-erosion --max-secs 3000 \
  --tag "inv2_$name" --out-csv "$OUT/$name.csv" > "$OUT/$name.log" 2>&1
