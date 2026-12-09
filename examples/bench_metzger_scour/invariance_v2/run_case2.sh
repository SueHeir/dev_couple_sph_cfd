#!/usr/bin/env bash
# Case 2 of PROTOCOL.md (sp = 2.0 mm Hyper-g, wall-capped). Usage: run_case2.sh <name> <np> <u_jet> <max_secs>
set -uo pipefail
cd "$(dirname "$0")/../../.."
OUT=examples/bench_metzger_scour/invariance_v2/out; mkdir -p "$OUT"
name=$1 np=$2 u=$3 ms=$4
mpirun --oversubscribe -np "$np" ./target/release/examples/bench_metzger_scour \
  --g 17.66 --u-jet "$u" --nx 32 --nz 36 --spacing 0.002 --dt-sph 2e-5 \
  --couple-dt 0.005 --cfd-init-substeps 600 --cfd-substeps 20 --t-end 1.0 \
  --half-window --subgrid-shields --partial-porosity-erosion --max-secs "$ms" \
  --tag "inv2_$name" --out-csv "$OUT/$name.csv" > "$OUT/$name.log" 2>&1
