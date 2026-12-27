#!/usr/bin/env bash
# Run the erosion pilot of PILOT.md. Usage: run_pilot.sh [runs at once, default 3]
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")/../.."
export OMP_NUM_THREADS=1

bin=$(cargo build --locked --release --example bench_stubbs_sonic --message-format=json |
  python3 -I -c '
import json, sys
print([m["executable"] for m in map(json.loads, sys.stdin)
       if m.get("reason") == "compiler-artifact" and m.get("executable")][-1])')
out=examples/bench_stubbs_sonic/out/pilot
mkdir "$out" # Fails if it exists, so that no earlier result is overwritten.
{ git rev-parse HEAD; git status --short; grep -m1 dev_soil_sph Cargo.lock; } > "$out/version.txt"

refined="--nx 32 --nz 43 --spacing 0.00625 --dt-sph 4.5e-5 --h-bed 0.075 --cfd-init-substeps 10600 --cfd-substeps 200"
export bin out
run() {
  read -r tag args <<< "$1"
  # shellcheck disable=SC2086 # the flags are separate words
  "$bin" --pilot --tag "$tag" --out-csv "$out/$tag.csv" --profile-csv "$out/${tag}_profile.csv" \
    $args > "$out/$tag.log" 2>&1 && echo "$tag done" || { echo "$tag FAILED"; exit 1; }
}
export -f run
# Longest first.
xargs -P "${1:-3}" -d '\n' -I{} bash -c 'run "$1"' _ {} << EOF
07_box --half-xy 0.152 --nx 36 --t-end 0.4
02_refined $refined
11_refined_quadratic $refined --quadratic-kernel
08_deep --h-bed 0.144 --nz 39 --t-end 0.4
01_base --t-end 0.5
06_gas_time --cfd-substeps 300
03_parcels --spacing 0.00625 --dt-sph 4.5e-5 --h-bed 0.075
09_erosion --erosion
04_narrow --jet-spread 0.086
05_wide --jet-spread 0.102
10_no_drag --severed-drag
EOF
