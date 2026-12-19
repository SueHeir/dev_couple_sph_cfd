#!/usr/bin/env bash
# Euler / laminar (no SST) np = 1 vs np = 4 control for bench_metzger_scour:
# shows the coupled SPH + erosion trajectory is round-off sensitive even without
# turbulence. Output: out/mpi_invariance/x86_euler_laminar/ (run on elizabeth-hpc).
set -e
[ -f ~/projects/.build-env ] && source ~/projects/.build-env
cd "$(dirname "$0")/../.."
CARGO_TARGET_DIR=${CARGO_TARGET_DIR:-target}
cargo build --release --features mpi-routing --example bench_metzger_scour
B=$CARGO_TARGET_DIR/release/examples/bench_metzger_scour
O=examples/bench_metzger_scour/out/mpi_invariance/x86_euler_laminar
mkdir -p $O
A="--g 9.81 --u-jet 30.0 --nx 32 --nz 36 --spacing 0.004 --dt-sph 4e-5 --couple-dt 0.005 --cfd-init-substeps 600 --cfd-substeps 20 --t-end 0.02 --half-window --subgrid-shields --partial-porosity-erosion --max-secs 3000"
for t in euler laminar; do for n in 1 4; do
  mpirun --oversubscribe -np $n $B $A --turbulence $t --tag x86_${t}_np$n --out-csv $O/${t}_np$n.csv > $O/${t}_np$n.log 2>&1 &
done; done
wait
for t in euler laminar; do for n in 1 4; do echo "== $t np$n"; cut -d, -f1,2,7,8 $O/${t}_np$n.csv; done; done
