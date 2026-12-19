#!/usr/bin/env bash
# MPI rank-invariance check for bench_metzger_scour (Pope SST + sub-grid Shields
# + partial-porosity erosion, half window, sp = 4.0 mm, t_end = 0.05 s).
#
# Runs the `mpi-routing` build at np = 1, 2, 4, 8 (decompositions 1x1x1, 2x1x1,
# 2x2x1, 2x2x2, Full26 CFD halo, SST BC kept off rank-internal faces) and two
# negative controls: np = 4 with the face-only halo, and np = 2 with
# `--sst-ghost-bc-on-rank-faces` (SST physical-BC ghost fill also applied on
# rank-internal faces, the pre-fix behaviour). Every CSV column except wall_s is
# compared against np = 1.
#
#   bash examples/bench_metzger_scour/mpi_invariance.sh
#
# Output: examples/bench_metzger_scour/out/mpi_invariance/{np*.csv,*.log,summary.txt}
set -euo pipefail
cd "$(dirname "$0")/../.."
OUT=examples/bench_metzger_scour/out/mpi_invariance
mkdir -p "$OUT"
cargo build --release --features mpi-routing --example bench_metzger_scour
BIN=./target/release/examples/bench_metzger_scour
ARGS=(--g 9.81 --u-jet 30.0 --nx 32 --nz 36 --spacing 0.004 --dt-sph 4e-5
      --couple-dt 0.005 --cfd-init-substeps 600 --cfd-substeps 20 --t-end 0.05
      --half-window --subgrid-shields --partial-porosity-erosion --max-secs 3000)

run() { # name np extra...
  local name=$1 np=$2; shift 2
  mpirun --oversubscribe -np "$np" "$BIN" "${ARGS[@]}" --tag "inv_$name" \
      --out-csv "$OUT/$name.csv" "$@" > "$OUT/$name.log" 2>&1
}
run np1 1
run np2 2 &
run np4 4 &
wait
run np8 8 &
run np4_faceonly 4 --halo-face-only &
run np2_sstctrl 2 --sst-ghost-bc-on-rank-faces &
wait

python3 - "$OUT" <<'EOF' | tee "$OUT/summary.txt"
import csv, sys, os
out = sys.argv[1]
def load(n):
    with open(os.path.join(out, n + ".csv")) as f:
        return list(csv.DictReader(f))
ref = load("np1")
cols = [c for c in ref[0] if c not in ("wall_s",)]
print(f"reference np1: {len(ref)} rows, cols={cols}")
worst_ok = 0.0
for n in ("np2", "np4", "np8", "np4_faceonly", "np2_sstctrl"):
    rows = load(n)
    assert len(rows) == len(ref), (n, len(rows), len(ref))
    parts = []
    worst = 0.0
    for c in cols:
        mabs, mrel = 0.0, 0.0
        for a, b in zip(ref, rows):
            x, y = float(a[c]), float(b[c])
            d = abs(x - y)
            mabs = max(mabs, d)
            mrel = max(mrel, d / max(abs(x), 1e-12) if d > 0 else 0.0)
        worst = max(worst, mrel)
        parts.append(f"{c}: abs={mabs:.3e} rel={mrel:.3e}")
    print(f"{n}: max_rel={worst:.3e} | " + "; ".join(parts))
    if n not in ("np4_faceonly", "np2_sstctrl"):
        worst_ok = max(worst_ok, worst)
print(f"Full26 np=2/4/8 worst relative difference vs np=1: {worst_ok:.3e}")
EOF
