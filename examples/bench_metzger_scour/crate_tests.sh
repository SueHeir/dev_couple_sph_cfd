#!/usr/bin/env bash
# Crate-level evidence for the sph_cfd edits made for bench_metzger_scour MPI routing:
#   1. full `sph_cfd` test suite, default features (serial path, incl. setup.rs
#      `predeposit_initial_porosity_in` -> `deposit_porosity`),
#   2. full `sph_cfd` test suite with `--features mpi-routing` (single process),
#   3. the MPI integration tests under mpirun at np = 1/2/4/8, including the new
#      serial-vs-MPI test `mpi_shields_erosion_eval`.
# Output: examples/bench_metzger_scour/out/mpi_invariance/crate_tests/*.log
set -uo pipefail
cd "$(dirname "$0")/../.."
OUT=examples/bench_metzger_scour/out/mpi_invariance/crate_tests
mkdir -p "$OUT"
echo "host=${MAC_RUN_HOST:-$(hostname)} arch=$(uname -m)-$(uname -s)" > "$OUT/host.txt"
rc=0
cargo test --release -p sph_cfd > "$OUT/test_default.log" 2>&1; r=$?; echo "test_default rc=$r" | tee -a "$OUT/rc.txt"; rc=$((rc|r))
cargo test --release -p sph_cfd --features mpi-routing > "$OUT/test_mpi_feature.log" 2>&1; r=$?; echo "test_mpi_feature rc=$r" | tee -a "$OUT/rc.txt"; rc=$((rc|r))
for t in mpi_shields_erosion_eval mpi_shields_sink mpi_porosity_refresh_scratch; do
  bin=$(cargo test --release -p sph_cfd --features mpi-routing --test $t --no-run --message-format=json 2>/dev/null \
        | python3 -c 'import sys,json
for l in sys.stdin:
    try: m=json.loads(l)
    except: continue
    if m.get("reason")=="compiler-artifact" and m.get("executable") and m["target"]["name"]==sys.argv[1]: print(m["executable"])' $t | tail -1)
  for np in 1 2 4 8; do
    mpirun --oversubscribe -np $np "$bin" --nocapture > "$OUT/${t}_np$np.log" 2>&1; r=$?
    echo "$t np=$np rc=$r" | tee -a "$OUT/rc.txt"; rc=$((rc|r))
  done
done
exit $rc
