#!/usr/bin/env bash
# Build both MPI Shields tests and run them at np=1/2/4/8; logs to parity_out/<tag>/
set -u
tag="$1"
out="${PARITY_OUT:-parity_out}/$tag"; mkdir -p "$out"
{ uname -srm; rustc -V; mpirun --version | head -1; echo "MAC_RUN_HOST=${MAC_RUN_HOST:-none}"; } > "$out/env.txt" 2>&1
cargo test --release -p sph_cfd --features mpi-routing --test mpi_shields_positivity_guard --test mpi_shields_sink --no-run --message-format=json > "$out/build.json" 2> "$out/build.log"
brc=$?; echo "build_rc=$brc" >> "$out/env.txt"
[ $brc -eq 0 ] || { tail -40 "$out/build.log"; exit $brc; }
rc_all=0
for t in mpi_shields_positivity_guard mpi_shields_sink; do
  bin=$(python3 -c "
import json,sys
for l in open('$out/build.json'):
    try: m=json.loads(l)
    except: continue
    if m.get('reason')=='compiler-artifact' and m.get('target',{}).get('name')=='$t' and m.get('executable'): print(m['executable'])
" | tail -1)
  echo "$t bin=${bin##*/}" >> "$out/env.txt"
  for np in 1 2 4 8; do
    timeout 900 mpirun --oversubscribe -np $np "$bin" --nocapture > "$out/${t}_np${np}.log" 2>&1
    rc=$?; echo "$t np=$np rc=$rc" | tee -a "$out/rc.txt"
    [ $rc -eq 0 ] || rc_all=1
  done
done
grep -h "^MPI_SHIELDS" "$out"/*.log
exit $rc_all
