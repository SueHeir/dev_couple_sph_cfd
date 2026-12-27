#!/usr/bin/env bash
# Run the erosion pilot of PILOT.md in two stages.
#
#   run_pilot.sh [jobs]          stage 1: runs 1 to 3, then requirements 1 to 4
#   run_pilot.sh stage2 [jobs]   stage 2: runs 4 to 11, once stage 1 is finished
#
# jobs defaults to 3. Started again, it skips finished runs and repeats the others from the
# beginning. MAX_HOURS sets the time limit of one run (default 12). T_END replaces the end time
# of the runs it starts: to repeat one that reached onset too late, delete its .log first.
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")/../.."
export OMP_NUM_THREADS=1
stop() { echo "run_pilot.sh: $*" >&2; exit 2; }

stage=1
if [ "${1:-}" = stage2 ]; then stage=2; shift; fi
jobs=${1:-3}
[[ $# -le 1 && $jobs =~ ^[1-9][0-9]*$ ]] || stop "usage: run_pilot.sh [stage2] [jobs]"
max_secs=$((${MAX_HOURS:-12} * 3600))

# The pilot needs the wall law in which granular walls carry their full friction.
walls=$(cargo metadata --locked --format-version 1 | python3 -I -c '
import json, os, sys
print([os.path.dirname(p["manifest_path"]) for p in json.load(sys.stdin)["packages"]
       if p["name"] == "soil_sph_physics"][0] + "/src/lib.rs")')
# Defined once and used at least once.
[ "$(grep -c 'no_slip_wall_gradient(' "$walls")" -ge 2 ] ||
  stop "the locked dev_soil_sph has the old wall law, see 'Before it starts' in PILOT.md"

bin=$(cargo build --locked --release --example bench_stubbs_sonic --message-format=json |
  python3 -I -c '
import json, sys
print([m["executable"] for m in map(json.loads, sys.stdin)
       if m.get("reason") == "compiler-artifact" and m.get("executable")][-1])')
build=$(sha256sum "$bin" | cut -d' ' -f1)

out=examples/bench_stubbs_sonic/out/pilot
if [ -e "$out/build.txt" ]; then
  [ "$(head -n 1 "$out/build.txt")" = "$build" ] ||
    stop "$out holds runs of another build. Move it away to start afresh."
else
  version=$(git rev-parse HEAD; git status --short --untracked-files=no
    grep -m1 dev_soil_sph Cargo.lock)
  mkdir -p "$out"
  printf '%s\n' "$build" "$version" > "$out/build.txt"
fi
exec 9> "$out/lock"
flock -n 9 || stop "runs in $out are still going"

# A finished run has a .log. Until then its files end in .part.
run() {
  read -r tag args <<< "$1"
  if [ -e "$out/$tag.log" ]; then echo "$tag already finished, skipped"; return; fi
  local code=0
  # shellcheck disable=SC2086 # the flags are separate words
  "$bin" --pilot --tag "$tag" --max-secs "$max_secs" --out-csv "$out/$tag.csv.part" \
    --profile-csv "$out/${tag}_profile.csv.part" $args ${T_END:+--t-end "$T_END"} \
    > "$out/$tag.log.part" 2>&1 || code=$?
  if [ $code != 0 ]; then
    echo "$tag FAILED with exit code $code, see $out/$tag.log.part"
  elif grep -q '^WALL_CAP' "$out/$tag.log.part"; then
    echo "$tag INCOMPLETE: stopped by the time limit, raise MAX_HOURS"
  elif ! grep -q '^DONE' "$out/$tag.log.part"; then
    echo "$tag INCOMPLETE: no end line in $out/$tag.log.part"
  else
    for part in "$out/$tag.csv" "$out/${tag}_profile.csv" "$out/$tag.log"; do
      mv "$part.part" "$part"
    done
    echo "$tag done"
    return
  fi
  return 1
}
export bin out max_secs
export -f run

refined="--nx 32 --nz 55 --spacing 0.00625 --dt-sph 4.5e-5 --h-bed 0.075 --cfd-init-substeps 10600 --cfd-substeps 200"
stage1="02_refined $refined
01_base --t-end 0.5
03_parcels --spacing 0.00625 --dt-sph 4.5e-5 --h-bed 0.075"
stage2="07_box --half-xy 0.152 --nx 36 --t-end 0.4
11_refined_quadratic $refined --quadratic-kernel
08_deep --h-bed 0.144 --nz 39 --t-end 0.4
06_gas_time --cfd-substeps 300
09_erosion --erosion
04_narrow --jet-spread 0.086
05_wide --jet-spread 0.102
10_no_drag --severed-drag"

if [ $stage = 1 ]; then
  runs=$stage1
else
  runs=$stage2
  while read -r tag _; do
    [ -e "$out/$tag.log" ] || stop "stage 1 is not finished: $tag is missing"
  done <<< "$stage1"
fi
# Longest first.
xargs -P "$jobs" -d '\n' -I{} bash -c 'run "$1"' _ {} <<< "$runs" ||
  stop "some runs did not finish. Start the script again to repeat only those."
[ $stage = 2 ] || python3 -I examples/bench_stubbs_sonic/pilot_check.py "$out"
