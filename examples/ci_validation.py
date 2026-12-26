#!/usr/bin/env python3
"""Run the dev_couple_sph_cfd validation sweeps expected to be green in stock CI.

The full examples directory intentionally also contains honest known-fail,
MPI-only, and long-running 3-D PSI campaign benchmarks. Keep those exclusions
explicit here so the CI coverage decision is reviewable instead of hiding
behind a one-off command.
"""

from __future__ import annotations

import argparse
import os
import subprocess
import sys
from pathlib import Path


REPO_ROOT = Path(__file__).resolve().parents[1]

Sweep = tuple[str, tuple[str, ...]]

# Fast, deterministic, stock no-MPI verification & validation gates for PR CI.
# Covers volume conservation + adjointness (Gate 1), well-balanced still-bed
# uniform-gas preservation (Gate 2), and two-way momentum conservation (Gate 5).
SMOKE_SWEEPS: list[Sweep] = [
    ("examples/bench_vf_volume_conservation/sweep.py", ()),
    ("examples/bench_vf_still_bed_uniform_gas/sweep.py", ()),
    ("examples/bench_vf_momentum_conservation/sweep.py", ()),
]

# Full green no-MPI suite (adds Ergun pressure-drop Gate 3 and U_mf fluidization
# Gate 4 on top of the smoke verification gates).
FULL_SWEEPS: list[Sweep] = [
    ("examples/bench_vf_volume_conservation/sweep.py", ()),
    ("examples/bench_vf_still_bed_uniform_gas/sweep.py", ()),
    ("examples/bench_vf_momentum_conservation/sweep.py", ()),
    ("examples/bench_vf_ergun_pressure_drop/sweep.py", ()),
    ("examples/bench_vf_umf_fluidization/sweep.py", ()),
]

# Executable legacy imposed-flow packed-bed smoke check (formerly validation/run.sh).
# Completion proves only that this configured cross-substrate path executed;
# it does not validate a plume or crater.
PACKED_BED_SMOKE_CMD: tuple[str, ...] = (
    "cargo",
    "run",
    "--release",
    "--example",
    "packed_bed_seam",
    "--",
    "examples/packed_bed_seam/config.toml",
)

DOCUMENTED_EXCLUSIONS: dict[str, str] = {
    "examples/bench_vf_wall_jet_shields/sweep.py": (
        "documented honest FAIL on single-grain Shields magnitude in "
        "examples/VALIDATION.md (continuum mu(I) sheet-yield vs Soulsby & "
        "Whitehouse 1997); retained outside green PR CI so it cannot be "
        "mistaken for a regression"
    ),
    "examples/bench_vf_mpi_coupled_drag/sweep.py": (
        "requires multi-rank OpenMPI (mpirun -np {1,2,4,8}) and "
        "--features mpi-routing, outside the stock no-MPI validation suite"
    ),
    "examples/bench_metzger_scour/sweep.py": (
        "multi-case 3-D PSI crater sweep with documented honest FAIL on 1-g "
        "absolute depth/volume in examples/VALIDATION.md; too heavy for stock "
        "PR CI and retained outside green PR CI"
    ),
    "examples/bench_rocket_landing/sweep.py": (
        "multi-case 3-D supersonic rocket plume-surface & footpad landing "
        "campaign; crater and landing passes withdrawn on 2026-12-26 "
        "(examples/VALIDATION.md); too heavy for stock PR CI"
    ),
    "examples/bench_stubbs_sonic/sweep.py": (
        "multi-case 3-D compressible sonic-nozzle crater campaign; too heavy "
        "for stock PR CI"
    ),
    "examples/bench_psi_fluidized_landing/sweep.py": (
        "multi-case 3-D PSI fluidized-regolith landing & bearing campaign "
        "(Cases A/B/C/D + CFD/SPH ladder + MPI + 1080p MP4); plume and "
        "resolution passes withdrawn on 2026-12-26 "
        "(examples/VALIDATION.md); too heavy for stock PR CI"
    ),
}


def format_sweep(sweep: Sweep) -> str:
    path, extra_args = sweep
    if extra_args:
        return " ".join((path, *extra_args))
    return path


def sweep_paths(sweeps: list[Sweep]) -> set[str]:
    return {path for path, _ in sweeps}


def discover_sweeps() -> set[str]:
    return {
        path.relative_to(REPO_ROOT).as_posix()
        for path in (REPO_ROOT / "examples").rglob("sweep.py")
    }


def validate_manifest() -> bool:
    discovered = discover_sweeps()
    run_paths = sweep_paths(FULL_SWEEPS)
    excluded_paths = set(DOCUMENTED_EXCLUSIONS)
    accounted = run_paths | excluded_paths

    missing = sorted(discovered - accounted)
    stale = sorted(accounted - discovered)
    duplicate_runs = sorted(
        path
        for path in run_paths
        if sum(1 for sweep_path, _ in FULL_SWEEPS if sweep_path == path) > 1
    )

    if not missing and not stale and not duplicate_runs:
        return True

    print("CI validation manifest is inconsistent:")
    for path in missing:
        print(f"  MISSING {path}")
    for path in stale:
        print(f"  STALE {path}")
    for path in duplicate_runs:
        print(f"  DUPLICATE {path}")
    return False


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--suite",
        choices=("smoke", "full"),
        default="smoke",
        help="validation suite to run (default: smoke)",
    )
    parser.add_argument(
        "--list",
        action="store_true",
        help="list selected sweeps, documented exclusions, and accounting",
    )
    parser.add_argument(
        "--skip-packed-bed-smoke",
        action="store_true",
        help="skip the legacy packed_bed_seam executable smoke run",
    )
    return parser.parse_args()


def main() -> int:
    args = parse_args()
    sweeps = SMOKE_SWEEPS if args.suite == "smoke" else FULL_SWEEPS

    if not validate_manifest():
        return 2

    if args.list:
        for sweep in sweeps:
            print(format_sweep(sweep))
        if not args.skip_packed_bed_smoke:
            print(f"[smoke] {' '.join(PACKED_BED_SMOKE_CMD)}")
        print("\nDocumented exclusions from stock no-MPI green CI:")
        for sweep, reason in DOCUMENTED_EXCLUSIONS.items():
            print(f"{sweep}: {reason}")
        print(
            "\nAccounting: "
            f"{len(FULL_SWEEPS)} run + {len(DOCUMENTED_EXCLUSIONS)} excluded = "
            f"{len(discover_sweeps())} discovered sweep.py drivers"
        )
        return 0

    python = os.environ.get("BENCH_PYTHON", sys.executable)
    timeout_s = int(os.environ.get("SPH_CFD_CI_BENCH_TIMEOUT", "1800"))
    failures: list[str] = []

    print(f"dev_couple_sph_cfd CI validation sweeps ({args.suite}):")
    for sweep in sweeps:
        sweep_path, extra_args = sweep
        print(f"  RUN {format_sweep(sweep)}")
        try:
            proc = subprocess.run(
                [python, sweep_path, *extra_args],
                cwd=REPO_ROOT,
                timeout=timeout_s,
                check=False,
            )
        except subprocess.TimeoutExpired:
            print(f"  TIMEOUT {format_sweep(sweep)} after {timeout_s}s")
            failures.append(f"{format_sweep(sweep)} (timeout)")
            continue

        if proc.returncode == 0:
            print(f"  PASS {format_sweep(sweep)}")
        else:
            print(f"  FAIL {format_sweep(sweep)} exit={proc.returncode}")
            failures.append(f"{format_sweep(sweep)} (exit {proc.returncode})")

    if not args.skip_packed_bed_smoke:
        print(f"  RUN {' '.join(PACKED_BED_SMOKE_CMD)}")
        try:
            proc = subprocess.run(
                list(PACKED_BED_SMOKE_CMD),
                cwd=REPO_ROOT,
                timeout=timeout_s,
                check=False,
            )
        except subprocess.TimeoutExpired:
            print(f"  TIMEOUT packed_bed_seam after {timeout_s}s")
            failures.append("packed_bed_seam (timeout)")
        else:
            if proc.returncode == 0:
                print("  PASS packed_bed_seam (smoke only; not physical validation)")
            else:
                print(f"  FAIL packed_bed_seam exit={proc.returncode}")
                failures.append(f"packed_bed_seam (exit {proc.returncode})")

    print("\nDocumented exclusions from stock no-MPI green CI:")
    for sweep, reason in DOCUMENTED_EXCLUSIONS.items():
        print(f"  SKIP {sweep}: {reason}")

    if failures:
        print("\nCI VALIDATION FAILED")
        for failure in failures:
            print(f"  {failure}")
        return 1

    print("\nCI VALIDATION PASSED")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
