# Cross-architecture check: MPI Shields sink and positivity guard

This directory holds the evidence for the 2026-12-09 cross-architecture re-run of two
MPI integration tests in `crates/sph_cfd/tests/`:

- `mpi_shields_positivity_guard`: serial vs MPI parity of the collective cell-level
  momentum positivity guard in the sub-grid Shields reaction sink;
- `mpi_shields_sink`: 1/2/4/8-rank invariance of the two-way `PostFlux` RK-stage
  Shields sink.

Both tests were first verified on `x86_64-unknown-linux-gnu` only. This run repeats them
on `aarch64-apple-darwin` and compares the two platforms.

## Reproduce

    ./examples/verify_mpi_shields_cross_arch/run_parity.sh <tag>          # local
    ~/projects/fleet/bin/mac-run --pull parity_out -- \
        './examples/verify_mpi_shields_cross_arch/run_parity.sh mac'      # Mac mini

The script builds both tests (`--release --features mpi-routing`), runs each under
`mpirun --oversubscribe -np {1,2,4,8}` with a 900 s cap per run, and writes logs to
`parity_out/<tag>/`. `parity_out/` is scratch output and is not committed.

## Committed results

| File | Content |
|---|---|
| `results/x86_summary.txt` | every `MPI_SHIELDS_*` line, `elizabeth-hpc`, `x86_64-linux`, rustc 1.96.1, OpenMPI 5.0.10 |
| `results/mac_summary.txt` | the same lines, `Elizabeths-Mac-Mini` (mac-run host `mini-1`), `aarch64-apple-darwin`, rustc 1.100.1, OpenMPI 5.0.11 |
| `results/*_env.txt` | host, toolchain, and the exit code of each of the 8 runs |

`cmp results/x86_summary.txt results/mac_summary.txt` reports no difference. The two
files are byte-identical. See `examples/VERIFICATION.md`, addendum of 2026-12-09, for
the bands and the limits of this check.
