# bench_vf_volume_conservation (Gate 1)

Conservative solid volume-fraction deposition from moving granular SPH particles
(`dev_soil_sph`) onto a finite-volume CFD mesh (`dev_field_efvm`), multi-rank
MPI decomposition invariance, and discrete adjoint gas-state interpolation.

All deposition and interpolation operators are reused directly from
`peri_cfd::deposit` and `peri_cfd::interp` via `sph_cfd::volfrac` (no
copy-paste).

## Evidence tier

Numerical / MPI / discrete-adjoint verification (DIRT standard).

## Pass bands

- **Moving SPH particles** (`grass_multi` coupling, 20 steps, `NearestCell`,
  `Trilinear`, `QuadraticBSpline`, `N_z ∈ {8, 16, 24}`): global solid volume
  error `<= 1e-13`, `0` clamped cells.
- **Multi-rank decomposition invariance** (`1×1×1`, `2×1×1`, `2×2×1`, `2×2×2`,
  `4×2×1`, plus live 4-rank OpenMPI integration test
  `crates/sph_cfd/tests/vf_mpi_volume_conservation.rs`): global volume error
  `<= 1e-13`, max cell-by-cell `|Δφ| <= 1e-14` vs. serial.
- **Discrete adjoint identity**:
  `|<I p, V>_p - <p, D V>_c| / |<p, D V>_c| <= 1e-13`.

## Result

> **Refreshed on 2026-12-31** for the new wall law of `dev_soil_sph` (`c594a9d`). The conservation errors stay at round-off. Old and new values: [`VALIDATION.md`](../VALIDATION.md#addendum-2026-12-31-new-wall-law-and-missing-layers-in-dev_soil_sph).

- **Platform:** `x86_64-linux`, `--release`, 2026-12-31
- **Moving SPH bed (all 9 cases):** max relative solid-volume error
  `1.06e-15 – 1.76e-14`, `0` clamped cells — **PASS**.
- **Multi-rank decompositions (all 5 topologies):** global volume error
  `6.12e-15 – 6.35e-15`, max cell-by-cell `|Δφ| = 1.22e-15` — **PASS**.
- **Adjoint interpolation (`NearestCell` / `Trilinear` / `QuadraticBSpline`):**
  `2.18e-15` / `1.54e-16` / `2.49e-15` — **PASS**.

![Volume conservation, MPI invariance, and adjointness](plots/volume_conservation.png)

## How to run

```bash
cargo run --release --example bench_vf_volume_conservation
uv run --with matplotlib --with numpy python3 examples/bench_vf_volume_conservation/sweep.py
```

## Where this gate is weak

Verifies exact discrete solid-volume conservation and adjointness on uniform
Cartesian meshes in the unresolved regime (`V_cell >= V_parcel`). Non-uniform or
AMR meshes are not exercised here.
