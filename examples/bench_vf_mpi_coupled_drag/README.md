# `bench_vf_mpi_coupled_drag` — 1/2/4-Rank MPI Decomposition Invariance Gate

**Evidence tier:** Numerical & parallel verification (multi-rank MPI decomposition invariance, global interphase drag-pair momentum symmetry, analytical packed-bed Ergun pressure drop, and 3-D periodic two-way momentum conservation with negative control).

## What it verifies

Exercises the MPI-distributed granular drag exchange (`granular_drag_source_mpi_system` and `assemble_granular_exchange_mpi_with_dt` in `crates/sph_cfd/src/volfrac.rs`, reusing `peri_cfd::seam::MpiCouplingBuffers` for shared grid/deposition sync and `GranularMpiBuffers` for allocation-free sparse four-pass gather → reverse-reduce → owner-closure → forward-scatter exchange) across serial (no MPI feature) and live OpenMPI runs at `1`, `2`, and `4` ranks (`mpirun --oversubscribe -np {1,2,4}`):

1. **Gate A (`ERGUN_MPI`, `ERGUN_PROFILE`) — `bench_vf_ergun_pressure_drop` under 1/2/4 ranks:**
   Settled granular SPH bed (`dev_soil_sph`, 496 free particles, `ε_bed = 0.449954`, `L_bed = 0.038747 m`) on a `1 × 1 × 80` uniform mesh (`Hllc` + `Minmod` MUSCL + `TVD-RK3` + `PointImplicit` drag, 4,000 RK3 steps / 12,000 stages) decomposed into `1×1×1`, `1×1×2`, and `1×1×4` (cutting directly through the porous bed at `z = 0.025` and `0.050 m`), across `Ergun`, `Gidaspow`, and `DiFelice` closures, `Trilinear` (B1) and `QuadraticBSpline` (B2) kernels, and two particle Reynolds numbers (`Re_p ≈ 53` and `Re_p ≈ 266`).
2. **Gate B (`MOM_MPI`) — `bench_vf_momentum_conservation` under 1/2/4 ranks:**
   Periodic 3-D moving granular SPH cloud (`8 × 8 × 8` mesh with `HaloPeriodicity::ALL`, decomposed `1×1×1`, `2×1×1`, `2×2×1`, 40 coupled steps) across all 6 cases (`Ergun`/`Gidaspow`/`DiFelice` × `RK3`/`Euler` × `PointImplicit`/`Explicit` × `Trilinear`/`QuadraticBSpline`, plus the omit-`-V_p ∇p` negative control).

Companion multi-rank integration test `crates/sph_cfd/tests/vf_mpi_coupled_drag.rs` additionally verifies per-point forces (`F_drag`, `-V_p ∇p`), per-cell CFD `rhs`, and global drag-pair symmetry against the serial oracle across all five `GranularDragLaw` closures (`Ergun`, `MacDonald`, `WenYu`, `Gidaspow`, `DiFelice`) × (`PointImplicit`, `Explicit`) × (`Trilinear`, `QuadraticBSpline`) on `1`, `2`, and `4` ranks with uneven point ownership misaligned with CFD subdomains.

## Results & Pass Band

Executed in `--release` mode on **`Elizabeths-Mac-Mini-2`** (`arm64-darwin`, OpenMPI 5.0.11):

| Gate | Metric | Measured (serial / 1 / 2 / 4 ranks) | Pass band | Status |
|---|---|---|---|---|
| Gate A (`ERGUN_MPI`) | `Ergun` / `Gidaspow` `Δp` vs. compressible Ergun (`Re_p ≈ 53`, B1) | `0.272%` (all ranks) | `≤ 5.0%` | **PASS** |
| Gate A (`ERGUN_MPI`) | `Ergun` `Δp` vs. compressible Ergun (`Re_p ≈ 53`, B2 / `Re_p ≈ 266`, B1) | `4.237%` (B2), `0.828%` (`Re_p ≈ 266`) | `≤ 5.0%` | **PASS** |
| Gate A (`ERGUN_MPI`) | Global drag-pair symmetry `\|Σ_c V_c S_mom,c + Σ_p F_drag,p\| / \|Σ_p F_drag,p\|` | `6.23e-15 – 1.97e-14` | `≤ 1e-13` | **PASS** |
| Gate A (`ERGUN_MPI`) | 1/2/4-rank invariance vs. serial (`Δp`, `F_drag_z`, `F_pgrad_z`, `p(z)`) | `0.00e+00` (1 rank), `≤ 1.80e-12` (2 ranks), `≤ 3.96e-12` (4 ranks); `p(z)` `0.00e+00` | `≤ 1e-11` | **PASS** |
| Gate B (`MOM_MPI`) | Global total momentum conservation `\|ΔP_tot\| / \|P_0\|` (5 positive cases) | `3.47e-16 – 6.39e-16` | `≤ 1e-12` | **PASS** |
| Gate B (`MOM_MPI`) | Negative control (omit `-V_p ∇p`, all ranks) | `1.85e-03` | `≥ 1e-3` | **PASS** |
| Gate B (`MOM_MPI`) | Global drag-pair symmetry (all 6 cases × all ranks) | `3.12e-16 – 1.67e-15` | `≤ 1e-13` | **PASS** |
| Gate B (`MOM_MPI`) | 1/2/4-rank trajectory invariance vs. serial (`P_gas`, `P_solid`, `F_drag`, `F_pgrad`) | `0.00e+00` (all 6 cases × 1/2/4 ranks) | `≤ 1e-11` | **PASS** |
| Integration test | `vf_mpi_coupled_drag` (`mpirun -np {1,2,4}`, 5 closures × 2 integrators × 2 kernels) | 1/1, 2/2, 4/4 ranks PASS | per-pt/cell `≤ 1e-12`; pair `≤ 1e-13` | **PASS** |

## Run & regenerate plots

```bash
# Run serial + 1/2/4-rank MPI sweep and regenerate plots:
python3 examples/bench_vf_mpi_coupled_drag/sweep.py

# Regenerate plot from committed results.csv without rerunning simulations:
python3 examples/bench_vf_mpi_coupled_drag/sweep.py --from-csv examples/bench_vf_mpi_coupled_drag/results.csv

# Run companion multi-rank unit/integration test:
TEST_BIN=$(cargo test --release -p sph_cfd --features mpi-routing --test vf_mpi_coupled_drag --no-run --message-format=json \
  | python3 -c "import sys,json; exes=[d['executable'] for l in sys.stdin if l.startswith('{') for d in [json.loads(l)] if d.get('executable')]; print(exes[-1])")
for np in 1 2 4; do mpirun --oversubscribe -np $np "$TEST_BIN" --nocapture; done
```

## Plots

![1/2/4-rank MPI decomposition invariance for Ergun packed bed and 3-D periodic momentum conservation](plots/mpi_coupled_drag_invariance.png)

## Honest weaknesses

1. **Duplicate CSR routing tables alongside `MpiCouplingBuffers`:** `peri_cfd::seam::MpiCouplingBuffers` keeps its internal sparse reverse-reduce (`reverse_reduce_f64`) and forward-scatter (`forward_exchange_closure`) helpers private. `sph_cfd::volfrac` therefore reuses `MpiCouplingBuffers` for `global_grid` and `deposit_points_system` point sync, while maintaining a companion flat-SoA `GranularMpiBuffers` for the drag gather/reduce/scatter passes. Promoting those two exchange primitives to `pub` in `peri_cfd` would eliminate the duplicate routing metadata.
2. **Gate B advances SPH with `sph_substeps = 0` (direct CFD impulse kick):** Matching serial `bench_vf_momentum_conservation`, Gate B applies `Δv = F_step · dt_cfd / m` directly to local SPH atoms rather than stepping `dev_soil_sph`'s internal Verlet/contact loop (`sph_substeps > 0`). While this isolates exact two-way momentum conservation across MPI ranks without timestep mismatch, it does not test multi-rank SPH particle migration (`comm::exchange`) during active fluidization or cratering.
3. **1-D decomposition in Gate A and modest rank counts (`1/2/4`):** Gate A uses the `1 × 1 × 80` Ergun geometry (`1×1×1`, `1×1×2`, `1×1×4`), and Gate B uses `8 × 8 × 8` (`1×1×1`, `2×1×1`, `2×2×1`). Neither tests 3-D `2×2×2` (8-rank) decomposition, strong/weak wall-time scaling at large particle counts, or heterogeneous MPMD (`sph` ranks ≠ `cfd` ranks) communicator splits.
4. **Gate A `1e-12` floating-point drift over 12,000 RK3 stages:** While Gate B achieves exact `0.00e+00` 1/2/4-rank invariance over 40 steps, Gate A exhibits up to `3.96e-12` relative difference in `F_pgrad_z` / `Δp` (`ergun_bspline_re53` at 4 ranks) due to floating-point addition-order differences across rank-boundary stencil reductions accumulated over 12,000 RK3 stages (still well inside the `1e-11` pass band).
