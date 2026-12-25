# `bench_vf_mpi_coupled_drag` — 1/2/4/8-Rank MPI Decomposition Invariance & Active-SPH Migration Gate

**Evidence tier:** Numerical & parallel verification (multi-rank 1/2/4/8-rank MPI decomposition invariance including 3-D `2×2×2`, global interphase drag-pair momentum symmetry, analytical packed-bed Ergun pressure drop, 3-D periodic two-way momentum conservation with negative control, and active-SPH-stepping fluidization with live `dev_soil_sph` `comm::exchange` particle migration).

## What it verifies

Exercises the MPI-distributed granular drag exchange (`granular_drag_source_mpi_system` and `assemble_granular_exchange_mpi_with_dt` in `crates/sph_cfd/src/volfrac.rs`, reusing `peri_cfd::seam::MpiCouplingBuffers` directly for bounding-box CSR routing and `reverse_reduce_f64` / `forward_exchange_closure` exchanges, paired with flat-SoA `GranularExchangeScratch` and migration-safe `SphVolFracForceData` `AtomData`) across serial (no MPI feature) and live OpenMPI runs at `1`, `2`, `4`, and `8` ranks (`mpirun --oversubscribe -np {1,2,4,8}`):

1. **Gate A (`ERGUN_MPI`, `ERGUN_PROFILE`) — `bench_vf_ergun_pressure_drop` under 1/2/4/8 ranks:**
   Settled granular SPH bed (`dev_soil_sph`, 496 free particles, `ε_bed = 0.449954`, `L_bed = 0.038747 m`) on a `1 × 1 × 80` uniform mesh (`Hllc` + `Minmod` MUSCL + `TVD-RK3` + `PointImplicit` drag, 4,000 RK3 steps / 12,000 stages) decomposed into `1×1×1`, `1×1×2`, `1×1×4`, and `1×1×8` (cutting directly through the porous bed), across `Ergun`, `Gidaspow`, and `DiFelice` closures, `Trilinear` (B1) and `QuadraticBSpline` (B2) kernels, and two particle Reynolds numbers (`Re_p ≈ 53` and `Re_p ≈ 266`).
2. **Gate B (`MOM_MPI`) — `bench_vf_momentum_conservation` under 1/2/4/8 (`2×2×2`) ranks:**
   Periodic 3-D moving granular SPH cloud (`8 × 8 × 8` mesh with `HaloPeriodicity::ALL`, decomposed `1×1×1`, `2×1×1`, `2×2×1`, `2×2×2`, 40 coupled steps) across all 6 cases (`Ergun`/`Gidaspow`/`DiFelice` × `RK3`/`Euler` × `PointImplicit`/`Explicit` × `Trilinear`/`QuadraticBSpline`, plus the omit-`-V_p ∇p` negative control).
3. **Gate C (`FLUIDIZE_MPI`) — Active-SPH-stepping (`sph_substeps = 2 > 0`) 3-D fluidization under 1/2/4/8 (`2×2×2`) ranks:**
   Fluidizing granular SPH bed (`dev_soil_sph`, 512 free + 128 frozen floor particles, `CorePlugins` + `SphDefaultPlugins` + `SphGravityPlugin`) on an `8 × 8 × 16` mesh (`x`/`y` periodic with `HaloPeriodicity::on([true, true, false])`, `z` supercritical oblique `SubsonicInflow` → `PressureOutlet`, decomposed `1×1×1`, `2×1×1`, `2×2×1`, `2×2×2`, 120 coupled steps × 2 SPH substeps = 240 live Verlet steps) across `Gidaspow`/B1 and `DiFelice`/B2. Verifies live `dev_soil_sph` `comm::exchange` particle migration across `x`, `y`, and `z` rank boundaries (`n_migrated = 128 / 224 / 260` on `2 / 4 / 8` ranks), exact global particle conservation (`512 → 512`), bed upward lift (`Δz_cm ≈ 2.96 mm`), global drag-pair symmetry, and 1/2/4/8-rank trajectory invariance (`P_gas`, `P_sph`, `F_drag`, `F_pgrad`, unwrapped `r_cm`).

Companion multi-rank integration test `crates/sph_cfd/tests/vf_mpi_coupled_drag.rs` additionally verifies per-point forces (`F_drag`, `-V_p ∇p`), per-cell CFD `rhs`, and global drag-pair symmetry against the serial oracle across all five `GranularDragLaw` closures (`Ergun`, `MacDonald`, `WenYu`, `Gidaspow`, `DiFelice`) × (`PointImplicit`, `Explicit`) × (`Trilinear`, `QuadraticBSpline`) on `1`, `2`, `4`, and `8` (`2×2×2`) ranks with uneven point ownership misaligned with CFD subdomains.

## Results & Pass Band

Executed in `--release` mode on **`Elizabeths-Mac-Mini-2`** (`arm64-darwin`, OpenMPI 5.0.11):

| Gate | Metric | Measured (serial / 1 / 2 / 4 / 8 ranks) | Pass band | Status |
|---|---|---|---|---|
| Gate A (`ERGUN_MPI`) | `Ergun` / `Gidaspow` `Δp` vs. compressible Ergun (`Re_p ≈ 53`, B1) | `0.272%` (all ranks) | `≤ 5.0%` | **PASS** |
| Gate A (`ERGUN_MPI`) | `Ergun` `Δp` vs. compressible Ergun (`Re_p ≈ 53`, B2 / `Re_p ≈ 266`, B1) | `4.237%` (B2), `0.828%` (`Re_p ≈ 266`) | `≤ 5.0%` | **PASS** |
| Gate A (`ERGUN_MPI`) | Global drag-pair symmetry `\|Σ_c V_c S_mom,c + Σ_p F_drag,p\| / \|Σ_p F_drag,p\|` | `3.77e-15 – 1.97e-14` | `≤ 1e-13` | **PASS** |
| Gate A (`ERGUN_MPI`) | 1/2/4/8-rank invariance vs. serial (`Δp`, `F_drag_z`, `F_pgrad_z`, `p(z)`) | `0.00e+00` (1), `≤ 1.80e-12` (2), `≤ 3.96e-12` (4), `≤ 2.49e-12` (8); `p(z)` `0.00e+00` | `≤ 1e-11` | **PASS** |
| Gate B (`MOM_MPI`) | Global total momentum conservation `\|ΔP_tot\| / \|P_0\|` (5 positive cases) | `3.47e-16 – 6.39e-16` | `≤ 1e-12` | **PASS** |
| Gate B (`MOM_MPI`) | Negative control (omit `-V_p ∇p`, all ranks) | `1.85e-03` | `≥ 1e-3` | **PASS** |
| Gate B (`MOM_MPI`) | Global drag-pair symmetry (all 6 cases × all ranks) | `2.48e-16 – 1.67e-15` | `≤ 1e-13` | **PASS** |
| Gate B (`MOM_MPI`) | 1/2/4/8-rank trajectory invariance vs. serial (`P_gas`, `P_solid`, `F_drag`, `F_pgrad`) | `0.00e+00` (all 6 cases × 1/2/4/8 ranks) | `≤ 1e-11` | **PASS** |
| Gate C (`FLUIDIZE_MPI`) | Live `comm::exchange` particle migrations (`512` free particles) | `128` (2 ranks), `224` (4 ranks), `260` (8 ranks `2×2×2`); `512 → 512` conserved | `> 0` (`ranks ≥ 2`); exact count | **PASS** |
| Gate C (`FLUIDIZE_MPI`) | Bed fluidization lift `Δz_cm` & global drag-pair symmetry | `2.958e-3 m` (Gidaspow/B1), `2.963e-3 m` (DiFelice/B2); pair `1.73e-15 – 4.21e-14` | `Δz_cm > 0`; pair `≤ 1e-13` | **PASS** |
| Gate C (`FLUIDIZE_MPI`) | 1/2/4/8-rank trajectory invariance vs. serial (`P_gas`, `P_solid`, `F_drag`, `F_pgrad`, unwrapped `r_cm`) | `≤ 2.28e-13` (Gidaspow/B1), `≤ 1.07e-29` (DiFelice/B2) | `≤ 1e-11` | **PASS** |
| Integration test | `vf_mpi_coupled_drag` (`mpirun -np {1,2,4,8}`, 5 closures × 2 integrators × 2 kernels) | 1/1, 2/2, 4/4, 8/8 ranks PASS | per-pt/cell `≤ 1e-12`; pair `≤ 1e-13` | **PASS** |

## Run & regenerate plots

```bash
# Run serial + 1/2/4/8-rank MPI sweep and regenerate plots:
python3 examples/bench_vf_mpi_coupled_drag/sweep.py

# Run sweep without matplotlib (e.g., on compute nodes) and plot locally from CSV:
python3 examples/bench_vf_mpi_coupled_drag/sweep.py --no-plot
uv run --with matplotlib python3 examples/bench_vf_mpi_coupled_drag/sweep.py --from-csv examples/bench_vf_mpi_coupled_drag/results.csv

# Run companion multi-rank unit/integration test:
TEST_BIN=$(cargo test --release -p sph_cfd --features mpi-routing --test vf_mpi_coupled_drag --no-run --message-format=json \
  | python3 -c "import sys,json; exes=[d['executable'] for l in sys.stdin if l.startswith('{') for d in [json.loads(l)] if d.get('executable')]; print(exes[-1])")
for np in 1 2 4 8; do mpirun --oversubscribe -np $np "$TEST_BIN" --nocapture; done
```

## Plots

![1/2/4/8-rank MPI decomposition invariance for Ergun packed bed, 3-D periodic momentum conservation, and active-SPH fluidization with live particle migration](plots/mpi_coupled_drag_invariance.png)

## Honest weaknesses

1. **SPMD communicator only (no MPMD split):** Gates A, B, and C run in SPMD mode where SPH and CFD share the same MPI communicator and rank count (`1/2/4/8`). Heterogeneous MPMD splits (`sph` ranks ≠ `cfd` ranks via `grass_multi` topology routing) and strong/weak wall-time scaling at large particle counts (`N ≥ 10^5`) remain untested.
2. **Gate B advances SPH with `sph_substeps = 0` (direct CFD impulse kick):** Matching serial `bench_vf_momentum_conservation`, Gate B applies `Δv = F_step · dt_cfd / m` directly to local SPH atoms to isolate exact two-way momentum conservation without Verlet timestep mismatch. Active SPH stepping (`sph_substeps = 2 > 0`) and live `comm::exchange` migration are verified separately in Gate C (which has open `z` inflow/outlet boundaries rather than a closed momentum box).
3. **Gate C fluidization horizon is short (`120` coupled steps / `240` SPH steps, `t_sph = 1.2 ms`):** Chosen to keep the full 5-run (`serial` + `1/2/4/8` ranks) invariance sweep fast while moving over half the bed (`260 / 512` free particles) across `x`, `y`, and `z` rank boundaries on `2×2×2`. Long-time bed expansion/slugging or impinging-jet cratering at `8+` ranks is not exercised here.
4. **Gate A `1e-12` floating-point drift over 12,000 RK3 stages:** While Gate B achieves exact `0.00e+00` 1/2/4/8-rank invariance over 40 steps and Gate C achieves `≤ 2.28e-13` over 120 steps, Gate A exhibits up to `3.96e-12` relative difference in `F_pgrad_z` / `Δp` (`ergun_bspline_re53` at 4 ranks) due to floating-point addition-order differences across rank-boundary stencil reductions accumulated over 12,000 RK3 stages (still well inside the `1e-11` pass band).
5. **Gate C does not balance the exchanged impulse:** The CFL-limited gas step (`1.70e-6 s` at the first exchange) is shorter than the SPH interval (`1.0e-5 s`), so parcels feel each force about `5.9×` longer than the gas does. The gate tests rank invariance and per-stage force symmetry only, and calls `allow_unequal_exchange_intervals` to say so.
