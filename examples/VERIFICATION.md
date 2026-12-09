# dev_couple_sph_cfd Numerical and Software Verification

This document records evidence that `dev_couple_sph_cfd` is numerically stable,
reproducible, parallel-correct, and wired through its public APIs as intended. These
checks are important release gates, but they are **not** independent evidence that
the coupled SPH↔CFD physics reproduces an experiment, a theory, or another solver.

Scientific validation and cross-code comparisons live in
[`VALIDATION.md`](VALIDATION.md).

> **Headline: the repository's verification surface is three self-consistent unit
> tests, one exact-equality MPI routing demo, and four fail-closed guard scripts.
> There is no convergence study of any kind, no determinism or restart check, and no
> decomposition-invariance comparison of a coupled result.** As of 2026-11-28 the
> Rust half cannot be executed at all: every `cargo` invocation exits **101** because
> the dependency `dev_soil_sph` no longer compiles against upstream `soil`. Full exit
> codes and the resolved dependency commits are in
> [`VALIDATION.md` § Execution status](VALIDATION.md#execution-status) and are not
> repeated here; each entry below records only its own result.

Results are labelled `[run]` (measured for this index, queue jobs `5892` / `5913`,
2026-11-28, worktree at `b6a489f`) or `[committed]` (taken from material already in
the repository). The repository commits no numeric output, so there is no
`[committed]` numeric result to fall back on anywhere.

## Numerical verification

### Root-finder convergence — `measure_umf` and `drag_to_weight_speed`

Both scalar inversions in the repository are fixed-iteration bisections on a bracket,
with no tolerance test and no convergence diagnostic:

| Function | Bracket | Iterations | Final interval |
|---|---|---|---|
| `bed.rs:131` `measure_umf` | `[1e-5, 50]` m/s | 200 | `≈ 50 / 2²⁰⁰` |
| `uniform_inflow_surface_seam/main.rs:141` `drag_to_weight_speed` | `[1e-4, 500]` m/s | 200 | `≈ 500 / 2²⁰⁰` |

**Band and result.** The `measure_umf` inversion is checked by the unit test
`force_balance_measurement_uses_drag_pressure_gradient_and_buoyancy`
(`bed.rs:186`), which requires the net force at the returned velocity to vanish to a
relative `1e-12`. The closed-form root used by the analytic brackets is checked
separately by `force_balance_solution_satisfies_packed_bed_quadratic`
(`reference.rs:39`), also at `1e-12`. **PASS** `[run]`, but only out-of-tree — in-tree
`cargo test --workspace` exits **101**; lifting `bed.rs`/`drag.rs`/`reference.rs`
verbatim into scratch crates gave exit **0** on all three tests (jobs local + `5913`).

**Honest read.** 200 bisections over those brackets reach floating-point resolution
long before iteration 200, so these are converged by construction rather than by
verification — the iteration count is simply generous. Both tests are
**self-consistent**: each substitutes the returned root back into the *same*
expression the solver minimized, so they confirm the root-finder found a root of its
own residual and nothing more. Neither detects a wrong force model, a wrong
coefficient, or a wrong `ε` power — a corrupted closure still has a well-converged
root. There is also no guard against the root lying *at* a bracket end: a
configuration whose true `U_mf` exceeds 50 m/s would silently return 50, and
`drag_to_weight_speed` would silently return 500, with no warning and no failing
assertion.

### Timestep, mesh, and particle-count convergence

**Absent.** There is no convergence ladder anywhere in the repository. Grepping the
three examples and the crate finds no refinement sweep, no Richardson/observed-order
fit, and no self-convergence check. The relevant resolutions are each set once, in
one place, by configuration:

- `packed_bed_seam/config.toml`: `sph_dt = 1.0e-5`, `spacing = 0.005`, gas mesh
  `8 × 8 × 40`, `settle_steps = 1200`, `dyn_steps = 2500`.
- `uniform_inflow_surface_seam/config.toml`: `sph_dt = 2.0e-5`, `spacing = 4.0e-3`,
  gas mesh `60 × 4 × 16`, `settle_steps = 4000`, `dyn_steps = 800`.
- The only adaptive numerical control is the CFD solver's `cfl = 0.25` in
  `uniform_inflow_surface_seam` (`main.rs:422`); `packed_bed_seam` attaches no
  `SolverPlugin` at all, so it has no CFL condition to satisfy.

**Honest read.** This is the largest verification gap in the repository, and it
undercuts everything in `VALIDATION.md`: without a refinement study, no printed
diagnostic can be separated from its discretization error. The gas mesh in
`packed_bed_seam` is 8 cells across a 2 cm bed while the deposition mesh uses
`2 × spacing = 1 cm` cells, so the `ε` field the closure consumes is resolved by a
handful of cells; nothing establishes that the reported `U_mf` is insensitive to
either. `dev_field_efvm` demonstrates the missing pattern on the CFD tier it depends
on (`isentropic_vortex_convergence`, `isentropic_vortex_muscl_convergence`, which
assert a fitted order ≥ 1.8), and `dev_soil_sph`'s `column_collapse` carries a
three-spacing resolution ladder (`config_a/b/c`) on the SPH tier. Neither pattern has
been applied to the seam.

### Two-way momentum-exchange residual

`coupled_seam_system` (`seam.rs:188`–`:214`) sums total local gas momentum before and
after `cfd_ibm::coupling::apply_momentum_sink`, and compares the change with the
analytic impulse `−Σ F_drag·dt`, reporting
`‖Δm − impulse‖ / ‖impulse‖` as `CoupledSeamDiag::mom_err`. `packed_bed_seam` prints
the worst value across the dynamic sweep.

**Band.** **None.** Printed as
`two-way momentum-exchange residual (diagnostic): {worst_mom:.2e}`; the program exits
0 for any value.

**Result.** `UNAVAILABLE (build)` `[run]` — exit **101**.

**Honest read.** The quantity is exactly the right one and the identity it checks is
analytic, so this is the cheapest strong gate the repository could have; as wired it
is a number on stdout that nothing can fail. It is also a **local** sum
(`mesh.is_local_cell`) with no MPI reduction, so under a split domain it would
measure per-rank closure, not global conservation. Proposed as a gated check in
[`VALIDATION.md` § Missing validation #3](VALIDATION.md#missing-validation).

### Deposited void-fraction consistency

`deposit_worst_err` (`bed.rs:170`) reports the worst relative deviation of any
occupied local cell's deposited `ε` from the bulk `ε_bed`, for both the SPH continuum
bed and the FCC bed.

**Band.** **None** (printed as a percentage).

**Result.** `UNAVAILABLE (build)` `[run]` — exit **101**.

**Honest read.** Self-consistent by construction: `ε_bed` is computed by
`read_sph_bed` from the same parcels that are then deposited, so the check compares a
field with the mean of its own source. It verifies the binning in `nearest_center`
and the cell sizing, which is worth having, but it cannot detect a wrong voidage —
only an inconsistent one. `nearest_center` also assumes a uniform axis spacing
(`dx = cs[1] - cs[0]`) and clamps out-of-range coordinates to the end cell, so a
parcel outside the deposition mesh is silently binned into the boundary cell rather
than reported.

## Reproducibility and restart verification

### Run-to-run determinism

**Absent.** No determinism check exists. There is no seeded randomness to control —
both examples build their beds from deterministic lattices (`[[sph.insert]]` with a
fixed `spacing`; `fcc_packing` from a fixed basis) — so bitwise repeatability is
plausible, but **plausible is not verified**, and nothing would catch a future change
that introduced order-dependent accumulation. `dirt`'s
`bench_clump_insertion_determinism` and `bench_restart_determinism`, and
`dev_field_efvm`'s `restart_determinism`, are the established patterns in the stack.

### Checkpoint / restart

**Absent.** Neither example writes or reads a checkpoint. `packed_bed_seam` sets
`[output] dir = "/tmp/packed_bed_seam_dump"` in its generated SPH config, and
`run_coupled` re-settles the bed from scratch at every sweep point via
`prime_sph_and_spec`, so there is no restart path to verify.

### Figure regeneration

The repository commits exactly one figure,
`uniform_inflow_surface_seam/plots/external_comparison_ineligible.png`, regenerated by
`sweep.py`.

**Result.** **FAIL to regenerate** `[run]` — `$BENCH_PYTHON sweep.py` exits **101**.
`sweep.py` runs the coupled example *before* the reference audit (deliberately, so
that an ineligible reference cannot mask a broken executable path), and that
`cargo run` is what dies. `git status --porcelain` was empty afterwards, confirming
the committed PNG was not touched.

**Honest read.** The ordering choice is sound and the committed figure's *content* is
still accurate — it is a rendering of five static mismatch lines that
`external_reference_audit.py` still prints verbatim today `[run]`, not a plot of
simulation output — so the figure has not gone stale in the usual sense. But the
repository's only committed artifact cannot currently be reproduced from source,
which is exactly the condition a verification document exists to surface.

## MPI and parallel correctness

### Same-binary local and 3+2 split routed coupling

[`routed_sph_cfd`](routed_sph_cfd/main.rs) runs one binary and one `mode = "auto"`
TOML either locally or as a 5-rank MPI split (`sph` 3 ranks, `cfd` 2 ranks) over
GRASS's generic addressed exchange, with coupling-owned parcel/force records
(`crates/sph_cfd/src/routing.rs`) and FIELD-owned position→rank lookup
(`PartitionDirectory`).

**Band.** **Exact**, and these are the only hard numerical assertions in the whole
repository (`main.rs:62`, `:78`, `:79`):

- every decoded parcel's owner must be the receiving CFD rank —
  `assert_eq!(owners.owner_rank(parcel.center), Some(rank))`;
- the returned force count must equal the sent parcel count;
- the returned force must equal `load(parcel)` **bitwise** — no tolerance.

**Result.** `UNAVAILABLE (build)` `[run]`:
`cargo run --example routed_sph_cfd --features mpi-routing` exit **101**;
`cargo build --example routed_sph_cfd --features mpi-routing` exit **101**;
`mpirun --oversubscribe -np 5 target/debug/examples/routed_sph_cfd` exit **183**
(`prun: exe-not-accessible` — a consequence of the failed build, not an MPI fault).
This is the one path CI covers, so CI is currently red for the same reason.

**Honest read.** The contract it proves is real but narrow, and it is important not
to read it as a parallel-correctness result for the coupling:

1. **It routes 3 parcels and a toy force.** Each `sph` rank contributes one
   `RoutedParcel`, and the "CFD" side applies a hand-written
   `load(p) = 1.5·V·(u_fluid − v)` with an analytic `u_fluid`
   (`main.rs:27`–`:30`). **None of `crates/sph_cfd/src/seam.rs` runs** —
   not `coupled_seam_system`, not `macdonald_beta`, not the ∇P term, not the momentum
   sink. It verifies the *transport* of a coupling record, not the coupled physics.
2. **There is no decomposition-invariance comparison.** Nothing runs the same
   coupled case at 1 rank and at N ranks and compares trajectories, momentum, or
   energy — the check `dirt`'s `bench_mpi_decomposition` performs. The exact
   force equality above is self-referential in the same way the unit tests are: both
   sides call the same `load()`.
3. **`crates/sph_cfd/src/routing.rs` has no unit tests at all.** The encode/decode
   codec (`PARCEL_BYTES = 68`, `FORCE_BYTES = 36`), the entity-ID/frame cross-check,
   the short-payload error paths, and the duplicate-ID summation in `reduce_forces`'s
   `BTreeMap` are exercised only incidentally by the 3-parcel demo — in which no
   parcel is ever duplicated, so the summation branch is never taken.
4. Because `coupled_seam_system`'s momentum residual is a rank-local sum (above),
   even a working split run would not report global momentum closure.

### Shared-type coupling contract across the seam

The repository's hard structural requirement is that both sub-Apps resolve to **one**
`grass_app::App` and one `soil_core::Atom` type (`Cargo.toml:34`–`:43`).

**Band / result.** Enforced implicitly by `rustc`: a divergent resolution is a type
error, not a silent wrong answer, so a successful build *is* the check. **No
dedicated test exists.**

**Honest read.** Two caveats. The contract rests on Cargo unifying
same-URL/same-branch git dependencies, and there is **no `Cargo.lock`** (it is in
`.gitignore`), so the guarantee is re-derived on every resolve rather than pinned —
which is precisely how the current build breakage arrived. And the comment that
documents the mechanism is **stale**: it describes "sibling PATH deps for the shared
substrates, and a `[patch]` that redirects the SPH tier's git deps", but there is no
`[patch]` section and every dependency is `git … branch = "main"`. CI actively
*rejects* `path = "../"` dependencies, so the comment describes a layout the project
has since forbidden.

## API and integration contracts

### Case-scope guard — imposed flow only

`require_imposed_uniform_flow` (`packed_bed_seam/main.rs:125`) asserts
`flow.model == "imposed_uniform_interstitial_velocity"` and panics otherwise, with a
message naming what the case is *not* ("not a nozzle, plume, crater, or erosion
model").

**Band.** Exact string equality. **Result.** `UNAVAILABLE (build)` `[run]` — exit
**101**.

**Honest read.** A good and unusual guard: it stops a renamed or edited config from
being presented as an advancing-nozzle calculation. It is a guard on *provenance*,
not on numerics — it cannot detect a physically wrong imposed velocity, only a
mislabelled forcing model.

### Fail-closed external-reference firewall

`external_reference_audit.py` compares the live `config.toml` with the transcribed
Metzger et al. (2009) case and exits nonzero on any mismatch; `sweep.py` wraps it and
**raises if the audit ever exits zero** or omits its verdict string, so the
ineligibility cannot be silently inverted into a pass.

**Band.** Exit 1 plus the literal verdict
`EXTERNAL PSI COMPARISON: INELIGIBLE`. **Result.** **PASS (fail-closed as designed)**
`[run]` — exit **1** with all five mismatch lines emitted; full output quoted in
[`VALIDATION.md`](VALIDATION.md#uniform_inflow_surface_seam--metzger-et-al-2009-crater-depth-ineligible).
This is the one gate in the repository that ran and behaved exactly as specified.

**Honest read.** It is a *metadata* firewall: regex-parsed config fields against a
hand-transcribed reference table. It never reads the published depth series, so it
could not catch a case that matched on geometry and disagreed numerically. Its
guard-on-the-guard in `sweep.py` is the right design, but `sweep.py` itself currently
cannot reach the audit (exit **101** at its `cargo run` step), so in practice the
firewall is only exercised by invoking the audit directly.

### Dependency-hygiene gate (CI)

`.github/workflows/ci.yml` rejects private-network, SSH, and sibling-path
dependencies:
`! grep -R -E '192\.168\.|ssh://git@|path = "\.\./' --include='Cargo.toml' .`

**Band.** No match permitted. **Result.** **PASS** `[run]` — exit **0**.

**Honest read.** A genuine portability contract and the reason this repository is
publicly buildable in principle. It is also, with no `Cargo.lock`, the mechanism that
guarantees every build re-resolves five upstream tiers from `branch = "main"` —
reproducible-by-location, not reproducible-by-version.

### Feature gating

`mpi-routing` is opt-in at both levels (root `mpi-routing = ["sph_cfd/mpi-routing"]`;
crate `mpi-routing = ["grass_multi/mpi", "field_core/mpi_backend"]`), and
`routed_sph_cfd` declares `required-features = ["mpi-routing"]`, so the local
packed-bed case does not drag in MPI.

**Band / result.** Verified only by building both configurations, both
`UNAVAILABLE (build)` `[run]` (exit **101**). Default-feature and `mpi-routing`
builds are separate CI steps, so the gating is covered when CI is green.

### Unit-test inventory

Three `#[test]` functions exist in the entire repository, all in `crates/sph_cfd`:

| Test | File | Band | Result `[run]` |
|---|---|---|---|
| `beta_closures_match_published_coefficients` | `drag.rs:51` | rel. `1e-12` | PASS (out-of-tree); in-tree **101** |
| `force_balance_solution_satisfies_packed_bed_quadratic` | `reference.rs:39` | rel. `1e-12` | PASS (out-of-tree); in-tree **101** |
| `force_balance_measurement_uses_drag_pressure_gradient_and_buoyancy` | `bed.rs:186` | rel. `1e-12` | PASS (out-of-tree, job `5913`); in-tree **101** |

Nothing in `seam.rs` (366 lines), `routing.rs` (152 lines), or `config.rs` is
unit-tested, and there is no `tests/` directory. All three existing tests are
self-consistent in the sense defined in [`VALIDATION.md`](VALIDATION.md): each
restates the expression under test.

## Missing verification

Ranked by risk, and emitted as `FOLLOWUP` lines for the planner. These are
verification gaps; the physics-validation gaps are ranked separately in
[`VALIDATION.md` § Missing validation](VALIDATION.md#missing-validation). The
build breakage that blocks all of them is already owned by the in-flight goal
`ch-cfd-couplers-build-against-soil-main` and is not re-proposed.

### 1. No convergence study of any kind

Every diagnostic the repository prints is quoted at a single, unexamined resolution.

```
FOLLOWUP: bench_sph_cfd_convergence — add examples/bench_sph_cfd_convergence/ with a resolution ladder for the packed-bed seam: refine sph_dt, parcel spacing, deposition cell size and gas mesh independently, and check self-convergence of U_mf, the deposited voidage error and the momentum residual toward the finest level, with a fitted order and a committed plot. Follow dev_field_efvm/examples/isentropic_vortex_convergence for the order fit and dev_soil_sph/examples/column_collapse config_a/b/c for the ladder layout. Report the observed order honestly even if it is below design.
```

### 2. No determinism or restart check

Bitwise repeatability is plausible but unverified, so any future order-dependent
accumulation would land silently.

```
FOLLOWUP: bench_sph_cfd_determinism — add examples/bench_sph_cfd_determinism/ byte-comparing repeated packed_bed_seam runs at fixed configuration (identical runs must match exactly; a changed spacing or settle_steps must differ), following dirt/examples/bench_clump_insertion_determinism and dev_field_efvm/examples/restart_determinism. Extend to a checkpoint/resume comparison if dev_soil_sph exposes one.
```

### 3. No MPI decomposition invariance for a coupled result

`routed_sph_cfd` proves record transport with exact equality but never runs the real
seam and never compares a coupled trajectory across decompositions. The momentum
residual is additionally rank-local, so a split run reports nothing global.

```
FOLLOWUP: bench_sph_cfd_mpi_decomposition — add examples/bench_sph_cfd_mpi_decomposition/ running the same coupled packed-bed case at 1, 2 and 4 ranks and comparing parcel identity/count, total momentum, bed voidage and per-parcel positions against the single-rank trajectory, following dirt/examples/bench_mpi_decomposition. Route the real coupled_seam_system rather than routed_sph_cfd's hand-written load(), and make the two-way momentum residual an MPI-reduced global sum so the check means something under a split domain.
```

### 4. `crates/sph_cfd/src/routing.rs` is untested

152 lines of hand-rolled little-endian codec and reduction logic, with no unit test:
no round-trip property, no short/long payload error-path coverage, no entity-ID
mismatch case, and no duplicate-ID case to exercise the `reduce_forces` summation
branch.

```
FOLLOWUP: test_sph_cfd_routing_codec — add unit tests for crates/sph_cfd/src/routing.rs: encode/decode round-trip for RoutedParcel and RoutedParcelForce, exact PARCEL_BYTES/FORCE_BYTES payload sizes, rejection of truncated and oversized payloads, rejection of an entity-ID/frame mismatch, and reduce_forces summing duplicate IDs across ranks. Mirror the typed-error and test layout used by the sibling dem_cfd routing codec rather than its String errors.
```

### 5. No pin, and the only executable case is outside CI

CI runs `cargo test --workspace` and the routed example; `packed_bed_seam`,
`uniform_inflow_surface_seam`, `validation/run.sh` and both Python guards are not in
CI. With no `Cargo.lock` and five `branch = "main"` dependencies, an upstream change
can break every example without CI noticing — which is what happened.

```
FOLLOWUP: ci_sph_cfd_cover_executable_cases — extend .github/workflows/ci.yml to run validation/run.sh, examples/uniform_inflow_surface_seam/external_reference_audit.py (asserting its fail-closed nonzero exit) and sweep.py, so an upstream substrate change cannot break every executable case silently; and decide explicitly whether to commit a Cargo.lock or add a scheduled resolve-and-build canary, recording the decision in the repo README. Correct the stale Cargo.toml comment describing sibling PATH deps and a [patch] section that do not exist.
```

## Authorship and limits

Compiled with AI assistance, as was the code it describes. It changes no code, no
configuration and no pass band. Exit codes are captured directly from queue jobs
`5892` and `5913` on 2026-11-28 at worktree commit `b6a489f`. A green verification
suite would still not be scientific evidence; see
[`VALIDATION.md`](VALIDATION.md) for what this repository does and does not
establish physically.

---

## Addendum (2026-12-07): Volume-fraction (porous overlap) SPH ↔ CFD verification (`sph_cfd::volfrac`)

Executed in `--release` mode on **`Elizabeths-Mac-Mini`** /
**`Elizabeths-Mac-Mini-2`** (`aarch64-apple-darwin`). All deposition,
interpolation, and volume-averaged Euler operators are reused directly from
`peri_cfd` (`dev_couple_peri_cfd`).

| Gate | Benchmark / Test | Evidence tier | Measured result | Pass band | Status |
|---|---|---|---|---|---|
| Gate 1 | [`bench_vf_volume_conservation`](bench_vf_volume_conservation/README.md) + `vf_mpi_volume_conservation` (`mpirun -np 4`) | Conservation / MPI / adjoint | Moving SPH bed (9 cases, 3 kernels × `N_z ∈ {8,16,24}`): max vol err **`1.06e-15 – 1.75e-14`**, `0` clamped; 5 rank decompositions (`1×1×1`–`4×2×1`): vol err `6.12e-15 – 6.24e-15`, max `|Δφ| = 1.22e-15`; adjoint `9.25e-16 – 6.97e-15`; live 4-rank OpenMPI (`2×2×1`, 3 kernels × 8 moving steps): **4/4 ranks PASS** | vol/adjoint `≤ 1e-13`; `|Δφ| ≤ 1e-14`; `0` clamped | **PASS** |
| Gate 2 | [`bench_vf_still_bed_uniform_gas`](bench_vf_still_bed_uniform_gas/README.md) | Well-balancing + neg. control | Quiescent (`Gidaspow`, `DiFelice`) & parallel (`u_x = 10 m/s`), 1st-order & MUSCL (100 RK3 steps): max `|Δρ|/ρ_0 ≤ 5.18e-15`, `|Δp|/p_0 ≤ 2.76e-15`, `|Δu| ≤ 1.11e-12 m/s`; neg. controls (no `p ∇ε`): `|Δp|/p_0 = 80.6% / 76.6%` | `|Δρ|/ρ_0, |Δp|/p_0 ≤ 1e-12`; `|Δu| ≤ 1e-10`; neg. control `≥ 1e-2` | **PASS** |
| Gate 5 | [`bench_vf_momentum_conservation`](bench_vf_momentum_conservation/README.md) | Analytical conservation + neg. control | 5 positive cases (`Ergun`/`Gidaspow`/`DiFelice` × `RK3`/`Euler` × `PointImplicit`/`Explicit` × `Trilinear`/`QuadraticBSpline`, 40 steps, moving SPH): **`4.70e-16 – 6.39e-16`**; omit-`-V_p ∇p` neg. control: **`1.854e-3`** | positive `≤ 1e-12`; neg. control `≥ 1e-3` | **PASS** |
| Unit tests | `cargo test --release --workspace` | Unit | 6/6 tests pass (`sph_cfd::volfrac` drag limits, point-implicit solver residual, exact momentum conservation + 3 legacy tests) | 100% pass | **PASS** |
| MPI Coupled Drag | [`bench_vf_mpi_coupled_drag`](bench_vf_mpi_coupled_drag/README.md) + `vf_mpi_coupled_drag` (`mpirun -np {1,2,4,8}`) | MPI decomposition invariance + conservation + active-SPH migration | Executed on `Elizabeths-Mac-Mini-2` (`arm64-darwin`, OpenMPI 5.0.11), reusing `peri_cfd::seam::MpiCouplingBuffers` CSR routing directly and migration-safe `SphVolFracForceData` `AtomData`. **Gate A (`bench_vf_ergun_pressure_drop`, `1×1×80` → `1×1×{1,2,4,8}`, 4000 RK3 steps, 5 cases):** `Ergun`/`Gidaspow` `Δp` err `0.272%` (B1) / `4.237%` (B2) / `0.828%` (`Re_p ≈ 266`); drag-pair symmetry `3.77e-15 – 1.97e-14`; 1/2/4/8-rank invariance vs. serial `≤ 3.96e-12` (`p(z)` `0.00e+00`). **Gate B (`bench_vf_momentum_conservation`, `8×8×8` `HaloPeriodicity::ALL` → `1×1×1`, `2×1×1`, `2×2×1`, `2×2×2`, 6 cases, 40 steps):** positive `|ΔP_tot|/|P_0| = 3.47e-16 – 6.39e-16`; neg. control `1.85e-03`; drag-pair symmetry `2.48e-16 – 1.67e-15`; 1/2/4/8-rank trajectory invariance vs. serial **`0.00e+00`** across all 6 cases. **Gate C (Active-SPH fluidization, `sph_substeps = 2`, `8×8×16` → `1×1×1`, `2×1×1`, `2×2×1`, `2×2×2`, 120 coupled / 240 SPH steps, `Gidaspow`/B1 & `DiFelice`/B2):** `128 / 224 / 260` live `comm::exchange` particle migrations on `2 / 4 / 8` ranks (`512 → 512` conserved), bed lift `2.96e-3 m`, drag-pair symmetry `1.73e-15 – 4.21e-14`, 1/2/4/8-rank invariance vs. serial `≤ 2.28e-13` (Gidaspow/B1) / `≤ 1.07e-29` (DiFelice/B2). **Integration test `vf_mpi_coupled_drag` (5 closures × 2 integrators × 2 kernels):** 1/1, 2/2, 4/4, 8/8 ranks PASS. | `Δp` `≤ 5%`; pair `≤ 1e-13`; mom pos `≤ 1e-12`, neg `≥ 1e-3`; `mig > 0`; rank invariance `≤ 1e-11` | **PASS** |

**Honest weaknesses of the MPI coupled-drag gate:**
1. SPMD communicator only (`1/2/4/8` ranks sharing a communicator); heterogeneous MPMD (`sph` ranks ≠ `cfd` ranks) splits and large-`N` (`≥ 10^5`) wall-time scaling remain untested.
2. Gate B uses `sph_substeps = 0` (direct CFD impulse kick) to isolate exact closed-box momentum conservation; active SPH stepping (`sph_substeps = 2`) with live `comm::exchange` migration is verified separately in open-`z` Gate C over a short 120-step (`1.2 ms`) fluidization window rather than long-time cratering.
3. Over 12,000 RK3 stages in Gate A (`ergun_bspline_re53` at 4 ranks), rank-boundary floating-point reduction order produces a `3.96e-12` relative difference vs. serial (inside the `1e-11` band, vs. exact `0.00e+00` in 40-step Gate B and `≤ 2.28e-13` in 120-step Gate C).

## Addendum (2026-12-08): DIRT-layout & CI verification updates

- Consolidated all workspace dependencies into root `[workspace.dependencies]`
  with a committed `Cargo.lock`, replacing the stale sibling-path comment in
  `Cargo.toml`.
- Added `cargo clippy --workspace --all-targets -- -D warnings`, `cargo doc --no-deps`,
  and `python3 examples/ci_validation.py --list` to `.github/workflows/ci.yml`
  alongside `cargo test --workspace` and the `routed_sph_cfd` local + 3+2 MPI gate.
- Replaced `validation/run.sh` + `validation/manifest.toml` with
  [`ci_validation.py`](ci_validation.py). Retired the superseded surface-seam
  prototypes (`uniform_inflow_surface_seam`, `plume_surface`, `jet_crater`;
  see [`RETIRED_SURFACE_SEAM_PROTOTYPES.md`](RETIRED_SURFACE_SEAM_PROTOTYPES.md))
  while retaining `packed_bed_seam` and the `routed_sph_cfd` MPI gate.

## Addendum (2026-12-09): Cross-architecture re-run of the MPI Shields sink and positivity guard

The two MPI Shields tests below had been verified only on `x86_64` because the Macs were
full at the time. They were rerun on both architectures from the same commit (`753e29b`)
on 2026-12-09. Evidence, the runner script and the raw summaries are in
[`verify_mpi_shields_cross_arch/`](verify_mpi_shields_cross_arch/README.md).

| Platform | Host | Toolchain | MPI |
|---|---|---|---|
| `x86_64-unknown-linux-gnu` | `elizabeth-hpc` (queue job `11382`) | rustc 1.96.1 | OpenMPI 5.0.10 |
| `aarch64-apple-darwin` | `Elizabeths-Mac-Mini` (mac-run `mini-1`) | rustc 1.100.1 | OpenMPI 5.0.11 |

| Test | Ranks | Pass band (in-test, unchanged) | x86_64 | aarch64-apple-darwin | Status |
|---|---|---|---|---|---|
| `mpi_shields_positivity_guard` (discrete `ξ = 1`, partial `ξ = 0.95`) | `np = 1, 2, 4, 8` | serial vs MPI forces / momentum sink / energy sink `≤ 1e-12` of max; clamped-cell count equal and `> 0`; `max dt\|S\|/\|p_pred\| ≤ 0.9 (1 + 1e-12)`; no momentum reversal; Newton-3 `< 1e-13` | all 8 runs exit 0; `rel_df = rel_ds = rel_de = 0.000e0`; clamped `56`/`72`; `max dt\|S\|/\|p_pred\| = 9.000000000000002e-1` / `9.000000000000010e-1`; `32` deep-crater cells sinked | all 8 runs exit 0; **identical**: `0.000e0` parity, `56`/`72` clamped, `9.000000000000002e-1` / `9.000000000000010e-1`, `32` cells | **PASS** |
| `mpi_shields_sink` (discrete `ξ = 1`, partial `ξ = 0.25`) | `np = 1, 2, 4, 8` | Newton-3 `< 1e-13` per rank count; erosion/detachment active | all 8 runs exit 0 | all 8 runs exit 0; every `MPI_SHIELDS_SINK` hash (`px…sfz` at `%.15e`) **identical** to x86_64 | **PASS** |

**Cross-architecture result: PASS.** Taken as a whole, the 16 `MPI_SHIELDS_*` summary lines
(8 runs × 2 cases) are **byte-identical** between the two platforms
(`cmp results/x86_summary.txt results/mac_summary.txt` reports no difference). The
`0.000e0` serial/MPI parity of the guard and the `1e-12` bands therefore hold on
macOS/aarch64. The bit-level agreement is stronger than the bands require. In the
cross-rank columns, the rank-count drift seen on x86_64 (for example
`px = 6.182888614205366e-4` at `np = 1` vs `…5338e-4` at `np = 4`) is reproduced exactly
on aarch64. That drift comes from reduction order, not from the platform.

**Honest weaknesses.**
1. The cross-platform comparison covers the **printed** summaries only, at `%.15e`
   (16 significant digits), plus `%.3e` for the relative-difference columns. A difference
   in the 17th digit of any f64 would not be seen. Per-cell and per-parcel fields are
   compared serial against MPI *within* each platform by the test's own asserts. They are
   not compared across platforms.
2. The toolchains differ (rustc 1.96.1 vs 1.100.1, OpenMPI 5.0.10 vs 5.0.11), so this is a
   combined platform-plus-toolchain check. Identical output implies that neither
   difference matters for these cases. It does not separate the two.
3. rustc does not contract `a*b + c` into FMA unless asked, and neither test calls
   `mul_add`. Nothing under `crates/` calls it either (grep); git dependencies such as
   `peri_cfd` were not audited. The aarch64 FMA path is therefore probably never exercised, and the "macOS
   FMA" half of the question reduces to "no implicit contraction". That is the expected
   and correct outcome, but it does not test kernels that use FMA explicitly.
4. These are small single-step cases (`8×8×12` guard slab; 5 TVD-RK3 steps for the sink
   invariance test), so last-bit libm differences would have little room to amplify.
   Long-horizon cross-architecture reproducibility of a coupled run is still unverified.
