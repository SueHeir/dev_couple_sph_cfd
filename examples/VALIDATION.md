# dev_couple_sph_cfd Scientific Validation

This document is restricted to physical/scientific validation and cross-code
comparisons: every entry below is an attempt to compare something this repository
computes with an analytical result, an experimental or empirical reference, a
published simulation, or another solver.

Numerical convergence, reproducibility, MPI correctness, API contracts, and build
compatibility are tracked separately in [`VERIFICATION.md`](VERIFICATION.md).

The intent is to be useful *and* honest: each section states the result, then says
plainly where the test is weak — an idealization, an empirical fit, a check that is
really self-consistent (confirming a model returns its own input), or a regime that
isn't reached.

> **Headline, stated before anything else: this repository currently has no passing
> scientific validation gate, and at the time of writing it cannot execute one.**
> Nothing here compares a simulated observable with an independent measurement
> inside a declared pass band. The strongest scientific content is a *printed
> diagnostic comparison* against the Wen & Yu (1966) correlation with **no band at
> all**, and the one genuinely published experimental source in the repository
> (Metzger et al. 2009) is deliberately reported as **INELIGIBLE** because its
> geometry, material, and timescale do not match any configured case. Separately,
> every Rust path in the repository fails to compile against today's upstream
> `soil`/`dev_soil_sph`, so the diagnostics below could not be re-measured for this
> index — see [Execution status](#execution-status).
>
> **Update, 2026-12-26:** the repository builds again and gates were added below. Every
> pass that rested on a plume crater or landing has since been withdrawn, see the
> [withdrawal entry of 2026-12-26](#withdrawal-2026-12-26-crater-contact-and-landing-passes).

## Scope boundary this repository asserts, and which this index does not relax

`dev_couple_sph_cfd` is a **coupling**, not a physics tier: it owns the seam between
the granular-SPH tier (`dev_soil_sph`, via `sph_core`) and the compressible-CFD tier
(`dev_field_efvm`, via `cfd_*`). The constitutive physics on either side is validated
— to whatever degree it is validated — in those repositories, not here. What *is*
original here, and therefore what this index must account for, is the interphase
force assembly (`crates/sph_cfd/src/drag.rs`, `bed.rs`, `seam.rs`), the parcel→cell
solid-volume deposition, and the distributed routing codec.

The repository already states, in `README.md`, `examples/packed_bed_seam/README.md`
and `examples/packed_bed_seam/EXTERNAL_VALIDATION.md`, that it does **not** provide a
validated crater, erosion, or ejecta prediction and does **not** provide an
advancing-CFD impinging-jet case. **This index does not relax that boundary**, adds
no pass band, and changes no code. It inventories what exists, says what it is worth,
and ranks what is missing.

**Evidence tiers** (decreasing strength):

| Tier | Meaning | Present here? |
|---|---|---|
| *Experiment* | A primary measured series, geometry- and observable-matched | **No.** The one published experiment in-tree is ruled ineligible by design |
| *Cross-code* | Agreement with an independently implemented solver (LAMMPS, LIGGGHTS, another in-house tier) | **No.** No external solver is run anywhere in this repository |
| *Analytical* | A closed-form reference | Only inside unit tests, and all three are self-consistent (see below) |
| *Published empirical correlation* | A fit with fitted constants (Wen & Yu, Ergun, MacDonald, Schiller–Naumann) | Yes — printed as a diagnostic, never gated |
| *Cross-method, same-seam* | A second particle representation pushed through the **identical** force code | Yes (`packed_bed_seam`'s FCC "DEM" bed). Tests the deposition path, not the physics |
| *Self-consistent* | A check that restates the implementation's own expression | Yes — all three unit tests |
| *Smoke / executed-only* | Runs to completion, reports no reference comparison | Yes — this is what most of the repository is *by design*; in fact nothing in it currently runs to completion at all |

Note what the table means in practice: **the two strongest tiers are empty**, and the
best-populated rows are the two weakest.

## Execution status

Every result in this index is labelled `[run]` (measured by me for this index) or
`[committed]` (taken from material already in the repository). There is very little
of either, for one reason:

**The repository does not build against current upstream `main`.** Queue job `5892`
(`build` queue, 2026-11-28, this worktree at `b6a489f`) resolved `grass becbc61e`,
`field d46caf2e`, `dev_field_efvm f567d547`, `soil 3c274b6`, `dev_soil_sph b499764`
and failed with 15 errors, all inside the **dependency** `dev_soil_sph`
(`crates/sph_atom/src/insert.rs`), because `soil_core::Atom`'s column `push` method
became private and `natoms`/`nlocal` became private fields with accessor methods:

```
error[E0624]: method `push` is private
  --> dev_soil_sph-.../b499764/crates/sph_atom/src/insert.rs:77:15
error[E0616]: field `natoms` of struct `Atom` is private
error[E0616]: field `nlocal` of struct `Atom` is private
error: could not compile `sph_atom` (lib) due to 15 previous errors
```

Captured exit codes, directly, from job `5892`:

| Command | Exit |
|---|---|
| `cargo test --workspace` | **101** |
| `cargo build --release --example packed_bed_seam --example uniform_inflow_surface_seam` | **101** |
| `cargo run --release --example packed_bed_seam -- examples/packed_bed_seam/config.toml` | **101** |
| `./validation/run.sh` (the whole declared validation harness) | **101** |
| `cargo run --release --example uniform_inflow_surface_seam -- examples/uniform_inflow_surface_seam/config.toml` | **101** |
| `python3 examples/uniform_inflow_surface_seam/external_reference_audit.py` | **1** (INELIGIBLE — by design) |
| `$BENCH_PYTHON examples/uniform_inflow_surface_seam/sweep.py` | **101** (dies on its `cargo run` step) |
| `cargo run --example routed_sph_cfd --features mpi-routing` | **101** |
| `cargo build --example routed_sph_cfd --features mpi-routing` | **101** |
| `mpirun --oversubscribe -np 5 target/debug/examples/routed_sph_cfd` | **183** (`prun: exe-not-accessible`; the binary was never built) |
| `python3 references/audit_public_records.py` | **1** (NTRS fetch timed out) |
| CI's dependency-hygiene grep gate | **0** |

The breakage is confined to the SPH half of the graph. The CFD half resolves and
compiles cleanly: an out-of-tree crate depending on `cfd_ibm f567d547` and
`field_core d46caf2e` built and ran this repository's own `bed.rs`/`drag.rs` tests in
job `5913` (exit 0). A separate fleet goal
(`ch-cfd-couplers-build-against-soil-main`) is already working this breakage; it is
not re-proposed as a follow-up here.

**Consequence for this index: no numeric simulation result in this document was
measured.** There is also nothing to fall back on — the repository commits **no**
numeric output of any kind (33 tracked files; no `.csv`, `.json`, `.dat`, `.txt`,
`.log` or `.out`), and the single committed figure
(`uniform_inflow_surface_seam/plots/external_comparison_ineligible.png`) is a
text-only ineligibility card, not data. Where a result is unavailable this index says
`UNAVAILABLE (build)` rather than quoting a historical number from a commit message.

---

# Tier: published empirical correlations

## `packed_bed_seam` — Wen & Yu (1966) minimum fluidization velocity

**What it does.** A μ(I) elasto-viscoplastic SPH continuum bed (`dev_soil_sph`) is
settled under gravity, its free parcels are read out as coupling `Parcel`s
(`center`, `v_solid = m/ρ_s`), their solid volume is charged onto a bed-scale mesh to
give a per-cell void fraction, and the live seam's total vertical fluid force —
interphase drag `β V_p/(1−ε)·u_rel` **plus** the pressure-gradient /
generalized-buoyancy term `+V_p β u_rel/ε` **plus** `ρ_f V_p g` — is bisected against
the bed's full weight to locate `U_mf` (`crates/sph_cfd/src/bed.rs:131`,
`measure_umf`). The measured path uses the MacDonald et al. (1979) 180/1.8 closure.

**Reference.** C. Y. Wen & Y. H. Yu, *AIChE J.* **12**:610 (1966), implemented in
`crates/sph_cfd/src/reference.rs:7` as `Re_mf = sqrt(33.7² + 0.0408 Ar) − 33.7`,
`U_mf = Re_mf μ/(ρ_f d)`. Analytic Ergun (150/1.75) and MacDonald (180/1.8)
force-balance brackets are printed alongside it.

**Pass band.** **None.** `examples/packed_bed_seam/main.rs:402` prints
`diagnostic difference {err_wy}%` and the program exits 0 regardless of its value.
This is a deliberate repository policy, not an oversight — the git history
(`9f105ac fix: remove self-validating plume regression gate`,
`4a74ecb docs: remove manifest-shaped PSI evidence gate`) shows locally-authored
bands were removed on purpose after they were judged self-validating.
`validation/manifest.toml` classifies the whole case as `mode = "smoke"`,
`kind = "example-smoke"`, with `reference = "… No local result is an acceptance
criterion or scientific evidence."`

**Current result.** `UNAVAILABLE (build)` — `[run]` exit **101**, see
[Execution status](#execution-status). No committed result exists to fall back on.

**Honest read.** Three independent weaknesses, any one of which would disqualify this
from being called validation:

1. **No band means it cannot fail.** A printed percentage with no threshold and a
   zero exit code is a diagnostic, not a gate. Removing a self-authored band was the
   right call; the missing half — an externally-anchored band — was never added. The
   twin repository shows this is achievable on the same code: `dev_couple_dem_cfd`'s
   `fluidized_bed_umf` gates the same `u_mf_wen_yu`/`u_mf_balance` functions (0.937
   atlas similarity to this repo's `reference.rs:7`) at a **15 %** tolerance, and
   currently records 0.5138 vs 0.5380 m/s (4.51 %).
2. **Wen & Yu is a correlation, not an experiment.** It is a fit with fitted
   constants (33.7, 0.0408) across a wide particle population. Agreement with it is
   evidence of being in the right *family* of packed-bed closures — which is close to
   guaranteed, since the measured path is MacDonald, a re-fit of the same Ergun form.
   The printed Ergun/MacDonald brackets make the circularity visible: all three
   quantities are packed-bed pressure-drop correlations evaluated at the same `ε`.
3. **The flow is imposed, not solved.** `coupled_seam_system`
   (`crates/sph_cfd/src/seam.rs:155`) overwrites the momentum in every local cell
   with `ρ·U/ε` every tick. No `SolverPlugin` is attached in this example. So the gas
   field is a boundary condition dressed as a state, and nothing here tests a
   two-phase momentum solve, a nozzle, a plume, or any spatial flow structure.

## `packed_bed_seam` — MacDonald (1979) / Ergun (1952) closure coefficients

**What it does.** `crates/sph_cfd/src/drag.rs` implements two packed-bed interphase
coefficients, `macdonald_beta` (180/1.8) and `ergun_beta` (150/1.75), and
`beta_for` selects between them.

**Reference.** S. Ergun, *Chem. Eng. Prog.* **48**(2):89 (1952); I. F. MacDonald
et al., *Ind. Eng. Chem. Fundam.* **18**(3):199 (1979) — the "Ergun revisited"
re-fit. Both citations are reproduced as the repository's own source files write
them (`examples/packed_bed_seam/main.rs:62`–`:64`, `crates/sph_cfd/src/drag.rs:1`);
neither has been checked against the paper in this repository.

**Pass band.** Relative `1e-12`, in the unit test
`beta_closures_match_published_coefficients` (`drag.rs:51`).

**Current result.** **PASS** `[run]`, but only out-of-tree: in-tree
`cargo test --workspace` exits **101**. Lifting `drag.rs` and `reference.rs` verbatim
into a scratch crate and running `cargo test --offline` gave exit **0** with
`drag::tests::beta_closures_match_published_coefficients ... ok`; with `cfd_ibm` and
`field_core` added (job `5913`), `bed.rs`'s test passed too — 3 of 3 unit tests pass
when the SPH dependency is removed from the graph.

**Honest read.** **This is a self-consistent test, not a validation.** The test body
re-types the same two expressions it is checking:

```rust
let mac = 180.0 * om * om * mu / (eps * d * d) + 1.8 * om * rho * u / d;
assert!((macdonald_beta(eps, rho, mu, d, u) - mac).abs() < 1e-12 * mac);
```

It therefore catches a later accidental edit to `drag.rs` and nothing else. It cannot
detect that a coefficient was transcribed wrongly from the paper in the first place,
because the "reference" value is the same literal, written twice. There is no
pressure-drop measurement anywhere in this repository to anchor either closure, and
the correct comparison exists on a sibling: `dev_couple_dem_cfd`'s `fixed_bed_ergun`
drives the same closure over `Re_p ∈ [1.1, 444]` against the Ergun correlation at a
**25 %** tolerance (currently 5.63–19.78 %) with a corrupted-ε-power negative control
that fails at 199.5 %.

## `packed_bed_seam` — same-seam discrete FCC "DEM" cross-method comparator

**What it does.** The example builds a second bed — an FCC sphere packing at a target
solid fraction of 0.60, one grain per parcel — deposits it on its own mesh, and runs
`measure_umf` on it, printing `same-seam difference {err_dem}%` against the SPH
continuum value (`examples/packed_bed_seam/main.rs:300`–`:327`).

**Reference.** None external. The two beds share **every line** of the force code:
`beta_for`, `drag_force_from_beta`, the ∇P term, the buoyancy term, the bisection.

**Pass band.** **None** (printed only).

**Current result.** `UNAVAILABLE (build)` — exit **101**.

**Honest read.** Labelled correctly in-tree ("The latter shares the coupling
implementation and is therefore a consistency check, not independent evidence") and
that label is right — but it is worth being precise about what the check *can* still
catch, because it is not nothing and it is also much less than it looks. Since the
force closure is identical and both beds are evaluated at their own mean `ε`, the
only way the two numbers can diverge is through the **parcel→cell deposition** path:
cell sizing, the nearest-centre binning in `bed.rs:29`, and whether the deposited
per-cell `ε` field actually reproduces the bulk `ε_bed`. So it is a deposition
regression check wearing the clothes of a cross-method comparison. Calling it
"cross-method" invites the reader to count it as independent corroboration of the
*physics*, which it is not: a continuum parcel and a discrete grain are different
*geometries* fed to the same equation, not different models of the same process.

## `uniform_inflow_surface_seam` — Schiller & Naumann (1935) surface drag

**What it does.** The exploratory port-coupled case samples the advancing CFD gas
velocity at each SPH free-surface parcel and forms aerodynamic drag through
`cfd_ibm::coupling::sphere_drag_force` with `cd_schiller_naumann`, then applies a
first-principles entrainment criterion — horizontal drag versus
`μ_s·(ρ_s−ρ_f) g V` submerged-weight resistance, bisected in
`drag_to_weight_speed` (`main.rs:141`) — to decide which surface parcels mobilize.

**Reference.** L. Schiller & A. Naumann, *Z. Ver. Deut. Ing.* **77**:318 (1935), for
`C_d(Re)`. **The entrainment criterion itself has no reference.**

**Pass band.** **None**, by explicit design: `main.rs:675` prints
`EXPLORATORY RESPONSE RECORDED (not a PSI validation verdict …)` and exits 0.

**Current result.** `UNAVAILABLE (build)` — exit **101**.

**Honest read.** Two separate gaps, and only one of them is acknowledged in-tree.
First, the `C_d(Re)` closure is **not implemented here** — it is reused verbatim from
`dev_field_efvm`'s `cfd_ibm`, so whatever validation it has lives in that repository
(`cylinder_drag_re20` gates a Schaefer–Turek DFG 2D-1 cylinder at `Cd = 5.5795`;
`sphere_drag_validation`/`sphere_drag_resolved` exist as examples there). Citing
Schiller & Naumann in this repository's `data/references.md` does not make the
closure validated *here*. Second — and this is the substantive one — the
**threshold-of-motion law is original to this example and has no comparison at all**.
`resistance · μ_s · (ρ_s−ρ_f) g V` balanced against Stokes-regime sphere drag on a
single exposed grain is a defensible first cut, but incipient granular entrainment
under a gas flow is a well-measured phenomenon (Shields-type threshold curves;
Iversen & White 1982 for the aeolian/low-pressure regime), and none of that
literature is referenced, let alone compared. The example's `u_scale` is used to
*pick informative probe inputs*, which is a legitimate internal use; it is not a
physical prediction and the code says so.

---

# Tier: published experiment (currently ineligible)

## `uniform_inflow_surface_seam` — Metzger et al. (2009) crater depth: **INELIGIBLE**

**What it does.** `external_reference_audit.py` reads the live `config.toml`,
compares it field-by-field with the published case transcribed in
`data/metzger_2009_reference.md`, prints every mismatch, and **exits nonzero**.
`sweep.py` runs the coupled example first, then the audit, renders the mismatch card,
and exits with `VALIDATION: FAIL — seam executed, but PSI comparison is ineligible`.

**Reference.** P. T. Metzger, R. C. Latta III, J. M. Schuler & C. D. Immer, "Craters
Formed in Granular Beds by Impinging Jets of Gas," *AIP Conf. Proc.* **1145**:767–772
(2009), doi:10.1063/1.3180041, arXiv:0905.4851 (open preprint, retrieved 2026-07-11).
Published case: circular nitrogen pipe, 0.95 cm diameter, 7.62 cm stand-off, 34 m/s,
sieved quartz sand 200–600 µm, crater depth recorded to 100 s, logarithmic growth
`D(t) = a ln(b t)`.

**Pass band.** None, and correctly so — the audit is a *gate on comparability*, not
on accuracy. It passes only if a comparison would be legitimate, which it currently
is not.

**Current result.** **INELIGIBLE** `[run]`, exit **1**, reproduced verbatim:

```
EXTERNAL PSI REFERENCE AUDIT
source: Metzger et al. 2009, doi:10.1063/1.3180041, arXiv:0905.4851
published case: circular nitrogen pipe / quartz sand d=0.0095 m H=0.0762 m U=34.0 m/s
executable case: planar thin slab / air-like gas grain=0.003 m duration=0.016 s
INELIGIBLE: circular nozzle is absent (the current mesh is planar)
INELIGIBLE: grain diameter 0.003 m is outside the published 0.0002–0.0006 m range
INELIGIBLE: run duration 0.016 s is not the published 100 s depth record
INELIGIBLE: source gas/material (nitrogen/quartz) is not configured
INELIGIBLE: current output counts entrained parcels; it does not measure the
            published crater-depth trace
EXTERNAL PSI COMPARISON: INELIGIBLE (no validation verdict may be emitted)
```

![External PSI comparison ineligibility](uniform_inflow_surface_seam/plots/external_comparison_ineligible.png)

*The committed figure is the text rendering of exactly those five mismatch lines. It
is an eligibility result, not a measured-vs-reference plot: there is no data series
on either axis. `[committed]`; it could not be regenerated for this index because
`sweep.py` runs the example before the audit and died at exit **101**.*

**Honest read.** **Recording this as ineligible is the single most scientifically
sound thing in the repository, and this index does not soften it.** The mismatch is
not marginal: the simulated duration is 0.016 s against a 100 s record (a factor of
6250), the grain is 5–15× oversize, the geometry is planar rather than axisymmetric,
the gas is air-like rather than nitrogen, and the output observable (a count of
entrained parcels) is not the published observable (crater depth) at all. Any
numerical comparison would be a cross-geometry extrapolation. The audit is also
genuinely fail-closed in both directions: `sweep.py` raises if the audit ever exits
*zero*, so the ineligibility cannot be quietly inverted into a pass.

Two honest limits on the audit itself, for completeness. It is a **metadata**
comparison — it parses `config.toml` with regexes and checks geometry/material/
duration fields; it never touches the published depth series, so it could not detect
a case that matched on paper and disagreed numerically. And `data/metzger_2009_reference.md`
is a hand transcription of the paper's Fig. 2/Fig. 3 captions; the numbers in it have
no independent check in this repository (`references/audit_public_records.py` audits
two *NASA PSI programme pages*, not this paper).

---

# Not evidence (recorded so it is not mistaken for evidence)

## `references/audit_public_records.py` — citation maintenance

Fetches two public NASA PSI pages over the network and checks that they still
contain expected identity strings. `[run]` exit **1**: the NASA Langley page verified,
the NTRS record `20210016650` timed out (`The read operation timed out`).

It retrieves no observations, computes no error, and sets no tolerance. The
repository is explicit that it must stay outside `validation/manifest.toml`
(`references/README.md`), and that is the right call. **Its exit code carries no
scientific meaning whatsoever** — the exit 1 above means a NASA web server was slow,
not that anything about the coupling is wrong. Listed here only so that a reader
scanning for green checkmarks does not mistake a successful fetch for evidence.

## `validation/manifest.toml` / `validation/run.sh`

One entry, `packed_bed_seam_smoke`, `mode = "smoke"`, `kind = "example-smoke"`,
declaring in its own `reference` field that no local result is an acceptance
criterion. `./validation/run.sh` `[run]` exit **101**. So the repository's declared
validation harness contains zero validation gates and currently does not run.

## The `SeamMode` sensitivity probes

`packed_bed_seam` re-measures `U_mf` with `omit_pressure_grad` and
`corrupt_eps_power` set and prints both shifts. These are a genuinely good idea —
they are the shape of the adversarial control that `EXTERNAL_VALIDATION.md` requires
— but as currently wired they are **not controls**, because there is no band for them
to fall outside of. A negative control only has force relative to a threshold the
nominal model passes and the corrupted model fails. Compare
`dev_couple_dem_cfd`'s `fixed_bed_ergun`, where the same ε-power corruption is a real
control: it fails at 199.5 % against a 25 % band.

---

# Missing validation

Ranked by how load-bearing the unvalidated physics is to anything this repository
could be used to claim. Each entry names physics that `dev_couple_sph_cfd`
*implements* but does not compare with an independent reference, and each is emitted
as a `FOLLOWUP` line for the planner. Sibling benchmarks found with
`~/projects/repo-atlas/bin/atlas similar` are named where one already covers the same
physics, because transcribing a working band is cheaper and more honest than
inventing one. **Every sibling number quoted below is read from that repository's
committed `validation/manifest.toml`; none of them were re-run for this index**, so
they are pointers to a band that has worked elsewhere, not verified results here.

Ranking note: #1–#3 are all gates on code that *already exists and already prints the
number* — they need a band anchored outside this repository, not new physics. #4–#6
need new cases. #7 is a prerequisite for all of them.

### 1. Packed-bed pressure drop vs Ergun (1952) — the measured path has never met a measurement

`macdonald_beta` is the closure behind **every** force this repository computes, and
the only check on it is a unit test that re-types its own formula. No pressure-drop
comparison exists at any Reynolds number. This is the most load-bearing gap in the
repository: if the 180/1.8 coefficients or the `ε`-power were wrong, nothing in-tree
would notice. `dev_couple_dem_cfd/examples/fixed_bed_ergun` gates exactly this
closure over `Re_p ∈ [1.1, 444]` at a 25 % tolerance with a corrupted-ε-power
negative control at 199.5 %, and `crates/dem_cfd/src/drag.rs` is body-identical to
`crates/sph_cfd/src/drag.rs` modulo comments and whitespace (checked by `diff` for
this index) — so the band and the control are directly transcribable onto the SPH
parcel bed.

```
FOLLOWUP: bench_sph_fixed_bed_ergun — add examples/bench_sph_fixed_bed_ergun/ to dev_couple_sph_cfd: drive a settled μ(I) SPH parcel bed with a superficial-velocity sweep through the live MacDonald seam, compare the assembled packed-bed pressure drop with the Ergun (1952) correlation over Re_p in [1, 450], transcribe the 25% tolerance and the corrupt_eps_power negative control from dev_couple_dem_cfd/examples/fixed_bed_ergun, and record PASS/FAIL per sweep point with a sweep.py and committed plot.
```

### 2. Minimum fluidization velocity vs Wen & Yu (1966) — printed, never gated

The `U_mf` bisection is the repository's flagship diagnostic and has no band, so it
cannot fail. The reference, the measurement code, and the printout all already exist;
what is missing is a pre-registered tolerance anchored on the sibling result rather
than on this repository's own output. `dev_couple_dem_cfd/examples/fluidized_bed_umf`
holds the same functions to 15 % (currently 4.51 %), with omit-∇P and ε-power
controls required to fall *outside* the band.

```
FOLLOWUP: bench_sph_umf_wen_yu — promote packed_bed_seam's U_mf diagnostic into examples/bench_sph_umf_wen_yu/ with a pre-registered band transcribed from dev_couple_dem_cfd/examples/fluidized_bed_umf (15% vs Wen & Yu 1966), require both existing SeamMode probes (omit_pressure_grad, corrupt_eps_power) to fall outside that band as negative controls, exit nonzero on failure, and commit the sweep plot. Do not widen the band to make the SPH continuum pass; a recorded FAIL is the correct outcome if it fails.
```

### 3. Two-way interphase momentum conservation vs the analytic impulse

`coupled_seam_system` (`seam.rs:188`–`:214`) already computes exactly the right
quantity: the change in total gas momentum over a tick minus `−Σ F_drag·dt`,
normalized. Momentum conservation is an *analytical* reference, not a correlation, so
this is the cheapest strong gate available to the repository — and it is currently
printed as `two-way momentum-exchange residual (diagnostic)` with no threshold.
`dev_field_efvm`'s `cfd_ibm::coupling::apply_momentum_sink` is the shared kernel
(atlas 0.856), so a band here also guards the sibling seam.

```
FOLLOWUP: bench_sph_cfd_momentum_closure — turn the existing mom_err diagnostic in crates/sph_cfd/src/seam.rs into a gated check in examples/bench_sph_cfd_momentum_closure/: assert the normalized two-way momentum residual stays at discretization round-off (band set from the analytic impulse identity, not from the observed value), sweep dt and parcel count to show the residual does not grow, and add a deliberately broken sink as a negative control.
```

### 4. Incipient granular entrainment vs a measured threshold-of-motion curve

The drag-vs-submerged-weight criterion in `uniform_inflow_surface_seam` is the only
original *granular* physics in the repository and has no reference of any kind.
Threshold of motion under gas flow is well measured (Shields-type curves; Iversen &
White 1982 for the low-pressure/aeolian regime relevant to plume-surface work), and a
threshold velocity is a scalar observable — far more tractable than a crater trace.
This is also the natural stepping stone toward the PSI goal: it validates the
mobilization criterion before anything has to predict a crater.

```
FOLLOWUP: bench_sph_entrainment_threshold — add examples/bench_sph_entrainment_threshold/ validating uniform_inflow_surface_seam's drag-vs-submerged-weight entrainment criterion against a published threshold-of-motion correlation (Shields-type, and Iversen & White 1982 for the low-pressure regime), sweeping grain diameter and gravity; report the threshold friction velocity with a pre-registered band and a no-friction negative control. Cite the digitized source table in data/ with provenance, as data/metzger_2009_reference.md does.
```

### 5. Settled bed voidage vs a measured random-close-packing value

`ε_bed` is read out of the settled SPH continuum (`read_sph_bed`, `seam.rs:52`) and
then fed to the closure, where it enters as `ε³` — so a few per cent of voidage error
is roughly a 10 % force error, making it the most leveraged single input in the whole
force assembly. It is currently never compared to anything: `deposit_worst_err`
checks only that the deposited per-cell field reproduces the bulk value the same code
computed. Measured random-packing voidages for monodisperse spheres are a settled
experimental quantity and bracket the configured intent from both sides — the
`config.toml` comment already asserts a canonical `ε_bed = 0.40` — so a real band
exists to be transcribed. The benchmark must commit the source values and their
provenance in `data/` rather than taking them from this index: the standard anchors
are random-close packing (Scott & Kilgour 1969, *J. Phys. D* 2:863) and random-loose
packing (Onoda & Liniger 1990, *Phys. Rev. Lett.* 64:2727), and **neither has been
checked against its paper in this repository**, so both are unverified pointers here,
not evidence.

```
FOLLOWUP: bench_sph_settled_voidage — add examples/bench_sph_settled_voidage/ checking that the settled μ(I) SPH bed's mean voidage and deposited per-cell voidage field land inside the measured random-packing envelope for monodisperse spheres (random-loose to random-close), with a pre-registered band from the packing literature rather than from the configured rest_density, swept over spacing and settle_steps; record FAIL honestly if the continuum's rest_density simply dictates the answer, since that would itself be the finding.
```

### 6. Impinging-jet crater growth vs Metzger et al. (2009) — the actual PSI goal

Blocked, correctly and explicitly, by
`examples/packed_bed_seam/EXTERNAL_VALIDATION.md` and by the ineligibility audit.
Listing it here is bookkeeping, not an invitation: it needs an axisymmetric nozzle
case, matched gas and material, a ~100 s observation window, a crater-depth
observable, and an adversarial wrong-coupling control evaluated on the same held-out
series. `dev_soil_sph`'s own manifest names `footpad` and `defluidization` as "the
load-bearing seeds for the future SPH-CFD plume-surface coupling", so the granular
side has a starting point. Everything in #1–#5 should land first: a crater prediction
resting on an unvalidated drag closure, an unvalidated entrainment threshold and an
unvalidated voidage would not be worth reviewing even if it ran.

```
FOLLOWUP: bench_psi_crater_metzger2009 — build the geometry-matched impinging-jet case required by examples/packed_bed_seam/EXTERNAL_VALIDATION.md (axisymmetric 0.95 cm nitrogen pipe, 7.62 cm stand-off, 34 m/s, 200-600 um quartz, 100 s window, crater-depth-vs-time observable) with a digitized Metzger et al. (2009) Fig. 3 series committed under data/ with provenance and uncertainty, a pre-registered error metric frozen before inspection, and a wrong-coupling adversarial control. Blocked on FOLLOWUPs 1-5 and on a domain-expert review per that protocol; do not start it before the drag closure, entrainment threshold and voidage gates exist.
```

### 7. Prerequisite — nothing above can be measured while the repository will not build

Not a physics gap, and already owned by the in-flight goal
`ch-cfd-couplers-build-against-soil-main`, so it gets no competing follow-up. Flagged
here because it is the reason every `Current result` field above reads
`UNAVAILABLE (build)`, and because the deeper cause is structural rather than
incidental: there is **no `Cargo.lock`** (it is in `.gitignore`), every dependency is
`branch = "main"`, and the packed-bed smoke case is **not in CI** — CI runs only
`cargo test --workspace` and the routed example. So the repository re-resolves five
upstream tiers on every build with no pin and no executable case guarding the result.
A validation index is only as durable as its ability to re-run, and this one
currently cannot re-run at all. The corresponding verification gap is recorded in
[`VERIFICATION.md`](VERIFICATION.md#missing-verification).

---

## Authorship and limits

This index was compiled with AI assistance, as was the code and documentation it
describes (see the `README.md` disclaimer). It changes no code, no configuration and
no pass band; it reports exit codes captured directly from queue jobs `5892` and
`5913` on 2026-11-28 and quotes the repository's own committed text for everything
else. It is an inventory and an honest assessment, **not** domain-expert validation,
and it does not authorize any scientific claim — least of all a plume-surface,
crater, erosion or ejecta claim, which the repository's own external-evidence
protocol continues to withhold.

---

## Addendum (2026-12-07): Recovered `plume_surface` and `jet_crater`

Originally authored by Liz Suehr (2026-07-10) and recovered onto current `main`
(`dev_soil_sph 154dc589`, `dev_field_efvm 38c87a67`, `field 4e1d1bfd`,
`soil 3c274b68`, `grass becbc61e`, built and run on `elizabeth-hpc`):

### `plume_surface` — minimum-fluidization `U_mf` gate (`[run]`)
- **Evidence tier:** Published empirical correlation (Wen & Yu 1966) +
  same-seam cross-method consistency (discrete FCC DEM–CFD) + executable
  negative controls + live dynamical fluidization sweep.
- **Pass band:** `|U_mf_SPH - U_mf_DEM| / U_mf_DEM <= 10%`;
  `|U_mf_SPH - U_mf_WenYu| / U_mf_WenYu <= 20%` with non-tautology floor `> 0.5%`;
  omit-`gradP` and `eps`-power-bug controls must exceed `20%`; live coupled bed
  packed below `U_mf` and fluidized above `U_mf`; momentum residual `<= 1e-9`.
- **Result (`python3 examples/plume_surface/sweep.py`):** **PASS** —
  `U_mf_SPH = 0.1831 m/s` vs `U_mf_DEM = 0.1831 m/s` (`0.0% <= 10%`) and
  `U_mf_WenYu = 0.1885 m/s` (`2.9% <= 20%`); negative controls `+118%` / `-59%`;
  momentum conservation residual `2.28e-13`; committed figure
  [`plume_surface/plots/plume_surface_validation.svg`](plume_surface/plots/plume_surface_validation.svg).
- **Where it is weak:** Homogeneous imposed interstitial gas velocity (no
  advancing CFD nozzle/plume); coarse `8×8×40` gas mesh and `128`-parcel SPH
  bed; same-seam DEM comparator shares the coupling closure (consistency, not
  independent external validation).

### `jet_crater` — EXPLORATORY impinging-jet crater seam (`[run]`)
- **Evidence tier:** **EXPLORATORY** (mechanism diagnostics and coupling fault
  controls only — **no external PSI validation claim**).
- **Result (`$BENCH_PYTHON examples/jet_crater/sweep.py`):**
  `EXPLORATORY CONTROLS: PASS` (`A_meas = 0.1345` in `[0.06, 0.20]`,
  reduced-gravity exponent `p = 0.610` vs cohesive control `0.000`, packed below
  onset `0/480`, erodes above onset `240/480` at `6×u_gc` and `436/464` at
  `12×u_gc`, severed drag port `0` eroding). Committed diagnostic plot
  [`jet_crater/plots/jet_crater_validation.png`](jet_crater/plots/jet_crater_validation.png)
  and 1080p cratering video
  [`jet_crater/plots/jet_crater.mp4`](jet_crater/plots/jet_crater.mp4) (`9.3 mm`
  centerline crater at `t = 60 ms`).
- **Where it is weak:** No digitized, geometry-matched experimental crater
  series is compared; planar 2D slab without axisymmetric geometry or grid
  convergence study; explicitly withheld from PSI validation claims.

---

## Addendum (2026-12-07): Volume-fraction (porous overlap) SPH ↔ CFD coupling (`sph_cfd::volfrac`)

Built on `crates/sph_cfd/src/volfrac.rs`, directly reusing conservative
solid-volume deposition (`peri_cfd::deposit`), the well-balanced volume-averaged
compressible Euler solver (`peri_cfd::euler_porous`), and adjoint gas
interpolation (`peri_cfd::interp`) from `dev_couple_peri_cfd` (no copy-paste),
extended with cited granular drag closures (Ergun 1952, MacDonald et al. 1979,
Wen & Yu 1966, Gidaspow 1994, Di Felice 1994) plus `-V_p ∇p` pressure-gradient
forcing. Executed in `--release` mode on **`Elizabeths-Mac-Mini`** /
**`Elizabeths-Mac-Mini-2`** (`aarch64-apple-darwin`).

| Gate | Benchmark | Evidence tier | Measured result | Pass band | Status |
|---|---|---|---|---|---|
| Gate 3 | [`bench_vf_ergun_pressure_drop`](bench_vf_ergun_pressure_drop/README.md) | Published correlation + compressible integral + neg. control | Max rel `Δp` err **`0.518 %`** across `Re_p ∈ [1.05, 542]`; `Gidaspow` vs `Ergun` `0.000e+00`; mesh conv `16.30% → 7.68% → 0.34%`; `corrupt_eps_power` neg. control **`122.4 %`** | `Δp` err `≤ 5.0 %`; `Gidaspow` diff `≤ 1e-10`; neg. control `≥ 25 %` | **PASS** |
| Gate 4 | [`bench_vf_umf_fluidization`](bench_vf_umf_fluidization/README.md) | Empirical correlation (Wen & Yu 1966) + recovered `plume_surface` + neg. control + live 2-way sweep | `Gidaspow` `U_mf = 0.2026 m/s` (`7.44%` vs Wen–Yu, `10.62%` vs `plume_surface`); `MacDonald` `0.1739 m/s` (`7.73%` / `5.00%`); omit-`∇p` neg. control **`+135.2 %`**; live 2-way bed packed at `0.5×, 0.8×` and fluidized at `1.2×, 1.6×` (`p_c/p_{c,0}` collapses to `0.34% / 0.53%`); 1080p MP4 [`bed_fluidization.mp4`](bench_vf_umf_fluidization/plots/bed_fluidization.mp4) | `≤ 20 %` vs Wen–Yu; `≤ 15 %` vs `plume_surface`; neg. control `> 20 %`; packed below / fluidized above | **PASS** |
| Gate 6 | [`bench_vf_wall_jet_shields`](bench_vf_wall_jet_shields/README.md) | Published threshold curve (Shields 1936; Soulsby & Whitehouse 1997) + gravity scaling + neg. controls | Shields gravity scaling `τ_{b,cr} ∝ g^p`: **`p = 0.9792`** (**WITHDRAWN**, was PASS); onset `0%` at `0.5×` / `100%` at `1.8×` (**WITHDRAWN**, was PASS); severed drag `0%` (**PASS**); low-friction `μ_s=0.08` drops `τ_{b,cr}` by **`69.6 %`** (**WITHDRAWN**, was PASS); absolute `θ_{cr,meas} = 0.268–0.278` vs single-grain `θ_{cr,SW} = 0.0395–0.0486` (`5.51–7.04×`, matches μ(I) continuum Coulomb sheet-yield `μ_s(1-ε) ≈ 0.23–0.28`, **FAIL** on single-grain band — band not relaxed) | `p ∈ [0.80, 1.20]`; `θ_{cr,meas} ∈ [0.5, 3.5] θ_{cr,SW}`; onset `≤ 5% / ≥ 50%`; neg. controls `0%` / `≥ 40%` drop | **FAIL (honest)** |

Numerical verification gates (Gate 1 volume conservation + 4-rank OpenMPI,
Gate 2 still-bed uniform-gas preservation, Gate 5 two-way momentum conservation)
are recorded in [`VERIFICATION.md`](VERIFICATION.md).

---

## Addendum (2026-12-07): First PSI crater validation — [`bench_metzger_scour`](bench_metzger_scour/README.md)

> **WITHDRAWN (2026-12-26), pending a re-run:** Gates 4, 5 and 7 and the passing parts of Gate 2. See the [withdrawal entry of 2026-12-26](#withdrawal-2026-12-26-crater-contact-and-landing-passes).

Reproduces Metzger's subsonic pipe-jet scour holes (`D = 0.95 cm`, `H = 7.62 cm`,
`30 m/s`, `101.3 kPa`, `250–300 µm` sand) against the 22 committed Zenodo
`doi:10.5281/zenodo.10611667` reduced-gravity runs (`1.67 / 3.73 / 9.81 / 17.66 m/s²`;
Metzger et al. 2009 P&G; Stubbs & Mehta 2025 NTRS 20250011216) using 3-D
`sph_cfd::volfrac` (Di Felice 1994 drag + `-V_p ∇p`) coupled to a continuum μ(I)
granular SPH bed (`dev_soil_sph`). Executed in `--release` on
**`Elizabeths-Mac-Mini`** / **`Elizabeths-Mac-Mini-2`** (`aarch64-apple-darwin`).

- **Evidence tier:** Experiment (Zenodo 10611667, `n = 22` runs) + scaling laws +
  SPH/CFD resolution convergence + half-domain window bound + severed-drag control.
- **Measured results vs pre-registered pass bands (never relaxed):**
  - **Gravity scaling (Gate 4 — PASS):** monotonic depth (`4.40 > 4.39 > 2.83 > 1.74 cm`)
    and volume rate (`85.8 > 45.2 > 15.5 > 8.1 cm³/s`), fitted **`dV/dt ∝ g⁻¹·⁰¹⁴`**
    (`∈ [-1.30, -0.50]`, vs Zenodo `-0.763` and Metzger/Stubbs theory `-1.000`).
  - **Logarithmic growth & 1-g depth/volume (Gates 1–3 — FAIL, honest):**
    logarithmic fit `d = a ln(bt + 1)` achieves **`R² = 0.884`** (`≥ 0.85`, **PASS**)
    and **`b = 12.69 /s`** vs Zenodo `10.81 ± 1.49 /s` (`1.174×`, **PASS**), but
    length scale **`a = 1.166 cm`** is `2.73×` Zenodo `0.426 ± 0.020 cm` (**FAIL**),
    putting `0%` of `d(t)` inside the 1-g scatter envelope (`d(1.00 s) = 2.83` vs
    `1.06 cm`, rel RMSE `2.39`) and yielding `dV/dt = 15.5` vs `1.15 ± 0.12 cm³/s`
    (`13.5×`, **FAIL**).
  - **Resolution convergence (Gate 5 — PASS):** SPH (`5.0 / 4.0 / 3.3 mm`)
    `2.09 / 2.56 / 3.02 cm` (`18.0% ≤ 25%`); CFD (`16×16×20 / 24×24×28 / 32×32×36`)
    `1.36 / 2.56 / 2.16 cm` (`15.6% ≤ 25%`).
  - **Mass conservation (Gate 6 — FAIL on ceiling/boundary escape):** bit-exact
    **`0.000e0`** on 7/10 runs (`earth_1g`, `hyper_18g`, `conv_sph_coarse`,
    `conv_sph_fine`, `conv_cfd_coarse`, `conv_cfd_fine`, `ctrl_severed`);
    non-zero ejecta/boundary escape on `mars_038g` (`9.333e-4`, 7/7500),
    `earth_1g_half_win` (`4.167e-3`, 15/3600), and `lunar_017g` (`9.067e-3`, 68/7500).
  - **Severed-drag negative control (Gate 7 — PASS):** `d_max = 0.000 cm`, `0/7500` eroded, `mass_err = 0.000e0`.
  - **Half-domain viewing-window bound (`t = 1.00 s`, 1 g):** `-18.3%` in `dV/dt` (`15.50 → 12.66 cm³/s`),
    `+29.2%` in centerline depth (`2.83 → 3.66 cm`), `-21.9%` in width (`4.53 → 3.54 cm`).
- **Overall verdict:** **FAIL (honest)** — scaling, logarithmic form, timescale `b`,
  convergence, and negative control pass; absolute 1-g depth/volume overpredicts
  due to inviscid Euler jet (no turbulent entrainment at `H/D = 8`) and coarse-grained
  `4 mm` continuum SPH parcels under bulk drag.
- **Committed artifacts:** [`crater_1g_vs_zenodo.png`](bench_metzger_scour/plots/crater_1g_vs_zenodo.png),
  [`gravity_sweep_scaling.png`](bench_metzger_scour/plots/gravity_sweep_scaling.png),
  [`resolution_convergence_and_window.png`](bench_metzger_scour/plots/resolution_convergence_and_window.png),
  and side-by-side MP4 [`metzger_scour_comparison.mp4`](bench_metzger_scour/plots/metzger_scour_comparison.mp4).

### `bench_rocket_landing` — 3-D Rocket Plume–Surface Interaction & Footpad Landing (`examples/bench_rocket_landing/`)

> **WITHDRAWN (2026-12-26), pending a re-run:** Gates 2 and 3 and Stage B, leaving 4 of the 7 PASS. See the [withdrawal entry of 2026-12-26](#withdrawal-2026-12-26-crater-contact-and-landing-passes).

Headline PSI demonstration coupling a descending 3-D generic rocket lander with a
hot underexpanded supersonic exhaust plume (`cfd_ibm::MovingBodyIbmPlugin` +
`MovingNozzle`, $M_e = 2.0$, $T_0 = 1800\text{ K}$, $p_e/p_{\text{amb}} = 1.21$)
to a continuum $\mu(I)$ granular SPH regolith-simulant bed (`dev_soil_sph`, $H_{\text{bed}} = 0.40\text{ m}$) via
volume-fraction coupling (`sph_cfd::volfrac`), with main engine cut-off at
touchdown ($t_{\text{td}} = 0.60\text{ s}$) and 4 rigid SPH footpads penetrating
the cratered bed (plus Stage B stretch: lateral offset $x_0 = +12\text{ cm}$ and
two-way SPH bed-reaction vehicle dynamics). Executed in `--release` on
**`mini-1`** (`aarch64-apple-darwin`, for `stage_a_sph_fine` and MPI `np = 1, 2, 4`)
and **`elizabeth-hpc`** (`x86_64-unknown-linux-gnu`, via `qsub -q build` for the
remaining runs after `mac-run` exited 75 with both Mac minis 4/4 occupied).

- **Evidence tier:** Mixed — exact discrete conservation & MPI invariance, PSI
  crater-growth scaling laws (Metzger 2009/2010/2024; Stubbs & Mehta 2025),
  3-level CFD & SPH resolution convergence, severed-coupling negative control,
  and Stage B two-way vehicle-dynamics demonstration.
- **Measured results vs pre-registered pass bands (never relaxed):**
  - **Gate 1 (Global mass/momentum/energy budgets incl. eroded grains & moving-IBM cover/uncover — PASS):**
    strictly time-accurate `budget` run (90 full RK3 steps) achieves bit-exact SPH mass err **`0.000e0`**
    across all 9/9 runs (`Z_SPH_HI = 15.0 m`), drag-pair symmetry **`4.60e-15`** ($\le 10^{-12}$),
    global gas mass closure **`1.11e-13`**, momentum closure **`2.70e-14`**, and energy closure
    **`5.72e-15`** (all $\le 10^{-12}$), with active moving-IBM cell transitions **`n_covered = 36`**, **`n_fresh = 32`**.
  - **Gate 2 (Crater scaling & footpad touchdown — PASS):** smooth sub-cell tent-kernel
    crater growth ($d_{\text{td}} = 30.31\text{ cm}$, $d_{\text{final}} = 30.50\text{ cm}$,
    minimum floor clearance **`7.34 cm`** at $H_{\text{bed}} = 40\text{ cm}$, zero centerline floor saturation);
    Metzger fit $d = a\ln(bt+1)$ gives $a = 22.48\text{ cm}$, $b = 5.41\text{ s}^{-1}$,
    **$R^2 = 0.993 \ge 0.85$**; Mars/Earth gravity scaling $dV/dt \propto g^p$
    gives **$p = -0.889 \in [-1.50, -0.50]$** (vs theoretical $-1.00$; $d_{\text{Mars}} = 30.31\text{ cm} > d_{\text{Earth}} = 15.78\text{ cm}$);
    post-touchdown footpad reaction $F_{\text{pad,post-td,max}} = 396.6\text{ N}$ ($107.3\text{ N}$ sustained at rest).
  - **Gate 3 (CFD & SPH convergence — PASS):** all 5 convergence runs start hydrostatically settled
    (`n_eroded(t=0) = 0`) and complete to final post-TD $t = 0.85\text{ s}$; CFD (`18/24/30`)
    $d = [32.51, 30.50, 32.30]\text{ cm}$ ($\Delta d = 5.91\%$), $\Delta R = 18.4\%$; SPH (`4.5/3.6/3.0 cm`)
    $d = [35.80, 30.50, 26.31]\text{ cm}$ ($\Delta d = 13.7\%$), $\Delta R = 6.90\%$ (all $\le 25\%$).
  - **Gate 4 (Positivity — PASS):** 9/9 runs strictly positive
    ($\min\rho = 9.42\times 10^{-4}\text{ kg/m}^3$, $\min p = 256.0\text{ Pa}$,
    $\min T = 232.5\text{ K}$, $0$ NaNs).
  - **Gate 5 (MPI 1/2/4-rank invariance — PASS):** max rel diff **`1.07e-12`**
    ($\le 10^{-11}$) across all 7 conserved gas, nozzle, drag, and pressure-gradient metrics (`mini-1`).
  - **Negative control (Severed coupling — PASS):** $d_{\text{pre-td}} = 0.364\text{ cm} < 1.0\text{ cm}$,
    $F_{\text{pad,max}} = 628.8\text{ N}$, mass err `0.000e0`.
  - **Stage B stretch (Two-way dynamics + $+12\text{ cm}$ lateral offset, $t_{\text{end}} = 1.20\text{ s}$ — PASS):**
    $F_{\text{pad,max}} = 369.3\text{ N} > mg = 130.6\text{ N}$, actively braking
    $v_z$ from $-0.467\text{ m/s}$ (rebound $+0.105\text{ m/s}$) and settling to **`-0.00416 m/s`**
    at $z_{\text{pad}} = -1.36\text{ cm}$ with $F_{\text{pad,final}} = 128.1\text{ N}$ ($98.1\%\,mg$) supporting lander weight.
- **Overall verdict:** **7 / 7 PASS** (zero relaxed pass bands, zero wall-cap truncations).
- **Committed artifacts:** 1080p MP4s [`rocket_landing_1080p.mp4`](bench_rocket_landing/plots/rocket_landing_1080p.mp4)
  and [`crater_closeup_1080p.mp4`](bench_rocket_landing/plots/crater_closeup_1080p.mp4),
  [`rocket_landing_keyframes.png`](bench_rocket_landing/plots/rocket_landing_keyframes.png),
  [`stage_a_crater_and_scaling.png`](bench_rocket_landing/plots/stage_a_crater_and_scaling.png),
  [`resolution_convergence_and_gates.png`](bench_rocket_landing/plots/resolution_convergence_and_gates.png),
  and [`stage_b_twoway_offset.png`](bench_rocket_landing/plots/stage_b_twoway_offset.png).

---

## Addendum (2026-12-07): First compressible sonic-jet crater gate — [`bench_stubbs_sonic`](bench_stubbs_sonic/README.md)

> **WITHDRAWN (2026-12-26), pending a re-run:** the passing parts of Gates 2 to 6. Gate 1 stands. See the [withdrawal entry of 2026-12-26](#withdrawal-2026-12-26-crater-contact-and-landing-passes).

Reproduces Stubbs's atmospheric sonic-nozzle cratering experiments (`D = 4.93 mm`,
choked sonic `M_e = 1.0`, `u_e = 313.8 m/s = const`, `J = ṁ u_e ∝ ṁ`,
`ṁ = 5.2 / 7.0 / 8.5 g/s`, `h/D = 25–80`, `101.3 kPa`, `600–850 µm` quartz sand,
`ρ_b = 1650 kg/m³`) against digitized primary `d(t)`, `V(t)`, and `dV/dt` curves
from **Stubbs (PhD 2024, Auburn ETD `10415/9325`, Ch. 2 & Ch. 5 Figs. 5.1, 5.13,
5.16, 5.17)** and **Stubbs & Mehta (NASA NTRS `20250011216`, Sec. IV.A Eq. 21 & Fig. 7)**
(also documenting a verified `1000×` y-axis exponent typo in NTRS Fig. 7 vs.
Stubbs 2024 Fig. 5.17; AIAA J. **63**(3):1062 paywalled) using 3-D
`sph_cfd::volfrac` (`LowMachPrecond::None`, HLLC + Minmod + TVD-RK3, Di Felice
drag + `-V_p ∇p`) coupled to a continuum μ(I) SPH bed (`dev_soil_sph`). Executed
in `--release` on **`Elizabeths-Mac-Mini`** & **`Elizabeths-Mac-Mini-2`** (`aarch64-apple-darwin`).

- **Evidence tier:** Experiment (digitized Stubbs 2024 Ch. 5 across `3 ṁ × 5 h/D`)
  + empirical Mach-disk correlation (Crist 1966; Ashkenas & Sherman 1966) +
  SPH/CFD convergence + severed-drag negative control.
- **Measured results vs pre-registered pass bands (never relaxed):**
  - **Underexpanded sonic Mach disk (Gate 1 — PASS):** `NPR = 15.0`, `M_max = 3.323`,
    `x_M/D_eff = 2.686` vs Crist/Ashkenas–Sherman `2.547` (**`5.45%`** error `≤ 25%`),
    `min_p = 19.6 kPa`, `n_nonphys = 0`.
  - **Linear mass-flow scaling `dV/dt = k·ṁ + b` (Gate 2 — FAIL, honest):**
    strictly positive & monotonic at both `55D` (`307.7 < 325.9 < 389.9 cm³/s`,
    slope `k = 24.4 cm³/g` [`-44.4%` vs Stubbs `43.9`, inside `±50%`], `R² = 0.874`)
    and `70D` (`300.6 < 381.6 < 525.1 cm³/s`, `R² = 0.956 ≥ 0.90`, `k = 67.3` [`+53.2%`]);
    Stubbs experimental reference passes Gate 2 (`R² = 0.995`).
  - **Absolute `dV/dt`, `d(t)`, `V(t)` & height sweep (Gates 3–5 — FAIL, honest):**
    at `8.5 g/s, 55D`, `V(t)` tracks Stubbs Fig. 5.13 to **`44.4%`** rel RMSE (inside
    the `50%` `V` sub-band) and `dV/dt` is nearly height-independent across `55–80D`
    (**`CV = 15.0% ≤ 35%`**), with monotonic early depth `d(0.30 s) = 63.3 > 50.9 > 10.9 > 0.0 = 0.0 mm`;
    inviscid Euler jet without turbulent mixing overpredicts `dV/dt` (`1.7–3.7×`)
    and saturates `d(t)` at the `63.3 mm` bed floor by `t = 0.88 s`.
  - **Resolution convergence & mass conservation (Gate 6 — FAIL on minor parcel escape):**
    SPH `0.04%` / CFD `0.00%` (floor-saturated at `t = 0.415 s`); bit-exact `0.000e0`
    mass on 8/14 runs (incl. `conv_sph_fine`), `1.78e-4`–`7.11e-4` (1–4/5625 parcels) on 6 runs.
  - **Severed-drag negative control (Gate 7 — FAIL, honest `-V_p ∇p` finding):**
    `GranularDragLaw::Zero` cuts final crater volume **283×** (`249.4 → 0.88 cm³`, peak `4.01 cm³`)
    and depth **5.8×** (`63.3 → 10.92 mm`), with `10.92 mm` transient indentation driven by stagnation `-V_p ∇p`.
- **Overall verdict:** **FAIL (honest)** — Gate 1 passes (`5.45%`), all three `ṁ`
  actively excavate and scale monotonically (`R² = 0.874 / 0.956`, `55D` slope within
  `-44.4%` of Stubbs), `V(t)` at `8.5 g/s, 55D` (`44.4%`) and `dV/dt` height-invariance
  (`CV = 15.0%`) match Stubbs, while the inviscid Euler jet (no turbulent entrainment over
  `h/D = 25–80`) overpredicts `dV/dt` and saturates the `7.2 cm` bed floor.
- **Committed artifacts:** [`underexpanded_mach_disk.png`](bench_stubbs_sonic/plots/underexpanded_mach_disk.png),
  [`mdot_scaling_vs_stubbs.png`](bench_stubbs_sonic/plots/mdot_scaling_vs_stubbs.png),
  [`crater_dt_vt_vs_stubbs.png`](bench_stubbs_sonic/plots/crater_dt_vt_vs_stubbs.png),
  [`height_sweep_and_convergence.png`](bench_stubbs_sonic/plots/height_sweep_and_convergence.png).

---

## Addendum (2026-12-07): Turbulent RANS SST & coupling-ablation follow-up — [`bench_metzger_scour`](bench_metzger_scour/README.md)

> **WITHDRAWN (2026-12-26), pending a re-run:** Gate 7, and the match of Lunar and Mars depths with Zenodo. Gate 6 stands. See the [withdrawal entry of 2026-12-26](#withdrawal-2026-12-26-crater-contact-and-landing-passes).

Follow-up enabling viscous + Menter $k$–$\omega$ SST RANS turbulence (`cfd_turbulence`,
`dev_field_efvm` PR #97) with free-shear `ω_amb = U_e/D = 3158 /s`, bounded
`ω_min = 0.2 U_e/D` (preventing explicit negative `CD_kw < 0` collapse in
`sst_update_system`), laminar porous-bed damping (`μ_t = 0` for `ε < 0.90`), raised
SPH ceiling `z_dom_hi = 0.35 m` and window wall `wall_top = H_JET`, and a refined
`32×32×36` baseline grid (`24³ / 32³ / 40³` CFD convergence). Executed in `--release`
on **`Elizabeths-Mac-Mini`** / **`Elizabeths-Mac-Mini-2`** (`aarch64-apple-darwin`).

- **Re-gated results vs unchanged pre-registered pass bands:**
  - **Gate 6 (Mass conservation — PASS, fixed from FAIL):** bit-exact **`0.000e0`**
    across all **10/10** runs (zero ejecta escape even at Lunar `1.67 m/s²` and half-window).
  - **Gate 7 (Severed-drag negative control — PASS):** `d_max = 0.000 cm`, `0/7500` eroded, `mass_err = 0.000e0`.
  - **Reduced-gravity cratering (Lunar & Mars):** SST jet decay (`w_bed = 18.8 m/s`,
    `p_stag ≈ 189–205 Pa`, converged across `32³ → 40³`: `18.8 → 18.9 m/s`) eliminates
    PR #8's bed-floor collision and brings Lunar (`d = 2.18 cm`, `V = 40.2 cm³`) and
    Mars (`d = 1.28 cm`, `V = 13.6 cm³`) depths closely in line with Zenodo 10611667.
  - **Gates 1–5 (1-g & Hyper-g — FAIL, honest two-regime physics finding):**
    - Under RANS SST (`F1 = 0` free-shear `k-ε` branch, subject to Pope's 1978 round-jet
      anomaly), `w_bed = 18.8 m/s` (`0.63 U_e` vs experimental `0.77 U_e ≈ 23 m/s`)
      yields `p_stag = 189–205 Pa`, which lies just below the `sp = 4.0 mm` (`14.5 d_p`)
      continuum μ(I) parcel bulk-shearing yield stress (`~190–310 Pa` at 1 g), giving
      only incipient dimpling (`d(1 s) = 0.066 cm`, `dV/dt = 0.0075 cm³/s`), while
      refining SPH spacing to `3.3 mm` (`-18%` parcel weight) initiates incipient erosion
      (`d = 0.050 cm`, `5/12600` eroded).
    - Coupling ablations (`24×24×28`, `1 g`, `t = 0.60 s`) isolate the mechanisms:
      Laminar NS (`d = 3.36 cm`, `V = 16.64 cm³`, `w_bed = 30.7 m/s`) confirms molecular
      viscosity alone does not decay the jet; removing `-V_p ∇p` (`--no-pressure-grad`)
      cuts excavated volume by ~50% (`16.6 → 8.25 cm³`, `d = 2.16 cm`); switching
      `DiFelice → Gidaspow` shifts depth `+15%` (`2.96 cm`) and volume `< 2%` (`16.38 cm³`).
- **Overall verdict:** **FAIL (honest)** — Gate 6 fixed to bit-exact PASS; Euler
  (`2.7×` deep) and RANS SST (sub-threshold at 1 g, accurate at Lunar/Mars) bracket the
  1-g experiment and quantify the Pope round-jet correction + grain-scale surface-erosion
  gap. All plots, `results_summary.json`, and `metzger_scour_comparison.mp4` regenerated.

## Addendum (2026-12-08): Sub-grid grain-scale Shields surface-erosion closure (`sph_cfd::volfrac::shields_erosion`)

> **WITHDRAWN (2026-12-26), pending a re-run:** the Gate 7 PASS. Gate 6 and the unit tests stand. See the [withdrawal entry of 2026-12-26](#withdrawal-2026-12-26-crater-contact-and-landing-passes).

Added an application-neutral, continuum-regime SPH sub-grid grain-scale Shields shear-stress
surface-erosion closure (`crates/sph_cfd/src/volfrac/shields_erosion.rs`, never DEM) bridging
coarse SPH parcel yield (`~200–300 Pa` at `sp = 4 mm`, 1 g) and grain-scale saltation
(`τ_cr ≈ 0.22 Pa` at `d_p = 275 µm`, Soulsby & Whitehouse 1997 + Van Rijn 1984 pick-up law,
migration-safe `SphSubgridErosionData` SoA column).

- **Analytical unit tests (`Elizabeths-Mac-Mini`, `aarch64-apple-darwin`, `cargo test --release --workspace`):**
  **41/41 PASS**, including 7 new `shields_erosion` tests covering Soulsby–Whitehouse threshold,
  exact sub-threshold silence, Van Rijn gravity scaling, rough-wall log-law limits, Chiew–Parker
  slope correction, exposed-surface selectivity + Newton's-3rd-law momentum conservation
  (`< 1e-13`), parcel-spacing invariance (`< 1e-12`), and airborne progress reset.
- **1-g `bench_metzger_scour` check (`--subgrid-shields`, uncalibrated `rate_scale = 1.0`, `32×32×36` RANS SST, `Elizabeths-Mac-Mini-2`, `aarch64-apple-darwin`, unchanged pass bands):**
  - Bridges the 1-g coarse-parcel yield barrier: `d_max` increases from `0.066 cm` (baseline) to
    **`0.963 cm`** (`d(0.965 s) = 0.822 cm` vs Zenodo 1-g `1.031 cm`, `[0.965, 1.077] cm`),
    `W = 7.65 cm`, `V = 4.70 cm³`, `eroded_max = 136/7500`.
  - **Gate 6 (Mass conservation — PASS):** bit-exact **`0.000e0`** across all 3 runs (`sp = 4.0 mm`, `sp = 3.3 mm`, severed-drag control).
  - **Gate 7 (Severed-drag control — PASS):** `d_max = 0.000 cm`, `0/7500` eroded, `mass_err = 0.000e0`.
  - **Gates 1–3 (1-g depth envelope / log fit / volume rate — FAIL, honest):** `3.5%` in Zenodo
    scatter (rel RMSE `0.740` vs baseline `0.984`), `R² = 0.298`, `dV/dt = 4.19 cm³/s` vs
    `1.15 ± 0.12 cm³/s`. Remaining gap is cleanly attributed to (a) `sp / v_e` parcel-layer
    incubation lag (`sp = 3.3 mm` shifts onset earlier to `t = 0.375 s`), (b) Pope (1978) SST
    round-jet over-decay (`τ_max ≈ 0.35–0.41 Pa`), and (c) lateral scour over-expansion without
    two-way CFD wall-jet momentum extraction during RK substeps.
  - Committed plot: [`crater_1g_subgrid_shields.png`](bench_metzger_scour/plots/crater_1g_subgrid_shields.png).

## Addendum (2026-12-08): DIRT-layout consolidation & legacy prototype retirement

- Replaced `validation/run.sh` and `validation/manifest.toml` with
  [`ci_validation.py`](ci_validation.py) (`--suite smoke|full`, `--list`),
  accounting for all 10 `examples/*/sweep.py` drivers (5 green no-MPI gates +
  5 explicitly documented exclusions) plus the legacy `packed_bed_seam`
  executable smoke run.
- Moved `references/audit_public_records.py` into
  [`packed_bed_seam/audit_public_records.py`](packed_bed_seam/audit_public_records.py)
  and folded `references/README.md` into
  [`packed_bed_seam/EXTERNAL_VALIDATION.md`](packed_bed_seam/EXTERNAL_VALIDATION.md).
- Retired the three superseded legacy surface-seam prototypes
  (`uniform_inflow_surface_seam`, `plume_surface`, `jet_crater`); their commit
  SHAs and supersession rationale are preserved in
  [`RETIRED_SURFACE_SEAM_PROTOTYPES.md`](RETIRED_SURFACE_SEAM_PROTOTYPES.md).

## Addendum (2026-12-08): `bench_psi_fluidized_landing` — Coupled PSI Fluidized-Regolith Landing & Bearing Capacity

> **WITHDRAWN (2026-12-26), pending a re-run:** Gates 1 and 2 and the SPH resolution PASS. The dry case, Case D, conservation, positivity and ranks stand. See the [withdrawal entry of 2026-12-26](#withdrawal-2026-12-26-crater-contact-and-landing-passes).

Added [`examples/bench_psi_fluidized_landing/`](bench_psi_fluidized_landing/README.md) on top of
the cleaned `crates/sph_cfd` crate (`sph_cfd::volfrac` + `sph_cfd::lander`), addressing Liz's
2026-12-08 review ("feet looked disconnected from SPH particles; key goal is PSI leading to
fluidization impacting landing ability") and directly bridging `dev_soil_sph/examples/footpad`
and `dev_soil_sph/examples/defluidization` to live two-way CFD-plume fluidization.

- **Visual & physical $y = 0$ slice alignment (`'+'` footpad layout):** Rotated the 4-legged lander
  into a `'+'` layout at $(x_c \pm 0.22, 0)$ and $(x_c, \pm 0.22)\text{ m}$ (inside/on the edge of
  the plume-fluidized zone) and sliced strictly through $|y| \le 1.5\,\text{sp}$ with zero
  off-plane projection. Engine thrust stays active past touchdown ($t_{\text{td}} = 0.40\text{ s}$,
  $t_{\text{MECO}} = 0.48\text{ s}$).
- **Four apples-to-apples free planar 3-DOF $(x, z, \theta)$ landing cases (`mini-1` / `mini-2`, `aarch64-apple-darwin`):**
  - **Gate 1 (Direct $y = 0$ footpad–SPH contact — PASS):** Dry Case A $F_{\text{tot,max}} = 288.6\text{ N} > mg$ ($130.6\text{ N}$), $F_{y=0,\max} = 144.3\text{ N}$, local $y = 0$ particle displacement $1.93\text{ cm}$ (Plume Case B $F_{y=0,\max} = 76.4\text{ N}$, disp $29.01\text{ cm}$).
  - **Gate 2 (Fluidized bearing drop, post-MECO recovery & Case D bridge — PASS):** Live plume Case B sinks **$13.58\text{ cm}$** vs dry Case A **$1.66\text{ cm}$** (**$8.16\times$** increase, $+11.91\text{ cm}$), with under-pad granular pressure dropping $85.7\%$ ($1239 \to 177\text{ Pa}$), $\rho/\rho_c: 1.003 \to 0.857 \to 0.996$, and enduring-contact fraction handoff $100\% \to 7.1\% \to 79.9\%$ after MECO ($v_{z,\text{end}} = -0.080\text{ m/s}$, $F_{\text{end}} = 153.5\text{ N}$). Artificially pre-fluidized Case D (matching `dev_soil_sph/examples/defluidization`, no CFD plume) sinks **$14.21\text{ cm}$** with KT-to-contact handoff $0.0\% \to 93.0\%$.
  - **Gate 3 (Asymmetric fluidized-rim tilt — HONEST FAIL on medium-grid ratio):** Case C ($+12\text{ cm}$ rim divert) yields $\Delta z_{\max} = 4.58\text{ cm}$ ($13.47\text{ cm}$ crater pad vs $8.88\text{ cm}$ firm rim) and $\theta_{\max} = -5.98^\circ$ (tip-over margin $0.766$ vs $\theta_{\text{tip}} = 25.56^\circ$), missing the strict $3\times$/$5\times$ ratio vs medium-grid `sp = 3.6 cm` Case B ($1.90\text{ cm}$, $2.47^\circ$ lattice drift; fine SPH `sp = 3.0 cm` Case B has $0.00^\circ$ / $0.00\text{ cm}$).
  - **Gate 4 (Conservation, positivity, resolution & MPI — HONEST FAIL on CFD `25%` band):** Bit-exact SPH mass conservation `0.000e0` across all 8 runs, coupled gas budget closure $\le 1.07\times 10^{-13}$, drag-pair symmetry $3.63\times 10^{-15}$, $0$ NaNs, MPI 1/2/4-rank invariance **`2.03e-12`**, and SPH convergence **`10.97%`** (`[26.18, 13.58, 12.09] cm`) all **PASS**; CFD grid convergence (`18/24/30`, `[8.57, 13.58, 9.63] cm`) is **`29.09%`** vs `25%` due to Cartesian circular-nozzle staircasing.
- **Required 1080p H.264 MP4 (< 15 MB):** [`plots/psi_fluidized_landing_1080p.mp4`](bench_psi_fluidized_landing/plots/psi_fluidized_landing_1080p.mp4) (`2.31 MB`, side-by-side Dry vs Live Plume $y = 0$ slice + synchronized telemetry + Case C asymmetric tilt clip).

## Addendum (2026-12-08): Two-way `PostFlux` RK-stage Shields momentum sink (`SubgridShieldsSinkPlugin`)

> **WITHDRAWN (2026-12-26), pending a re-run:** the Gate 7 PASS. Gate 6 and the unit and MPI tests stand. See the [withdrawal entry of 2026-12-26](#withdrawal-2026-12-26-crater-contact-and-landing-passes).

Wired `apply_cfd_reaction = true` for `sph_cfd::volfrac::shields_erosion` into a reusable
`MeshScheduleSet::PostFlux` RK-stage momentum + work sink plugin (`SubgridShieldsSinkPlugin`,
serial + `mpi-routing` via `MpiCouplingBuffers`, buffered scatter + point-implicit tangential
limiting so stiff sinks never reverse wall-jet velocity while recovering exact steady-state
`-F_ero`).

- **Unit & MPI invariance verification (`Elizabeths-Mac-Mini`, `aarch64-apple-darwin`):**
  - `cargo test --release --workspace`: **46/46 PASS** (including new tests for point-implicit
    non-reversal + `< 1e-13` Newton's-3rd-law conservation and live TVD-RK3 `PostFlux` momentum
    extraction + `apply_cfd_reaction = false` negative control).
  - 1/2/4/8-rank MPI decomposition invariance (`crates/sph_cfd/tests/mpi_shields_sink.rs` under
    `mpirun -np 1/2/4/8`, where `2×2×2` cuts directly along `z = 0` between `p.pos` and
    `pos_ref = p.pos + z_ref n̂`): **PASS** across all ranks with max relative drift `4.5e-15`
    in global gas momentum and `1.9e-15` in stage-weighted forces, plus `< 1e-13` Newton's 3rd law.
- **1-g `bench_metzger_scour` two-way RK-sink sweep (`Elizabeths-Mac-Mini`, `aarch64-apple-darwin`, unchanged pass bands):**
  - **`sp = 4.0 mm` (`t = 1.000 s`):** Two-way wall-jet momentum extraction bounds late-time
    lateral scour width **`W_end = 3.54 cm`** (**-53.8%** vs one-way `7.65 cm`) and volume
    **`V_end = 2.55 cm³`** (**-45.6%** vs `4.70 cm³`, `eroded_max = 96/7500` vs `136/7500`)
    while maintaining `d_end = 0.838 cm` (`d_max = 0.869 cm`) and bit-exact mass conservation
    (`0.000e0`).
  - **Refined `sp = 3.3 mm` (`t = 0.600 s`):** `d_max = 0.789 cm`, `W_end = 5.41 cm`,
    `V_end = 1.78 cm³`, `mass_err = 0.000e0`; improves Gate 1 rel RMSE (`0.818 → 0.643`),
    `R²` (`0.202 → 0.551`), and `dV/dt` (`4.74 → 3.53 cm³/s`).
  - **Gate 6 (Mass conservation — PASS):** `0.000e0` across all 3 runs (`sp = 4.0 mm`,
    `sp = 3.3 mm`, severed-drag control).
  - **Gate 7 (Severed-drag control — PASS):** `d_max = 0.000 cm`, `0/7500` eroded, `mass_err = 0.000e0`.
  - **Gates 1–3 (1-g depth / log fit / volume rate — FAIL, honest):** Discrete `4 mm`
    parcel-layer detachment/slumping (`W_max = 9.19 cm` transient burst near `t = 0.90 s`,
    `dV/dt = 4.74 cm³/s`) and `sp / v_e` incubation lag remain the limiting factors.
  - Regenerated comparison plot via `examples/bench_metzger_scour/sweep.py`:
    [`crater_1g_subgrid_shields.png`](bench_metzger_scour/plots/crater_1g_subgrid_shields.png).

## Addendum (2026-12-08): `bench_psi_fluidized_landing` — Sub-cell `MovingNozzle` Flux Weighting & Fine SPH `sp = 3.0 cm` Campaign

> **WITHDRAWN (2026-12-26), pending a re-run:** Gates 1 to 3 and the resolution PASSes of Gate 4. The dry case, Case D, gas budget, positivity and ranks stand. See the [withdrawal entry of 2026-12-26](#withdrawal-2026-12-26-crater-contact-and-landing-passes).

Bumped `dev_field_efvm` in `Cargo.lock` (`11fb9ac9 → 0de19d05`) to adopt exact sub-cell
area-preserving circular nozzle flux weighting in `MovingNozzle` (enabled by default) and
re-ran the full `examples/bench_psi_fluidized_landing` campaign on Apple Silicon Mac minis
(`Elizabeths-Mac-Mini` and `Elizabeths-Mac-Mini-2`, `aarch64-apple-darwin`) at fine SPH
`sp = 3.0 cm` (24,064 particles) without widening any pass band:

- **Gate 1 (Direct $y = 0$ footpad–SPH contact — PASS):** Dry Case A $F_{\text{tot,max}} = 317.6\text{ N} > mg$ ($130.6\text{ N}$), $F_{y=0,\max} = 158.8\text{ N}$, local $y = 0$ disp $1.76\text{ cm}$; Plume Case B $F_{y=0,\max} = 93.9\text{ N}$, disp $18.39\text{ cm}$.
- **Gate 2 (Fluidized bearing drop, post-MECO recovery & Case D bridge — PASS):** Live plume Case B sinks **$8.14\text{ cm}$** vs dry Case A **$1.13\text{ cm}$** (**$7.20\times$**, $+7.01\text{ cm}$), $\rho/\rho_c: 1.002 \to 0.912 \to 0.993$, enduring-contact fraction $100\% \to 34.4\% \to 85.7\%$, $v_{z,\text{end}} = +0.005\text{ m/s}$, $F_{\text{end}} = 137.5\text{ N}$; Case D pre-fluidized control sinks **$12.59\text{ cm}$** with contact handoff $0.0\% \to 100.0\%$.
- **Gate 3 (Asymmetric fluidized-rim tilt — PASS, upgraded from HONEST FAIL):** Symmetric Case B at `sp = 3.0 cm` recovers exact **$0.00^\circ$ / $0.00\text{ cm}$** pitch drift (down from $2.47^\circ$ / $1.90\text{ cm}$), while Case C ($+12\text{ cm}$ rim divert) yields $\Delta z_{\max} = \mathbf{8.37\text{ cm}}$ ($11.41\text{ cm}$ crater pad vs $3.04\text{ cm}$ firm rim) and $\theta_{\max} = \mathbf{-10.97^\circ}$ (tip margin $0.571$).
- **Gate 4 (Conservation, positivity, resolution & MPI — HONEST FAIL on coarsest-SPH floor leak; CFD & SPH resolution PASS):**
  - **CFD grid convergence (`18/24/30`, `sp = 3.0 cm`) — PASS:** Monotonic **`[6.77, 8.14, 8.35] cm`**, fine-to-medium diff **`2.54%`** (down **11.5×** from `29.09%`, well inside the `25%` band).
  - **SPH resolution convergence (`4.5/3.6/3.0 cm`, `24×24×32`) — PASS:** Monotonic **`[15.93, 9.81, 8.14] cm`**, fine-to-medium diff **`17.01%`** ($\le 25\%$).
  - **Gas budget & drag symmetry — PASS:** `gas_mass = 1.04e-13`, `gas_mom = 7.94e-15`, `gas_energy = 2.22e-16`, `drag_sym = 2.98e-15`, `n_covered = 24, n_fresh = 24`, $0$ NaNs.
  - **MPI 1/2/4-rank invariance — PASS:** **`2.30e-12`** ($\le 10^{-11}$).
  - **SPH mass conservation — HONEST FAIL (`1.849e-4` vs `1e-12`):** Bit-exact `0.000e0` across all 7 runs at `sp = 3.0–3.6 cm` plus `budget`, while the coarsest `sp = 4.5 cm` run (`5,408` free particles) excavates to $d = 35.78\text{ cm}$ on the $40\text{ cm}$ bed and leaks 1 particle through the 2-layer fixed bottom floor (`z_low = -0.49 m`).
- **Updated plots & 1080p H.264 MP4 (< 15 MB):** [`plots/psi_fluidized_landing_1080p.mp4`](bench_psi_fluidized_landing/plots/psi_fluidized_landing_1080p.mp4) (`2.09 MB`), [`four_case_bearing_comparison.png`](bench_psi_fluidized_landing/plots/four_case_bearing_comparison.png), [`case_c_asymmetric_tilt.png`](bench_psi_fluidized_landing/plots/case_c_asymmetric_tilt.png), [`resolution_conservation_mpi.png`](bench_psi_fluidized_landing/plots/resolution_conservation_mpi.png), [`psi_fluidized_keyframes.png`](bench_psi_fluidized_landing/plots/psi_fluidized_keyframes.png).

## Addendum (2026-12-08): `bench_psi_fluidized_landing` — Reflective `z_low` Floor Guard & Gate 4 **4 / 4 PASS**

> **WITHDRAWN (2026-12-26), pending a re-run:** the 4 / 4 PASS. Gate 4 keeps mass, gas budget, positivity and ranks, and loses its resolution part. See the [withdrawal entry of 2026-12-26](#withdrawal-2026-12-26-crater-contact-and-landing-passes).

Hardened the bottom floor boundary in [`examples/bench_psi_fluidized_landing/main.rs`](bench_psi_fluidized_landing/main.rs) by registering a reflective `z_low` floor guard (`FloorZGuardConfig` / `enforce_floor_z_guard` at `z_min = -H_BED - 1.0 * sp`, restitution `0.5`, scheduled in `ParticleSimScheduleSet::PostInitialIntegration` before `PreExchange`/`pbc`) and re-ran `case_b_sph_coarse` (`sp = 4.5 cm`) and `budget` in `--release` on **`Elizabeths-Mac-Mini-2`** (`aarch64-apple-darwin`, `wall = 568.6 s` / `1.1 s`):

- **Coarsest-SPH floor leak resolved (`case_b_sph_coarse`, `sp = 4.5 cm`):** `max_merr` drops from `1.849e-4` (`1/5408` particle) to bit-exact **`0.000e0`** with `d = 35.78 cm` on the `40 cm` bed and `sink_max = 15.97 cm` (preserving monotonic SPH convergence **`[15.97, 9.81, 8.14] cm`**, fine-to-medium diff **`17.01%`** $\le 25\%$).
- **Gate 4 — PASS (`4 / 4 PASS` overall via `examples/bench_psi_fluidized_landing/sweep.py --no-video`, exit `0`):** Bit-exact **`0.000e0`** SPH mass conservation across all 8 runs + `budget`, gas budget closure `1.04e-13` / `7.94e-15` / `2.22e-16`, drag symmetry `2.98e-15`, MPI 1/2/4 invariance `2.30e-12`, CFD convergence `2.54%`, and SPH convergence `17.01%` — all inside pre-registered bands with zero band relaxation. Regenerated [`results_summary.json`](bench_psi_fluidized_landing/results_summary.json) and [`resolution_conservation_mpi.png`](bench_psi_fluidized_landing/plots/resolution_conservation_mpi.png).

## Addendum (2026-12-08): `bench_metzger_scour` — Half-Window Pope (1978) + Partial-Parcel Erosion, 4-Gravity Sweep & Integer-Snapped `H_BED`

> **WITHDRAWN (2026-12-25), pending a re-run:** all partial-erosion results below, including Gate 4. The run without the closure and the severed control stand. See the [withdrawal entry](#withdrawal-2026-12-25-partial-porosity-erosion-results).

Snapped `H_BED` in [`examples/bench_metzger_scour/main.rs`](bench_metzger_scour/main.rs) to an exact integer multiple of `sp` (`snapped_bed_height(sp) = round(H_BED / sp) * sp`: `4.80 cm` at `sp = 4.0 mm`, `4.75 cm` = 19 layers at `sp = 2.5 mm`) and executed a 7-run half-window + 4-gravity + snapped-`sp = 2.5 mm` campaign on Apple Silicon Mac minis (`Elizabeths-Mac-Mini` and `Elizabeths-Mac-Mini-2`, `aarch64-apple-darwin`, `--release`, Pope SST + `--subgrid-shields --partial-porosity-erosion`, two-way RK sink, `--cfd-init-substeps 600`) without relaxing any pre-registered pass band:

- **Gate 1 & Gate 2 (1-g half-window depth & log fit — HONEST FAIL, improved):** Half-window `sp = 4.0 mm` (`t = 1.000 s`, `wall = 963 s`) cuts Gate 1 `rel_rmse` by **-40%** vs full 3-D (`0.314 → 0.187`, `frac_in_scatter = 25.0% < 80%`, `d_max = 1.220 cm`, `d_end = 0.812 cm`) and raises Gate 2 `R²` (`0.450 → 0.672`); half-window `sp = 2.5 mm` (`t = 0.515 s`, `wall = 2413 s`) reaches `rel_rmse = 0.247` (`-69%` vs full 3-D `sp = 2.5 mm`) and `R² = 0.807` (`< 0.85`).
- **Gate 3 (1-g lateral confinement & volumetric rate — HONEST FAIL):** Half-window reduces `dV/dt` by `-8.9%` at `sp = 4.0 mm` (`7.31 → 6.66 cm³/s`, `5.79×` Zenodo `1.15 cm³/s`) and `-54.5%` at `sp = 2.5 mm` (`7.30 → 3.32 cm³/s`, `2.89×` Zenodo), showing viewing-window confinement alone does not close the volumetric gap.
- **Gate 4 (4-gravity sweep `1.67 / 3.73 / 9.81 / 17.66 m/s²` — HONEST FAIL on Hyper-g cutoff):** Strictly monotonic in depth (`3.67 > 2.11 > 0.81 > 0.35 cm`) and volumetric rate (`47.14 > 24.26 > 6.66 > 0.092 cm³/s`), improving the 4-gravity exponent from `-7.43` (baseline SST) to **`p = -2.39`** (outside `[-1.30, -0.50]`). Across the 3-gravity above-yield regime (Lunar → Mars → Earth), `dV/dt ∝ g^-1.11` lies squarely inside `[-1.30, -0.50]` and matches Metzger/Stubbs `g⁻¹` theory; Hyper-g (`17.66 m/s²`) drops below the `4 mm` continuum yield stress (`ρ_b g sp = 112 Pa`).
- **Integer-snapped `H_BED` finding (`sp = 2.5 mm`):** Snapping `H_BED` from `19.2` to `19` exact layers (`4.75 cm`) reproduces the exact same `3.97 cm` early-time bounce (`t = 0.025 s`, `vsph = 0.13–0.16 m/s`) in `earth_1g_pope_sp2_5mm_noshields_snapped`, falsifying the fractional-layer hypothesis and proving the true cause is **overdamped settling** (fixed `0.985` per-step damping at `dt_sph = 2.5e-5 s` gives `τ_damp = 1.67 ms ≪ T_ac = 34 ms`, so `Ke` jumps **11×** from `4.69e-5` to `5.30e-4 J` when damping turns off at step 1440).
- **Gate 6 & Gate 7 (conservation & severed control — HONEST FAIL on Lunar half-window ejecta & half-window wall ripple):** Bit-exact `0.000e0` mass conservation on 6/7 runs, while Lunar half-window leaks `6/3600` lofted ejecta over `wall_top = H_JET` (`mass_err = 1.667e-3`); half-window severed control holds `d_max = 0.000 cm` and `0.000e0` mass error, with a transient `90`-parcel wall-settling velocity ripple at `t = 0.005 s` decaying to `0` by `t = 0.035 s`.
- **Committed plot & machine-readable summary:** [`crater_half_window_and_gravity_pope_partial.png`](bench_metzger_scour/plots/crater_half_window_and_gravity_pope_partial.png) and [`results_summary.json`](bench_metzger_scour/results_summary.json).

## Addendum (2026-12-08): `bench_rocket_landing` — Deep-Bed ($H_{\text{bed}} = 0.50\text{ m}$) Sub-cell `MovingNozzle` & Partial-Parcel Shields Refresh

> **WITHDRAWN (2026-12-26), pending a re-run:** Gate 3 and Stage B. Gates 1, 4 and 5 and the negative control stand. See the [withdrawal entry of 2026-12-26](#withdrawal-2026-12-26-crater-contact-and-landing-passes).

> **WITHDRAWN (2026-12-25), pending a re-run:** the opt-in `stage_a_partial_erosion` PASS. The other gates stand. See the [withdrawal entry](#withdrawal-2026-12-25-partial-porosity-erosion-results).

Refreshed the full [`examples/bench_rocket_landing/`](bench_rocket_landing/README.md) 10-run validation suite, convergence ladder, Earth 1-g scaling, Stage B two-way vehicle dynamics, and opt-in partial-parcel Shields erosion under upstream `dev_field_efvm` sub-cell `MovingNozzle` (`0de19d05`) with deeper bed depth $H_{\text{bed}} = 0.50\text{ m}$ ($14{,}157$ free SPH parcels at `sp = 3.6 cm`, 3-layer frozen SPH floor) and gravity-scaled pre-ignition hydrostatic settling for $g > 5\text{ m/s}^2$ (`1400` steps, damp `0.90` every `25` steps). Executed in `--release` on **`Elizabeths-Mac-Mini`** (`mini-1`, `aarch64-apple-darwin`: `stage_a_partial_erosion`, `stage_a_cfd_coarse`, `stage_a_sph_coarse`, `severed`), **`Elizabeths-Mac-Mini-2`** (`mini-2`, `aarch64-apple-darwin`: `budget`, MPI `np = 1, 2, 4`, `stage_a_med`, `stage_a_cfd_fine`, `stage_a_sph_fine`, `stage_b_offset`), and **`elizabeth-hpc`** (`x86_64-unknown-linux-gnu` via `qsub -q build` job `10646` for the re-settled `stage_a_earth1g` run after both Mac minis stayed 4/4 occupied for 50 min; wall-capped at $t = 0.650\text{ s}$, past touchdown $t_{\text{td}} = 0.600\text{ s}$).

- **Measured results vs unchanged pre-registered pass bands (never relaxed):**
  - **Gate 1 (Global mass/momentum/energy budgets + moving-IBM cover/uncover — PASS):** Bit-exact SPH mass error **`0.000e0`** across all 10/10 runs; drag-pair symmetry **`9.46e-15`**; gas closure **`3.65e-14`** (mass), **`8.36e-15`** (momentum), **`2.43e-15`** (energy); **`n_covered = 48`**, **`n_fresh = 32`** (`mini-2`).
  - **Gate 2 (Metzger crater growth, Earth 1-g gravity scaling & footpad touchdown — HONEST FAIL on Earth 1-g `dV/dt` exponent):**
    - Mars Stage A eliminates touchdown floor saturation ($d_{\text{td}} = 41.28\text{ cm}$, $5.33\text{ cm}$ above $-H_{\text{bed}}$; $d_{\text{final}} = 43.11\text{ cm}$, $V_{\text{final}} = 4.31\times 10^{-2}\text{ m}^3$), improves Metzger fit to **$R^2 = 0.981$** ($a = 32.75\text{ cm}$, $b = 5.29\text{ s}^{-1}$), preserves monotonic depth vs Earth ($41.28\text{ cm} > 21.24\text{ cm}$), and records $F_{\text{pad,post-td,max}} = 247.9\text{ N}$.
    - **Honest failure:** On $H_{\text{bed}} = 0.50\text{ m}$ at Earth 1-g ($9.81\text{ m/s}^2$), weakly compressible $K = 8\times 10^4\text{ Pa}$ ($c_{\text{sph}} \approx 7.1\text{ m/s}$) excites a whole-bed vertical elastic bounce mode ($T \approx 0.28\text{ s}$, even after settling to `n_eroded(0) = 0`) that depresses the surface across the full $1.2\times 1.2\text{ m}$ domain at $t = 0.60\text{ s}$, inflating $dV/dt_{\text{Earth}} = 0.0732$ vs $dV/dt_{\text{Mars}} = 0.0726\text{ m}^3/\text{s}$ (**$p = +0.008$** vs $[-1.50, -0.50]$).
  - **Gate 3 (CFD & SPH resolution convergence at `t = 0.85 s` — PASS, tightened across all 4 metrics):** All 5 runs settled (`n_eroded(0) = 0`); CFD (`18/24/30`): $d = [33.18, 43.11, 37.98]\text{ cm}$ (**`11.90%`**), $R = [24.09, 24.35, 26.38]\text{ cm}$ (**`8.35%`**); SPH (`4.5/3.6/3.0 cm`): $d = [42.14, 43.11, 47.73]\text{ cm}$ (**`10.72%`**), $R = [20.81, 24.35, 25.74]\text{ cm}$ (**`5.70%`**) (all $\le 25\%$).
  - **Gate 4 (Positivity — PASS):** 10/10 runs strictly positive ($\min\rho = 1.045\times 10^{-3}\text{ kg/m}^3$, $\min p = 313.6\text{ Pa}$, $\min T = 10.16\text{ K}$ under opt-in partial erosion / $233.8\text{ K}$ baseline, $0$ NaNs).
  - **Gate 5 (MPI 1/2/4-rank invariance — PASS):** Max rel diff **`7.45e-13`** ($\le 10^{-11}$, `mini-2`).
  - **Negative control (Severed coupling — PASS):** $d_{\text{pre-td}} = 0.604\text{ cm} < 1.0\text{ cm}$, $F_{\text{pad,max}} = 326.8\text{ N}$, mass err `0.000e0` (`mini-1`).
  - **Stage B stretch (Two-way dynamics + $+12\text{ cm}$ offset, $t_{\text{end}} = 1.20\text{ s}$ — PASS):** $F_{\text{pad,max}} = 212.2\text{ N} > 130.6\text{ N}$, settles to **`-0.0489 m/s`** at $z_{\text{pad}} = -4.80\text{ cm}$ with $F_{\text{final}} = 98.3\text{ N}$ ($75.3\%\,mg$), $d_{\text{final}} = 34.29\text{ cm}$ (`mini-2`).
  - **Opt-in partial-parcel Shields erosion (`stage_a_partial_erosion` — PASS):** Zero pre-touchdown floor saturation ($d_{\text{td}} = 40.04\text{ cm}$, $6.57\text{ cm}$ above floor), Metzger **$R^2 = 0.991$** ($a = 27.32\text{ cm}$, $b = 6.65\text{ s}^{-1}$), $d_{\text{final}} = 46.61\text{ cm}$ (reaches $-H_{\text{bed}}$ post-MECO), $R_{\text{final}} = 26.14\text{ cm}$, $V_{\text{final}} = 5.18\times 10^{-2}\text{ m}^3$, $F_{\text{pad,post-td,max}} = 244.1\text{ N}$, mass err `0.000e0` (`mini-1`).
- **Overall verdict:** **7 / 8 PASS, 1 HONEST FAIL (Gate 2 Earth 1-g `dV/dt`)** via `examples/bench_rocket_landing/sweep.py` (exit `1`, zero band relaxation). Regenerated all 10 CSV/JSON outputs, [`results_summary.json`](bench_rocket_landing/results_summary.json), static plots, keyframes, and both 1080p MP4s ([`rocket_landing_1080p.mp4`](bench_rocket_landing/plots/rocket_landing_1080p.mp4) `2.63 MB`, [`crater_closeup_1080p.mp4`](bench_rocket_landing/plots/crater_closeup_1080p.mp4) `3.23 MB`).

## Addendum (2026-12-08): `bench_metzger_scour` — Extended `sp = 2.5 mm` (`t_end = 1.0 s`) & Fine `sp = 2.0 mm` Half-Window 1-g / Hyper-g Sweeps

> **WITHDRAWN (2026-12-25), pending a re-run:** every result below. See the [withdrawal entry](#withdrawal-2026-12-25-partial-porosity-erosion-results).

Follow-up half-window (`32×16×36`, Pope SST + `--subgrid-shields --partial-porosity-erosion`, two-way RK sink, `dt`-invariant physical settling, raised `wall_top = z_dom_hi`, `--cfd-init-substeps 600`) sweeps in [`examples/bench_metzger_scour/`](bench_metzger_scour/README.md) executed in `--release` on **`Elizabeths-Mac-Mini`** (`mini-1`) and **`Elizabeths-Mac-Mini-2`** (`mini-2`, `aarch64-apple-darwin`), with zero pass-band relaxation:

- **Extended `sp = 2.5 mm` Earth 1-g (`t_end = 1.000 s`, `wall = 4882 s`, `mini-1`) & Hyper-g (`t_end = 0.885 s` wall cap, `wall = 5022 s`, `mini-2`):**
  - **Gate 2 `R² >= 0.85` sub-gate — PASS (`0.8671`); full Gate 2 — HONEST FAIL:** Extending Earth 1-g to the full `1.000 s` window raises logarithmic fit `R²` from `0.825 → 0.8671` (`>= 0.85`), while `a = 0.171 cm` (`-60.0%` vs `0.426 cm ± 35%`) and `b = 99.4 /s` (`9.19×` vs `10.81 /s`) remain outside band. Full-window Gate 1 records `25.0%` in scatter (`rel RMSE = 0.219`, `d_end = 0.816 cm`, `d_max = 0.830 cm`, **FAIL**), and Gate 3 records `dV/dt = 9.72 cm³/s` (**FAIL**).
  - **Gate 4 (4-gravity `sp = 2.5 mm` sweep) — HONEST FAIL (`p = -1.3047` vs `[-1.30, -0.50]`):** Hyper-g grows to `d_end = 0.377 cm`, `V_end = 3.51 cm³`, `dV/dt = 1.49 cm³/s` (`R²_vol = 0.885`), improving the 4-gravity exponent from `p = -1.323` (`t = 0.60 s`) to **`p = -1.3047`** (monotonic in depth and `dV/dt`; within `0.0047` of `-1.30`; Lunar/Mars remain at `t_end = 0.600 s`).
  - **Gate 6 (Mass conservation) — PASS:** Bit-exact **`0.000e0`** across all runs.
- **Fine `sp = 2.0 mm` (`30,000` free / `72,500` total parcels, `dt_sph = 2.0e-5 s`, exact `24` bed layers) Earth 1-g (`t_end = 0.385 s`, `wall = 5417 s`, `mini-1`) & Hyper-g (`t_end = 0.410 s`, `wall = 5455 s`, `mini-1`):**
  - **Earth 1-g (`sp = 2.0 mm`):** Achieves **`Gate 2 R² = 0.9313 >= 0.85`** (**R² PASS**, `a = 0.253 cm`, `b = 31.2 /s`, full Gate 2 **FAIL**), cuts Gate 1 `rel RMSE` to **`0.113`** (`-41%` vs `sp = 2.5 mm`), and places **`81.25%`** of samples inside the Zenodo 1-g scatter band over the wall-capped partial `[0.25, 0.385] s` window (caveated as partial window; Gate 3 `dV/dt = 10.32 cm³/s` **FAIL**; Gate 6 **`0.000e0` PASS**).
  - **Hyper-g (`sp = 2.0 mm`):** Records `d_end = 0.181 cm`, `V_end = 1.22 cm³`, `dV/dt = 0.317 cm³/s`, `mass_err = 0.000e0` (**Gate 6 PASS**). Even at `sp = 2.0 mm` (`ρ_b g sp = 56 Pa`), Hyper-g stays below μ(I) bulk continuum yield and remains in the slow partial-porosity saltation regime (`268` active Shields parcels, `tau_max = 0.71 Pa`), confirming that closing Hyper-g requires stronger near-bed impingement or higher-rate sub-grid saltation rather than SPH spacing refinement alone.
- **Refreshed artifacts:** [`crater_half_window_sp2_5mm_gravity.png`](bench_metzger_scour/plots/crater_half_window_sp2_5mm_gravity.png), [`crater_half_window_sp2_0mm_vs_sp2_5mm.png`](bench_metzger_scour/plots/crater_half_window_sp2_0mm_vs_sp2_5mm.png), and [`results_summary.json`](bench_metzger_scour/results_summary.json).

## Addendum (2026-12-08): `bench_rocket_landing` — Acoustic-Timescale Settling & Crater-Footprint Volume Integration (Gate 2 PASS, 8/8 PASS)

> **WITHDRAWN (2026-12-26), pending a re-run:** Gates 2 and 3, and with them the 8 / 8 PASS. See the [withdrawal entry of 2026-12-26](#withdrawal-2026-12-26-crater-contact-and-landing-passes).

> **WITHDRAWN (2026-12-25), pending a re-run:** the partial-erosion gate counted in 8/8, leaving 7/7 PASS and 1 withdrawn. See the [withdrawal entry](#withdrawal-2026-12-25-partial-porosity-erosion-results).

Resolved the Gate 2 Earth 1-g whole-bed elastic bounce (`p = +0.008` honest FAIL above) on $H_{\text{bed}} = 0.50\text{ m}$ without widening any pass band by pairing `HydrostaticSettleConfig::for_bed` (`1410` damped + `235` undamped verification steps, `vrms = 0.0029 m/s` at 1-g, `0.0008 m/s` at Mars) with optional crater-footprint volume integration (`CraterConfig::r_volume_max = Some(0.45)`, strictly inside the footpad circle and excluding truncated outer-edge columns on `[-0.60, 0.60]^2`; default `None` preserves existing callers). Re-ran `stage_a_earth1g`, `stage_a_sph_coarse`, and `stage_a_sph_fine` (wall-capped at $t = 0.725\text{ s}$, past $t_{\text{td}} = 0.600\text{ s}$) on **`Elizabeths-Mac-Mini`** (`mini-1`, `aarch64-apple-darwin`) and `stage_a_med` on **`Elizabeths-Mac-Mini-2`** (`mini-2`, `aarch64-apple-darwin`); `sph_cfd` unit tests (`64 passed, 0 failed`) verified `r_volume_max` enclosure/clipping.

- **Gate 2 (Metzger crater growth, Earth 1-g gravity scaling & footpad touchdown — PASS):** Mars `stage_a_med` reaches $d_{\text{td}} = 36.76\text{ cm}$ ($12.76\text{ cm}$ floor clearance, zero floor contact), Metzger **$R^2 = 0.989$** ($a = 21.58\text{ cm}, b = 9.33\text{ s}^{-1}$), $dV/dt_{\text{Mars}} = 0.03843\text{ m}^3/\text{s}$, $F_{\text{pad,post-td,max}} = 268.7\text{ N}$; Earth 1-g `stage_a_earth1g` eliminates the whole-bed bounce (`V(0) = 0`, `n_eroded(0) = 0`, `max n_eroded = 522` vs `9927`), giving $d_{\text{td}} = 16.17\text{ cm} < 36.76\text{ cm}$ and $dV/dt_{\text{Earth}} = 0.01419\text{ m}^3/\text{s}$, i.e., **$p = -1.031 \in [-1.50, -0.50]$**.
- **Gate 3 (CFD & SPH resolution convergence — PASS):** All 5 runs settled (`n_eroded(0) = 0`); SPH (`4.5/3.6/3.0 cm`, `t_cmp = 0.72 s`, all 3 refreshed): $d = [36.99, 35.60, 30.64]\text{ cm}$ (**`13.93%`**), $R = [18.23, 18.83, 19.39]\text{ cm}$ (**`2.99%`**); CFD (`18/24/30`, `t_cmp = 0.85 s`, coarse/fine retained from `b6c99b3` after both Mac minis stayed 4/4 occupied for 44 min): $d = [33.18, 31.66, 37.98]\text{ cm}$ (**`19.96%`**), $R = [24.09, 21.69, 26.38]\text{ cm}$ (**`21.63%`**).
- **Overall verdict:** **8 / 8 PASS** via `examples/bench_rocket_landing/sweep.py --skip-video` (exit `0`, zero relaxed pass bands, bit-exact `0.000e0` SPH mass error across all 10 runs). Updated [`results_summary.json`](bench_rocket_landing/results_summary.json) and static plots.

## Addendum (2026-12-09): `bench_rocket_landing` — Full Consistent Refresh Under `HydrostaticSettleConfig::for_bed`, `r_volume_max = Some(0.45)` & Fixed `extract_bed_surface` Column Widths

> **WITHDRAWN (2026-12-26), pending a re-run:** Gates 2 and 3 and Stage B, leaving 4 / 4 standing gates PASS and 4 withdrawn. See the [withdrawal entry of 2026-12-26](#withdrawal-2026-12-26-crater-contact-and-landing-passes).

> **WITHDRAWN (2026-12-25), pending a re-run:** the opt-in `stage_a_partial_erosion` PASS, leaving 7/7 PASS and 1 withdrawn. See the [withdrawal entry](#withdrawal-2026-12-25-partial-porosity-erosion-results).

Completed the full consistent refresh of [`examples/bench_rocket_landing/`](bench_rocket_landing/README.md) on the Mac fleet (`aarch64-apple-darwin`, `--release`) under `HydrostaticSettleConfig::for_bed`, `CraterConfig::r_volume_max = Some(0.45)`, and exact domain-fitting `extract_bed_surface` column widths (`col_wx`, `col_wy`, commit `49efde2`) so all 10 CSVs share an identical settling, footprint, and column-width configuration: **`Elizabeths-Mac-Mini`** (`mini-1`: `stage_a_cfd_coarse`, `stage_a_cfd_fine`, `stage_a_partial_erosion`, `stage_a_sph_coarse`, plus `stage_a_sph_fine` [exact 32-column grid at `sp = 3.0 cm`, wall-capped at `t = 0.720 s`]) and **`Elizabeths-Mac-Mini-2`** (`mini-2`: `stage_a_med` + 1080p MP4 frames, `stage_a_earth1g`, `stage_b_offset`, `severed`, plus `budget` and Gate 5 MPI `np = 1, 2, 4`).

- **Gate 2 (Metzger growth & Earth 1-g scaling — PASS):** `stage_a_med` achieves **$R^2 = 0.993$** ($a = 26.42\text{ cm}, b = 6.37\text{ s}^{-1}$, $d_{\text{td}} = 37.13\text{ cm}$, $d_{\text{final}} = 34.00\text{ cm}$, $V_{\text{final}} = 1.87\times 10^{-2}\text{ m}^3$, floor clearance $7.88\text{ cm}$, $F_{\text{pad,post-td,max}} = 268.7\text{ N}$); Earth 1-g gives $d_{\text{td}} = 17.81\text{ cm} < 37.13\text{ cm}$ and $dV/dt_{\text{Earth}} = 0.01409$ vs Mars $0.04107\text{ m}^3/\text{s}$, i.e. **$p = -1.106 \in [-1.50, -0.50]$**.
- **Gate 3 (CFD & SPH resolution convergence — PASS, CFD tightened 4.3×):** All 5 runs settled (`n_eroded(0) = 0`); CFD (`18/24/30`, `t_cmp = 0.85 s`): $d = [36.66, 34.00, 35.56]\text{ cm}$ (**`4.59%`**), $R = [17.01, 20.22, 18.25]\text{ cm}$ (**`9.70%`**); SPH (`4.5/3.6/3.0 cm`, `t_cmp = 0.72 s`): $d = [36.95, 38.42, 30.64]\text{ cm}$ (**`20.25%`**), $R = [17.95, 19.74, 19.39]\text{ cm}$ (**`1.79%`**) (all $\le 25\%$).
- **Negative control, Stage B & Opt-in Partial Erosion (all PASS):** `severed` drops to **$d_{\text{pre-td}} = 0.009\text{ cm}$** ($F_{\text{pad,max}} = 345.9\text{ N}$); `stage_b_offset` brakes to **`-0.0311 m/s`** at $z_{\text{pad}} = -3.92\text{ cm}$ with $F_{\text{pad,max}} = 225.3\text{ N}$ and $F_{\text{final}} = 111.3\text{ N}$ ($85.2\%\,mg$); `stage_a_partial_erosion` records **$R^2 = 0.992$**, $d_{\text{td}} = 39.21\text{ cm}$, $d_{\text{final}} = 42.60\text{ cm}$ ($7.26\text{ cm}$ floor clearance, zero floor contact), $V_{\text{final}} = 3.20\times 10^{-2}\text{ m}^3$, $\min T = 12.10\text{ K}$.
- **Overall verdict:** **8 / 8 PASS** via `examples/bench_rocket_landing/sweep.py` (exit `0`, zero relaxed pass bands, bit-exact `0.000e0` SPH mass conservation across all 10/10 runs, `0` NaNs). Regenerated [`results_summary.json`](bench_rocket_landing/results_summary.json), all static plots, keyframes, and both 1080p MP4s ([`rocket_landing_1080p.mp4`](bench_rocket_landing/plots/rocket_landing_1080p.mp4) `2.41 MB`, [`crater_closeup_1080p.mp4`](bench_rocket_landing/plots/crater_closeup_1080p.mp4) `2.93 MB`).

## Addendum (2026-12-09): `bench_metzger_scour` — Extended Lunar/Mars `sp = 2.5 mm` & Earth `sp = 2.0 mm` Windows + Hyper-g Saltation-Stall Investigation

> **WITHDRAWN (2026-12-25), pending a re-run:** every result below. See the [withdrawal entry](#withdrawal-2026-12-25-partial-porosity-erosion-results).

Follow-up half-window runs in [`examples/bench_metzger_scour/`](bench_metzger_scour/README.md) executed in `--release` on **`Elizabeths-Mac-Mini`** (`mini-1`) and **`Elizabeths-Mac-Mini-2`** (`mini-2`, `aarch64-apple-darwin`), with zero pass-band relaxation:

- **Extended `sp = 2.5 mm` Lunar (`t_end = 0.695 s`, `wall = 5204 s`, `mini-2`) & Mars (`t_end = 1.000 s`, `wall = 4818 s`, `mini-2`):**
  - **Mars (`sp = 2.5 mm`, full uniform 5 ms rows to `1.000 s`):** Reaches `d_end = 1.803 cm`, `V_end = 26.04 cm³`, `dV/dt = 26.59 cm³/s`, `R² = 0.952`, bit-exact `mass_err = 0.000e0` (**Gate 6 PASS**).
  - **Lunar (`sp = 2.5 mm`, full uniform 5 ms rows to `0.695 s`):** Reaches `d_end = 2.351 cm`, `V_end = 35.45 cm³`, `dV/dt = 40.64 cm³/s`, `R² = 0.984`, `mass_err = 0.000e0` (**Gate 6 PASS**) before hitting a genuine CFD non-finite state at `k = 140` (`t = 0.700 s`, `cfd_nan = 9389`, `sph_nan = 0`, deep crater with `687` lofted parcels — recorded honestly and tracked as a stability follow-up).
  - **Gate 4 (4-gravity `sp = 2.5 mm` sweep, `t_cmp = 0.695 s`) — HONEST FAIL (`p = -1.3212` vs `[-1.30, -0.50]`):** Strictly monotonic in depth (`2.35 > 1.78 > 0.72 > 0.28 cm`) and `dV/dt` (`40.64 > 26.59 > 9.72 > 1.49 cm³/s`), within `0.021` of `-1.30`.
- **Extended Earth 1-g `sp = 2.0 mm` (`t_end = 0.515 s`, `wall = 7150 s`, `mini-1`, serial 1-rank wall cap `7200 s`, full uniform 5 ms rows):**
  - Reaches `d_end = 0.681 cm`, `V_end = 5.08 cm³`, `mass_err = 0.000e0` (**Gate 6 PASS**), improves `Gate 2 R²` to **`0.9451 >= 0.85`** (**R² PASS**, full Gate 2 **FAIL**), and lowers Gate 1 `rel RMSE` to **`0.0975`** (`frac_in_scatter = 75.0% < 80%` over `[0.25, 0.515] s`, honest **FAIL**; Gate 3 `dV/dt = 8.04 cm³/s` **FAIL**). Full `t_end = 1.0 s` serially requires `~3.8 h` (MPI-parallelizing `bench_metzger_scour` is tracked as a follow-up).
- **Hyper-g `sp = 2.0 mm` slow saltation-stall investigation (`mini-1` / `mini-2`):**
  - **Root cause:** Baseline `sp = 2.0 mm` Hyper-g erodes the top layer smoothly to `d = 0.194 cm ≈ 1.0 sp` by `t = 0.10 s`, then stalls (`d = 0.181 cm`, `eroded = 0` at `t = 0.410 s`, `dV/dt = 0.317 cm³/s`) because pinned top-layer parcels (`ξ_i >= 1`, `|v| < 0.2 m/s`) keep applying `-F_detach` momentum sink into the coarse `32×16×36` wall-jet cell (`dz = 3.45 mm > sp`), capping `tau_max = 0.71 Pa`.
  - **Finer nozzle/jet CFD + lower inlet turbulence (`40×20×44`, `--ti 0.02`, `rate_scale = 1.0`, `t_end = 0.150 s`, `wall = 2083 s`, `mini-1`, full uniform 5 ms rows):** Does **not** close Hyper-g (`w_bed = 18.0 m/s`, `p_stag = 182 Pa` converged to `32×16×36`, `tau_max = 0.79 Pa`, `d = 0.167 cm`, `V = 1.039 cm³`, `mass_err = 0.000e0`).
  - **Calibrated sub-grid saltation pickup (`--shields-rate-scale 5.0`, `t_end = 0.270 s`, `wall = 3849 s`, `mini-2`, full uniform 5 ms rows):** **Breaks past the 1-layer stall**, reaching `d = 0.307 cm` (`d_max = 0.309 cm`, `1.55 sp`), `V = 1.255 cm³`, `dV/dt = 2.39 cm³/s` (`7.5×` baseline), `R² = 0.953`, and active parcel detachment (`eroded_max = 58/30000`, peak `vsph = 1.10 m/s`, `mass_err = 0.000e0`), indicating `rate_scale ≈ 2–3` matches Zenodo Hyper-g depth (`0.247 cm` at `0.25 s`), though increasing `rate_scale` globally would also elevate 1-g Gate 3 `dV/dt`.
- **Refreshed artifacts:** [`crater_half_window_sp2_5mm_gravity.png`](bench_metzger_scour/plots/crater_half_window_sp2_5mm_gravity.png), [`crater_half_window_sp2_0mm_vs_sp2_5mm.png`](bench_metzger_scour/plots/crater_half_window_sp2_0mm_vs_sp2_5mm.png), [`results_summary.json`](bench_metzger_scour/results_summary.json), and [`out/*.csv`](bench_metzger_scour/out/).

## Addendum (2026-12-09): `bench_metzger_scour` — Deep-Crater Positivity Fix & Full `t = 1.000 s` Lunar `sp = 2.5 mm` Gate 4 PASS

> **WITHDRAWN (2026-12-25), pending a re-run:** the Gate 4 PASS (`p = -1.2760`) and the Lunar run. The solver positivity fix and its unit tests stand. See the [withdrawal entry](#withdrawal-2026-12-25-partial-porosity-erosion-results).

- **Root cause & fix (`sph_cfd::volfrac`):** Under `--partial-porosity-erosion`, fully eroded/lofted parcels (`ξ_i = 1.0`) deposit zero intact solid volume into `PorosityField` (`ε = 1.0`, `1 - ε = 0.0`). Previously `solve_point_implicit_granular_speed` evaluated point-implicit stiffness using `β = (1 - ε)(β/φ) = 0`, collapsing to un-damped explicit drag on Weiss–Smith pseudo-`dt` so clustered lofted parcels in the free-gas plume overshot and reversed gas velocity (`u = 30.0 → -36.98 m/s` in one stage), triggering the `k = 140` (`t = 0.700 s`, `cfd_nan = 9389`, `sph_nan = 0`) non-finite state. Fixed in both serial and MPI granular drag (`solve_point_implicit_granular_speed_with_phi` using `φ_eff = (1 - ε).max(φ_drag)` where `φ_drag = Σ_p w_{p,c} V_p / V_c`), complemented by face-averaged porous-interface diffusive CFL clamping in `max_volume_averaged_diffusive_lambda` and a Newton's-3rd-law-preserving collective cell momentum guard in `assemble_subgrid_shields_sink_global_with_dt`, with unit/regression tests (`lofted_parcels_partial_porosity_point_implicit_no_overshoot`, `diffusive_lambda_accounts_for_porous_interface_face_mu_t`).
- **Refreshed `hw_lunar_sp25` run (`Elizabeths-Mac-Mini-2`, `aarch64-apple-darwin`, `--release`, `wall = 4673 s`, full uniform 5 ms rows to `t_end = 1.000 s`):** Completes cleanly with `0` NaNs and `906` lofted parcels, reaching `d_end = 2.736 cm`, `W_end = 11.44 cm`, `V_end = 42.11 cm³`, `dV/dt = 36.06 cm³/s`, `R² = 0.970`, and bit-exact `mass_err = 0.000e0` (**Gate 6 PASS**).
- **Gate 4 (4-gravity `sp = 2.5 mm` half-window sweep, `t_cmp = 0.885 s`) — PASS (`p = -1.2760` in unchanged `[-1.30, -0.50]` band):** Strictly monotonic in depth (`2.756 > 1.784 > 0.724 > 0.377 cm`) and volumetric erosion rate (`36.06 > 26.59 > 9.72 > 1.49 cm³/s`), zero pass-band relaxation. Refreshed [`lunar_017g_half_win_pope_partial_sp2_5mm.csv`](bench_metzger_scour/out/lunar_017g_half_win_pope_partial_sp2_5mm.csv), [`crater_half_window_sp2_5mm_gravity.png`](bench_metzger_scour/plots/crater_half_window_sp2_5mm_gravity.png), and [`results_summary.json`](bench_metzger_scour/results_summary.json).

## Addendum (2026-12-09): MPI parity of the sub-grid Shields sink collective momentum positivity guard

- **Gap closed (`sph_cfd::volfrac::shields_erosion`):** the collective cell-level momentum positivity guard (`dt * |S_mom,c| <= 0.9 * |p_pred,c|`, each eroding parcel rescaled by the minimum cell scale over its deposition stencil) existed only in serial `assemble_subgrid_shields_sink_global_with_dt`. `assemble_subgrid_shields_sink_mpi_with_dt` now applies the same guard: cell scales are evaluated on owned cells (which hold the complete routed sink), per-rank stencil minima are returned to the owning rank through `MpiCouplingBuffers::reverse_reduce_f64` using one `(flag, alpha)` slot pair per rank (so the sum-only reduction is exact), and the rescaled `(F_ero, work)` closure is re-exchanged before the buffered scatter. A new diagnostic, `SubgridShieldsDiagnostics::n_guard_clamped_cells`, reports the global clamped-cell count on both paths.
- **Evidence tier:** code-to-code verification (serial path as the independent reference), not physical validation.
- **Test:** `crates/sph_cfd/tests/mpi_shields_positivity_guard.rs` — `8×8×12` periodic-x/y slab, six-layer `0.004 m` bed with a radius-`9 mm` crater three layers deep, gas at `(20, 0, 2) m/s`, `dt = 2e-4 s`, and a flux residual that removes 95 % of deep-crater cell momentum per stage, so the guard must engage. Every rank runs the serial assembler on the undecomposed mesh and the MPI assembler on its own block with identical fields (ghosts included), for discrete (`ξ = 1`) and partial-porosity (`ξ = 0.95`) erosion.
- **Pass band:** parcel forces, momentum sinks and energy (work) sinks within `1e-12` of the largest value; clamped-cell count equal to serial and `> 0`; `max dt|S|/|p_pred| <= 0.9 (1 + 1e-12)`; `p_new · p_pred > 0` on every sink cell; Newton's 3rd law `< 1e-13`.
- **Result (`elizabeth-hpc`, `x86_64-linux`, OpenMPI, `--release`): PASS at `np = 1, 2, 4, 8`** with differences of exactly `0.000e0` in forces, momentum and energy sinks; `56` (discrete) / `72` (partial) clamped cells on both paths; `max dt|S|/|p_pred| = 0.9000000000000002` / `0.900000000000001`; `32` deep-crater cells carrying a sink. **Negative control:** with the MPI rescale disabled, `np = 2` and `np = 4` FAIL (`2.93e-2` relative force/sink mismatch, `max dt|S|/|p_pred| = 0.9265 > 0.9`), while `np = 1` passes because it delegates to the serial path. The existing `mpi_shields_sink` invariance test reproduces its previous `np = 1/2/4/8` hashes unchanged (it never clamps), and `cargo test -p sph_cfd --features mpi-routing --lib` passes `68/68`.
- **Where this test is weak:** it checks one assembler call on synthetic fields, not a time-marched coupled run; the `2`-rank decomposition puts every parcel on rank 0 (the stencils still span both ranks, which is what the negative control shows); bit-exact agreement depends on the stencil-local reduction order matching serial on this case and should be read as "round-off", as the pass band states. Run on Linux only: both Mac minis were fully occupied for this goal, so there is no `aarch64-apple-darwin` run.

## Addendum (2026-12-09): `bench_metzger_scour` — Decoupled Pinned `-F_detach` Sink Test for the Hyper-g `sp = 2.0 mm` Stall (honest negative result)

> **WITHDRAWN (2026-12-25), pending a re-run:** all four runs and the conclusion that the hypothesis is falsified. The Newton-3 tests stand. See the [withdrawal entry](#withdrawal-2026-12-25-partial-porosity-erosion-results).

- **Code (`sph_cfd::volfrac::shields_erosion`):** New opt-in `SubgridShieldsConfig::decouple_pinned_detach_sink` (CLI `--decouple-fdetach-sink`, default `false`, active only with `partial_porosity_erosion`). Fully eroded (`ξ_i >= 1`) parcels exert zero Shields force and zero CFD sink in all three paths (`evaluate_subgrid_shields_erosion`, the global RK sink and the MPI RK sink). Eroding parcels exchange only `F_salt`. The kernels are unchanged SoA loops with no new allocations. Unit test `decouple_pinned_detach_sink_frees_lower_layer_and_preserves_newton3_and_zero_alloc` checks Newton-3 to `< 1e-13` and zero scratch reallocation. MPI test `mpi_shields_sink` gains a `partial_decoupled_mixed` case that is invariant across 1/2/4/8 ranks (`fx = 2.863988824822088e-1`, spread `≤ 2e-15` relative). Both pass on elizabeth-hpc (`x86_64-linux`).
- **Runs (half-window `32×16×36`, `sp = 2.0 mm`, Pope SST + partial erosion, `mini-1` / `mini-2`, `aarch64-apple-darwin`, `mass_err = 0.000e0`, Gate 6 PASS):**
  - Hyper-g decoupled at `rate_scale = 1.0` and `2.5` (`t_end = 0.500 s`): depth still stalls at `0.97 / 1.04 sp` (`d(0.5 s) = 0.182 / 0.208 cm`, below the Zenodo Hyper-g envelope `[0.243, 0.441] cm`), and `tau_max` stays `0.71 Pa`, the same as the coupled run. **Hyper-g is not closed**, and the prior pinned-sink root-cause hypothesis is falsified.
  - 1-g decoupled at `rate_scale = 1.0` (`t_end = 0.755 s`) and `2.5` (`t_end = 0.425 s`): `dV/dt = 8.00 / 9.51 cm³/s` against the coupled `8.04 / 9.19 cm³/s` over matched windows (`-0.5% / +3.5%`). There is no Gate 3 over-prediction, but Gate 3 remains an honest **FAIL** (unchanged `±50%` band).
- **Artifacts:** [`crater_sp2_0mm_decoupled_fdetach_sink.png`](bench_metzger_scour/plots/crater_sp2_0mm_decoupled_fdetach_sink.png), the `half_window_sp2_0mm_decoupled_fdetach_sink` block in [`results_summary.json`](bench_metzger_scour/results_summary.json), and `out/*_decoupled*.csv`. Confounds are stated in the bench README item 6.

## Withdrawal (2026-12-25): partial-porosity-erosion results

**Status: WITHDRAWN, pending a re-run.** Every recorded result from a run with `--partial-porosity-erosion` active is withdrawn. No gate, tolerance or configuration changed.

- **Defect:** the porosity refresh deposited the intact volume `(1 - ξ) V_p` and rescaled the gas to match, but each CFD stage then deposited the full volume `V_p` again. The gas flowed through an un-eroded bed, drag acted on the full volume, and exchanges added gas mass and pressure. In the transient driver, the porosity-rate term also counted the refresh a second time.
- **Closed box, gas at rest, `ξ = 0.5`, before the fix:** mean pressure rose from `101,325` to `297,289 Pa` and gas mass from `1.280e-4` to `2.750e-4 kg` in 5 transient exchanges. The quasi-steady driver used for Metzger raised pressure by `8 %` at the first exchange. Both now hold pressure to `1e-9` and gas mass to `1e-11` relative on 1, 2 and 4 ranks (`mpi_partial_erosion_closed_box`).
- **Withdrawn, `bench_metzger_scour`:** the two "Pope SST + partial Shields" rows; all half-window sweeps at `sp = 4.0`, `2.5` and `2.0 mm`, including **Gate 4 PASS (`p = -1.2760`)**, its earlier FAIL values, the Gate 2 `R²` sub-gate passes, the `--shields-rate-scale` and fine-jet runs; the decoupled-sink runs and their conclusion; five plots.
- **Withdrawn, `bench_rocket_landing`:** the "Partial Erosion (Opt-In)" PASS and its curves in `stage_a_crater_and_scaling.png`. The suite was then 7/7 PASS with 1 withdrawn.
- **Rocket Gates 1 and 4 now leave the withdrawn run out:** 9 runs instead of 10. Gate 4's minimum temperature becomes `233.8 K`; the earlier `12.10 K` and `10.16 K` came from withdrawn runs. Minimum density and pressure do not change, and no pass band changed.
- **Not affected:** runs without the flag, including the pre-registered Metzger gate table, the discrete Shields runs and all other rocket gates (short Metzger and rocket runs with the flag off give identical CSVs before and after the fix); severed controls, where the closure is inactive; and the MPI sink tests, which call the closure directly.

Size of the effect, one before/after pair per gravity (half-window `32×16×36`, `sp = 4.0 mm`, `--cfd-init-substeps 140`, `x86_64-linux`, stopped by a wall cap near `t = 0.9 s`, so not a replacement for the withdrawn runs):

| Quantity | Earth before | Earth after | Lunar before | Lunar after |
|---|---|---|---|---|
| Depth at `t = 0.50 s` [cm] | `0.54` | `0.51` | `2.19` | `1.93` |
| Depth at `t = 0.88 s` [cm] | `0.87` | `0.67` | `2.53` | `2.75` |
| Volume at `t = 0.88 s` [cm³] | `6.55` | `5.23` | `40.29` | `44.13` |
| `dV/dt`, `t = 0.10–0.88 s` [cm³/s] | `7.78` | `7.23` | `53.3` | `55.6` |
| Largest depth difference [cm] | `0.37` | | `0.43` | |

The Lunar–Earth exponent from these rates moves from `-1.087` to `-1.152`. That shift (`-0.065`) is larger than the `0.024` margin by which Gate 4 passed, so the PASS cannot be assumed to survive. Part of the difference may be sensitivity of the avalanching bed to any small change; that was not separated.

**To restore a verdict:** re-run the affected cases with the fixed code, regenerate the summaries and plots, and remove the withdrawal marks.

## Addendum (2026-12-25): force on fully eroded parcels with `--decouple-fdetach-sink`

- **Defect:** once the gas saw only the intact volume, a parcel at `ξ >= 1` got no gas force at all with this flag, and could stay pinned. It affects no standing result: every run with the flag is already withdrawn.
- **Rule now:** such a parcel is loose grains, so granular drag acts on its whole volume, with the equal and opposite sink (and work) on the gas. `F_salt` ends because no bed mass is left to erode. The parcel gets no `-V_p ∇p`: that force is balanced in the gas through `ε`, and loose grains displace no gas in this model.
- **Test:** `mpi_partial_erosion_closed_box`, one gas step at `50 m/s` over a bed whose top layer is fully eroded. Before, the drag on every eroded parcel was `0`; now the weakest is `1.8e3 m/s²`. Impulse lost by the gas and given to the parcels agrees to `1e-9` or better on 1, 2 and 4 ranks.
- **Not covered:** the hindrance factor uses the local `ε`, which ignores the loose grains themselves. No crater run was repeated with this rule.

## Addendum (2026-12-25): porosity refresh no longer counted twice in transient runs

- **Defect:** a porosity refresh rescales the gas to the new `ε`. In transient drivers with a moving bed, the next gas step then applied `-p ∂ε/∂t` for the same change. The earlier fix covered only `--partial-porosity-erosion`; now every refresh rebases the rate tracker.
- **Test:** `mpi_partial_erosion_closed_box`, erosion off, gas at rest at `101,325 Pa`, bed moved by `0.5 mm` per exchange. Before, the first exchange gave `100,166–102,575 Pa`; now pressure holds to `1e-9` relative on 1, 2 and 4 ranks, with both the transient and the quasi-steady driver.
- **Recorded runs that contain it:** `bench_rocket_landing` Stage A and Stage B, and the plume cases of `bench_psi_fluidized_landing`. **They predate this fix and are not withdrawn for it**, because the effect is in the last printed digits. The driver resets the gas clock every exchange, so the change is spread over about `4.9 ms` but acts for one gas step of about `5 µs`.
- **Not affected:** `bench_metzger_scour` and `bench_stubbs_sonic` hold the rate at zero (identical CSVs over `0.10 s`, wall time aside), and drivers without a refresh.

Largest difference before against after, `x86_64-linux`, `t = 0–0.30 s` (before touchdown), over 61 rows:

| Quantity | Rocket Stage A (`24×24×36`, `sp = 3.6 cm`) | PSI plume (`24×24×32`, `sp = 3.6 cm`) |
|---|---|---|
| Crater depth | `1e-6 m` of `0.240 m` | `1e-6 m` of `0.260 m` |
| Crater volume | `1.4e-8 m³` of `0.0129 m³` | `1.2e-8 m³` of `0.0137 m³` |
| Crater radius, eroded count | none | none |
| Minimum gas pressure | `0.002 Pa` | `0.003 Pa` |
| Minimum gas density | `1.3e-7 kg/m³` | `1.1e-7 kg/m³` |
| Gas temperature | `0.08 K` (maximum) | `0.01 K` (minimum) |
| Total pad force | none | `0.001 N` of `27.3 N` |

The part after touchdown was not compared.

## Addendum (2026-12-25): time covered per exchange in the hand-driven loops

Four drivers tick the gas and the SPH bed themselves, so the exchange-interval check cannot see them. Each holds the force of its last gas step on the parcels for a whole exchange, while the gas integrates far less time. **This is meant as a quasi-steady shortcut, but the shipped step counts are too small for it.** No physics, default or verdict changed here; each driver now declares the mismatch and prints the measured intervals as `EXCHANGE` lines.

| Driver | Gas per exchange | SPH per exchange | SPH/gas | Gas before the bed is released | Kind of gas advance |
|---|---|---|---|---|---|
| `bench_metzger_scour` | `0.21 ms` pseudo-time (cap 20 steps) | `5.00 ms` | `24` | `140` steps, about `1.5 ms` | quasi-steady solver with a convergence check that the cap usually cuts off |
| `bench_stubbs_sonic` | `0.078 ms` (cap 24 steps) | `4.98 ms` | `64` | `160` steps, about `0.5 ms` | same, without preconditioning |
| `bench_rocket_landing`, Stage A and B | `0.126 ms` (25 steps) | `5.10 ms` | `41` | `100` steps, about `0.5 ms` | fixed step count, no convergence check |
| `bench_psi_fluidized_landing`, plume cases | `0.125 ms` (25 steps) | `5.10 ms` | `41` | `90` steps, about `0.5 ms` | fixed step count, no convergence check |

Default grids, first `0.05 s`, `x86_64-linux`. The gas step follows the CFL limit, so it shrinks on finer grids.

- **Impulse and energy:** the parcels receive about `24`, `64` and `41` times the momentum, and drag work, that the integrated gas loses. Forces are equal and opposite at every stage, but coupled impulse and energy budgets of these runs do not close. SPH mass is unaffected. The budget modes use equal intervals and do close.
- **When the shortcut is right:** the force per unit time is correct once the gas has settled for the current crater. The jet supplies the missing momentum. That needs the jet to reach the bed, and the pressure in the bed to settle, before the parcels move.
- **What goes wrong:** the start-up is shorter than the jet's flight to the bed, so the jet arrives late on the SPH clock. In the recorded Stubbs runs at `8.5 g/s`, crater onset (`1 cm³`) moves with stand-off as `0.14, 0.215, 0.295, 0.37, 0.415 s` for `25, 40, 55, 70, 80 D`: that is the jet crossing the gap in slowed time, not cratering physics.
- **SPH clock:** the step count per exchange is rounded, but the driver adds `5.00 ms`. The bed therefore runs `2 %` fast against the lander path and the time axis in the rocket and PSI drivers (`17 × 0.3 ms`), and `0.4 %` slow in Stubbs (`83 × 0.06 ms`).

Effect of giving the gas more steps, with everything else unchanged:

| Case | Quantity | Shipped | Longer start-up only | More steps per exchange |
|---|---|---|---|---|
| Stubbs, `8.5 g/s`, `55 D` | onset of `1 cm³` [s] | `0.295` | `0.010` (1600) | `0.015` (up to 1500) |
| | depth at `0.10 s` [cm] | `0` | `4.9` | `5.9` |
| | volume at `0.15 s` [cm³] | `0` | `199` | `271` |
| Stubbs, `8.5 g/s`, `80 D` | depth at `0.10 s` [cm] | `0` | `4.1` (2400) | not run |
| Metzger, Lunar, `sp = 4 mm` | onset of `0.1 cm³` [s] | `0.090` | `0.020` (600) | `0.030` (up to 200) |
| | volume at `0.25 s` [cm³] | `5.5` | `6.5` | `8.0` |
| Rocket Stage A, `18×18×27` | depth at `0.05 s` [cm] | `0.53` | `4.4` (1100) | `3.6` (400) |
| | depth at `0.10 s` [cm] | `6.1` | `10.8` | `10.5` (400), `10.2` (100) |
| | depth at `0.20 s` [cm] | `14.2` | not reached | `17.7` (100) |
| PSI plume, `18×18×24`, `sp = 3.6 cm` | depth at `0.05 s` [cm] | `1.2` | not run | `3.3` (200) |
| | depth at `0.10 s` [cm] | `6.8` | not run | `10.5` (200) |

**Judgement.** The method is reasonable; the start-up is a mistake in all four drivers. In Metzger and the landers the per-exchange count matters as well. Recorded crater depths, onset times and growth rates carry this lag, so any verdict that uses early depth or a rate fitted from `t = 0` needs a re-run with a settled gas start before it is relied on:

- `bench_stubbs_sonic` Gates 2–5, including the passing sub-bands and the early-depth ordering with stand-off.
- `bench_metzger_scour` Gates 1–5.
- `bench_rocket_landing` Gate 2, and Gate 3, where a fixed count gives finer grids less gas time.
- `bench_psi_fluidized_landing` Gates 2 and 3, and its CFD resolution check for the same reason.

They are now withdrawn, see the [withdrawal entry of 2026-12-26](#withdrawal-2026-12-26-crater-contact-and-landing-passes). **Limits:** one short run per setting, coarse lander grids, no run past touchdown, and the counts with more steps were not themselves shown to be converged.

Other coupled drivers: `bench_vf_umf_fluidization`, `bench_vf_wall_jet_shields` and both budget modes use one gas step per equal SPH step, and the interval check enforces it. `bench_vf_momentum_conservation` and Gate B of `bench_vf_mpi_coupled_drag` move the parcels with the gas step itself. Gate C of `bench_vf_mpi_coupled_drag` already declares its `5.9×` mismatch. The remaining drivers keep the bed fixed or have no gas force.

## Addendum (2026-12-26): move to the corrected solver versions

Versions: `dev_soil_sph d19d06f`, `dev_soil_peri e5019b0`, `dev_field_efvm ddccf51b`, `dev_couple_peri_cfd f0a1c4f`, `field 67b8701`, `soil f3809d9`. The runs below used `dev_soil_sph 990b80b` with `soil 70cf05f`, one commit earlier in each; the present versions repeat the records of the six serial gates exactly. "Before" means commit `8e8101d`. All runs below: `x86_64-linux`, release build.

**Short gates.** No verdict changed, and every gated value agrees before and after to the digits shown, apart from round-off in the conservation errors. In the wall-jet gate the surface speeds of the onset checks change in the fifth digit:

| Gate | Before | After | Verdict |
|---|---|---|---|
| Volume conservation, largest error | `1.75e-14` | `1.75e-14` | PASS |
| Still bed, largest pressure error | `2.04e-15` | `2.04e-15` | PASS |
| Momentum conservation, largest error | `6.12e-16` | `6.39e-16` | PASS |
| Ergun pressure drop, largest error | `0.516 %` | `0.516 %` | PASS |
| Fluidization velocity, Gidaspow | `0.2026 m/s` | `0.2026 m/s` | PASS |
| Coupled drag on 4 ranks, bed lift | `2.947e-3 m` | `2.947e-3 m` | PASS |
| Wall jet, critical Shields number (Moon, Mars, Earth), start-up artefact | `0.148, 0.140, 0.131` | `0.148, 0.140, 0.131` | FAIL |

The gate tables of 2026-12-07 above give other values for some of these. Those were already different before this move; the READMEs of the gates hold the present ones.

**Wall jet: the gated values are a start-up artefact.** The gate settles the bed for `0.6 ms` without damping, less than its acoustic period of `0.96 ms`, so the jet starts on a bouncing bed. From a damped, settled bed the critical Shields number is `0.257, 0.251, 0.246` (Moon, Mars, Earth), `5.1–6.5×` the single-grain curve: **all three fail**. The PASS that the gate gives for Mars and Earth is not reliable, and is now withdrawn with the other onset passes (see the [withdrawal entry of 2026-12-26](#withdrawal-2026-12-26-crater-contact-and-landing-passes)). The settled values are near the Coulomb sheet-yield estimate of `0.274` and near the `0.268–0.278` recorded on 2026-12-07; `dev_soil_sph` changes later that day altered how the bed bounces. The gate is unchanged. Details: [README](bench_vf_wall_jet_shields/README.md).

**One test result moved.** In `mpi_floor_z_guard`, the mean height of the 256 free parcels goes from `13.997` to `14.037 mm`, on 1, 2 and 4 ranks. The test passes. With only the stress-rotation fix undone, all printed digits return to the old values.

**Early craters.** One short run per plume benchmark, before and after, one core each. These are not gate runs:

| Case | Time | Depth before → after [cm] | Volume before → after [cm³] |
|---|---|---|---|
| Stubbs, `8.5 g/s`, `55 D` | `0.30 s` | `1.10 → 1.10` | `6.5 → 6.9` |
| | `0.45 s` | `5.90 → 6.34` | `246.4 → 248.7` |
| Metzger, Lunar, `sp = 4 mm`, `24×24×28` | `0.20 s` | `0.58 → 0.58` | `4.9 → 4.2` |
| | `0.30 s` | `0.89 → 0.98` | `5.8 → 9.1` |
| | `0.40 s` | `0.98 → 1.29` | `8.7 → 8.8` |
| Rocket Stage A, `24×24×36`, `sp = 3.6 cm` | `0.10 s` | `3.35 → 3.35` | `407 → 407` |
| | `0.30 s` | `24.02 → 24.01` | `12,911 → 12,693` |
| PSI plume, `24×24×32`, `sp = 3.0 cm` | `0.10 s` | `5.15 → 5.15` | `1,270 → 1,270` |
| | `0.30 s` | `21.53 → 21.59` | `12,738 → 12,716` |

**Metzger changes most in the middle of the run.** At `0.30 s` the volume grows from `5.8` to `9.1 cm³` and the eroded count from `172` to `240`; the near-equal volumes at `0.40 s` are a coincidence of that time. Four repeats with starting positions shifted by at most `1e-9` of a spacing give `9.1–9.2 cm³` at `0.30 s`, and spread by up to `0.7 cm³` (at `0.305 s`) in the other rows compared, so the change is well above round-off scatter.

Which fix moves them, from runs with one fix undone or only the gas solvers new:

- **Stress rotation (Jaumann sign):** moves all four. It is the whole change in the rocket case. In Metzger it rises above round-off scatter only after about `0.3 s`; until then the change comes from the gas solvers.
- **Granular transport coefficients:** the rest of the change in the PSI case (`0.02 %` of the volume at `0.30 s`, up to `3.5 %` in one earlier row).
- **Particle pairs and ghosts (`soil`):** no change in Metzger, rocket and PSI. In Stubbs only the volume changes, by at most `0.3 %`. These runs use one rank. On 1, 2 and 4 ranks the coupled-drag gate agrees with the serial run both before and after.
- **Gas solvers:** no change in rocket and PSI. In Metzger they take more steps: the convergence residual is now scaled by the whole exchange instead of one gas step, which makes the same limit much stricter, so exchanges that stopped after 10 steps now run to the cap of 20 (mean gas time `0.182 → 0.212 ms` per exchange). With only that scaling and the older stopping rule put back, the mean returns to `0.182 ms`; the stopping rule alone changes nothing. A smaller difference remains from `0.105 s` on, before any gas speed differs in the printed digits. In Stubbs the eroded count and gas speed stay equal in every row; only depth, width and volume differ.
- **Not used by any case here:** erosion totals, wall heat, body forces and heat conduction.

**The depth reading scatters.** It is the lowest of four centre columns. In Stubbs and Metzger some parcels start exactly on a column edge, so round-off decides which column counts them. Repeats with starting positions shifted by at most `1e-9` of a spacing differ in depth by up to `1.24 cm` in Stubbs (6 runs) and `0.12 cm` in Metzger (3 runs). The Stubbs depth change in the table is therefore not evidence of a physical change; the Metzger change at `0.40 s` is larger than its scatter. The scatter in the rocket and PSI cases was not measured.

**Gas force with the shipped steps.** The bed was frozen at one exchange and the gas marched for 8,000 more steps. The error is the difference in the parcel forces from that last state, relative to it:

| Case | Bed time | Steps per exchange | Error as shipped | Error after 2,000 more steps | Net vertical force on the bed, shipped → last [N] |
|---|---|---|---|---|---|
| Metzger, Lunar | `0.01 s` | `20` | `94 %` | `15 %` | `-0.11 → -0.04` |
| Metzger, Lunar | `0.20 s` | `20` | `51 %` | `27 %` | `-0.05 → -0.04` |
| Stubbs, `8.5 g/s`, `55 D` | `0.10 s` | `24` | `100 %` | `7 %` | `+0.25 → -1.69` |
| Rocket Stage A | `0.10 s` | `25` | `39 %` | `14 %` | `-270 → +58` |
| PSI plume | `0.10 s` | `25` | `25 %` | `9 %` | `-31 → +126` |

In Stubbs, rocket and PSI the net vertical force has the wrong sign. The Metzger jet stays unsteady: its residual levels off at `2e-2` to `5e-2`, far above the limit of `1e-5`, so more steps do not make it converge, and its errors include that unsteadiness. One or two bed times per case, default grids.

**Limits:** one run per setting, up to `0.45 s`, before touchdown in the landers. The plume gates were not run again, and their recorded values predate this move. Their passes are now withdrawn, see the [withdrawal entry of 2026-12-26](#withdrawal-2026-12-26-crater-contact-and-landing-passes).

## Withdrawal (2026-12-26): crater, contact and landing passes

**Status: WITHDRAWN, pending a re-run.** Every PASS that rests on a crater, or on footpads landing in one, is withdrawn in the four plume benchmarks. So is every PASS in the wall-jet benchmark that reads the onset of motion. **No crater or plume-landing result in this repository now supports a passing verdict.** Recorded FAILs stay as they are. No gate, tolerance, configuration or recorded value changed.

**Reasons for all four plume benchmarks:**

- **The bed was released before the jet had settled.** The start-up is shorter than the gas needs to reach a steady force on the bed.
- **The gas force had not converged.** It was off by `25` to `100 %` against a settled gas on the same bed. In Stubbs, rocket and PSI the net force on the bed had the wrong direction. See the [table above](#addendum-2026-12-26-move-to-the-corrected-solver-versions).

**Reasons for each case.** The numbers without a link come from study runs that are not in this repository:

| Benchmark | Further faults |
|---|---|
| `bench_stubbs_sonic` | The jet does not spread on its way to the bed. The nozzle is narrower than one gas cell, so jet speed follows the gas grid. The crater reaches the bed floor: at `0.41 s` in the recorded `8.5 g/s`, `55 D` run, and within `0.06 s` once the jet is settled first. The driver also takes the nozzle as choked at every flow rate, which makes the thrust 49 % too high at `5.2 g/s` and 17 % at `7.0 g/s`. Depth reading scatters by up to `1.24 cm` from round-off |
| `bench_metzger_scour` | The gas solver does not converge at the shipped preconditioner setting (about `9 %` force error). The open top adds momentum to the jet. Depth depends on the gas grid. Depth reading scatters by up to `0.13 cm` |
| `bench_rocket_landing` | First-order gas flux: seepage through the bed is about 6 times the drag law, and craters are about a quarter too shallow at `0.20 s`. `4` to `5 %` of the nozzle flow leaks through the curved hull. The depth reading is the lowest of four columns, not the crater centre |
| `bench_psi_fluidized_landing` | First-order gas flux and hull leak, as for the rocket |

**Reason for `bench_vf_wall_jet_shields`:** the jet starts on a bed that is still bouncing, which about halves the measured threshold of motion. Its overall verdict was and stays FAIL.

**A further fault: gas cells that do not fit the parcel spacing.** The gas sees each parcel through a stencil one cell wide. If the cell width is not close to a simple multiple of the spacing, a uniform bed looks patchy. Measured in the settled bed before the jet starts, where the porosity should be `0.38` (Stubbs) or `0.40` (others) everywhere:

| Recorded runs | Cell / parcel, horizontal | Porosity in the bed | Fits |
|---|---|---|---|
| Stubbs, crater runs (`25`, `55`, `80 D` checked) | `1.04` | `0.33` to `0.42` | yes |
| Stubbs convergence, `10 mm` parcels | `0.83` | `0.27` to `0.43` | **no** |
| Stubbs convergence, `6.5 mm` parcels | `1.28` | `0.19` to `0.47` | **no** |
| Stubbs convergence, `16` and `32` cells | `1.56`, `0.78` | `0.26` to `0.47`, `0.01` to `0.47` | **no** |
| Metzger baseline, `32×32×36`, `4 mm` | `0.78` | **`-0.07` to `0.50`** | **no** |
| Metzger, `40×40×44`, `4 mm` | `0.62` | **`-0.75` to `0.80`** | **no** |
| Metzger, `5 mm` parcels | `0.62` | **`-0.72` to `0.80`** | **no** |
| Metzger, `2.5 mm` parcels | `1.25` | `0.28` to `0.49` | **no** |
| Metzger, `24×24×28` with `4 mm`; `3.3 mm` parcels | `1.04`; `0.95` | `0.36` to `0.41`; `0.33` to `0.46` | yes |
| Rocket baseline | `1.39` | `0.19` to `0.53` | **no** |
| Rocket, `18` cells | `1.85` | `0.34` to `0.40` | yes |
| Rocket, `30` cells; `4.5` and `3.0 cm` parcels | `1.11`; `1.11`, `1.67` | `0.25` to `0.48` | **no** |
| PSI baseline | `1.67` | `0.25` to `0.46` | **no** |
| PSI, `18` cells | `2.22` | `0.35` to `0.42` | yes |
| PSI, `30` cells; `4.5` and `3.6 cm` parcels | `1.33`; `1.11`, `1.39` | `0.18` to `0.53` | **no** |

- "Fits" means that no cell inside the bed strays from the mean by more than `0.10`. The values are taken before the lower limit of `0.25` that these runs apply. A negative porosity means more solid than the cell can hold.
- **What it does to the force is known only for Stubbs:** with `6.25 mm` cells and `8 mm` parcels, the net gas force on a bed at rest is `-0.67 N`, against `-0.86` to `-1.31 N` on three fitting grids. The net force is a small remainder of larger forces, so it is a weak measure. For the other benchmarks it was not measured. The pattern does not go away in the bed below the crater: after `0.08 s` of a Stubbs test run, that same grid still saw `0.05` to `0.55` there. The sheared layer at the crater surface was not measured.
- **It adds a reason, not a verdict.** Every crater, contact and landing result of these runs is already FAIL or withdrawn. The standing passes read mass, positivity, ranks and budgets, which hold for any porosity.
- **Fluidized-bed and drag gates fit:** `bench_vf_ergun_pressure_drop`, `bench_vf_umf_fluidization`, `bench_vf_wall_jet_shields`, `bench_vf_momentum_conservation`, `bench_vf_volume_conservation` and `bench_vf_mpi_coupled_drag` use cells of exactly `0.5`, `1`, `1.5`, `2`, `3` or `4` spacings (the video of the fluidized bed: `2.05` in height). Only `bench_vf_still_bed_uniform_gas` does not, in height (`0.67`). It checks that gas at rest stays at rest, which must hold for any porosity.
- **A fitting ratio is not enough by itself.** At ratios such as `0.5`, `1.25` and `1.5` the error also depends on where the cells sit relative to the parcels. The gates named above fit at their actual positions.
- Each coupled run now prints the porosity it sees. It gives a notice if a cell strays from the mean by more than `0.05`, and a warning above `0.10`. A re-run must choose fitting cells, best with a cell of one or two spacings and never smaller than the spacing.

**Another fault: a floor layer lost to rounding.** `dev_soil_sph` rounds the number of parcel layers in a box down. For some spacings a floor of exactly two or three layers comes out one layer short, because the division gives `1.9999`. The bed then starts above a gap, drops into it and keeps moving. This was found while preparing the Stubbs pilot.

| Recorded run | Floor layers wanted | Built |
|---|---|---|
| Stubbs convergence, `6.5 mm` parcels | 2 | 1 |
| Metzger, `2.5 mm` parcels | 2 | 1 |
| Rocket, `3.0 cm` parcels | 3 | 2 |
| PSI, `4.5 cm` parcels | 2 | 1 |

- The rocket and PSI numbers are confirmed by the parcel count of the driver, the other two follow from the same rounding rule.
- **The PSI run is the one that lost a parcel "through the 2-layer floor"** (2026-12-08). Its floor had one layer.
- No verdict changes: every crater result of these runs is already FAIL or withdrawn.
- `build_sph_bed_app` now allows for the rounding. This repairs the Stubbs, Metzger and fluidized-bed drivers. The rocket and PSI drivers build their beds without it. They are repaired since 2026-12-31 by the fix in `dev_soil_sph` itself, checked by parcel count. The gates of `bench_vf_umf_fluidization` keep their parcels; the bed in its video gains one layer.
- Beds whose depth is not a whole number of layers are also built short, for example 13 instead of 13.9 layers in the rocket baseline. That is not changed.

**Gate by gate:**

| Benchmark, gate | What it reads | Now |
|---|---|---|
| Stubbs 1 | Free jet, no bed | **PASS** stands |
| Stubbs 2 | Crater volume rate against mass flow | FAIL; passing slope, fit and order withdrawn |
| Stubbs 3 | Crater volume rate | FAIL; had no passing part |
| Stubbs 4 | Crater depth and volume over time | FAIL; passing volume curve withdrawn |
| Stubbs 5 | Crater depth and volume rate against height | FAIL; passing spread withdrawn |
| Stubbs 6 | Crater depth on three grids; SPH mass | FAIL on mass; passing convergence withdrawn |
| Stubbs 7 | Crater without drag | FAIL stays |
| Metzger 1, 2, 3 | Crater depth, its log fit, volume rate | FAIL; one passing fit constant withdrawn (Gate 2, Pope run) |
| Metzger 4 | Crater against gravity | FAIL; order and match of Lunar and Mars depths withdrawn |
| Metzger 5 | Crater depth on three grids | FAIL; passing gas-grid part withdrawn |
| Metzger 6 | SPH mass | **PASS** stands |
| Metzger 7 | Crater without drag, but **with** the gas pressure force | PASS **WITHDRAWN** |
| Rocket 1, 4, 5 | Budgets, positivity, rank agreement | **PASS** stands |
| Rocket 2 | Crater growth, gravity trend, footpad force | PASS **WITHDRAWN** |
| Rocket 3 | Crater depth and radius on three grids | PASS **WITHDRAWN** |
| Rocket negative control | Bed with every gas force switched off | **PASS** stands |
| Rocket Stage B | Lander settling in the crater | PASS **WITHDRAWN** |
| Rocket partial erosion | Crater | Withdrawn on 2026-12-25 |
| PSI 1 | Footpad contact, dry and in the plume case | PASS **WITHDRAWN**; the dry half stands |
| PSI 2 | Sinkage in the plume case against the dry case | PASS **WITHDRAWN**; Case D uses no plume and its values stand |
| PSI 3 | Tilt on the crater rim | PASS **WITHDRAWN** |
| PSI 4 | Budgets, mass, positivity, ranks, and sinkage on three grids | Resolution **WITHDRAWN**; the rest **PASS** |
| Wall jet, gravity scaling | Onset of motion on three bodies | PASS **WITHDRAWN** |
| Wall jet, onset bracketing | Motion at 0.5 and 1.8 times the onset speed | PASS **WITHDRAWN** |
| Wall jet, low friction | Drop of the onset stress | PASS **WITHDRAWN** |
| Wall jet, Shields number | Onset of motion | Moon FAIL stays; Mars and Earth PASS **WITHDRAWN** |
| Wall jet, no drag | Motion without any drag | **PASS** stands |

| Suite | Gates passing before | Standing now | Withdrawn today |
|---|---|---|---|
| Stubbs | 1 of 7 | 1 | 0 whole gates, parts of 4 |
| Metzger, main table | 2 of 7 | 1 | 1 |
| Rocket | 7, and 1 already withdrawn | 4 | 3 |
| PSI | 4 of 4 | 0 whole, most of Gate 4 | 3, and the resolution part of Gate 4 |
| Wall jet | 6 of 7 checks, overall FAIL | 1 | 5 |

**What standing mass and positivity gates mean:** they show that the recorded runs lost no mass and stayed physical. A re-run with a settled jet is a different run and must pass them again.

**To restore a verdict:** fix the faults listed for the case, re-run it, regenerate the summaries and plots, and remove the marks. The sweeps blank the withdrawn verdicts, so the old output cannot restore them.

## Addendum (2026-12-31): new wall law and missing layers in `dev_soil_sph`

`dev_soil_sph` moves from `d19d06f` to `c594a9d`. Nothing else in `Cargo.lock` changes. All runs: `x86_64-linux`, release build. No band, limit or configuration changed. **No standing verdict changes, and withdrawn results stay withdrawn.**

**What changed upstream:**

- **Wall law:** a granular wall now carries its full friction. This moves every bed on a frozen floor a little.
- **Missing layers:** a box that holds a whole number of parcel layers no longer loses one to rounding.
- Insertion warns about boxes that do not hold whole layers.

| Gate | Quantity | Old | New | Limit | Reason | Verdict |
|---|---|---|---|---|---|---|
| Volume conservation | Largest error, moving bed | `1.75e-14` | `1.76e-14` | `1e-13` | round-off | PASS |
| Still bed | Largest pressure error | `2.04e-15` | `2.19e-15` | `1e-12` | round-off | PASS |
| Momentum conservation | All values | | identical | | no wall | PASS |
| Ergun pressure drop | Parcels in the bed | `496` | `512` | | missing layer | |
| Ergun pressure drop | Largest error | `0.516 %` | `1.04 %` | `5 %` | missing layer | PASS |
| Fluidization velocity | `U_mf`, Gidaspow | `0.2026 m/s` | `0.2026 m/s` | | | PASS |
| Fluidization, live sweep | Speed at `1.2` and `1.6 U_mf` | `1.25e-2`, `2.85e-2 m/s` | `1.21e-2`, `2.81e-2 m/s` | | wall law | PASS |
| Coupled drag, Gate A | Error at `Re_p ≈ 53` | `0.270 %` | `0.442 %` | `5 %` | missing layer | PASS |
| Coupled drag, Gate A | Largest difference between ranks | `2.80e-12` | `2.27e-12` | `1e-11` | round-off | PASS |
| Coupled drag, Gate C | Bed lift | `2.947e-3 m` | `2.947e-3 m` | | | PASS |
| Wall jet | Critical Shields number, Moon | `0.148` | `0.164` | `0.138` | wall law | FAIL |
| Wall jet | Mars | `0.140` | `0.160` | `0.153` | wall law | FAIL, was a withdrawn PASS |
| Wall jet | Earth | `0.131` | `0.166` | `0.170` | wall law | WITHDRAWN |
| Wall jet | Gravity exponent | `0.933` | `1.005` | `0.80` to `1.20` | wall law | WITHDRAWN |
| Wall jet | Drop with low friction | `56.7 %` | `65.7 %` | at least `40 %` | wall law | WITHDRAWN |

- **The Ergun error doubles but stays far inside its limit.** It comes from the missing layer: with the new wall law alone the error stays at `0.516 %`. The bed now fills its `40 mm`. Before, it was `38.75 mm` long, and the comparison used that length, so the old result was consistent in itself. Why the full bed gives a slightly larger error was not studied.
- **Wall jet:** the gate still starts on a bouncing bed. The study from a settled bed (`0.246` to `0.257`) was made with the old wall law and was not repeated.
- **Not refreshed:** the plume benchmarks. Their crater results are FAIL or withdrawn until they are re-run.
- **Beds of the plume drivers:** PSI with `4.5 cm` parcels now has both floor layers and rocket with `3.0 cm` parcels all three. Beds and boxes that do not hold whole parcels are still built short, and `dev_soil_sph` now says so at the start of each run.
