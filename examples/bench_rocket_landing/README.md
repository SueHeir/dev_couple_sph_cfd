# `bench_rocket_landing` — 3-D Rocket Plume–Surface Interaction & Footpad Landing on Granular SPH Regolith

Headline plume–surface interaction (PSI) demonstration for `dev_couple_sph_cfd`:
a generic 3-D rocket lander with an active hot underexpanded supersonic exhaust
plume (`cfd_ibm::MovingBodyIbmPlugin` + `MovingNozzle`) descending onto a
continuum $\mu(I)$ granular SPH regolith-simulant bed (`dev_soil_sph`) coupled
through volume fraction (`sph_cfd::volfrac`), excavating a growing crater with
airborne ejecta curtains, followed by main engine cut-off (MECO) at touchdown
and rigid 4-legged footpad penetration into the cratered bed (reusing
`dev_soil_sph/examples/footpad` driven boundary mechanics).

- **Stage A:** Prescribed constant-deceleration terminal descent ending at
  touchdown ($t_{\text{td}} = 0.60\text{ s}$) with MECO and rigid footpad
  penetration into the cratered bed, plus gravity-scaling, CFD/SPH convergence,
  budget/positivity, severed-coupling negative control, and 1/2/4-rank MPI
  invariance gates.
- **Stage B (stretch):** 3-D 4-legged lander with lateral offset
  ($x_0 = +12\text{ cm}$) and **two-way vehicle dynamics** after MECO, where
  SPH bed reaction forces (`SphPlateForce`) exceed lander weight and actively
  decelerate the vehicle.

## Required Headline 1080p MP4 Videos & Keyframes

The crater and the landing shown here are **WITHDRAWN** as evidence, see [the results](#pre-registered-pass-bands--results-never-relaxed).

- **Full landing 1080p MP4 (1920×1080, 24 fps, H.264, 2.41 MB):**
  [`plots/rocket_landing_1080p.mp4`](plots/rocket_landing_1080p.mp4) —
  descending lander, supersonic Mach plume ($M = 1$ sonic contour) with colorbars,
  plume temperature + velocity vectors, granular SPH regolith coloured by speed,
  crater formation, airborne ejecta curtains, MECO, footpad touchdown, and live
  synchronized telemetry HUD.
- **Crater & touchdown close-up 1080p MP4 (1920×1080, 24 fps, H.264, 2.93 MB):**
  [`plots/crater_closeup_1080p.mp4`](plots/crater_closeup_1080p.mp4) —
  zoomed view of the crater floor, rim buildup, ejecta velocity vectors, and
  rigid footpads penetrating the cratered regolith bed.

![Rocket landing keyframes](plots/rocket_landing_keyframes.png)

---

## Setup, Regime & Generic Assumed Parameters

All vehicle, engine, ambient, and regolith parameters are **generic and ASSUMED**
(zero proprietary or ITAR content). Because `sph_cfd::volfrac` operates on 3-D
Cartesian `UniformMesh` grids (no axisymmetric cylindrical SPH/CFD coupling
exists yet), both Stage A and Stage B are run in **full 3-D** rather than
quarter symmetry to avoid frozen-wall friction artifacts on the crater
centerline $r = 0$ and to represent all four landing legs directly.

- **Regime:** Strictly **continuum** ($\text{Kn}_{\text{nozzle}} \approx 5\times 10^{-5} \ll 0.01$, $\text{Kn}_{\text{grain}} \approx 6\times 10^{-3} < 0.01$).
- **Gas-phase turbulence / viscous model:** **Inviscid volume-averaged
  compressible Euler** (`viscous = false`, 1st-order HLLC) with **laminar
  viscous interphase drag** ($\mu = 1.60\times 10^{-5}\text{ Pa}\cdot\text{s}$,
  Di Felice 1994) + $-V_p \nabla p$ pressure-gradient forcing. `cfd_turbulence::SstPlugin`
  is merged in `dev_field_efvm` for pure-gas static-wall flows but is not yet
  volume-fraction- or moving-IBM-aware, so RANS SST is not used here.
- **Opt-in continuous partial-parcel Shields erosion:** Pass
  `--subgrid-shields --partial-porosity-erosion` (optionally `--shields-one-way`,
  `--shields-rate-scale <f>`) to enable the sub-grid grain-scale Shields shear-stress
  closure (`SubgridShieldsSinkPlugin` + `apply_subgrid_shields_step` using a
  reusable allocation-free `SubgridShieldsScratch` SoA buffer), continuous
  intact parcel volumes in the exported points (`register_sph_partial_erosion`),
  and partial-erosion crater surface weighting (`CraterConfig::account_partial_erosion`).
  Default runs keep this off so all baseline gates remain unchanged.
- **Prescribed Stage A descent profile:** Constant-deceleration terminal descent
  $z_{\text{pad}}(t) = 0.56 - 1.40\,t + \tfrac{1}{2}(1.5556)\,t^2\text{ m}$ for
  $t \in [0, 0.60]\text{ s}$ (touchdown at $t_{\text{td}} = 0.60\text{ s}$ with
  $z_{\text{pad}} = 0$, $v_z = -0.467\text{ m/s}$, MECO via
  `MovingNozzle::with_active_window(0.0, 0.60)`), followed by linear braking to
  rest over $0.15\text{ s}$ ($3.5\text{ cm}$ prescribed footpad penetration) and
  post-touchdown settling.

| Parameter | Value | Provenance |
|---|---|---|
| Lander hull shape & radius $R_{\text{hull}}$ | 3-D sphere, $0.22\text{ m}$ ($0.44\text{ m}$ diam.) | **ASSUMED** (generic small robotic lander) |
| Nozzle exit radius $R_e$ | $0.08\text{ m}$ ($D_e = 0.16\text{ m}$) | **ASSUMED** |
| Leg clearance $H_{\text{leg}}$ (nozzle to pad) | $0.28\text{ m}$ ($H/D_e = 1.75$ at TD) | **ASSUMED** |
| 4 rigid footpads | $(\pm 0.32, \pm 0.32)\text{ m}$ ($r_{\text{pad}} = 0.453\text{ m}$), $0.12\times 0.12\text{ m}$ | **ASSUMED** (reuses `dev_soil_sph/examples/footpad`) |
| Lander dry mass $m_{\text{lander}}$ & strut damper $c_{\text{strut}}$ (Stage B) | $35.0\text{ kg}$ ($mg = 130.6\text{ N}$ on Mars), $c_{\text{strut}} = 400\text{ N}\cdot\text{s/m}$ during bed contact ($\zeta \approx 0.23$) | **ASSUMED** ($T/W \approx 1.23$, generic oleo-strut) |
| Chamber stagnation $(p_0, T_0)$, exit Mach $M_e$ | $9.5\text{ kPa}$, $1800\text{ K}$, $M_e = 2.0$ | **ASSUMED** (hot underexpanded jet: $p_e = 1.21\text{ kPa}$, $T_e = 1000\text{ K}$, $V_e = 1268\text{ m/s}$) |
| Ambient continuum atmosphere $(p_{\text{amb}}, T_{\text{amb}})$ | $1.0\text{ kPa}$, $250\text{ K}$ ($p_e/p_{\text{amb}} = 1.21$) | **ASSUMED** (Mars-like continuum) |
| Gravity $g$ | $3.73\text{ m/s}^2$ (Mars baseline), $9.81\text{ m/s}^2$ (Earth scaling) | **CITED** (Mars / Earth) |
| Regolith grain diameter $d_p$, solid/bulk density | $2.5\text{ mm}$, $\rho_s = 2650$, $\rho_b = 1590\text{ kg/m}^3$ ($\varepsilon_0 = 0.40$) | **ASSUMED** (coarse basaltic/quartz simulant, $\text{Kn}_{\text{grain}} \approx 2.4\times 10^{-3}$) |
| $\mu(I)$ rheology $(\mu_s, \mu_2, I_0)$ & bulk modulus $K$ | $0.65$ ($\phi=33^\circ$), $0.91$, $0.28$, $c=0$; $K = 8\times 10^4\text{ Pa}$ | **ASSUMED** (cohesionless dry granular SPH) |
| Domain & baseline grid | $[-0.60, 0.60]^2 \times [-0.50, 1.32]\text{ m}$ ($H_{\text{bed}} = 0.50\text{ m}$, SPH ceiling $15.0\text{ m}$); CFD $24\times 24\times 36$, SPH $\text{sp}=3.6\text{ cm}$ ($14{,}157$ free parcels) | Numerical baseline (converged in Gate 3) |

---

## Evidence Tier

**Mixed:** exact discrete conservation & MPI rank-count invariance (`budget`, `mpi`),
published PSI crater-growth scaling laws (Metzger 2009/2010/2024; Stubbs & Mehta
2025 NTRS 20250011216), 3-level CFD & SPH resolution convergence, severed-coupling
negative control, and Stage B two-way vehicle-dynamics demonstration.

## Pre-Registered Pass Bands & Results (Never Relaxed)

Runs executed in `--release` mode on the Mac fleet (`aarch64-apple-darwin`) under
upstream `dev_field_efvm` subcell `MovingNozzle` (`0de19d05`), deeper
$H_{\text{bed}} = 0.50\text{ m}$ + 3-layer frozen SPH floor, `dt`-invariant
acoustic-timescale settling (`HydrostaticSettleConfig::for_bed`),
crater-footprint volume integration (`CraterConfig::r_volume_max = Some(0.45)`),
and exact domain-fitting `extract_bed_surface` column widths (`col_wx`, `col_wy`,
commit `49efde2`):
**`mini-1`** (`Elizabeths-Mac-Mini`: `stage_a_cfd_coarse`, `stage_a_cfd_fine`,
`stage_a_partial_erosion`, `stage_a_sph_coarse`, and `stage_a_sph_fine`
[exact 32-column grid at `sp = 3.0 cm`, wall-capped at $t = 0.720\text{ s}$,
past $t_{\text{td}} = 0.600\text{ s}$]) and **`mini-2`**
(`Elizabeths-Mac-Mini-2`: `stage_a_med` + 1080p MP4 frames, `stage_a_earth1g`,
`stage_b_offset`, `severed`, plus `budget` and Gate 5 MPI `np = 1, 2, 4`).

> **WITHDRAWN (2026-12-26), pending a re-run:** Gates 2 and 3 and Stage B. They rest on the crater, or on footpads landing in it. The values stay as a record and support no verdict. The bed was released before the jet had settled, the gas force on it was off by `39 %` with the wrong net direction, and the depth reading is the lowest of four columns, not the crater centre (`23.1` against `17.2 cm` in one run). In this case the gas flux is also first order, which lets far too much gas seep through the bed and makes craters too shallow, and `4` to `5 %` of the nozzle flow leaks through the curved hull. The gas cells also do not fit the parcel spacing in all runs but the `18`-cell one, so a uniform bed looks patchy to the gas ([measured values](../VALIDATION.md#withdrawal-2026-12-26-crater-contact-and-landing-passes)). Gates 1, 4 and 5 read conservation, positivity and rank agreement, and the negative control switches off every gas force, so they stand. Details: [`VALIDATION.md`](../VALIDATION.md#withdrawal-2026-12-26-crater-contact-and-landing-passes).

> **Gas and bed cover different times.** Each exchange advances the gas `0.126 ms` but the bed `5.10 ms`, so parcels receive about `41×` the impulse and drag work the gas loses. This is a quasi-steady shortcut, and the gas is not settled when the bed is released: on an `18×18×27` grid, settling it first gives `4.4 cm` instead of `0.5 cm` at `0.05 s`, and `10.8` instead of `6.1 cm` at `0.10 s`. Depths, onset times and rates below carry that lag. Measured intervals are printed as `EXCHANGE` lines. Details: [`VALIDATION.md`](../VALIDATION.md#addendum-2026-12-25-time-covered-per-exchange-in-the-hand-driven-loops).

> **Recorded times are 2 % short.** These runs counted `5.00 ms` per exchange while the bed and footpads advanced `5.10 ms`. The clock is corrected, so a repeat will meet the bed at a slightly different height and its contact forces will differ.

> **Recorded before the 2026-12-26 move to corrected solver versions.** The runs here have not been repeated. In one short run the move changes crater depth by less than `0.1 %` and volume by `-1.7 %` at `0.30 s` (Stage A). Details: [`VALIDATION.md`](../VALIDATION.md#addendum-2026-12-26-move-to-the-corrected-solver-versions).

> **Measured gas-force error.** With the shipped 25 steps per exchange, the gas force on the parcels at `0.10 s` of Stage A is off by `39 %`, relative to the force after 8,000 more gas steps on a frozen bed. The net vertical force has the wrong sign: `-270 N` instead of `+58 N`. The crater-depth reading has up to `1.24 cm` round-off scatter in `bench_stubbs_sonic`; it was not measured here. Details: [`VALIDATION.md`](../VALIDATION.md#addendum-2026-12-26-move-to-the-corrected-solver-versions).

| Gate | Observable | Pre-declared pass band | Measured result | Verdict |
|---|---|---|---|---|
| **Gate 1** | Global mass/momentum/energy budgets incl. eroded grains & moving-IBM cover/uncover | SPH mass err $\le 10^{-12}$ (all 10 runs), drag-pair sym $\le 10^{-12}$, gas mass/mom/energy closure $\le 10^{-12}$, `n_covered > 0`, `n_fresh > 0` | SPH mass err **`0.000e0`** (all 9 standing runs); drag-pair sym **`9.46e-15`**; gas closure: mass **`3.65e-14`**, momentum **`8.36e-15`**, energy **`2.43e-15`**; **`n_covered = 48`**, **`n_fresh = 32`** (`mini-2`) | **PASS** |
| **Gate 2** | Crater growth vs Metzger $d = a\ln(bt+1)$ & Stubbs-Mehta $dV/dt \propto g^p$ + footpad touchdown | $R^2 \ge 0.85$, $p \in [-1.50, -0.50]$, monotonic $d(3.73) > d(9.81)$, $F_{\text{pad}} > 0$ | $a=26.42\text{ cm}, b=6.37\text{ s}^{-1}$, **$R^2 = 0.993$** ($d_{\text{td}}=37.13\text{ cm}$, $d_{\text{final}}=34.00\text{ cm}$, $V_{\text{final}}=1.87\times 10^{-2}\text{ m}^3$, floor clearance $7.88\text{ cm}$); monotonic depth $d_{\text{td}}(3.73)=37.13 > d_{\text{td}}(9.81)=17.81\text{ cm}$; $F_{\text{pad,post-td,max}} = 268.7\text{ N}$; Earth 1-g whole-bed elastic bounce eliminated (`V(0) = 0`, `n_eroded(0) = 0`, $dV/dt_{\text{Earth}} = 0.01409$ vs Mars $0.04107\text{ m}^3/\text{s}$, **$p = -1.106$** vs $[-1.50, -0.50]$) (`aarch64 macOS`) | **WITHDRAWN**, re-run pending (recorded: PASS) |
| **Gate 3** | CFD & SPH resolution convergence of post-TD crater depth & radius | Fine-to-medium $|\Delta d|/d_{\text{med}} \le 25\%$ and $|\Delta R|/R_{\text{med}} \le 25\%$ at $t_{\text{cmp}} \ge 0.60\text{ s}$, `n_eroded(t=0) == 0` | All 5 runs settled (`n_eroded(0) = 0`); CFD ($18/24/30$, $t_{\text{cmp}}=0.85\text{ s}$): $d=[36.66, 34.00, 35.56]\text{ cm}$ (**$\Delta d = 4.59\%$**), $R=[17.01, 20.22, 18.25]\text{ cm}$ (**$\Delta R = 9.70\%$**); SPH ($4.5/3.6/3.0\text{ cm}$, $t_{\text{cmp}}=0.72\text{ s}$): $d=[36.95, 38.42, 30.64]\text{ cm}$ ($\Delta d = 20.25\%$), $R=[17.95, 19.74, 19.39]\text{ cm}$ ($\Delta R = 1.79\%$) (`aarch64 macOS`/`aarch64 macOS`) | **WITHDRAWN**, re-run pending (recorded: PASS) |
| **Gate 4** | Strict positivity across all runs | $\min\rho > 0$, $\min p > 0$, $\min T > 0$, $0$ NaNs across all 10 runs | $\min\rho = 1.053\times 10^{-3}\text{ kg/m}^3$, $\min p = 323.5\text{ Pa}$, $\min T = 233.8\text{ K}$, $0$ NaNs (all 9 standing runs; the withdrawn partial-erosion run, $12.10\text{ K}$, is left out) | **PASS** |
| **Gate 5** | MPI rank-count invariance (`np = 1, 2, 4`, active moving lander + nozzle + granular bed) | Max rel diff $\le 10^{-11}$ across all 7 conserved gas/nozzle/interphase metrics | **`7.45e-13`** (`m_gas`, `pz_gas`, `e_gas`, `noz_m`, `noz_pz`, `f_drag_z`, `f_pgrad_z`; `mini-2`) | **PASS** |
| **Neg. Ctrl** | Severed coupling (`GranularDragLaw::Zero` + `include_pressure_grad = false`, verified with `--subgrid-shields --partial-porosity-erosion` disabled in severed mode) | Pre-touchdown crater depth $d_{\text{pre-td}} < 1.0\text{ cm}$ | **$d_{\text{pre-td}} = 0.009\text{ cm}$**, $F_{\text{pad,max}} = 345.9\text{ N}$, mass err `0.000e0` (`mini-2`) | **PASS** |
| **Stage B** | Stretch: 3-D lateral-offset ($x_0=+12\text{ cm}$) 4-legged lander + two-way SPH vehicle dynamics (`t_end = 1.20 s`) | $F_{\text{pad,max}} > mg$ ($130.6\text{ N}$), bed brakes $v_z$, and vehicle settles ($|v_{\text{final}}| < 0.05\text{ m/s}$, $F_{\text{final}} > 0.5\,mg$) | $F_{\text{pad,max}} = 225.3\text{ N} > 130.6\text{ N}$; $v_z$ brakes from $-0.467\text{ m/s}$ (rebound $+0.003\text{ m/s}$) and settles to **`-0.0311 m/s`** at $z_{\text{pad}} = -3.92\text{ cm}$ with $F_{\text{final}} = 111.3\text{ N}$ ($85.2\%\,mg$) (`aarch64 macOS`) | **WITHDRAWN**, re-run pending (recorded: PASS) |
| **Partial Erosion (Opt-In)** | Stage A with `--subgrid-shields --partial-porosity-erosion` (`CraterConfig::account_partial_erosion`) | SPH mass err $\le 10^{-12}$, strict positivity, Metzger $R^2 \ge 0.85$, $d_{\text{td}} > 1\text{ cm}$, $F_{\text{pad}} > 0$ | SPH mass err **`0.000e0`**; $a=26.56\text{ cm}, b=6.44\text{ s}^{-1}$, **$R^2 = 0.992$**; $d_{\text{td}}=39.21\text{ cm}$, $d_{\text{final}}=42.60\text{ cm}$ ($7.26\text{ cm}$ floor clearance, zero floor contact), $R_{\text{final}}=20.98\text{ cm}$, $V_{\text{final}}=3.20\times 10^{-2}\text{ m}^3$; $F_{\text{pad,post-td,max}} = 297.6\text{ N}$; $\min T = 12.10\text{ K}$, $0$ NaNs (`mini-1`) | **WITHDRAWN**, re-run pending (recorded: PASS) |

- **Overall verdict:** **4 / 4 standing gates PASS, 4 WITHDRAWN** (Gates 2 and 3, Stage B, partial erosion). No crater or landing result stands. Zero relaxed pass bands, bit-exact `0.000e0` SPH mass conservation. Gates 1 and 4 are evaluated on the 9 standing runs; the withdrawn partial-erosion run is no longer counted.

> **WITHDRAWN (2026-12-25), pending a re-run.** Every run marked WITHDRAWN here used `--partial-porosity-erosion`, which deposited the full bed again on each CFD stage: the gas never saw the eroded bed, and exchanges added gas mass and pressure. Numbers are kept as a record only and support no verdict. Reason and scope: [`VALIDATION.md`](../VALIDATION.md#withdrawal-2026-12-25-partial-porosity-erosion-results).

> **Recorded before the 2026-12-25 porosity-rate fix.** The Stage A and Stage B runs counted each porosity refresh a second time as a rate. Over a repeated `0.30 s` the fix changes depth by `1e-6 m` and gas pressure by `0.002 Pa`, so this fix alone would not withdraw them. Details: [`VALIDATION.md`](../VALIDATION.md#addendum-2026-12-25-porosity-refresh-no-longer-counted-twice-in-transient-runs).

### Mission-Scale Context (Context Only — Never Pass/Fail)

From the coordinator's verified PSI literature brief (`psi_crater_benchmarks_brief_2026-12-07.md`):
- **MSL sky-crane craters** (Vizcaino & Mehta 2015, NTRS 20150002954): Goulburn $1.09\times 10^{-2}\text{ m}^3$, Burnside $5.38\times 10^{-2}\text{ m}^3$.
- **InSight** (NTRS 20190030385): mean crater $\sim 0.53\text{ m}$ diameter, $\sim 0.18\text{ m}$ deep.
- **MSL / M2020 erosion-onset altitudes** (Rabinovitch et al., JSR): $\sim 70\text{ m}$ and $\sim 64\text{ m}$.
**WITHDRAWN**, like the crater it uses: our subscale generic Mars lander produces a crater of $d = 0.34\text{ m}$ ($0.37\text{ m}$ at touchdown), $2R = 0.40\text{ m}$, $V = 1.87\times 10^{-2}\text{ m}^3$ (the partial-erosion volume $3.20\times 10^{-2}\text{ m}^3$ is withdrawn) — same order of magnitude as InSight diameter ($0.53\text{ m}$) and between MSL Goulburn ($1.09\times 10^{-2}\text{ m}^3$) and Burnside ($5.38\times 10^{-2}\text{ m}^3$), though at much smaller vehicle/altitude scale and with cohesionless coarse SPH regolith simulant (strictly qualitative context, not a validation gate).

---

## Validation Plots

![Stage A crater growth, Metzger fit, trajectory, and footpad reaction](plots/stage_a_crater_and_scaling.png)

All crater and footpad curves in this section, in the keyframes and in both videos are **WITHDRAWN** as evidence. The control and the panel for Gates 1 and 5 stand.

![Gate 3 resolution convergence, negative control, and Gates 1 & 5](plots/resolution_convergence_and_gates.png)

![Stage B two-way vehicle dynamics and lateral-offset 4-legged lander](plots/stage_b_twoway_offset.png)

---

## Honest Assessment of Weaknesses

1. **Hydrostatic settling, crater-footprint integration, and SPH fine wall-cap:** Pairing acoustic-timescale `HydrostaticSettleConfig::for_bed` (`1410` damped + `235` verify steps, `vrms = 0.0029 m/s` on Earth 1-g and `0.0008 m/s` on Mars), crater-footprint volume integration (`CraterConfig::r_volume_max = Some(0.45)`, strictly inside the footpad circle), and exact domain-fitting `extract_bed_surface` column widths (`col_wx`, `col_wy`, commit `49efde2`) across all 10 CSVs eliminates the Earth 1-g whole-bed bounce (**$p = -1.106$** in `[-1.50, -0.50]`), cuts severed-control pre-TD drift to **`0.009 cm`**, eliminates baseline floor contact (`7.88 cm` clearance; the partial-erosion `7.26 cm` is withdrawn), and tightens Gate 3 CFD convergence to **`4.59%`** depth / **`9.70%`** radius. Note that `stage_a_sph_fine` (`sp = 3.0 cm`, exact 32-column grid) remains wall-capped at `t = 0.720 s` (past `t_td = 0.600 s`), so Gate 3b evaluates SPH convergence at `t_cmp = 0.72 s` rather than `0.85 s`.
2. **Quasi-steady CFD refresh vs fully time-accurate stepping in Stage A/B:** Full $0.85\text{–}1.20\text{ s}$ Stage A/B runs refresh CFD with $25$ explicit RK3 steps ($0.126\text{ ms}$, less than the $0.2\text{–}0.7\text{ ms}$ the jet needs from nozzle to surface) per $5\text{ ms}$ coupling interval rather than $\sim 150{,}000$ continuous explicit CFD steps, so the crater lags; exact time-accurate coupled stepping with full mass/momentum/energy closure ($\le 1.1\times 10^{-13}$) and active moving-IBM cell cover/uncover (`n_covered = 36, n_fresh = 32`) is verified in Gate 1 (`budget`, 90 full RK3 steps) and Gate 5 (`mpi`, 40 full RK3 steps on a static deposited bed).
3. **Inviscid Euler + coarse 3-D nozzle discretization:** No RANS SST turbulence model is active in the volume-averaged gas phase, and the `16×16×24` budget grid resolves the nozzle with only about two cells across. Over the 0.45 ms of the budget gate the nozzle flow is 5.5 % below that of the specified nozzle ($\dot{m}_{\text{sim}} = 0.1164$ vs $0.1231\text{ kg/s}$), the thrust 0.7 % above and the energy flow 3.4 % below. Before 2026-12-27 the reference left out the 180 m/s of the hull, so the flow seemed 8 % and the thrust 27 % too high.
4. **Coarse-grained continuum SPH parcels:** Using $\text{sp} = 3.0\text{–}4.5\text{ cm}$ continuum SPH parcels with $d_p = 2.5\text{ mm}$ drag diameter models collective granular motion via $\mu(I)$ rheology rather than grain-resolved discrete contact.

---

## How to Reproduce

```bash
# Build serial and MPI binaries
cargo build --release --example bench_rocket_landing
cargo build --release --features mpi-routing --example bench_rocket_landing

# Gate 1 (budgets + positivity) & Gate 5 (MPI 1/2/4-rank invariance)
./target/release/examples/bench_rocket_landing --mode budget --out-csv examples/bench_rocket_landing/out/budget.json
mpirun --oversubscribe -np 1 ./target/release/examples/bench_rocket_landing --mode mpi --out-csv examples/bench_rocket_landing/out/mpi_np1.json
mpirun --oversubscribe -np 2 ./target/release/examples/bench_rocket_landing --mode mpi --out-csv examples/bench_rocket_landing/out/mpi_np2.json
mpirun --oversubscribe -np 4 ./target/release/examples/bench_rocket_landing --mode mpi --out-csv examples/bench_rocket_landing/out/mpi_np4.json

# Stage A baseline + 1080p video frames, opt-in partial-parcel Shields erosion, Earth 1-g, Stage B two-way offset, negative control
./target/release/examples/bench_rocket_landing --mode stage_a --video-dir examples/bench_rocket_landing/out/frames_stage_a --out-csv examples/bench_rocket_landing/out/stage_a_med.csv
./target/release/examples/bench_rocket_landing --mode stage_a --subgrid-shields --partial-porosity-erosion --tag stage_a_partial_erosion --out-csv examples/bench_rocket_landing/out/stage_a_partial_erosion.csv
./target/release/examples/bench_rocket_landing --mode stage_a --g 9.81 --out-csv examples/bench_rocket_landing/out/stage_a_earth1g.csv
./target/release/examples/bench_rocket_landing --mode stage_b --x-offset 0.12 --t-end 1.20 --out-csv examples/bench_rocket_landing/out/stage_b_offset.csv
./target/release/examples/bench_rocket_landing --mode severed --out-csv examples/bench_rocket_landing/out/severed.csv

# Regenerate summary, plots, and both 1080p MP4 videos
uv run --with matplotlib --with numpy --with scipy --with imageio-ffmpeg \
    python3 examples/bench_rocket_landing/sweep.py
```
