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

- **Full landing 1080p MP4 (1920×1080, 24 fps, H.264, 2.63 MB):**
  [`plots/rocket_landing_1080p.mp4`](plots/rocket_landing_1080p.mp4) —
  descending lander, supersonic Mach plume ($M = 1$ sonic contour) with colorbars,
  plume temperature + velocity vectors, granular SPH regolith coloured by speed,
  crater formation, airborne ejecta curtains, MECO, footpad touchdown, and live
  synchronized telemetry HUD.
- **Crater & touchdown close-up 1080p MP4 (1920×1080, 24 fps, H.264, 3.23 MB):**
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
  partial-parcel porosity refresh (`refresh_porosity_preserve_intrinsic_partial_erosion`),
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
acoustic-timescale settling (`HydrostaticSettleConfig::for_bed`), and
crater-footprint volume integration (`CraterConfig::r_volume_max = Some(0.45)`):
**`mini-1`** (`Elizabeths-Mac-Mini`: refreshed `stage_a_earth1g`,
`stage_a_sph_coarse`, and `stage_a_sph_fine` [wall-capped at $t = 0.725\text{ s}$,
past $t_{\text{td}} = 0.600\text{ s}$], plus `stage_a_partial_erosion`,
`stage_a_cfd_coarse`, and `severed`) and **`mini-2`**
(`Elizabeths-Mac-Mini-2`: refreshed `stage_a_med`, plus `budget`, Gate 5 MPI
`np = 1, 2, 4`, `stage_a_cfd_fine`, and `stage_b_offset`).

| Gate | Observable | Pre-declared pass band | Measured result | Verdict |
|---|---|---|---|---|
| **Gate 1** | Global mass/momentum/energy budgets incl. eroded grains & moving-IBM cover/uncover | SPH mass err $\le 10^{-12}$ (all 10 runs), drag-pair sym $\le 10^{-12}$, gas mass/mom/energy closure $\le 10^{-12}$, `n_covered > 0`, `n_fresh > 0` | SPH mass err **`0.000e0`** (all 10/10 runs); drag-pair sym **`9.46e-15`**; gas closure: mass **`3.65e-14`**, momentum **`8.36e-15`**, energy **`2.43e-15`**; **`n_covered = 48`**, **`n_fresh = 32`** (`mini-2`) | **PASS** |
| **Gate 2** | Crater growth vs Metzger $d = a\ln(bt+1)$ & Stubbs-Mehta $dV/dt \propto g^p$ + footpad touchdown | $R^2 \ge 0.85$, $p \in [-1.50, -0.50]$, monotonic $d(3.73) > d(9.81)$, $F_{\text{pad}} > 0$ | $a=21.58\text{ cm}, b=9.33\text{ s}^{-1}$, **$R^2 = 0.989$** ($d_{\text{td}}=36.76\text{ cm}$, $d_{\text{final}}=31.66\text{ cm}$, $V_{\text{final}}=2.20\times 10^{-2}\text{ m}^3$, floor clearance $12.76\text{ cm}$); monotonic depth $d_{\text{td}}(3.73)=36.76 > d_{\text{td}}(9.81)=16.17\text{ cm}$; $F_{\text{pad,post-td,max}} = 268.7\text{ N}$; Earth 1-g whole-bed elastic bounce eliminated (`V(0) = 0`, `n_eroded(0) = 0`, `max n_eroded = 522`, $dV/dt_{\text{Earth}} = 0.01419$ vs Mars $0.03843\text{ m}^3/\text{s}$, **$p = -1.031$** vs $[-1.50, -0.50]$) (`mini-1`/`mini-2`) | **PASS** |
| **Gate 3** | CFD & SPH resolution convergence of post-TD crater depth & radius | Fine-to-medium $|\Delta d|/d_{\text{med}} \le 25\%$ and $|\Delta R|/R_{\text{med}} \le 25\%$ at $t_{\text{cmp}} \ge 0.60\text{ s}$, `n_eroded(t=0) == 0` | All 5 runs settled (`n_eroded(0) = 0`); CFD ($18/24/30$, $t_{\text{cmp}}=0.85\text{ s}$): $d=[33.18, 31.66, 37.98]\text{ cm}$ ($\Delta d = 19.96\%$), $R=[24.09, 21.69, 26.38]\text{ cm}$ ($\Delta R = 21.63\%$); SPH ($4.5/3.6/3.0\text{ cm}$, $t_{\text{cmp}}=0.72\text{ s}$): $d=[36.99, 35.60, 30.64]\text{ cm}$ ($\Delta d = 13.93\%$), $R=[18.23, 18.83, 19.39]\text{ cm}$ ($\Delta R = 2.99\%$) (`mini-1`/`mini-2`) | **PASS** |
| **Gate 4** | Strict positivity across all runs | $\min\rho > 0$, $\min p > 0$, $\min T > 0$, $0$ NaNs across all 10 runs | $\min\rho = 1.045\times 10^{-3}\text{ kg/m}^3$, $\min p = 313.6\text{ Pa}$, $\min T = 10.16\text{ K}$ (opt-in partial erosion; baseline $\min T = 233.8\text{ K}$), $0$ NaNs (10/10 runs) | **PASS** |
| **Gate 5** | MPI rank-count invariance (`np = 1, 2, 4`, active moving lander + nozzle + granular bed) | Max rel diff $\le 10^{-11}$ across all 7 conserved gas/nozzle/interphase metrics | **`7.45e-13`** (`m_gas`, `pz_gas`, `e_gas`, `noz_m`, `noz_pz`, `f_drag_z`, `f_pgrad_z`; `mini-2`) | **PASS** |
| **Neg. Ctrl** | Severed coupling (`GranularDragLaw::Zero` + `include_pressure_grad = false`, verified with `--subgrid-shields --partial-porosity-erosion` disabled in severed mode) | Pre-touchdown crater depth $d_{\text{pre-td}} < 1.0\text{ cm}$ | **$d_{\text{pre-td}} = 0.604\text{ cm}$**, $F_{\text{pad,max}} = 326.8\text{ N}$, mass err `0.000e0` (`mini-1`) | **PASS** |
| **Stage B** | Stretch: 3-D lateral-offset ($x_0=+12\text{ cm}$) 4-legged lander + two-way SPH vehicle dynamics (`t_end = 1.20 s`) | $F_{\text{pad,max}} > mg$ ($130.6\text{ N}$), bed brakes $v_z$, and vehicle settles ($|v_{\text{final}}| < 0.05\text{ m/s}$, $F_{\text{final}} > 0.5\,mg$) | $F_{\text{pad,max}} = 212.2\text{ N} > 130.6\text{ N}$; $v_z$ brakes from $-0.467\text{ m/s}$ (rebound $+0.020\text{ m/s}$) and settles to **`-0.0489 m/s`** at $z_{\text{pad}} = -4.80\text{ cm}$ with $F_{\text{final}} = 98.3\text{ N}$ ($75.3\%\,mg$) (`mini-2`) | **PASS** |
| **Partial Erosion (Opt-In)** | Stage A with `--subgrid-shields --partial-porosity-erosion` (`refresh_porosity_preserve_intrinsic_partial_erosion` + `CraterConfig::account_partial_erosion`) | SPH mass err $\le 10^{-12}$, strict positivity, Metzger $R^2 \ge 0.85$, $d_{\text{td}} > 1\text{ cm}$, $F_{\text{pad}} > 0$ | SPH mass err **`0.000e0`**; $a=27.32\text{ cm}, b=6.65\text{ s}^{-1}$, **$R^2 = 0.991$**; $d_{\text{td}}=40.04\text{ cm}$ ($6.57\text{ cm}$ above floor), $d_{\text{final}}=46.61\text{ cm}$, $R_{\text{final}}=26.14\text{ cm}$, $V_{\text{final}}=5.18\times 10^{-2}\text{ m}^3$; $F_{\text{pad,post-td,max}} = 244.1\text{ N}$; $\min T = 10.16\text{ K}$, $0$ NaNs (`mini-1`) | **PASS** |

- **Overall verdict:** **8 / 8 PASS** — zero relaxed pass bands, bit-exact `0.000e0` SPH mass conservation across all 10 runs.

### Mission-Scale Context (Context Only — Never Pass/Fail)

From the coordinator's verified PSI literature brief (`psi_crater_benchmarks_brief_2026-12-07.md`):
- **MSL sky-crane craters** (Vizcaino & Mehta 2015, NTRS 20150002954): Goulburn $1.09\times 10^{-2}\text{ m}^3$, Burnside $5.38\times 10^{-2}\text{ m}^3$.
- **InSight** (NTRS 20190030385): mean crater $\sim 0.53\text{ m}$ diameter, $\sim 0.18\text{ m}$ deep.
- **MSL / M2020 erosion-onset altitudes** (Rabinovitch et al., JSR): $\sim 70\text{ m}$ and $\sim 64\text{ m}$.
Our subscale generic Mars lander produces a crater of $d = 0.32\text{ m}$ ($0.37\text{ m}$ at touchdown), $2R = 0.43\text{ m}$, $V = 2.20\times 10^{-2}\text{ m}^3$ ($5.18\times 10^{-2}\text{ m}^3$ under opt-in partial-parcel erosion) — same order of magnitude as InSight diameter ($0.53\text{ m}$) and between MSL Goulburn ($1.09\times 10^{-2}\text{ m}^3$) and Burnside ($5.38\times 10^{-2}\text{ m}^3$), though at much smaller vehicle/altitude scale and with cohesionless coarse SPH regolith simulant (strictly qualitative context, not a validation gate).

---

## Validation Plots

![Stage A crater growth, Metzger fit, trajectory, and footpad reaction](plots/stage_a_crater_and_scaling.png)

![Gate 3 resolution convergence, negative control, and Gates 1 & 5](plots/resolution_convergence_and_gates.png)

![Stage B two-way vehicle dynamics and lateral-offset 4-legged lander](plots/stage_b_twoway_offset.png)

---

## Honest Assessment of Weaknesses

1. **Hydrostatic settling, crater-footprint integration, and mixed-refresh CFD ladder:** Replacing fixed per-step settling damping with acoustic-timescale `HydrostaticSettleConfig::for_bed` (`1410` damped + `235` verify steps, `vrms = 0.0029 m/s` on Earth 1-g and `0.0008 m/s` on Mars) eliminates both the Earth 1-g whole-bed vertical elastic bounce (`max n_eroded = 522` vs `9927` previously) and all baseline Mars floor contact (`max d = 37.24 cm`, `12.76 cm` floor clearance on `stage_a_med`; `d_pre_td = 33.08 cm` on `stage_a_sph_fine`). Restricting crater volume/radius integration to the crater footprint (`CraterConfig::r_volume_max = Some(0.45)`, strictly inside the footpad circle and away from truncated outer-edge columns on `[-0.60, 0.60]^2`) removes `t = 0` boundary-column volume artifacts and yields clean Stubbs–Mehta gravity scaling (**$p = -1.031$** in `[-1.50, -0.50]`). Note that `stage_a_cfd_coarse` and `stage_a_cfd_fine` (plus `stage_a_partial_erosion`, `stage_b_offset`, and `severed`) are retained from the prior `b6c99b3` refresh because both Mac minis remained 4/4 occupied for 44 min; Gate 3 CFD convergence still passes (`19.96%` / `21.63% <= 25%`), and `stage_a_sph_fine` was wall-capped at `t = 0.725 s` (past `t_td = 0.600 s`).
2. **Quasi-steady CFD refresh vs fully time-accurate stepping in Stage A/B:** Full $0.85\text{–}1.20\text{ s}$ Stage A/B runs refresh CFD with $25$ explicit RK3 steps ($\sim 1$ supersonic jet transit time) per $5\text{ ms}$ coupling interval rather than $\sim 150{,}000$ continuous explicit CFD steps; exact time-accurate coupled stepping with full mass/momentum/energy closure ($\le 1.1\times 10^{-13}$) and active moving-IBM cell cover/uncover (`n_covered = 36, n_fresh = 32`) is verified in Gate 1 (`budget`, 90 full RK3 steps) and Gate 5 (`mpi`, 40 full RK3 steps on a static deposited bed).
3. **Inviscid Euler + coarse 3-D nozzle discretization:** No RANS SST turbulence model is active in the volume-averaged gas phase, and even with upstream subcell area weighting in `MovingNozzle` (`dev_field_efvm 0de19d05`), the coarse `16×16×24` budget grid yields $\sim 5.5\%$ higher discrete circular nozzle mass flux than the analytic $\pi R_e^2$ value ($\dot{m}_{\text{sim}} = 0.1137$ vs $0.1078\text{ kg/s}$).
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
