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

- **Full landing 1080p MP4 (1920×1080, 24 fps, H.264, 3.07 MB):**
  [`plots/rocket_landing_1080p.mp4`](plots/rocket_landing_1080p.mp4) —
  descending lander, supersonic Mach plume ($M = 1$ sonic contour), plume
  temperature + velocity vectors, granular SPH regolith coloured by speed,
  crater formation, airborne ejecta curtains, MECO, footpad touchdown, and live
  synchronized telemetry HUD.
- **Crater & touchdown close-up 1080p MP4 (1920×1080, 24 fps, H.264, 4.15 MB):**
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
| 4 rigid footpads | $(\pm 0.28, \pm 0.28)\text{ m}$, $0.12\times 0.12\text{ m}$ | **ASSUMED** (reuses `dev_soil_sph/examples/footpad`) |
| Lander dry mass $m_{\text{lander}}$ (Stage B) | $75.0\text{ kg}$ ($mg = 279.8\text{ N}$ on Mars) | **ASSUMED** ($T/W \approx 1.21$) |
| Chamber stagnation $(p_0, T_0)$, exit Mach $M_e$ | $20\text{ kPa}$, $1800\text{ K}$, $M_e = 2.0$ | **ASSUMED** (hot underexpanded jet: $p_e = 2.56\text{ kPa}$, $T_e = 1000\text{ K}$, $V_e = 1268\text{ m/s}$) |
| Ambient continuum atmosphere $(p_{\text{amb}}, T_{\text{amb}})$ | $1.0\text{ kPa}$, $250\text{ K}$ ($p_e/p_{\text{amb}} = 2.56$) | **ASSUMED** (Mars-like continuum) |
| Gravity $g$ | $3.73\text{ m/s}^2$ (Mars baseline), $9.81\text{ m/s}^2$ (Earth scaling) | **CITED** (Mars / Earth) |
| Regolith grain diameter $d_p$, solid/bulk density | $1.0\text{ mm}$, $\rho_s = 2650$, $\rho_b = 1590\text{ kg/m}^3$ ($\varepsilon_0 = 0.40$) | **ASSUMED** (coarse basaltic/quartz simulant) |
| $\mu(I)$ rheology $(\mu_s, \mu_2, I_0)$ & bulk modulus $K$ | $0.65$ ($\phi=33^\circ$), $0.91$, $0.28$, $c=0$; $K = 8\times 10^4\text{ Pa}$ | **ASSUMED** (cohesionless dry granular SPH) |
| Domain & baseline grid | $[-0.60, 0.60]^2 \times [-0.24, 1.32]\text{ m}$ (SPH ceiling $3.0\text{ m}$); CFD $24\times 24\times 32$, SPH $\text{sp}=3.2\text{ cm}$ ($9582$ free parcels) | Numerical baseline (converged in Gate 3) |

---

## Evidence Tier

**Mixed:** exact discrete conservation & MPI rank-count invariance (`budget`, `mpi`),
published PSI crater-growth scaling laws (Metzger 2009/2010/2024; Stubbs & Mehta
2025 NTRS 20250011216), 3-level CFD & SPH resolution convergence, severed-coupling
negative control, and Stage B two-way vehicle-dynamics demonstration.

## Pre-Registered Pass Bands & Results (Never Relaxed)

All runs executed in `--release` mode on **`elizabeth-hpc`** (`x86_64-unknown-linux-gnu`,
via `qsub -q build` while both Mac minis were occupied 4/4 by sibling sweeps).

| Gate | Observable | Pre-declared pass band | Measured result | Verdict |
|---|---|---|---|---|
| **Gate 1** | Global mass/momentum/energy budgets incl. eroded grains | SPH mass err $\le 10^{-12}$, drag-pair sym $\le 10^{-12}$, gas mass closure $\le 10^{-2}$ | `budget`: SPH mass err **`0.000e0`**, drag-pair sym **`1.45e-14`**, gas mass closure **`1.74e-5`**; `stage_a_med`: **`1.565e-3`** (15/9582 Mars ejecta escaped `z > 3.0 m` ceiling; 6/9 runs bit-exact `0.000e0`) | **FAIL (honest)** |
| **Gate 2** | Crater growth vs Metzger $d = a\ln(bt+1)$ & Stubbs-Mehta $dV/dt \propto g^p$ + footpad touchdown | $R^2 \ge 0.85$, $p \in [-1.50, -0.50]$, monotonic $d(3.73) > d(9.81)$, $F_{\text{pad}} > 0$ | $a=6.14\text{ cm}, b=58.8\text{ s}^{-1}$, **$R^2 = 0.864$**; Mars/Earth $dV/dt = 0.154 / 0.050\text{ m}^3/\text{s}$, **$p = -1.160$**; $F_{\text{pad,max}} = 213.7\text{ N}$ | **PASS** |
| **Gate 3** | CFD & SPH resolution convergence of crater depth & radius | Fine-to-medium $|\Delta d|/d_{\text{med}} \le 25\%$ and $|\Delta R|/R_{\text{med}} \le 25\%$ | CFD ($18/24/30$, $t=0.71\text{ s}$): $\Delta d = 0.0\%$, $\Delta R = 9.8\%$; SPH ($4.0/3.2/2.6\text{ cm}$, $t=0.43\text{ s}$): $\Delta d = 6.4\%$, $\Delta R = 4.0\%$ | **PASS** |
| **Gate 4** | Strict positivity across all runs | $\min\rho > 0$, $\min p > 0$, $\min T > 0$, $0$ NaNs across all 9 runs | $\min\rho = 6.53\times 10^{-4}\text{ kg/m}^3$, $\min p = 228.1\text{ Pa}$, $\min T = 223.3\text{ K}$, $0$ NaNs (9/9 runs) | **PASS** |
| **Gate 5** | MPI rank-count invariance (`np = 1, 2, 4`, active moving lander + nozzle + granular bed) | Max rel diff $\le 10^{-11}$ across all 7 conserved gas/nozzle/interphase metrics | **`3.05e-14`** (`m_gas`, `pz_gas`, `e_gas`, `noz_m`, `noz_pz`, `f_drag_z`, `f_pgrad_z`) | **PASS** |
| **Neg. Ctrl** | Severed coupling (`GranularDragLaw::Zero` + `include_pressure_grad = false`) | Pre-touchdown crater depth $d_{\text{pre-td}} < 1.0\text{ cm}$ | **$d_{\text{pre-td}} = 0.000\text{ cm}$**, $F_{\text{pad,max}} = 345.9\text{ N}$, mass err `0.000e0` | **PASS** |
| **Stage B** | Stretch: 3-D lateral-offset ($x_0=+12\text{ cm}$) 4-legged lander + two-way SPH vehicle dynamics | $F_{\text{pad,max}} > mg$ ($279.8\text{ N}$) and bed reaction decelerates $v_z$ | $F_{\text{pad,max}} = 396.4\text{ N} > 279.8\text{ N}$; $v_z$ decelerates from $-0.617 \to -0.574\text{ m/s}$ | **PASS** |

- **Overall verdict:** **6 PASS, 1 HONEST FAIL** (Gate 1 strict `1e-12` mass conservation failed on `stage_a_med` solely due to 15/9582 Mars ejecta parcels exiting the `z = 3.0 m` SPH domain ceiling; no pass band was relaxed).

### Mission-Scale Context (Context Only — Never Pass/Fail)

From the coordinator's verified PSI literature brief (`psi_crater_benchmarks_brief_2026-12-07.md`):
- **MSL sky-crane craters** (Vizcaino & Mehta 2015, NTRS 20150002954): Goulburn $1.09\times 10^{-2}\text{ m}^3$, Burnside $5.38\times 10^{-2}\text{ m}^3$.
- **InSight** (NTRS 20190030385): mean crater $\sim 0.53\text{ m}$ diameter, $\sim 0.18\text{ m}$ deep.
- **MSL / M2020 erosion-onset altitudes** (Rabinovitch et al., JSR): $\sim 70\text{ m}$ and $\sim 64\text{ m}$.
Our subscale generic Mars lander produces a crater of $d = 0.19\text{ m}$, $2R = 0.88\text{ m}$, $V = 8.6\times 10^{-2}\text{ m}^3$ — same order of magnitude as InSight/MSL Burnside, though at much smaller vehicle/altitude scale and with cohesionless coarse SPH regolith simulant (strictly qualitative context, not a validation gate).

---

## Validation Plots

![Stage A crater growth, Metzger fit, trajectory, and footpad reaction](plots/stage_a_crater_and_scaling.png)

![Gate 3 resolution convergence, negative control, and Gates 1 & 5](plots/resolution_convergence_and_gates.png)

![Stage B two-way vehicle dynamics and lateral-offset 4-legged lander](plots/stage_b_twoway_offset.png)

---

## Honest Assessment of Weaknesses

1. **Floor proximity ($H_{\text{bed}} = 24\text{ cm}$):** Under the $M_e = 2.0$, $p_0 = 20\text{ kPa}$ supersonic jet, the crater centerline reaches $d = 19.0\text{ cm}$ (near the frozen floor boundary) by $t \approx 0.24\text{ s}$ on Mars ($0.38\text{ s}$ on Earth), which flattens $d(t)$ early and explains why CFD depth convergence is $0.0\%$ (floor-limited) while radius ($R$) and volume ($V$) continue evolving freely. Deepening $H_{\text{bed}}$ to $0.40\text{ m}$ or lowering $p_0$ further would keep the crater strictly unbounded by the floor throughout descent.
2. **Ceiling ejecta escape in Mars runs (Gate 1 honest FAIL):** In `stage_a_med` (Mars $3.73\text{ m/s}^2$), $15/9582$ high-velocity ejecta parcels ($0.1565\%$) flew above `Z_SPH_HI = 3.0 m` and were deleted by SOIL's fixed $z$-boundary (`stage_b_offset` lost $1/9582 = 0.010\%$). Six of nine runs (`budget`, `stage_a_earth1g`, `cfd_fine`, `sph_coarse`, `sph_fine`, `severed`) achieved bit-exact `0.000e0` mass conservation. Raising `Z_SPH_HI` to `8.0 m` (or tracking escaped-ejecta mass) would close Gate 1 to machine precision across all runs.
3. **Quasi-steady CFD refresh vs fully time-accurate stepping in Stage A/B:** Full $0.90\text{ s}$ Stage A/B runs refresh CFD with $35$ explicit RK3 steps ($\sim 1$ supersonic jet transit time) per $5\text{ ms}$ coupling interval rather than $150{,}000$ continuous explicit CFD steps; exact time-accurate coupled stepping is verified in Gate 1 (`budget`, 80 steps) and Gate 5 (`mpi`, 40 steps).
4. **Wall-clock cap (`900 s`) on finest runs:** `stage_a_med` reached $t = 0.820\text{ s}$, `stage_b_offset` reached $t = 0.820\text{ s}$ (showing clear active deceleration from $-0.617 \to -0.574\text{ m/s}$ under $F_{\text{pad}} = 396\text{ N} > 280\text{ N}$ weight, but not yet full $v_z = 0$ rest), `cfd_fine` reached $t = 0.710\text{ s}$, and `sph_fine` ($19{,}044$ free parcels) reached $t = 0.435\text{ s}$ before hitting `--max-secs 900`.
5. **Inviscid Euler + coarse staircased 3-D nozzle:** No RANS SST turbulence model is active in the volume-averaged gas phase, and on the coarse `16×16×20` budget grid staircasing yields $\sim 40\%$ of the continuous circular nozzle area ($\dot{m}_{\text{sim}} = 0.0915$ vs $0.227\text{ kg/s}$).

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

# Stage A baseline + 1080p video frames, Earth 1-g, Stage B two-way offset, negative control
./target/release/examples/bench_rocket_landing --mode stage_a --video-dir examples/bench_rocket_landing/out/frames_stage_a --out-csv examples/bench_rocket_landing/out/stage_a_med.csv
./target/release/examples/bench_rocket_landing --mode stage_a --g 9.81 --out-csv examples/bench_rocket_landing/out/stage_a_earth1g.csv
./target/release/examples/bench_rocket_landing --mode stage_b --x-offset 0.12 --out-csv examples/bench_rocket_landing/out/stage_b_offset.csv
./target/release/examples/bench_rocket_landing --mode severed --out-csv examples/bench_rocket_landing/out/severed.csv

# Regenerate summary, plots, and both 1080p MP4 videos
uv run --with matplotlib --with numpy --with scipy --with imageio-ffmpeg \
    python3 examples/bench_rocket_landing/sweep.py
```
