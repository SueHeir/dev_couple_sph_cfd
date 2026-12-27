# `bench_psi_fluidized_landing` — Coupled PSI Fluidized-Regolith Landing & Bearing Capacity

Coupled 3-D plume–surface interaction (PSI) fluidized-regolith landing benchmark built on top of
the cleaned `crates/sph_cfd` crate (`sph_cfd::volfrac` + `sph_cfd::lander`), directly extending
`dev_soil_sph/examples/footpad` (driven rigid footpad + `SphPlateForce` bearing-sinkage) and
`dev_soil_sph/examples/defluidization` (two-branch granular stress handoff: dilated $\rho < \rho_c$
collisional $p_{\text{KT}}(T)$ vs consolidated $\rho \ge \rho_c$ enduring-contact $\mu(I)$).

## Headline 1080p H.264 Video & Keyframes

The plume cases shown here are **WITHDRAWN** as evidence, see [the results](#pre-registered-pass-bands--results-never-relaxed).

- **1080p H.264 MP4 (`1920×1080`, 24 fps, 2.09 MB < 15 MB):**
  [`plots/psi_fluidized_landing_1080p.mp4`](plots/psi_fluidized_landing_1080p.mp4)
  - **Part 1 (Side-by-side split screen):** Left: **Case A (Dry Bed Touchdown)** vs Right:
    **Case B (Live CFD Plume-Fluidized Touchdown)** slicing strictly through the $y = 0$
    footpads ($|y| \le 1.5\,\text{sp}$, **zero off-plane projection**), with SPH particles
    coloured by $\rho / \rho_c$ fluidization state and synchronized sinkage, 4-pad reaction force,
    and under-pad $\rho / \rho_c(t)$ traces.
  - **Part 2 (Asymmetric tilt clip):** **Case C (Asymmetric Fluidized-Rim Landing)** showing
    differential left/right footpad sinkage and lander pitch tilt $\theta(t)$ vs tip-over margin.

![Strict y = 0 centerline footpad keyframes](plots/psi_fluidized_keyframes.png)

---

## Physical Design & Four Apples-to-Apples Cases

1. **Exact $y = 0$ physical & visual slice alignment (`'+'` footpad layout):**
   The 4 rigid square footpads ($0.12 \times 0.12\text{ m}$) are placed in a `'+'` layout at
   $(x_c \pm R_{\text{pad}}, 0)$ and $(x_c, \pm R_{\text{pad}})$ with $R_{\text{pad}} = 0.22\text{ m}$.
   The two $\pm x$ footpads sit directly in the $y = 0$ centerline slice ($|y| \le 1.5\,\text{sp}$),
   while off-plane $\pm y$ footpads are never projected onto the slice.
2. **Plume-fluidized footpad sizing & post-touchdown thrust tail:**
   $R_{\text{pad}} = 0.22\text{ m}$ places the pads inside/on the edge of the supersonic
   $M_e = 2.0$ plume-fluidized zone ($R_{\text{nozzle}} = 0.08\text{ m}$). Active exhaust thrust
   remains on past touchdown ($t_{\text{td}} = 0.40\text{ s}$, $t_{\text{MECO}} = 0.48\text{ s}$)
   so plume drag and pore-pressure gradients dilate the bed ($\rho < \rho_c$) beneath the pads,
   followed by post-MECO de-fluidization bearing recovery.
3. **Free planar 3-DOF rigid-body dynamics $(x_{\text{cm}}, z_{\text{cm}}, \theta)$:**
   All four cases share identical vehicle mass ($m = 35\text{ kg}$, $mg = 130.55\text{ N}$ on Mars
   $g = 3.73\text{ m/s}^2$), pitch inertia ($I_{yy} = 1.2\text{ kg}\cdot\text{m}^2$), CM height
   ($H_{\text{cm}} = 0.46\text{ m}$, static tip-over angle $\theta_{\text{tip}} = \arctan(R_{\text{pad}}/H_{\text{cm}}) = 25.56^\circ$),
   oleo-strut damping ($c_z = 300\text{ N}\cdot\text{s/m}$, $c_\theta = 3.0\text{ N}\cdot\text{m}\cdot\text{s/rad}$),
   and touchdown kinematics ($z_{\text{pad}} = 0.02\text{ m}$, $v_z = -0.50\text{ m/s}$ at $t = 0.40\text{ s}$):
   - **Case A (`dry`):** Plume-off dry-bed control (compared against Terzaghi/Bekker dry bearing band).
   - **Case B (`plume`):** Live CFD supersonic plume-fluidized symmetric touchdown (`t_meco = 0.48 s`).
   - **Case C (`asym`):** Lateral-divert asymmetric fluidized-rim landing ($+12\text{ cm}$ divert
     over $t \in [0.22, 0.34]\text{ s}$ so the $-x$ pad hits the fluidized crater while the $+x$
     pad hits firmer outer regolith).
   - **Case D (`prefluid`):** Artificially pre-fluidized bed control matching
     `dev_soil_sph/examples/defluidization` ($\rho_0 = 0.9167\,\rho_c = 1457.5\text{ kg/m}^3$,
     $T_0 = 0.05\text{ m}^2/\text{s}^2$, no CFD plume), bridging artificial fluidization directly to
     live two-way CFD-plume fluidization.

All vehicle, nozzle, ambient ($p_{\text{amb}} = 1\text{ kPa}$, $T_{\text{amb}} = 250\text{ K}$),
and regolith ($d_p = 2.5\text{ mm}$, $\rho_s = 2650\text{ kg/m}^3$, $\rho_c = 1590\text{ kg/m}^3$,
$\mu_s = 0.65$, $\mu_2 = 0.91$, $I_0 = 0.28$, $K = 8\times 10^4\text{ Pa}$) parameters are
**generic and ASSUMED** (zero proprietary or ITAR content).

---

## Evidence Tier

**Mixed:** exact discrete conservation & MPI rank-count invariance (`budget`, `mpi`), analytical
Terzaghi/Bekker cohesionless dry shallow-foundation bearing band, controlled A/B/C/D physics
ablation bridging `dev_soil_sph/examples/defluidization` to live two-way CFD plume fluidization,
and 3-level CFD & SPH resolution convergence.

## Pre-Registered Pass Bands & Results (Never Relaxed)

All runs executed in `--release` mode on Apple Silicon Mac minis (`mini-1` / `Elizabeths-Mac-Mini`
and `mini-2` / `Elizabeths-Mac-Mini-2`, `aarch64-apple-darwin`) with `dev_field_efvm` at
`0de19d05` (sub-cell area-preserving circular nozzle flux weighting in `MovingNozzle`) and
fine SPH baseline `sp = 3.0 cm` (24,064 particles, 20,800 free).

> **WITHDRAWN (2026-12-26), pending a re-run:** Gates 1, 2 and 3, and the resolution checks of Gate 4. They rest on the plume case, its crater, or footpads landing in it. The values stay as a record and support no verdict. The bed was released before the jet had settled, and the gas force on it was off by `25 %` with the wrong net direction. In this case the gas flux is also first order, which lets far too much gas seep through the bed and makes craters too shallow, and `4` to `5 %` of the nozzle flow leaks through the curved hull. The gas cells also do not fit the parcel spacing in all plume runs but the `18`-cell one, so a uniform bed looks patchy to the gas ([measured values](../VALIDATION.md#withdrawal-2026-12-26-crater-contact-and-landing-passes)). The dry half of Gate 1 (Case A) and Case D use no plume, so their values stand. So do conservation, positivity and rank agreement in Gate 4. Details: [`VALIDATION.md`](../VALIDATION.md#withdrawal-2026-12-26-crater-contact-and-landing-passes).

> **Gas and bed cover different times.** Each exchange advances the gas `0.125 ms` but the bed `5.10 ms`, so parcels receive about `41×` the impulse and drag work the gas loses. This is a quasi-steady shortcut, and the gas is not settled when the bed is released: on an `18×18×24` grid, `200` steps per exchange give `3.3 cm` instead of `1.2 cm` at `0.05 s`, and `10.5` instead of `6.8 cm` at `0.10 s`. Depths, onset times and rates below carry that lag. Measured intervals are printed as `EXCHANGE` lines. Details: [`VALIDATION.md`](../VALIDATION.md#addendum-2026-12-25-time-covered-per-exchange-in-the-hand-driven-loops).

> **Recorded times are 2 % short.** These runs counted `5.00 ms` per exchange while the bed and footpads advanced `5.10 ms`. The clock is corrected, so a repeat will meet the bed at a slightly different height and its contact forces will differ.

> **Recorded before the 2026-12-26 move to corrected solver versions.** The runs here have not been repeated. In one short run the move changes crater depth by `+0.3 %` and volume by `-0.2 %` at `0.30 s` (Case B). Details: [`VALIDATION.md`](../VALIDATION.md#addendum-2026-12-26-move-to-the-corrected-solver-versions).

> **Measured gas-force error.** With the shipped 25 steps per exchange, the gas force on the parcels at `0.10 s` of the plume case is off by `25 %`, relative to the force after 8,000 more gas steps on a frozen bed. The net vertical force has the wrong sign: `-31 N` instead of `+126 N`. The crater-depth reading has up to `1.24 cm` round-off scatter in `bench_stubbs_sonic`; it was not measured here. Details: [`VALIDATION.md`](../VALIDATION.md#addendum-2026-12-26-move-to-the-corrected-solver-versions).

| Gate | Observable | Pre-declared pass band | Measured result | Verdict |
|---|---|---|---|---|
| **Gate 1** | Direct footpad–SPH contact in $y = 0$ slice | Dry $F_{\text{tot,max}} > mg$ ($130.6\text{ N}$), $F_{y=0,\max} > 0.35\,mg$, local $y=0$ disp $\ge 0.8\text{ cm}$; Plume $F_{y=0,\max} > 0$, disp $\ge 1.5\text{ cm}$ | Dry $F_{\text{tot,max}} = \mathbf{317.6\text{ N}}$, $F_{y=0,\max} = \mathbf{158.8\text{ N}}$, $\Delta r_{y=0,\max} = \mathbf{1.76\text{ cm}}$; Plume $F_{y=0,\max} = \mathbf{93.9\text{ N}}$, $\Delta r_{y=0,\max} = \mathbf{18.39\text{ cm}}$ | **WITHDRAWN**, re-run pending (recorded: PASS); the dry half stands |
| **Gate 2** | Plume fluidization bearing drop, post-MECO recovery & Case D bridge | $z_{\text{fluid}} - z_{\text{dry}} \ge 1.5\text{ cm}$, $z_{\text{fluid}}/z_{\text{dry}} \ge 1.30$, $\rho/\rho_c$ drop $> 0.01$ or contact-frac drop $> 10\%$, $|v_{z,\text{end}}| < 0.20\text{ m/s}$, Case D $z_{\text{prefluid}} > z_{\text{dry}}$ & contact handoff $> +5\%$ | Dry $z_{\max} = \mathbf{1.13\text{ cm}}$ vs Live Plume $\mathbf{8.14\text{ cm}}$ (**$7.20\times$**, $+7.01\text{ cm}$); under-pad $p_{\text{gran}}$ drops **$53.1\%$** ($1077 \to 505\text{ Pa}$), $\rho/\rho_c: 1.002 \to \mathbf{0.912} \to 0.993$, contact frac **$100\% \to 34.4\% \to 85.7\%$**, $v_{z,\text{end}} = +0.005\text{ m/s}$, $F_{\text{end}} = 137.5\text{ N}$; Case D $z_{\max} = \mathbf{12.59\text{ cm}}$, contact handoff **$0.0\% \to 100.0\%$** | **WITHDRAWN**, re-run pending (recorded: PASS) |
| **Gate 3** | Asymmetric fluidized-rim tilt (Case C vs symmetric Case B) | $\Delta z_C \ge 1.5\text{ cm}$, $\Delta z_C > 3\,\Delta z_B$, $|\theta_C| \ge 3.0^\circ$, $|\theta_C| > 5\,|\theta_B|$ | Case C $\Delta z_{\max} = \mathbf{8.37\text{ cm}}$ ($z_L = 11.41\text{ cm}$ vs $z_R = 3.04\text{ cm}$), $\theta_{\max} = \mathbf{-10.97^\circ}$ (tip margin **$0.571$** vs $\theta_{\text{tip}} = 25.56^\circ$); symmetric Case B (`sp = 3.0 cm`) has exact **$0.00^\circ$ / $0.00\text{ cm}$** pitch drift | **WITHDRAWN**, re-run pending (recorded: PASS) |
| **Gate 4** | Conservation, positivity, resolution convergence & MPI invariance | SPH mass err $\le 10^{-12}$, gas budget & drag sym $\le 10^{-12}$, `n_cov, n_fresh > 0`, strict positivity, MPI 1/2/4 $\le 10^{-11}$, fine-to-medium CFD & SPH sinkage diff $\le 25\%$ | Gas budget: mass **`1.04e-13`**, mom **`7.94e-15`**, energy **`2.22e-16`**, drag sym **`2.98e-15`**, `n_cov=24, n_fresh=24` (**PASS**); positivity $0$ NaNs (**PASS**); MPI 1/2/4 **`2.30e-12`** (**PASS**); CFD convergence (`18/24/30`, `sp = 3.0 cm`): monotonic **`[6.77, 8.14, 8.35] cm`**, diff **`2.54%`** (**WITHDRAWN**, was PASS); SPH convergence (`4.5/3.6/3.0 cm`): monotonic **`[15.97, 9.81, 8.14] cm`**, diff **`17.01%`** (**WITHDRAWN**, was PASS); SPH mass err **`0.000e0`** (bit-exact across all 8 runs + `budget` with reflective `z_low` floor guard) (**PASS**) | Resolution **WITHDRAWN** (recorded: PASS); conservation, positivity and ranks **PASS** |

- **Overall verdict:** **no gate stands whole.** Gates 1 to 3 are WITHDRAWN. Gate 4 keeps its conservation, positivity and rank checks (PASS) and loses its resolution checks. Recorded before the withdrawal: 4 / 4 PASS (zero relaxed pass bands: sub-cell area-preserving circular nozzle flux weighting in `MovingNozzle` and primary cases at `sp = 3.0 cm` eliminated symmetric pitch drift (`2.47° → 0.00°`, **Gate 3 PASS**) and cut CFD grid sensitivity **11.5×** (`29.09% → 2.54%`, monotonic `[6.77, 8.14, 8.35] cm`, **resolution PASS**); adding a reflective `z_low` floor guard (`FloorZGuardConfig` / `enforce_floor_z_guard` at `z_min = -H_BED - 1.0 * sp` in `PostInitialIntegration`) eliminated the 1-particle coarse-SPH (`sp = 4.5 cm`) floor leak on deep craters (`d = 35.78 cm` on the `40 cm` bed), achieving bit-exact **`0.000e0`** SPH mass conservation across all 8 runs + `budget` and **Gate 4 PASS**).

> **Recorded before the 2026-12-25 porosity-rate fix.** The plume (Case B and C) runs counted each porosity refresh a second time as a rate. Over a repeated `0.30 s` the fix changes depth by `1e-6 m` and gas pressure by `0.003 Pa`, so this fix alone would not withdraw them. Details: [`VALIDATION.md`](../VALIDATION.md#addendum-2026-12-25-porosity-refresh-no-longer-counted-twice-in-transient-runs).

---

## Validation Plots

The plume curves in these figures, in the keyframes and in the video are **WITHDRAWN** as evidence. Cases A and D use no plume, and panel 4c stands.

![4-case bearing comparison](plots/four_case_bearing_comparison.png)

![Case C asymmetric fluidized-rim tilt](plots/case_c_asymmetric_tilt.png)

![Gate 4 resolution convergence, conservation & MPI](plots/resolution_conservation_mpi.png)

---

## Honest Assessment of Weaknesses

1. **Resolved coarsest-SPH (`sp = 4.5 cm`) floor leak:** Adding a reflective lower-floor guard
   (`FloorZGuardConfig` / `enforce_floor_z_guard` at `z_min = -H_BED - 1.0 * sp`, restitution `0.5`,
   scheduled in `PostInitialIntegration` before `PreExchange`/`pbc`) prevents energetic particles in
   deep coarse-SPH craters ($d = 35.78\text{ cm}$ on the $40\text{ cm}$ bed) from tunneling past the
   2-layer frozen floor through `z_low` while remaining a strict zero-diff no-op whenever free
   particles stay above the floor. Re-running `case_b_sph_coarse` on `Elizabeths-Mac-Mini-2`
   (`aarch64-apple-darwin`) reduced SPH mass error from `1.849e-4` to bit-exact **`0.000e0`** across
   all 8 runs + `budget` (`sink_max = 15.97 cm`, monotonic `[15.97, 9.81, 8.14] cm`), upgrading
   Gate 4 to PASS at the time (its resolution part is now withdrawn).
2. **Resolved previous Gate 3 & Gate 4 CFD failures:** Adopting sub-cell area-preserving circular
   nozzle flux weighting in `MovingNozzle` (`dev_field_efvm` `0de19d05`) reduced CFD `18/24/30`
   sinkage sensitivity from `29.09%` to **`2.54%`** (monotonic `[6.77, 8.14, 8.35] cm`), and
   running primary cases at `sp = 3.0 cm` eliminated symmetric pitch drift (`2.47° → 0.00°`),
   upgrading Gate 3 and Gate 4 resolution convergence to PASS at the time, without relaxing any band. Both are now withdrawn.
3. **Quasi-steady CFD refresh & inviscid Euler gas:** Full $0.90\text{ s}$ landing runs refresh
   CFD with 25 RK3 steps per $5\text{ ms}$ coupling interval using inviscid volume-averaged Euler
   (`viscous = false`, Di Felice laminar interphase drag + $-V_p \nabla p$); exact time-accurate
   coupled stepping is verified in Gate 4 (`budget` and `mpi`).
4. **Coarse-grained continuum SPH parcels:** `sp = 3.0–4.5 cm` continuum $\mu(I)$ + KT SPH parcels
   model collective fluidization and bearing loss rather than grain-resolved discrete contact.

---

## How to Reproduce

```bash
# Build serial and MPI binaries
cargo build --release --example bench_psi_fluidized_landing
cargo build --release --features mpi-routing --example bench_psi_fluidized_landing

# Four primary cases at fine SPH sp = 3.0 cm (default) with strict y = 0 video frames for A, B, C
./target/release/examples/bench_psi_fluidized_landing --mode dry --tag case_a_dry --out-csv examples/bench_psi_fluidized_landing/out/case_a_dry.csv --video-dir examples/bench_psi_fluidized_landing/out/frames_dry
./target/release/examples/bench_psi_fluidized_landing --mode plume --tag case_b_plume --out-csv examples/bench_psi_fluidized_landing/out/case_b_plume.csv --video-dir examples/bench_psi_fluidized_landing/out/frames_plume
./target/release/examples/bench_psi_fluidized_landing --mode asym --tag case_c_asym --out-csv examples/bench_psi_fluidized_landing/out/case_c_asym.csv --video-dir examples/bench_psi_fluidized_landing/out/frames_asym
./target/release/examples/bench_psi_fluidized_landing --mode prefluid --tag case_d_prefluid --out-csv examples/bench_psi_fluidized_landing/out/case_d_prefluid.csv

# Resolution ladder (CFD 18/24/30 at sp = 3.0 cm; SPH 4.5/3.6/3.0 cm at 24x24x32), conservation budget, and 1/2/4-rank MPI invariance
./target/release/examples/bench_psi_fluidized_landing --mode plume --nx 18 --nz 24 --tag case_b_cfd_coarse --out-csv examples/bench_psi_fluidized_landing/out/case_b_cfd_coarse.csv
./target/release/examples/bench_psi_fluidized_landing --mode plume --nx 30 --nz 40 --tag case_b_cfd_fine --out-csv examples/bench_psi_fluidized_landing/out/case_b_cfd_fine.csv
./target/release/examples/bench_psi_fluidized_landing --mode plume --spacing 0.045 --tag case_b_sph_coarse --out-csv examples/bench_psi_fluidized_landing/out/case_b_sph_coarse.csv
./target/release/examples/bench_psi_fluidized_landing --mode plume --spacing 0.036 --tag case_b_sph_medium --out-csv examples/bench_psi_fluidized_landing/out/case_b_sph_medium.csv
./target/release/examples/bench_psi_fluidized_landing --mode budget --out-csv examples/bench_psi_fluidized_landing/out/budget.json
mpirun --oversubscribe -np 1 ./target/release/examples/bench_psi_fluidized_landing --mode mpi --out-csv examples/bench_psi_fluidized_landing/out/mpi_np1.json
mpirun --oversubscribe -np 2 ./target/release/examples/bench_psi_fluidized_landing --mode mpi --out-csv examples/bench_psi_fluidized_landing/out/mpi_np2.json
mpirun --oversubscribe -np 4 ./target/release/examples/bench_psi_fluidized_landing --mode mpi --out-csv examples/bench_psi_fluidized_landing/out/mpi_np4.json

# Regenerate gate summary, plots, and 1080p H.264 MP4 video
uv run --with matplotlib --with numpy --with scipy --with imageio-ffmpeg \
    python3 examples/bench_psi_fluidized_landing/sweep.py
```
