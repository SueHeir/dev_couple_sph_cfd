# `bench_psi_fluidized_landing` — Coupled PSI Fluidized-Regolith Landing & Bearing Capacity

Coupled 3-D plume–surface interaction (PSI) fluidized-regolith landing benchmark built on top of
the cleaned `crates/sph_cfd` crate (`sph_cfd::volfrac` + `sph_cfd::lander`), directly extending
`dev_soil_sph/examples/footpad` (driven rigid footpad + `SphPlateForce` bearing-sinkage) and
`dev_soil_sph/examples/defluidization` (two-branch granular stress handoff: dilated $\rho < \rho_c$
collisional $p_{\text{KT}}(T)$ vs consolidated $\rho \ge \rho_c$ enduring-contact $\mu(I)$).

## Headline 1080p H.264 Video & Keyframes

- **1080p H.264 MP4 (`1920×1080`, 24 fps, 2.31 MB < 15 MB):**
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
and `mini-2` / `Elizabeths-Mac-Mini-2`, `aarch64-apple-darwin`).

| Gate | Observable | Pre-declared pass band | Measured result | Verdict |
|---|---|---|---|---|
| **Gate 1** | Direct footpad–SPH contact in $y = 0$ slice | Dry $F_{\text{tot,max}} > mg$ ($130.6\text{ N}$), $F_{y=0,\max} > 0.35\,mg$, local $y=0$ disp $\ge 0.8\text{ cm}$; Plume $F_{y=0,\max} > 0$, disp $\ge 1.5\text{ cm}$ | Dry $F_{\text{tot,max}} = \mathbf{288.6\text{ N}}$, $F_{y=0,\max} = \mathbf{144.3\text{ N}}$, $\Delta r_{y=0,\max} = \mathbf{1.93\text{ cm}}$; Plume $F_{y=0,\max} = \mathbf{76.4\text{ N}}$, $\Delta r_{y=0,\max} = \mathbf{29.01\text{ cm}}$ | **PASS** |
| **Gate 2** | Plume fluidization bearing drop, post-MECO recovery & Case D bridge | $z_{\text{fluid}} - z_{\text{dry}} \ge 1.5\text{ cm}$, $z_{\text{fluid}}/z_{\text{dry}} \ge 1.30$, $\rho/\rho_c$ drop $> 0.01$ or contact-frac drop $> 10\%$, $|v_{z,\text{end}}| < 0.20\text{ m/s}$, Case D $z_{\text{prefluid}} > z_{\text{dry}}$ & contact handoff $> +5\%$ | Dry $z_{\max} = \mathbf{1.66\text{ cm}}$ vs Live Plume $\mathbf{13.58\text{ cm}}$ (**$8.16\times$**, $+11.91\text{ cm}$); under-pad $p_{\text{gran}}$ drops **$85.7\%$** ($1239 \to 177\text{ Pa}$), $\rho/\rho_c: 1.003 \to \mathbf{0.857} \to 0.996$, contact frac **$100\% \to 7.1\% \to 79.9\%$**, $v_{z,\text{end}} = -0.080\text{ m/s}$, $F_{\text{end}} = 153.5\text{ N}$; Case D $z_{\max} = \mathbf{14.21\text{ cm}}$, contact handoff **$0.0\% \to 93.0\%$** | **PASS** |
| **Gate 3** | Asymmetric fluidized-rim tilt (Case C vs symmetric Case B) | $\Delta z_C \ge 1.5\text{ cm}$, $\Delta z_C > 3\,\Delta z_B$, $|\theta_C| \ge 3.0^\circ$, $|\theta_C| > 5\,|\theta_B|$ | Case C $\Delta z_{\max} = \mathbf{4.58\text{ cm}}$ ($z_L = 13.47\text{ cm}$ vs $z_R = 8.88\text{ cm}$), $\theta_{\max} = \mathbf{-5.98^\circ}$ (tip margin **$0.766$** vs $\theta_{\text{tip}} = 25.56^\circ$); fails strict $3\times$/$5\times$ ratio vs medium-grid Case B ($1.90\text{ cm}$, $2.47^\circ$ lattice-drift; fine SPH `sp=3.0 cm` Case B has **$0.00^\circ$ / $0.00\text{ cm}$**) | **FAIL (honest)** |
| **Gate 4** | Conservation, positivity, resolution convergence & MPI invariance | SPH mass err $\le 10^{-12}$, gas budget & drag sym $\le 10^{-12}$, `n_cov, n_fresh > 0`, strict positivity, MPI 1/2/4 $\le 10^{-11}$, fine-to-medium CFD & SPH sinkage diff $\le 25\%$ | SPH mass err **`0.000e0`** (all 8/8 runs); gas budget: mass **`1.07e-13`**, mom **`9.47e-15`**, energy **`2.33e-15`**, drag sym **`3.63e-15`**, `n_cov=24, n_fresh=24` (**PASS**); positivity $0$ NaNs (**PASS**); MPI 1/2/4 **`2.03e-12`** (**PASS**); SPH convergence (`4.5/3.6/3.0 cm`): `[26.18, 13.58, 12.09] cm`, diff **`10.97%`** (**PASS**); CFD convergence (`18/24/30`): `[8.57, 13.58, 9.63] cm`, diff **`29.09%`** vs `25%` | **FAIL (honest)** |

- **Overall verdict:** **2 / 4 PASS, 2 / 4 HONEST FAIL** (never relaxed bands: conservation, positivity, MPI invariance, SPH convergence, direct $y=0$ footpad contact, $8.16\times$ plume-fluidized sinkage increase, $100\% \to 7.1\% \to 79.9\%$ two-branch de-fluidization recovery, Case D bridge, and $-5.98^\circ$ / $4.58\text{ cm}$ asymmetric rim tilt all hold cleanly; medium-grid $24\times 24\times 32$ Cartesian nozzle staircasing yields $29.1\%$ CFD sinkage sensitivity and $2.47^\circ$ symmetric lattice drift vs $0.00^\circ$ at fine SPH `sp = 3.0 cm`).

---

## Validation Plots

![4-case bearing comparison](plots/four_case_bearing_comparison.png)

![Case C asymmetric fluidized-rim tilt](plots/case_c_asymmetric_tilt.png)

![Gate 4 resolution convergence, conservation & MPI](plots/resolution_conservation_mpi.png)

---

## Honest Assessment of Weaknesses

1. **Cartesian staircased nozzle area sensitivity (Gate 4 CFD `29.1%` vs `25%`):** On the
   `18×18×24`, `24×24×32`, and `30×30×40` uniform Cartesian grids, staircasing of the circular
   $R_e = 0.08\text{ m}$ nozzle shifts the discrete exit area and plume momentum flux across grid
   levels, producing non-monotonic sinkage `[8.57, 13.58, 9.63] cm` (`29.1%` fine-to-medium diff).
   Cut-cell or higher-resolution nozzle discretization is needed to tighten CFD grid convergence.
2. **Medium-grid symmetric lattice drift (Gate 3 ratio):** At `sp = 3.6 cm` (`24×24×32`), symmetric
   Case B develops a $+2.47^\circ$ pitch drift (`1.90 cm` differential sinkage) from discrete
   footpad-to-particle lattice phasing, whereas fine SPH (`sp = 3.0 cm`, 24,064 particles)
   recovers exact `0.00 deg` symmetry. Running Case B & C at `sp = 3.0 cm` eliminates this drift
   at ~2× runtime cost.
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

# Four primary cases (with strict y = 0 video frames for A, B, C)
./target/release/examples/bench_psi_fluidized_landing --mode dry --tag case_a_dry --out-csv examples/bench_psi_fluidized_landing/out/case_a_dry.csv --video-dir examples/bench_psi_fluidized_landing/out/frames_dry
./target/release/examples/bench_psi_fluidized_landing --mode plume --tag case_b_plume --out-csv examples/bench_psi_fluidized_landing/out/case_b_plume.csv --video-dir examples/bench_psi_fluidized_landing/out/frames_plume
./target/release/examples/bench_psi_fluidized_landing --mode asym --tag case_c_asym --out-csv examples/bench_psi_fluidized_landing/out/case_c_asym.csv --video-dir examples/bench_psi_fluidized_landing/out/frames_asym
./target/release/examples/bench_psi_fluidized_landing --mode prefluid --tag case_d_prefluid --out-csv examples/bench_psi_fluidized_landing/out/case_d_prefluid.csv

# Resolution ladder, exact conservation budget, and 1/2/4-rank MPI invariance
./target/release/examples/bench_psi_fluidized_landing --mode plume --nx 18 --nz 24 --tag case_b_cfd_coarse --out-csv examples/bench_psi_fluidized_landing/out/case_b_cfd_coarse.csv
./target/release/examples/bench_psi_fluidized_landing --mode plume --nx 30 --nz 40 --tag case_b_cfd_fine --out-csv examples/bench_psi_fluidized_landing/out/case_b_cfd_fine.csv
./target/release/examples/bench_psi_fluidized_landing --mode plume --spacing 0.045 --tag case_b_sph_coarse --out-csv examples/bench_psi_fluidized_landing/out/case_b_sph_coarse.csv
./target/release/examples/bench_psi_fluidized_landing --mode plume --spacing 0.030 --tag case_b_sph_fine --out-csv examples/bench_psi_fluidized_landing/out/case_b_sph_fine.csv
./target/release/examples/bench_psi_fluidized_landing --mode budget --out-csv examples/bench_psi_fluidized_landing/out/budget.json
mpirun --oversubscribe -np 1 ./target/release/examples/bench_psi_fluidized_landing --mode mpi --out-csv examples/bench_psi_fluidized_landing/out/mpi_np1.json
mpirun --oversubscribe -np 2 ./target/release/examples/bench_psi_fluidized_landing --mode mpi --out-csv examples/bench_psi_fluidized_landing/out/mpi_np2.json
mpirun --oversubscribe -np 4 ./target/release/examples/bench_psi_fluidized_landing --mode mpi --out-csv examples/bench_psi_fluidized_landing/out/mpi_np4.json

# Regenerate gate summary, plots, and 1080p H.264 MP4 video
uv run --with matplotlib --with numpy --with scipy --with imageio-ffmpeg \
    python3 examples/bench_psi_fluidized_landing/sweep.py
```
