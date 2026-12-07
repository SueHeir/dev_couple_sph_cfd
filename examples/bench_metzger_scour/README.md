# bench_metzger_scour — Metzger Subsonic Pipe-Jet Scour Holes

First continuum-regime plume–surface interaction (PSI) crater validation benchmark
for `dev_couple_sph_cfd` (`sph_cfd::volfrac`), coupling a 3-D volume-averaged
compressible Euler solver (`dev_field_efvm` + `peri_cfd`) to a continuum μ(I)
granular SPH bed (`dev_soil_sph`, never discrete DEM) via Di Felice (1994)
interphase drag and `-V_p ∇p` pressure-gradient forcing.

No erosion threshold or empirical scour-rate law is hard-coded: crater excavation
emerges directly from interphase drag and pressure-gradient forces acting on the
granular SPH bed.

## Primary References

1. **P. T. Metzger, R. C. Latta III, J. M. Schuler, and C. D. Immer**, *"Craters
   Formed in Granular Beds by Impinging Jets of Gas,"* AIP Conf. Proc.
   **1145**(1):767–770 (2009), doi:10.1063/1.3180041, arXiv:0905.4851.
2. **P. T. Metzger**, *"Reduced Gravity Experiment Data for Scour Hole Formation
   Including Raw Videos,"* Zenodo (2024-02-02), doi:10.5281/zenodo.10611667
   (22 per-run `.txt` files committed under `data/zenodo_10611667/` with SHA-256
   and MD5 provenance in [`data/PROVENANCE.md`](data/PROVENANCE.md)).
3. **T. Stubbs and M. Mehta**, *"Scaling of Plume-Surface Interaction Crater
   Formation to Flight Scale,"* NASA NTRS 20250011216 (2025), Sec. III.D.
4. **R. Di Felice**, *"The voidage function for fluid-particle interaction
   systems,"* Int. J. Multiphase Flow **20**(1):153–159 (1994).

## Setup & Parameters

Because `sph_cfd::volfrac` operates on 3-D Cartesian `UniformMesh` grids (no
axisymmetric cylindrical SPH/CFD mode exists yet), the pipe jet is modeled in
full 3-D (`10 cm × 10 cm × 12.42 cm` domain; bed depth `H_bed = 4.8 cm`, jet
stand-off `H = 7.62 cm`), with a separate half-domain viewing-window run
(`--half-window`) to bound wall-friction and confinement effects.

| Parameter | Value | Provenance |
|---|---|---|
| Pipe inner diameter `D` | `0.95 cm` | **CITED** (Metzger 2009; Stubbs & Mehta 2025) |
| Nozzle stand-off height `H` | `7.62 cm` (`H/D = 8.0`) | **CITED** (Metzger 2009; Stubbs & Mehta 2025) |
| Jet exit velocity `U_jet` | `30.0 m/s` (momentum-conserving sub-cell BC) | **CITED** (Stubbs & Mehta 2025 Sec. III.D; 34 m/s in Metzger 2009 Fig. 2–3) |
| Ambient pressure `p_amb` | `101.325 kPa` | **CITED** (`101 kPa`, Metzger 2009 / Stubbs & Mehta 2025) |
| Ambient gas temperature `T_amb` | `293.0 K` (air/N₂, `μ = 1.81e-5 Pa·s`) | **ASSUMED** (room temperature) |
| Gravity sweep `g` | `1.67, 3.73, 9.81, 17.66 m/s²` | **CITED** (Zenodo 10611667 Lunar/Mars/Earth/Hyper) |
| Sand grain diameter `d_p` | `275 µm` (midpoint of `250–300 µm`) | **CITED** (Zenodo 10611667 / Stubbs & Mehta 2025) |
| Grain solid density `ρ_s` | `2650 kg/m³` | **ASSUMED** (quartz sand) |
| Initial bed bulk density `ρ_b` | `1590 kg/m³` (`ε_0 = 0.40`) | **ASSUMED** (loose-to-medium quartz sand) |
| μ(I) rheology (`μ_s, μ_2, I_0`) | `0.65` (`φ = 33.0°`), `0.91`, `0.28`, cohesion `c = 0` | **ASSUMED** (dry quartz sand; Zenodo window outer slope ~`36°`) |
| SPH bulk modulus `K` | `5.0e4 Pa` (`c_sph ≈ 5.6 m/s`) | **ASSUMED** (weakly compressible SPH, matching `jet_crater/config.toml`) |
| Baseline discretization | CFD `24×24×28`, SPH `sp = 4.0 mm` (`7500` free parcels), `dt_sph = 4e-5 s`, `couple_dt = 5 ms` | Numerical baseline (converged in Gate 5) |

## Evidence Tier

**Experiment** (22 primary measured time series from Zenodo 10611667 across 4
gravities) + **scaling law** (`d = a ln(bt+1)` and `dV/dt ∝ g⁻¹`) + **resolution
convergence** (SPH & CFD) + **negative control** (`GranularDragLaw::Zero`).

## Pre-Registered Pass Bands & Results (Never Relaxed)

Executed in `--release` mode on **`Elizabeths-Mac-Mini`** and
**`Elizabeths-Mac-Mini-2`** (`aarch64-apple-darwin`).

| Gate | Observable | Pre-registered pass band | Measured result | Status |
|---|---|---|---|---|
| **Gate 1** | 1-g crater depth `d(t)` vs Zenodo run-to-run scatter (`t ∈ [0.25, 1.00] s`) | `≥ 80%` of samples inside Zenodo 1-g `[d_min, d_max]` | `0.0%` in band; `d(1.00 s) = 2.83 cm` vs Zenodo `1.06 cm` (`[1.00, 1.11] cm`, rel RMSE `2.39`) | **FAIL (honest)** |
| **Gate 2** | 1-g logarithmic fit `d = a ln(bt + 1)` | `R² ≥ 0.85`; `a` within `±35%` of `0.426 cm`; `b` within `2.0×` of `10.81 /s` | `R² = 0.884` (**PASS**); `b = 12.69 /s` (`1.174×`, **PASS**); `a = 1.166 cm` (`2.73×`, **FAIL**) | **FAIL (honest)** |
| **Gate 3** | 1-g volumetric erosion rate `dV/dt` | Within `±50%` of Zenodo 1-g `1.15 ± 0.12 cm³/s` | `15.50 cm³/s` (`13.5×`, consistent with `a³ b` scaling) | **FAIL (honest)** |
| **Gate 4** | Gravity sweep (`1.67 / 3.73 / 9.81 / 17.66 m/s²`) erosion-rate trend | Monotonic `d(g)` & `dV/dt(g)` decrease; `p ∈ [-1.30, -0.50]` in `dV/dt ∝ g^p` | Monotonic `d = 4.40 > 4.39 > 2.83 > 1.74 cm`; `dV/dt = 85.8 > 45.2 > 15.5 > 8.1 cm³/s`; **`p = -1.014`** (vs Zenodo `-0.763`, theory `-1.000`) | **PASS** |
| **Gate 5** | SPH & CFD resolution convergence (`t = 0.60 s`, 1 g) | Fine-to-medium `|Δd|/d_med ≤ 25%` for both SPH and CFD | SPH (`5.0 / 4.0 / 3.3 mm`): `2.09 / 2.56 / 3.02 cm` (`18.0%`); CFD (`16³ / 24³ / 32³`): `1.36 / 2.56 / 2.16 cm` (`15.6%`) | **PASS** |
| **Gate 6** | Mass conservation including eroded grains | `max |M(t) - M(0)| / M(0) ≤ 1e-12` across all runs | **`0.000e0`** (bit-exact) on 7/10 runs (`earth_1g`, `hyper_18g`, `conv_sph_coarse`, `conv_sph_fine`, `conv_cfd_coarse`, `conv_cfd_fine`, `ctrl_severed`); non-zero ejecta/boundary escape on `mars_038g` (`9.333e-4`, 7/7500), `earth_1g_half_win` (`4.167e-3`, 15/3600), and `lunar_017g` (`9.067e-3`, 68/7500) | **FAIL (honest)** |
| **Gate 7** | Severed-drag negative control (`GranularDragLaw::Zero`, 1 g) | `d_max < 1.0 mm` and `max_eroded == 0` | `d_max = 0.000 cm`, `0/7500` eroded, `mass_err = 0.000e0` | **PASS** |

- **Overall verdict:** **FAIL (honest physics & domain-ceiling findings; no pass band relaxed)**.

### Half-Domain Viewing-Window Wall-Friction Bound (1 g)

Metzger's experiments are half-domain behind a viewing window (`y = 0`). Comparing
our full 3-D run (`earth_1g`) against a half-domain run with frozen SPH window
particles at `y ≤ 0` and `SlipWall` CFD BC (`earth_1g_half_win`) at `t = 1.00 s`:

- **Volumetric erosion rate `dV/dt`:** `15.50 cm³/s` (full 3-D) vs `12.66 cm³/s`
  (half-window, **`-18.3%`**).
- **Centerline depth `d`:** `2.83 cm` (full 3-D) vs `3.66 cm` (half-window,
  **`+29.2%`**), while outer width narrows (`4.53 → 3.54 cm`, `-21.9%`).
- **Interpretation:** Window confinement inhibits lateral avalanching across
  `y = 0` and channels gas momentum downward along the `SlipWall` glass plane;
  true glass-grain friction is lower than rough frozen-SPH wall friction, so the
  real experimental window effect on `dV/dt` is bounded to `O(10–20%)`, while
  centerline depth is significantly sensitive to boundary treatment at `y = 0`.

## Honest Assessment of Weaknesses & Physical Diagnosis

1. **2.7× deeper 1-g length scale `a` (`1.17` vs `0.43 cm`) and `13.5×` higher `dV/dt`:**
   Two unmodeled physical effects account for this offset:
   - *Inviscid Euler jet (`viscous = false`, no turbulence model):* At `H/D = 8.0`,
     a real turbulent round jet entrains ambient air and decays to `u_c / U_e ≈ 0.77`
     (`q_c / q_e ≈ 0.60`), whereas inviscid Euler delivers nearly undiluted core
     dynamic pressure directly onto the bed.
   - *Coarse-grained continuum SPH (`spacing = 4.0 mm = 14.5 d_p`) with bulk
     Di Felice drag + `-V_p ∇p`:* The full stagnation pressure gradient acts on
     the top 1–2 continuum parcel layers, driving rapid diffusion-driven bulk
     shearing rather than grain-by-grain surface saltation (consistent with the
     continuum-vs-discrete finding in Gate 6 `bench_vf_wall_jet_shields`).
   - Remarkably, the **logarithmic functional form (`R² = 0.884`)**, **inverse
     time scale (`b = 12.69` vs `10.81 /s`, `1.174×`)**, and **gravity
     scaling exponent (`dV/dt ∝ g⁻¹·⁰¹⁴` vs theory `g⁻¹`)** all emerge
     quantitatively without calibration.
2. **Ceiling/boundary ejecta escape (Gate 6) & floor proximity:** At
   Lunar (`1.67 m/s²`) and Mars (`3.73 m/s²`) gravity, `0.907%` (`68/7500`) and
   `0.093%` (`7/7500`) of airborne ejecta flew above the SPH domain ceiling
   `z_dom_hi = 9.62 cm`, and in the half-domain viewing-window run (`earth_1g_half_win`),
   `0.417%` (`15/3600`) exited the fixed `y`/`z` domain boundaries; at reduced
   gravity the crater depth also reached `4.40 cm` near the `4.8 cm` bed floor (`H_bed`).
   Raising `z_dom_hi` to `0.35 m` and `H_bed` to `0.07 m` (or tracking escaped
   ejecta mass) is tracked as a follow-up.
3. **Simulation window (`t ≤ 1.00 s`) vs full Zenodo duration (`4–15 s`):**
   Covers the onset and early logarithmic period (`0.25–1.00 s`), not the late
   asymptotic plateau (`t > 5 s`).
4. **3-D Cartesian vs axisymmetric:** No axisymmetric cylindrical SPH/CFD mode
   is available yet in `sph_cfd::volfrac`; `24×24×28` resolves the `0.95 cm`
   pipe across ~`2.3` cells (verified against `32×32×36` in Gate 5, `15.6%`).

## Committed Plots & Side-by-Side Video

- ![1-g crater depth, width, volume vs Zenodo 10611667](plots/crater_1g_vs_zenodo.png)
- ![Reduced- and hyper-gravity sweep vs Zenodo 10611667](plots/gravity_sweep_scaling.png)
- ![SPH & CFD convergence, half-window bound, negative control](plots/resolution_convergence_and_window.png)
- **Side-by-side comparison video (101 frames, `t = 0.00–1.00 s`, H.264 MP4):**
  [`plots/metzger_scour_comparison.mp4`](plots/metzger_scour_comparison.mp4)

## How to Run

```bash
# Single 1-g run (writes CSV + centerline slice frames)
cargo run --release --example bench_metzger_scour -- \
    --g 9.81 --u-jet 30.0 --t-end 1.0 --out-csv examples/bench_metzger_scour/out/earth_1g.csv

# Regenerate all plots, video, and PASS/FAIL summary from out/*.csv
uv run --with matplotlib --with numpy --with scipy --with imageio-ffmpeg \
    python3 examples/bench_metzger_scour/sweep.py
```
