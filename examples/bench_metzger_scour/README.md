# bench_metzger_scour — Metzger Subsonic Pipe-Jet Scour Holes

First continuum-regime plume–surface interaction (PSI) crater validation benchmark
for `dev_couple_sph_cfd` (`sph_cfd::volfrac`), coupling a 3-D volume-averaged
compressible viscous RANS SST solver (`dev_field_efvm` `viscous = true` +
`cfd_turbulence::SstPlugin` + `peri_cfd`) to a continuum μ(I) granular SPH bed
(`dev_soil_sph`, never discrete DEM) via Di Felice (1994) interphase drag and
`-V_p ∇p` pressure-gradient forcing.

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
full 3-D (`10 cm × 10 cm × 14.82 cm` CFD domain; bed depth `H_bed = 7.2 cm`,
jet stand-off `H = 7.62 cm`, SPH ceiling `z_dom_hi = 0.40 m`), with a separate
half-domain viewing-window run (`--half-window`, frozen walls to `z = 0.20 m`)
to bound wall-friction and confinement effects.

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
| Baseline discretization | CFD `24×24×34` (`viscous = true`, `SstPlugin` `SST-Vm`, `WallDistanceSpec::None`, `I_jet = 5%`, `l_t = 0.07 D`), SPH `sp = 4.0 mm` (`11250` free parcels, `H_bed = 7.2 cm`, `z_dom_hi = 0.40 m`), `dt_sph = 4e-5 s`, `couple_dt = 5 ms` | Numerical baseline |

## Evidence Tier

**Experiment** (22 primary measured time series from Zenodo 10611667 across 4
gravities) + **scaling law** (`d = a ln(bt+1)` and `dV/dt ∝ g⁻¹`) + **resolution
convergence** (SPH & CFD) + **negative control** (`GranularDragLaw::Zero`).

## Pre-Registered Pass Bands & Results (Never Relaxed)

Executed in `--release` mode on **`Elizabeths-Mac-Mini`** and
**`Elizabeths-Mac-Mini-2`** (`aarch64-apple-darwin`).

| Gate | Observable | Pre-registered pass band | Measured result (viscous + RANS SST, `H_bed = 7.2 cm`, `z_dom_hi = 0.40 m`) | Status |
|---|---|---|---|---|
| **Gate 1** | 1-g crater depth `d(t)` vs Zenodo run-to-run scatter (`t ∈ [0.25, 1.00] s`) | `≥ 80%` of samples inside Zenodo 1-g `[d_min, d_max]` | `0.0%` in band; `d(1.00 s) = 0.00 cm` vs Zenodo `1.06 cm` (`[1.00, 1.11] cm`) — outer-SST round-jet over-decay (`wc_bed = 10.7 m/s` vs empirical `22 m/s`) drops `q_c` below 1-g scour threshold | **FAIL (honest)** |
| **Gate 2** | 1-g logarithmic fit `d = a ln(bt + 1)` | `R² ≥ 0.85`; `a` within `±35%` of `0.426 cm`; `b` within `2.0×` of `10.81 /s` | `R² = 0.035` (**FAIL**); `b = 0.050 /s` (**FAIL**); `a = 0.291 cm` (degenerate near-zero depth) | **FAIL (honest)** |
| **Gate 3** | 1-g volumetric erosion rate `dV/dt` | Within `±50%` of Zenodo 1-g `1.15 ± 0.12 cm³/s` | `0.004 cm³/s` (sub-threshold at 1 g) | **FAIL (honest)** |
| **Gate 4** | Gravity sweep (`1.67 / 3.73 / 9.81 / 17.66 m/s²`) erosion-rate trend | Monotonic `d(g)` & `dV/dt(g)` decrease; `p ∈ [-1.30, -0.50]` in `dV/dt ∝ g^p` | Lunar `1.45 cm` (`27.9 cm³/s`, `R² = 0.959`) > Mars `0.99 cm` (`5.15 cm³/s`) > Earth `0.00 cm` = Hyper `0.00 cm`; `p = -7.17` (steep cutoff because 1 g / 1.8 g fall below threshold) | **FAIL (honest)** |
| **Gate 5** | SPH & CFD resolution convergence (`t = 0.60 s`, 1 g) | Fine-to-medium `|Δd|/d_med ≤ 25%` for both SPH and CFD | SPH (`5.0 / 4.0 / 3.3 mm`): `0.00 / 0.00 / 0.00 cm` (`0.0%`); CFD (`16×16×24 / 24×24×34 / 32×32×44`): `0.28 / 0.00 / 0.00 cm` (`0.0%`) — trivially satisfied due to sub-threshold 1-g jet | **PASS (caveated)** |
| **Gate 6** | Mass conservation including eroded grains | `max |M(t) - M(0)| / M(0) ≤ 1e-12` across all runs | **`0.000e0`** (bit-exact) across **10/10 runs** — raising `z_dom_hi` to `0.40 m`, `H_bed` to `0.072 m`, and `--half-window` walls to `0.20 m` completely eliminated all ejecta escape | **PASS** |
| **Gate 7** | Severed-drag negative control (`GranularDragLaw::Zero`, 1 g) | `d_max < 1.0 mm` and `max_eroded == 0` | `d_max = 0.000 cm`, `0/11250` eroded, `mass_err = 0.000e0` | **PASS** |

- **Overall verdict:** **FAIL (honest RANS round-jet spreading finding; Gate 6 mass conservation now PASSES bit-exact across 10/10 runs; no pass band relaxed)**.
- *Provenance note:* `lunar_017g.csv` and `conv_sph_fine.csv` were reconstructed from their full Mac stdout logs (`Elizabeths-Mac-Mini` / `Elizabeths-Mac-Mini-2`) at 25-couple cadence because concurrent `mac-run` rsyncs overwrote the shared remote `out/` directory before `--pull`; the other 8 CSVs and 101 `video_earth_1g` frames were pulled directly from the Macs.

## Honest Assessment of Weaknesses & Physical Diagnosis

1. **Inviscid vs outer-SST bracketing of the 1-g Metzger crater (Pope 1978 round-jet anomaly):**
   - *Previous inviscid Euler (`viscous = false`):* Delivered nearly undiluted core velocity `wc_bed = 33.8 m/s` (`u_c / U_e = 1.13`) at `H/D = 8.0`, over-predicting 1-g crater depth by `2.7×` (`d = 2.83 cm`, `a = 1.17 cm` vs Zenodo `1.06 cm`, `a = 0.43 cm`).
   - *Current viscous + RANS SST (`SstPlugin`, `WallDistanceSpec::None` -> outer `k-ε` mode, `I_jet = 5%`, `l_t = 0.07 D`):* Decayed centerline velocity at `H/D = 8.0` down to **`wc_bed = 10.4–14.7 m/s`** (`u_c / U_e = 0.35–0.49`, `mut/mu ≈ 550–5600`), compared to the empirical turbulent round-jet decay `u_c / U_e ≈ 0.72–0.77` (`21.8–23.1 m/s`). This is the classic **Pope (1978) round-jet / plane-jet anomaly** of unmodified two-equation `k-ε` / outer SST (over-predicting round-jet spreading by ~35–40%), compounded by Cartesian nozzle-cell diffusion across `~2.3` cells. The resulting `5–8×` reduction in stagnation dynamic pressure `q_c` drops 1-g and 1.8-g below incipient scour while Lunar (`1.45 cm`, `R² = 0.959`) and Mars (`0.99 cm`) still excavate cleanly.
   - *Key takeaway:* Inviscid Euler (`2.83 cm`) and unmodified outer-SST (`0.00 cm`) **bracket** the experimental 1-g crater (`1.06 cm`), confirming turbulent jet decay at `H/D = 8` as the dominant lever and motivating a **Pope (1978) vortex-stretching round-jet correction** (or axisymmetric cylindrical RANS SST) in `dev_field_efvm::cfd_turbulence`.
2. **Gate 6 resolved:** Raising `z_dom_hi = 0.40 m`, `H_bed = 0.072 m`, and `--half-window` frozen walls to `0.20 m` eliminated all reduced-g and half-window ejecta escape (`max |ΔM|/M(0) = 0.000e0` across all 10 runs) and eliminated floor proximity (`1.45 cm` vs `7.2 cm` bed at Lunar `0.17 g`).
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
