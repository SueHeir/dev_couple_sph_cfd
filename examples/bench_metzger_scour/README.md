# bench_metzger_scour — Metzger Subsonic Pipe-Jet Scour Holes

First continuum-regime plume–surface interaction (PSI) crater validation benchmark
for `dev_couple_sph_cfd` (`sph_cfd::volfrac`), coupling a 3-D volume-averaged
compressible viscous + Menter $k$–$\omega$ SST RANS solver (`dev_field_efvm` +
`cfd_turbulence` + `peri_cfd`) to a continuum μ(I) granular SPH bed (`dev_soil_sph`,
never discrete DEM) via Di Felice (1994) interphase drag and `-V_p ∇p`
pressure-gradient forcing.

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
| Baseline discretization | CFD `32×32×36` (RANS SST, `I = 5%`, `ω_amb = U_e/D`, porous-bed `μ_t = 0` for `ε < 0.90`), SPH `sp = 4.0 mm` (`7500` free parcels, `z_dom_hi = 0.35 m`), `dt_sph = 4e-5 s`, `couple_dt = 5 ms` | Numerical baseline (CFD jet speed converged across `24³ / 32³ / 40³`: `11.4 / 18.8 / 18.9 m/s`) |

## Evidence Tier

**Experiment** (22 primary measured time series from Zenodo 10611667 across 4
gravities) + **scaling law** (`d = a ln(bt+1)` and `dV/dt ∝ g⁻¹`) + **resolution
convergence** (SPH & CFD) + **negative control** (`GranularDragLaw::Zero`).

## Pre-Registered Pass Bands & Results (Never Relaxed)

Executed in `--release` mode on **`Elizabeths-Mac-Mini`** and
**`Elizabeths-Mac-Mini-2`** (`aarch64-apple-darwin`).

### Turbulent RANS SST Baseline (`32×32×36`, `sp = 4.0 mm`, `z_dom_hi = 0.35 m`)

| Gate | Observable | Pre-registered pass band | Measured result | Status |
|---|---|---|---|---|
| **Gate 1** | 1-g crater depth `d(t)` vs Zenodo run-to-run scatter (`t ∈ [0.25, 1.00] s`) | `≥ 80%` of samples inside Zenodo 1-g `[d_min, d_max]` | `0.0%` in band; `d(1.00 s) = 0.066 cm` vs Zenodo `1.06 cm` (`[1.00, 1.11] cm`, rel RMSE `0.984`; below coarse-parcel yield) | **FAIL (honest)** |
| **Gate 2** | 1-g logarithmic fit `d = a ln(bt + 1)` | `R² ≥ 0.85`; `a` within `±35%` of `0.426 cm`; `b` within `2.0×` of `10.81 /s` | `R² = 0.298` (**FAIL**); `a = 0.842 cm` (`1.97×`, **FAIL**); `b = 0.050 /s` (`0.0046×`, **FAIL**) — incipient surface dimpling only | **FAIL (honest)** |
| **Gate 3** | 1-g volumetric erosion rate `dV/dt` | Within `±50%` of Zenodo 1-g `1.15 ± 0.12 cm³/s` | `0.0075 cm³/s` (`-99.3%`; zero full-parcel excavation at 1 g) | **FAIL (honest)** |
| **Gate 4** | Gravity sweep (`1.67 / 3.73 / 9.81 / 17.66 m/s²`) erosion-rate trend | Monotonic `d(g)` & `dV/dt(g)` decrease; `p ∈ [-1.30, -0.50]` in `dV/dt ∝ g^p` | Monotonic `d = 2.18 > 1.28 > 0.07 > 0.00 cm` (**Lunar `2.18 cm` & Mars `1.28 cm` match Zenodo depths**); `dV/dt = 51.0 > 16.3 > 0.0075 > 0.0 cm³/s`; `p = -7.43` (threshold cutoff at 1 g) | **FAIL (honest)** |
| **Gate 5** | SPH & CFD resolution convergence (`t = 0.60 s`, 1 g) | Fine-to-medium `|Δd|/d_med ≤ 25%` for both SPH and CFD | SPH (`5.0 / 4.0 / 3.3 mm`): `0.000 / 0.000 / 0.050 cm` (incipient erosion starts at `3.3 mm`, `5` eroded parcels); CFD (`24³ / 32³ / 40³`): `0.066 / 0.000 / 0.000 cm` (jet speed `w_bed` converged: `11.4 / 18.8 / 18.9 m/s`) | **FAIL (honest)** |
| **Gate 6** | Mass conservation including eroded grains | `max |M(t) - M(0)| / M(0) ≤ 1e-12` across all runs | **`0.000e0` (bit-exact) on all 10/10 runs** (raised `z_dom_hi = 0.35 m` and `wall_top = H_JET` eliminated all ejecta escape) | **PASS** |
| **Gate 7** | Severed-drag negative control (`GranularDragLaw::Zero`, 1 g) | `d_max < 1.0 mm` and `max_eroded == 0` | `d_max = 0.000 cm`, `0/7500` eroded, `mass_err = 0.000e0` | **PASS** |

- **Overall verdict:** **FAIL (honest two-regime physics finding; Gate 6 fixed to bit-exact PASS; no pass band relaxed)**.

### Physics & Coupling Ablation Matrix (1 g, `t = 0.60 s`, `sp = 4.0 mm`)

| Configuration | Grid | `w_bed` [m/s] | `p_stag` [Pa] | `μ_t / μ` | `d(0.60 s)` [cm] | `V(0.60 s)` [cm³] | Finding |
|---|---|---|---|---|---|---|---|
| Inviscid Euler + Di Felice + `-V_p ∇p` (PR #8) | `24×24×28` | ~30 | ~560 | `0` | `2.56` (`2.83` at `1 s`) | ~14.8 (at `1 s`) | Undecayed core; `2.7×` too deep at 1 g |
| Laminar NS + Di Felice + `-V_p ∇p` | `24×24×28` | `30.7` | `597` (peak) | `0` | `3.36` | `16.64` | Molecular viscosity alone (`Re_D = 18,900`) does not decay free jet |
| Euler + Di Felice, **no `-V_p ∇p`** | `24×24×28` | `30.9` | `562` (peak) | `0` | `2.16` | `8.25` | Removing `-V_p ∇p` cuts excavated volume by `~50%` (separates bulk pressure-gradient shearing from drag) |
| Euler + **Gidaspow** + `-V_p ∇p` | `24×24×28` | `31.6` | `617` (peak) | `0` | `2.96` | `16.38` | Drag-law choice changes depth `+15%`, volume `< 2%` |
| **RANS SST** + Di Felice + `-V_p ∇p` | `24×24×28` | `11.4` | `146` | `572` | `0.066` | `0.00` | Coarse nozzle (`2.3` cells/`D`) + SST over-decays jet |
| **RANS SST** + Di Felice + `-V_p ∇p` (baseline) | `32×32×36` | `18.8` | `205` | `478` | `0.000` (`0.066` at `1 s`) | `0.00` | Converged SST jet (`0.63 U_e`); below 1-g `4 mm` parcel yield, craters cleanly at Lunar (`2.18 cm`) & Mars (`1.28 cm`) |
| **RANS SST** + Di Felice + `-V_p ∇p` (fine CFD) | `40×40×44` | `18.9` | `189` | `568` | `0.000` | `0.00` | Confirms CFD jet convergence (`18.8 → 18.9 m/s`) |
| **RANS SST** + Di Felice + `-V_p ∇p` (fine SPH `3.3 mm`) | `32×32×36` | `17.4` | `182` | `524` | `0.050` | `0.00` | Finer parcel spacing lowers `ρ_b g sp` by `18%`, initiating incipient erosion (`5/12600` parcels) |

### Half-Domain Viewing-Window Bound (1 g, RANS SST `32×32×36`)

At `t = 1.00 s`, both full 3-D (`d = 0.066 cm`) and half-window (`d = 0.064 cm`, `-3.9%`) sit just below the 1-g bulk-parcel yield threshold with `mass_err = 0.000e0` (window wall raised to `H_JET`, eliminating PR #8's `15/3600` boundary escape).

### Sub-Grid Grain-Scale Shields Surface-Erosion Check (1 g, `--subgrid-shields`)

Opt-in check enabling `sph_cfd::volfrac::shields_erosion` (Soulsby & Whitehouse 1997 Shields threshold `τ_cr ≈ 0.22 Pa` at `d_p = 275 µm` + uncalibrated Van Rijn 1984 pick-up law, `rate_scale = 1.0`, continuum SPH bed only — never DEM) on the exact baseline RANS SST setup (`32×32×36`, `sp = 4.0 mm`), executed in `--release` on **`Elizabeths-Mac-Mini`** and **`Elizabeths-Mac-Mini-2`** (`aarch64-apple-darwin`):

| Run | Host | `t_end` [s] | `d_max` / `d_end` [cm] | `W_end` [cm] | `V_end` [cm³] | `dV/dt` [cm³/s] | `eroded_max` | `mass_err` | Gate verdict (unchanged bands) |
|---|---|---|---|---|---|---|---|---|---|
| Baseline RANS SST (no closure) | `Elizabeths-Mac-Mini` | `1.000` | `0.160` / `0.066` | `0.00` | `0.000` | `0.0075` | `0/7500` | `0.000e0` | Gates 1–3 **FAIL** (sub-threshold); Gates 6–7 **PASS** |
| **RANS SST + `--subgrid-shields` one-way** (`sp = 4.0 mm`) | `Elizabeths-Mac-Mini-2` | `0.965` | **`0.963` / `0.822`** | `7.65` | `4.70` | `4.19` | `136/7500` | **`0.000e0`** | Gate 1 (`6.25%` in band, rel RMSE `0.737`), Gate 2 (`R² = 0.298`), Gate 3 (`+264%`) **FAIL (honest)**; **Gate 6 PASS** |
| **RANS SST + `--subgrid-shields` two-way RK sink** (`sp = 4.0 mm`, `apply_cfd_reaction = true`) | `Elizabeths-Mac-Mini` | `1.000` | **`0.869` / `0.838`** | **`3.54`** (`max 9.19`) | **`2.55`** (`max 4.73`) | `4.74` | `96/7500` | **`0.000e0`** | Gate 1 (`6.25%`, rel RMSE `0.818`), Gate 2 (`R² = 0.202`), Gate 3 (`+312%`) **FAIL (honest)**; **Gate 6 PASS** |
| **Refined SPH + `--subgrid-shields` one-way** (`sp = 3.3 mm`) | `Elizabeths-Mac-Mini-2` | `0.395` | `0.129` / `0.129` | `3.83` | `0.354` | `0.879` | `97/12600` | **`0.000e0`** | Earlier onset confirms `sp / v_e` parcel-layer incubation lag; **Gate 6 PASS** |
| **Refined SPH + `--subgrid-shields` two-way RK sink** (`sp = 3.3 mm`) | `Elizabeths-Mac-Mini` | `0.600` | `0.789` / `0.459` | `5.41` | `1.78` | `3.53` | `112/12600` | **`0.000e0`** | Gate 1 (`18.8%`, rel RMSE `0.643`), Gate 2 (`R² = 0.551`), Gate 3 (`+207%`) **FAIL (honest)**; **Gate 6 PASS** |
| **Severed-drag control** (`--subgrid-shields --severed-drag`, two-way) | `Elizabeths-Mac-Mini` | `0.250` | `0.000` / `0.000` | `0.00` | `0.000` | `0.000` | `0/7500` | **`0.000e0`** | **Gate 7 PASS** (exact zero) |

- **Two-way `PostFlux` RK-stage momentum sink finding (recorded honestly):** Wiring `apply_cfd_reaction = true` into `SubgridShieldsSinkPlugin` (point-implicit `PostFlux` RK3 momentum + work sink, MPI-invariant to `4.5e-15` across 1/2/4/8 ranks) **bounds late-time lateral scour width and volume**: at `sp = 4.0 mm` (`t = 1.000 s`), `W_end` drops **-53.8%** from `7.65 cm` (one-way) to **`3.54 cm`**, `V_end` drops **-45.6%** from `4.70 cm³` to **`2.55 cm³`**, and peak eroded parcels drop **-29.4%** (`136 → 96`) while maintaining `d_end = 0.838 cm` and bit-exact mass conservation (`0.000e0`). Gates 1–3 still honestly **FAIL** because (1) discrete `4 mm` parcel-layer detachment/slumping produces depth oscillations and a transient `W_max = 9.19 cm` burst near `t = 0.90 s` (keeping fitted `dV/dt = 4.74 cm³/s`), and (2) the `sp / v_e` incubation lag delays early-time cratering (`sp = 3.3 mm` improves Gate 1 rel RMSE `0.818 → 0.643`, `R²: 0.202 → 0.551`, and `dV/dt: 4.74 → 3.53 cm³/s`).
- ![1-g sub-grid Shields closure (one-way vs two-way RK sink) vs Zenodo 10611667](plots/crater_1g_subgrid_shields.png)

### Pope (1978) Round-Jet SST + Continuous Partial-Parcel Porosity Erosion & Fine `sp = 2.5 mm` (1 g)

Enabling `SstConfig::pope_round_jet = true` (Pope 1978 vortex-stretching round-jet correction in `field_efvm_turbulence`, default-on in `bench_metzger_scour`, opt-out via `--no-pope-round-jet`) together with opt-in continuous partial-parcel porosity erosion (`SubgridShieldsConfig::partial_porosity_erosion = true`, `--partial-porosity-erosion`, which deposits remaining intact bed volume `(1 - ξ_i) V_p` into `PorosityField` and tent-kernel crater extraction while applying continuous saltation momentum exchange `F_salt = ṁ_ero (u_salt d̂ - v_p)` with exact `-F_salt` CFD reaction and bit-exact mass conservation) and fine SPH spacing `sp = 2.5 mm` (`30,400` free parcels, `dt_sph = 2.5e-5 s`), executed in `--release` on **`Elizabeths-Mac-Mini`** and **`Elizabeths-Mac-Mini-2`** (`aarch64-apple-darwin`, `--cfd-init-substeps 600`):

| Run | Host | `t_end` [s] | `wall` [s] | `d_max` / `d_end` [cm] | `W_end` [cm] | `V_end` [cm³] | `dV/dt` [cm³/s] | Gate 1 (`frac` / `rel RMSE`) | Gate 2 (`a` [cm] / `b` [/s] / `R²`) | `mass_err` | Gate verdict (unchanged bands) |
|---|---|---|---|---|---|---|---|---|---|---|---|
| **Pope SST, no closure** (`sp = 4.0 mm`) | `Elizabeths-Mac-Mini` | `1.000` | `1672` | `0.963` / `0.838` | `5.15` | `6.37` | `7.04` | `0.0%` / `0.448` (**FAIL**) | `0.197` / `16.69` (**PASS**) / `0.427` (**FAIL**) | **`0.000e0`** | Gates 1–3 **FAIL (honest)**; **Gate 6 PASS** |
| **Pope SST + partial Shields** (`sp = 4.0 mm`, two-way RK sink) | `Elizabeths-Mac-Mini` | `0.975` (wall cap) | `2401` | `1.163` / `0.904` | `4.30` | `7.44` | `7.31` | `18.8%` / **`0.314`** (**FAIL**) | `0.207` (**FAIL**, `-51.5%`) / `30.47` (**FAIL**, `2.82×`) / `0.450` (**FAIL**) | **`0.000e0`** | Gates 1–3 **FAIL (honest)**; **Gate 6 PASS** |
| **Pope SST + partial Shields** (`sp = 2.5 mm`, two-way RK sink) | `Elizabeths-Mac-Mini` | `0.390` (wall cap) | `2706` | `0.968` / `0.955` | `12.45` | `7.63` | `7.30` | `0.0%` / `0.806` (**FAIL**) | **`0.292`** (**PASS**, `-31.4%`) / `91.39` (**FAIL**) / **`0.827`** (**FAIL**) | **`0.000e0`** | Gates 1–3 **FAIL (honest)**; **Gate 6 PASS** |
| **Pope SST, no closure** (`sp = 2.5 mm`) | `Elizabeths-Mac-Mini-2` | `0.245` (wall cap) | `2741` | `3.966`* / `0.764` | `10.73` | `11.14` | `-66.3`* | `0.0%` / `0.711` (**FAIL**) | `0.184` / `500.0` / `-0.151` (**FAIL**) | **`0.000e0`** | Gates 1–3 **FAIL (honest)**; **Gate 6 PASS** (*discrete-bin standing-wave artifact at `t < 0.05 s`) |
| **Severed-drag control** (Pope + partial Shields, `sp = 4.0 mm`) | `Elizabeths-Mac-Mini-2` | `0.250` | `327` | `0.000` / `0.000` | `0.00` | `0.00` | `0.00` | — | — | **`0.000e0`** | **Gate 6 PASS**, **Gate 7 PASS** (`0/7500` eroded) |

- **Key physics findings (recorded honestly without relaxing any band):**
  1. **Pope (1978) restores 1-g continuum cratering:** Enabling `pope_round_jet = true` raises near-bed jet impingement (`w_bed ≈ 19–20.7 m/s`, `p_stag ≈ 200–223 Pa`) over the 1-g `4 mm` continuum yield threshold even without Shields (`d_end = 0.838 cm` vs `0.066 cm` without Pope; `rel RMSE: 0.984 → 0.448`).
  2. **Continuous two-way partial-parcel porosity erosion eliminates the incubation lag, bounds lateral scour width, and reduces depth error by 62%:** Combining Pope (1978) with `partial_porosity_erosion = true` (`sp = 4.0 mm`, exact two-way `-F_salt` CFD reaction active from `0 <= ξ_i < 1`) cuts Gate 1 `rel RMSE` from **`0.818`** (prior discrete two-way Shields) to **`0.314`**, triples `frac_in_scatter` (`6.25% → 18.8%`), raises `R²` from `0.202 → 0.450` (`0.827` at `sp = 2.5 mm`, with `a = 0.292 cm` inside the `±35%` band), and bounds late-time outer width to **`W_end = 4.30 cm`** (with `d_end = 0.904 cm`, `d_max = 1.163 cm` bracketing Zenodo's `1.06 cm` mean). Gates 1–2 still honestly **FAIL** (`18.8% < 80%`, `R² = 0.450 < 0.85`), and Gate 3 (`dV/dt = 7.31 cm³/s` vs `1.15 cm³/s`) still honestly **FAILs** because 3-D un-baffled radial wall-jet spreading excavates a wider/deeper outer bowl than the narrow viewing-window experiment.
  3. **Fine `sp = 2.5 mm` (`30,400` parcels) wall-clock & settling finding:** At `sp = 2.5 mm`, `H_BED / sp = 19.2` (non-integer layer count) retains a `0.13 m/s` vertical elastic standing-wave bounce after settling; tent-kernel extraction (`use_tent_kernel = true`, enabled with `--partial-porosity-erosion`) absorbs this smoothly (`R² = 0.827`, `a = 0.292 cm`), whereas discrete-bin extraction (`pope_sst_noshields_sp2_5mm`) suffers a `3.97 cm` bin-boundary artifact at `t < 0.05 s`. Full `t = 1.0 s` at `sp = 2.5 mm` in 3-D requires `~2 h` on one Mac mini (`t = 0.390 s` reached in `2706 s`).
- ![1-g Pope (1978) round-jet SST + continuous partial-parcel erosion & fine sp vs Zenodo 10611667](plots/crater_1g_pope_and_fine_sp.png)

### Half-Domain Viewing Window (`--half-window`), 4-Gravity Sweep & Integer-Snapped `H_BED` (Pope + Partial Erosion)

To test **Gate 3** lateral width/volume confinement against Metzger's viewing-window geometry, **Gate 4** gravity scaling across all four Zenodo gravities (`1.67, 3.73, 9.81, 17.66 m/s²`), and whether snapping `H_BED` to an exact integer multiple of `sp` (`snapped_bed_height(sp) = round(H_BED / sp) * sp`, giving `4.80 cm = 12` layers at `sp = 4.0 mm` and `4.75 cm = 19` layers at `sp = 2.5 mm`) eliminates the `sp = 2.5 mm` standing-wave bounce, we executed 7 runs in `--release` on **`Elizabeths-Mac-Mini`** and **`Elizabeths-Mac-Mini-2`** (`aarch64-apple-darwin`, `32×16×36` half-window / `32×32×36` full 3-D, Pope SST + `--subgrid-shields --partial-porosity-erosion`, two-way RK sink, `--cfd-init-substeps 600`):

| Run | Host | `t_end` [s] | `wall` [s] | `d_max` / `d_end` [cm] | `W_end` [cm] | `V_end` [cm³] | `dV/dt` [cm³/s] | Gate 1 (`frac` / `rel RMSE`) | Gate 2 (`a` [cm] / `b` [/s] / `R²`) | `mass_err` | Gate verdict (unchanged bands) |
|---|---|---|---|---|---|---|---|---|---|---|---|
| **Half-win Lunar `1.67 m/s²`** (`sp = 4.0 mm`) | `Elizabeths-Mac-Mini` | `1.000` | `927` | `3.670` / `3.670` | `6.96` | `50.71` | `47.14` | — | `2.19` / `4.38` / `0.959` | `1.667e-3` | Gate 6 **FAIL** (`6/3600` ejecta over `wall_top = H_JET`) |
| **Half-win Mars `3.73 m/s²`** (`sp = 4.0 mm`) | `Elizabeths-Mac-Mini` | `1.000` | `1238` | `2.110` / `2.110` | `9.82` | `26.84` | `24.26` | — | `0.548` / `28.32` / `0.888` | **`0.000e0`** | **Gate 6 PASS** |
| **Half-win Earth `9.81 m/s²`** (`sp = 4.0 mm`) | `Elizabeths-Mac-Mini-2` | `1.000` | `963` | `1.220` / `0.812` | `12.10` | `7.76` | `6.66` | `25.0%` / **`0.187`** (**FAIL**) | `0.167` / `152.3` / `0.672` (**FAIL**) | **`0.000e0`** | Gates 1–3 **FAIL (honest)**; **Gate 6 PASS** |
| **Half-win Hyper `17.66 m/s²`** (`sp = 4.0 mm`) | `Elizabeths-Mac-Mini-2` | `1.000` | `1163` | `0.464` / `0.349` | `0.71` | `0.338` | `0.092` | — | `0.076` / `500.0` / `0.493` | **`0.000e0`** | **Gate 6 PASS** (4-g **Gate 4**: `p = -2.39`, **FAIL (honest)**) |
| **Half-win Earth `9.81 m/s²`** (`sp = 2.5 mm`, `H_bed = 4.75 cm`) | `Elizabeths-Mac-Mini` | `0.515` (wall cap) | `2413` | `0.771` / `0.763` | `13.86` | `8.71` | `3.32` | `18.8%` / `0.247` (**FAIL**) | `0.146` / `466.4` / `0.807` (**FAIL**) | **`0.000e0`** | Gates 1–3 **FAIL (honest)**; **Gate 6 PASS** |
| **Full 3-D Earth, no Shields** (`sp = 2.5 mm`, `H_bed = 4.75 cm`) | `Elizabeths-Mac-Mini-2` | `0.250` | `1703` | `3.966`* / `0.764` | `12.45` | `8.65` | `-59.7`* | `0.0%` / `0.698` (**FAIL**) | `0.181` / `500.0` / `-0.145` (**FAIL**) | **`0.000e0`** | Gates 1–3 **FAIL**; **Gate 6 PASS** (*same `t = 0.025 s` bounce) |
| **Half-win severed control** (`sp = 4.0 mm`, `GranularDragLaw::Zero`) | `Elizabeths-Mac-Mini-2` | `0.250` | `208` | `0.000` / `0.000` | `0.00` | `0.00` | `0.00` | — | — | **`0.000e0`** | **Gate 6 PASS**; **Gate 7 FAIL** (`d_max = 0.000 cm`, transient `90` wall-ripple parcels at `t = 0.005 s → 0` by `t = 0.035 s`) |

- **Key physics findings (recorded honestly without relaxing any band):**
  1. **Gate 3 lateral confinement test (half-window vs full 3-D):** Adding the viewing-window wall improves 1-g crater depth accuracy by **-40%** (`rel RMSE: 0.314 → 0.187`, `frac_in_scatter: 18.8% → 25.0%`, `R²: 0.450 → 0.672` at `sp = 4.0 mm`; `rel RMSE: 0.806 → 0.247`, `R² = 0.807` at `sp = 2.5 mm`) and lowers `dV/dt` by **`-8.9%`** at `sp = 4.0 mm` (`7.31 → 6.66 cm³/s`) and **`-54.5%`** at `sp = 2.5 mm` (`7.30 → 3.32 cm³/s`). However, Gate 3 still honestly **FAILs** (`5.79×` / `2.89×` Zenodo `1.15 cm³/s`), demonstrating that viewing-window confinement alone does not close the volumetric gap: continuum SPH bulk shearing still excavates a wider outer depression than the narrow grain-scale saltation scour hole.
  2. **Gate 4 gravity scaling exponent (`1.67 / 3.73 / 9.81 / 17.66 m/s²`):** Half-window Pope + partial erosion produces strictly monotonic crater depths (`3.67 > 2.11 > 0.81 > 0.35 cm`) and volumetric rates (`47.14 > 24.26 > 6.66 > 0.092 cm³/s`) across all four gravities, improving the 4-gravity exponent from `p = -7.43` (baseline SST) to **`p = -2.39`** (still outside `[-1.30, -0.50]`, honest **FAIL**). Across the three gravities above the `4 mm` continuum yield threshold (Lunar → Mars → Earth), the fitted slope is **`p = -1.11`**, inside the pre-registered `[-1.30, -0.50]` band and closely matching Metzger/Stubbs `g⁻¹` theory; only Hyper-g (`17.66 m/s²`, `ρ_b g sp = 112 Pa`, bulk yield `~340–550 Pa > p_stag = 218 Pa`) falls into the sub-threshold dimpling regime.
  3. **Integer-snapped `H_BED` falsifies the 19.2-layer hypothesis and identifies the true `sp = 2.5 mm` settling defect:** Snapping `H_BED` from `4.80 cm` (`19.2` layers) to `4.75 cm` (`19` exact layers) reproduces the exact same `3.97 cm` standing-wave bounce at `t = 0.025 s` (`vsph = 0.13–0.16 m/s`) in `earth_1g_pope_sp2_5mm_noshields_snapped`. Inspecting the settling kinetic energy proves the true cause is **overdamped settling**: fixed per-step damping `0.985` at `dt_sph = 2.5e-5 s` has relaxation time `τ_damp = 1.67 ms ≪ T_ac = 34 ms`, freezing the bed before hydrostatic compression completes so `Ke` jumps **11×** (`4.69e-5 → 5.30e-4 J`) when damping turns off at step `1440`. Replacing the fixed per-step multiplier with `dt`-invariant physical damping `exp(-dt / τ_damp)` (`τ_damp ~ T_ac / (2π)`) is tracked as a focused follow-up.
  4. **Half-window Lunar ejecta & wall-settling control findings:** Lunar half-window (`1.67 m/s²`, `d = 3.67 cm`) leaks `6/3600` lofted ejecta above `wall_top = H_JET` (`mass_err = 1.667e-3`, honest Gate 6 FAIL; raising `wall_top` to `z_dom_hi` fixes this). The half-window severed-drag control holds `d_max = 0.000 cm` and `0.000e0` mass error, but exhibits a transient `90`-parcel (`> 0.05 m/s`) wall-settling ripple at `t = 0.005 s` that decays to `0` by `t = 0.035 s` (honest Gate 7 FAIL on strict `max_eroded == 0`).
- ![Half-window Pope (1978) + partial-parcel erosion, 4-gravity sweep & integer-snapped H_BED](plots/crater_half_window_and_gravity_pope_partial.png)

### `dt`-Invariant Physical Settling, Raised `wall_top = z_dom_hi` & 4-Gravity Half-Window Sweep at `sp = 2.5 mm`

Replacing fixed per-step `0.985` damping in `sph_cfd::volfrac::settle` with `dt`-invariant physical exponential damping `exp(-dt / tau_damp)` (`tau_damp = T_ac / (2π)`, `T_ac = 4 H_bed / sqrt(K / ρ_b)`, allocation-free SoA + `[[f64; 3]]` kernels, `HydrostaticSettleConfig::for_bed`), raising the half-window frozen `wall_top` from `H_JET` (`0.0762 m`) to `z_dom_hi` (`0.35 m`), and running the 4-gravity half-window Pope + partial-erosion sweep at `sp = 2.5 mm` (`15,200` free parcels, `35,200` total, `dt_sph = 2.5e-5 s`, `t_end = 0.600 s`) plus `sp = 4.0 mm` Lunar/control checks in `--release` on **`Elizabeths-Mac-Mini`** and **`Elizabeths-Mac-Mini-2`** (`aarch64-apple-darwin`, `32×16×36`, `--cfd-init-substeps 600`):

| Run | Host | `t_end` [s] | `wall` [s] | `d_end` [cm] | `W_end` [cm] | `V_end` [cm³] | `dV/dt` [cm³/s] | Gate 1 (`frac` / `rel RMSE`) | Gate 2 (`a` [cm] / `b` [/s] / `R²`) | `mass_err` | Gate verdict (unchanged bands) |
|---|---|---|---|---|---|---|---|---|---|---|---|
| **Half-win Lunar `1.67 m/s²`** (`sp = 4.0 mm`, `wall_top = z_dom_hi`) | `Elizabeths-Mac-Mini` | `1.000` | `1262` | `2.886` | `9.82` | `50.13` | `46.94` | — | `1.30` / `9.43` / `0.977` | **`0.000e0`** | **Gate 6 PASS** (bit-exact; `6/3600` escape eliminated) |
| **Half-win severed control** (`sp = 4.0 mm`, `dt`-invariant settle) | `Elizabeths-Mac-Mini` | `0.250` | `319` | `0.000` | `0.00` | `0.00` | `0.00` | — | — | **`0.000e0`** | **Gate 6 PASS**; Gate 7 **FAIL** (`d_max = 0.000 cm`, transient ripple cut `90 → 25` parcels, `0` by `t = 0.020 s`) |
| **Half-win Lunar `1.67 m/s²`** (`sp = 2.5 mm`, positivity fix) | `Elizabeths-Mac-Mini-2` | **`1.000`** (`0` NaNs) | `4673` | `2.736` | `11.44` | `42.11` | `36.06` | — | `0.996` / `14.40` / **`0.970`** | **`0.000e0`** | **Gate 6 PASS**; **4-g Gate 4 PASS** (`p = -1.276` in `[-1.30, -0.50]`, `906` lofted parcels) |
| **Half-win Mars `3.73 m/s²`** (`sp = 2.5 mm`, extended) | `Elizabeths-Mac-Mini-2` | `1.000` | `4818` | `1.803` | `9.76` | `26.04` | `26.59` | — | `0.702` / `14.58` / **`0.952`** | **`0.000e0`** | **Gate 6 PASS** |
| **Half-win Earth `9.81 m/s²`** (`sp = 2.5 mm`, extended) | `Elizabeths-Mac-Mini` | `1.000` | `4882` | `0.816` (`max 0.830`) | `12.32` | `12.64` | `9.72` | `25.0%` / `0.219` (**FAIL**) | `0.171` / `99.37` / **`0.867`** (**R² PASS**, full Gate 2 **FAIL**) | **`0.000e0`** | Gates 1–3 **FAIL (honest)**; **Gate 6 PASS** |
| **Half-win Hyper `17.66 m/s²`** (`sp = 2.5 mm`, extended) | `Elizabeths-Mac-Mini-2` | `0.885` (wall cap) | `5001` | `0.377` | `13.32` | `3.51` | **`1.49`** | — | `0.058` / `272.7` / `0.794` | **`0.000e0`** | **Gate 6 PASS** (4-g **Gate 4**: `p = -1.276`, **PASS**) |
| **Half-win Earth `9.81 m/s²`** (`sp = 2.0 mm`, `30,000` free, **4 MPI ranks**, SST rank-face fix) | `Elizabeths-Mac-Mini-2` | **`1.000`** | `4216` | **`0.841`** | `4.52` | `7.44` | `5.88` | `25.0%` / `0.178` (**FAIL**) | `0.204` / `48.87` / `0.951` (**R² PASS, full Gate 2 FAIL**) | **`0.000e0`** | Gate 2 **FAIL**, Gate 1 **FAIL**, Gate 3 **FAIL** (honest); **Gate 6 PASS** |
| **Half-win Hyper `17.66 m/s²`** (`sp = 2.0 mm`, baseline `scale=1`, **4 MPI ranks**, SST rank-face fix) | `Elizabeths-Mac-Mini` | **`1.000`** | `3652` | **`0.311`** | `10.12` | `1.45` | `0.69` | — | `0.051` / `133.0` / `0.568` | **`0.000e0`** | **Gate 6 PASS** (`eroded_max=39`) |
| **Half-win Hyper `17.66 m/s²`** (`sp = 2.0 mm`, `--shields-rate-scale 5.0`) | `Elizabeths-Mac-Mini-2` | `0.270` | `3849` | **`0.307`** (`max 0.309`) | `10.82` | `1.26` | **`2.39`** | — | `0.223` / `12.75` / **`0.953`** | **`0.000e0`** | **Gate 6 PASS** (breaks `1.0 sp` stall; `eroded_max=58`, `vsph=1.10 m/s`) |
| **Half-win Hyper `17.66 m/s²`** (`sp = 2.0 mm`, `40×20×44`, `--ti 0.02`, `scale=1`) | `Elizabeths-Mac-Mini` | `0.150` (wall cap) | `2083` | `0.167` | `13.86` | `1.04` | `1.55` | — | `15.03` / `0.05` / `0.626` | **`0.000e0`** | **Gate 6 PASS** (`w_bed=18.0 m/s`, `p_stag=182 Pa`, `tau_max=0.79 Pa`) |

- **Key physics & numerical findings (recorded honestly without relaxing any band):**
  1. **`dt`-invariant physical settling eliminates fine-`sp` elastic rebound:** At `sp = 2.5 mm`, `dt_sph = 2.5e-5 s` (`damp = exp(-dt/tau_damp) = 0.99537`, `tau_damp = 5.39 ms`, `2033` damped + `339` undamped verify ticks), the 1-g bed reaches `vmax = 0.0049 m/s`, `vrms = 0.0025 m/s`, `Ke = 8.56e-7 J` — **620× lower kinetic energy** than the prior `5.30e-4 J` rebound under fixed `0.985` — with `0/15200` spurious eroded parcels at `t = 0..0.015 s`. At `sp = 2.0 mm` (`30,000` free / `72,500` total parcels, `dt_sph = 2.0e-5 s`, exact `24` bed layers = `4.80 cm`, `2568` damped + `428` verify ticks), settling reaches `vmax = 0.0048 m/s`, `vrms = 0.0027 m/s`, `0/30000` spurious eroded parcels.
  2. **Raised `wall_top = z_dom_hi` restores bit-exact Gate 6 mass conservation:** Extending the half-window frozen walls from `H_JET` to `z_dom_hi` eliminates the `6/3600` Lunar ejecta escape (`1.667e-3 → 0.000e0`) and achieves **`0.000e0` bit-exact mass conservation across all `sp = 4.0`, `2.5`, and `2.0 mm` half-window runs**.
  3. **`sp = 2.0 mm` on 4 MPI ranks, after fixing an SST rank-face defect:** `bench_metzger_scour` now builds with `--features mpi-routing` (see *MPI routing & rank invariance* below). The first 4-rank runs on this branch (previously reported here as a FULL Gate 2 PASS, `d_end = 1.236 cm`) were made while upstream `sst_prepare_system` overwrote the halo-exchanged `(k, ω)` ghosts on rank-internal faces with the Outflow BC. Over the window shared with the serial `np = 1` runs those runs eroded far more than serial (Earth depth +32.0% / volume +41.3% at `t = 0.515 s`; Hyper-g depth +119.4% at `t = 0.410 s`), so they are withdrawn and kept only as `out/mpi_invariance/long_horizon/*_np4_prefix.csv`. With the fix the 4-rank runs track serial (Earth depth -6.9%, volume -2.2% at `t = 0.515 s`, mean volume difference `1.6%` over `t >= 0.1 s`; Hyper-g depth -0.8% at `t = 0.410 s`). Re-run results: Earth 1-g reaches `t = 1.000 s` in `4216 s` (mini-2, load `8–50` from other jobs) with `d = 0.841 cm`, `V = 7.44 cm³`, Gate 2 `R² = 0.951`, `a = 0.204 cm`, `b = 48.9 /s` (full Gate 2 **FAIL**), Gate 1 **FAIL** (`25.0%` in scatter), Gate 3 **FAIL** (`dV/dt = 5.88 cm³/s`). An earlier attempt at this run stopped at `t = 0.650 s` when its mac-run wrapper was interrupted; the completed run's first `131` rows (`t <= 0.650 s`) are bit-identical to it in every column except wall time. Hyper-g reaches `t = 1.000 s` in `3652 s` with `d = 0.311 cm`, `V = 1.45 cm³`, `dV/dt = 0.69 cm³/s`: the `~1 sp` stall seen serially persists to `~0.45 s` and the crater then deepens only to `~1.5 sp`. `mass_err = 0.000e0` on both (Gate 6 PASS). Bands unchanged.
  4. **Deep-crater positivity fix & full-window 4-gravity `sp = 2.5 mm` Gate 4 PASS (`p = -1.276` in `[-1.30, -0.50]`):** The prior `t = 0.700 s` (`k = 140`, `cfd_nan = 9389`, `sph_nan = 0`) failure occurred because under `--partial-porosity-erosion`, fully eroded/lofted parcels (`ξ_i = 1`) deposit zero intact solid volume into `PorosityField` (`ε = 1.0`, `1 - ε = 0.0`), causing `solve_point_implicit_granular_speed` to evaluate `β = (1 - ε)(β/φ) = 0` and drop point-implicit stabilization (`w* = w_pred`), so clustered lofted parcels in the free-gas plume overshot and reversed gas velocity under Weiss–Smith pseudo-`dt`. Computing the actual cell drag solid volume fraction `φ_drag = Σ_p w_{p,c} V_p / V_c` (`solve_point_implicit_granular_speed_with_phi` with `φ_eff = (1 - ε).max(φ_drag)`, plus face-averaged porous-interface diffusive CFL in `max_volume_averaged_diffusive_lambda` and a Newton's-3rd-law-preserving collective cell momentum guard in `assemble_subgrid_shields_sink_global_with_dt`) restores strict positivity. Re-running Lunar `sp = 2.5 mm` on `Elizabeths-Mac-Mini-2` reaches **`t_end = 1.000 s`** cleanly (`wall = 4673 s`, `0` NaNs, `906` lofted parcels, `d_end = 2.736 cm`, `W_end = 11.44 cm`, `V_end = 42.11 cm³`, `dV/dt = 36.06 cm³/s`, `R² = 0.970`, `mass_err = 0.000e0`), raising `t_cmp` to `0.885 s` with strictly monotonic depth (`2.756 > 1.784 > 0.724 > 0.377 cm`) and `dV/dt` (`36.06 > 26.59 > 9.72 > 1.49 cm³/s`) and bringing the 4-gravity exponent to **`p = -1.2760`** (**Gate 4 PASS**, zero pass-band relaxation).
  5. **Root-cause diagnosis & closure test for `sp = 2.0 mm` Hyper-g slow saltation stall:** Inspecting the serial run (kept as `out/mpi_invariance/long_horizon/hyper_18g_sp2_0mm_serial_np1.csv`; `out/hyper_18g_half_win_pope_partial_sp2_0mm.csv` is now the 4-rank run) shows the top parcel layer erodes smoothly over `t = 0..0.10 s` to `d = 0.194 cm ≈ 1.0 sp` (`ΔV = 0.61 cm³`), then stalls (`d = 0.181 cm`, `eroded = 0` through `t = 0.410 s`, `dV/dt = 0.317 cm³/s`) because pinned top-layer parcels (`ξ_i >= 1`, `|v| < 0.2 m/s`) keep applying `-F_detach` momentum sink into the coarse `32×16×36` wall-jet cell (`dz = 3.45 mm > sp`), capping `tau_max = 0.71 Pa` (`≈ 1.8 τ_cr`). Testing the two candidate remedies at `sp = 2.0 mm` proves:
     - *Finer nozzle/jet CFD + lower inlet turbulence (`40×20×44`, `--ti 0.02`, `rate_scale = 1.0`):* Does **not** close Hyper-g — the Pope SST jet is already grid-converged (`w_bed = 18.0 m/s`, `p_stag = 182 Pa` vs `19.1 m/s / 180 Pa`), raising `tau_max` by only `+11%` (`0.71 → 0.79 Pa`) and keeping Hyper-g below continuum yield (`d = 0.167 cm`, `V = 1.039 cm³` at `t = 0.150 s`, `wall = 2083 s`).
     - *Calibrated sub-grid saltation pickup (`--shields-rate-scale 5.0` on `32×16×36`):* **Breaks past the 1-layer `0.194 cm` stall**, reaching `d = 0.307 cm` (`d_max = 0.309 cm`, `1.55 sp`), `V = 1.255 cm³` (`V_max = 1.302 cm³`), `dV/dt = 2.39 cm³/s` (`7.5×` baseline), `R² = 0.953`, and active parcel detachment (`eroded_max = 58/30000`, peak `vsph = 1.10 m/s`, `mass_err = 0.000e0`) by `t = 0.270 s` (overshooting Zenodo Hyper-g's `0.247 cm` mean at `0.25 s`, indicating `rate_scale ≈ 2–3` matches Hyper-g depth, though raising `rate_scale` globally would further increase 1-g Gate 3 `dV/dt`). *(All 8 `sp = 2.5 mm` and `sp = 2.0 mm` half-window CSVs contain full uniform 5 ms `--out-csv` rows.)*
  6. **Decoupled pinned `-F_detach` sink test (`--decouple-fdetach-sink`, `SubgridShieldsConfig::decouple_pinned_detach_sink`) — hypothesis in item 5 FALSIFIED, Hyper-g `sp = 2.0 mm` NOT closed (honest):** With `partial_porosity_erosion = true` and the new opt-in flag, fully eroded (`ξ_i >= 1`) parcels exert zero Shields force and zero CFD sink, and actively eroding parcels exchange only `F_salt = ṁ_ero (u_salt d̂ - v_p)` (no ramped `F_detach`). Unit test `decouple_pinned_detach_sink_frees_lower_layer_and_preserves_newton3_and_zero_alloc` and MPI test `mpi_shields_sink` (`partial_decoupled_mixed`, 1/2/4/8 ranks, `fx = 2.863988824822088e-1` to `≤ 2e-15` relative, Newton-3 exact) pass. Four half-window `32×16×36`, `sp = 2.0 mm` runs on `mini-1` / `mini-2` (`aarch64-apple-darwin`, `--release`, `--cfd-init-substeps 600`, `mass_err = 0.000e0` in all four, Gate 6 PASS), with the half-window wall as the lateral confinement:

     | Run | Host | `t_end` [s] | `wall` [s] | `d(0.25 s)` / `d(0.5 s)` [cm] | `dV/dt` matched window [cm³/s] | Coupled baseline, same window [cm³/s] | Verdict (unchanged bands) |
     |---|---|---|---|---|---|---|---|
     | Hyper-g, decoupled, `rate_scale = 1.0` | `mini-1` | `0.500` | `3595` | `0.194` / `0.182` | `0.43` (`0–0.41 s`) | `0.32` | Stall persists (`d_max = 0.194 cm`, `0.97 sp`); `d(0.5 s)` below Zenodo `[0.243, 0.441]` cm — **not closed** |
     | Hyper-g, decoupled, `rate_scale = 2.5` | `mini-1` | `0.500` | `3421` | `0.203` / `0.208` | `1.45` (`0–0.41 s`) | `0.32` | `d(0.25 s)` inside Zenodo `[0.195, 0.267]` cm, but depth stalls at `1.04 sp` and `d(0.5 s)` is below the envelope — **not closed** |
     | 1-g, decoupled, `rate_scale = 1.0` | `mini-1` | `0.755` | `5424` | `0.565` / `0.681` | `8.00` (`0–0.515 s`) | `8.04` | `-0.5%` vs coupled — no Gate 3 over-prediction; Gate 3 still honest **FAIL** (`+596%`) |
     | 1-g, decoupled, `rate_scale = 2.5` | `mini-2` | `0.425` | `4552` | `0.567` / — | `9.51` (`0–0.425 s`) | `9.19` | `+3.5%` vs coupled; Gate 3 still honest **FAIL** (`+727%`) |

     *Baseline note:* the `dV/dt` columns above compare against the serial coupled run on `main`. `results_summary.json` (regenerated by `sweep.py`) now compares against the 4-rank coupled run, which reaches `t = 1.0 s`: 1-g `rate_scale = 1.0` over `0–0.755 s` gives `7.02` vs `6.40 cm³/s` (`+9.8%`), and `rate_scale = 2.5` over `0–0.425 s` gives `9.51` vs `9.22 cm³/s` (`+3.1%`). Neither changes a gate verdict.

     *Finding:* removing the pinned sink leaves the Hyper-g crater on the coupled trajectory: `tau_max` stays at `0.71 Pa` (decoupled, `t = 0.25–0.375 s`), the same as the coupled run, and the CFD sink is only `~1.4 mN`. So the pinned `-F_detach` sink is **not** what caps the near-bed shear, and the item-5 root cause is wrong. At `rate_scale = 2.5` the second layer erodes laterally (`V: 1.03 → 1.70 cm³` over `0.25–0.5 s`) but not downward. The limit therefore sits in the depth response to continuous sub-layer erosion (`v_e ≈ 3–5 mm/s` at `τ/τ_cr ≈ 4.5`, i.e. `sp / v_e ≈ 0.4–0.7 s` per layer) and the jet's `τ_max`, not in the momentum sink. On 1 g the flag is neutral (`|ΔdV/dt| ≤ 3.5%`), so it can be kept opt-in at no cost to the 1-g gates. It stays **default `false`**; no pass band was changed. Caveats: (i) the coupled `sp = 2.0 mm` baselines predate `1a2aac5` (lofted-parcel drag positivity fix) and were not re-run here. The 1-g decoupled run matches its baseline to `≤ 0.1%` in `d` and `V` through `t = 0.125 s`. The Hyper-g decoupled run matches in depth to `≤ 1%` for `t >= 0.07 s`, but its volume is `~0.3 cm³` lower throughout, already from `t = 0`: the old Hyper baseline starts with a `0.61 cm³` / `13.9 cm`-wide settled-bed noise offset, and the new run starts from `0`. So the Hyper `dV/dt` ratio against the coupled baseline is confounded and is not used for any verdict. (ii) A same-revision coupled Hyper-g control was not run (Mac slots were saturated).
- ![dt-invariant physical settling & 4-gravity half-window sweep at sp = 2.5 mm](plots/crater_half_window_sp2_5mm_gravity.png)
- ![Half-window resolution & window-length study at sp = 4.0 / 2.5 / 2.0 mm](plots/crater_half_window_sp2_0mm_vs_sp2_5mm.png)
- ![Decoupled pinned -F_detach sink at sp = 2.0 mm (1-g & Hyper-g)](plots/crater_sp2_0mm_decoupled_fdetach_sink.png)

## Honest Assessment of Weaknesses & Physical Diagnosis

1. **Two-regime bracketing (Inviscid Euler `2.7×` too deep vs RANS SST sub-threshold at 1 g):**
   - *Free-jet entrainment (`dev_field_efvm` RANS SST):* Enabling Menter SST (`WallDistanceSpec::None`, outer `k-ε` free-shear branch) with physically scaled `ω_amb = U_e/D = 3158 /s`, bounded `ω_min = 0.2 U_e/D`, and laminar porous-bed damping (`μ_t = 0` for `ε < 0.90`) converges near-bed jet speed to `w_bed = 18.8–18.9 m/s` (`0.63 U_e`) and `p_stag = 189–205 Pa` across `32³` and `40³`. This is slightly stronger decay than experimental round-jet scaling (`0.77 U_e ≈ 23 m/s`, `q_c ≈ 317 Pa` at `H/D = 8`) due to the classical Pope (1978) `k-ε` round-jet spreading anomaly.
   - *Coarse-parcel continuum yield stress vs grain-scale Shields erosion:* At `sp = 4.0 mm` (`14.5 d_p`), a single SPH parcel layer weighs `ρ_b g sp = 62.4 Pa` at 1 g, giving a μ(I) bulk-shearing bearing/yield threshold of `~190–310 Pa` — **above** the SST stagnation pressure (`189–205 Pa`) even though `205 Pa` is `> 500×` above the grain-scale Shields saltation threshold (`τ_c ≈ 0.36 Pa` for `275 µm` sand). Reducing gravity to Mars (`3.73 m/s²`, yield `~75–115 Pa`) and Lunar (`1.67 m/s²`, yield `~34–52 Pa`) immediately restores vigorous cratering (`1.28 cm` and `2.18 cm` at `t = 1.0 s`, closely matching Zenodo Mars/Lunar depths without hitting the bed floor!), and refining SPH spacing to `3.3 mm` (`-18%` parcel weight) initiates incipient 1-g erosion.
   - *Closing the 1-g gap:* Requires (a) a Pope (1978) vortex-stretching / round-jet correction in `cfd_turbulence` so `u_c/U_e ≈ 0.77` (`p_stag ≈ 317 Pa`) at `H/D = 8`, and/or (b) a sub-grid surface-erosion (Shields shear-stress) entrainment closure or axisymmetric/refined near-surface discretization (`sp ~ d_p`).
2. **Upstream `cfd_turbulence` numerical finding:** In `cfd_turbulence::sst_update_system`, negative cross-diffusion `CD_kw < 0` is integrated explicitly in `rhs.rho_omega`; at sharp free-shear/porous interfaces with default `omega_min = 1e-10`, an explicit overshoot collapses `ω → 1e-10` and drives `μ_t / μ → 1e13`. Folding `min(CD_kw, 0)` into the point-implicit sink `d_rate_w` in `dev_field_efvm` is tracked as a follow-up; here `SstConfig::omega_min = 0.2 U_e/D` (`~632 /s`) prevents the collapse without clipping physical jet dissipation (`ω ~ 2000–5000 /s`).
3. **Simulation window (`t ≤ 1.00 s`) & 3-D Cartesian vs axisymmetric:** Covers `0–1.0 s` in full 3-D Cartesian (`sph_cfd::volfrac` has no axisymmetric cylindrical mode yet).

## Committed Plots & Side-by-Side Video

- ![1-g crater depth, width, volume vs Zenodo 10611667](plots/crater_1g_vs_zenodo.png)
- ![Reduced- and hyper-gravity sweep vs Zenodo 10611667](plots/gravity_sweep_scaling.png)
- ![SPH & CFD convergence, half-window bound, negative control](plots/resolution_convergence_and_window.png)
- **Side-by-side comparison video (101 frames, `t = 0.00–1.00 s`, H.264 MP4):**
  [`plots/metzger_scour_comparison.mp4`](plots/metzger_scour_comparison.mp4)

### MPI routing & rank invariance (`--features mpi-routing`)

`main.rs` decomposes the SPH bed (`build_sph_bed_app_with_decomp`) and the CFD mesh (`decomp_for_size`: `2×1×1`, `2×2×1`, `2×2×2`), uses a `Full26` CFD halo, the subdomain nozzle `PipeJetNozzleBc::new_for_subdomain`, the MPI Shields path (`evaluate_subgrid_shields_erosion_mpi`), MPI crater reductions (`crater.rs`) and an all-reduced diffusive `dt`. Hot loops stay allocation-free SoA; nothing in the hot path uses atomics.

**SST rank-face defect (found here, worked around in the bench).** `field_efvm_turbulence::sst_prepare_system` fills `SstState` / `EddyViscosity` ghosts on every side from the SST BC registry and skips only `Periodic` sides when the halo plan has links. On a rank-internal face it therefore overwrote the halo-exchanged neighbour `(k, ω)` with the Outflow extrapolation. Under MPI the bench now marks rank-internal sides `SstBc::Periodic`, which leaves the exchanged ghosts in place; physical sides keep their BC. `--sst-ghost-bc-on-rank-faces` restores the old behaviour as a negative control. The proper fix belongs in `dev_field_efvm` (follow-up).

**Short-horizon invariance** ([`mpi_invariance.sh`](mpi_invariance.sh), `Elizabeths-Mac-Mini-2`, `aarch64-apple-darwin`, `sp = 4.0 mm`, Pope SST + Shields + partial erosion, `t_end = 0.05 s`, 11 rows; [`out/mpi_invariance/summary.txt`](out/mpi_invariance/summary.txt)):

| case vs `np = 1` | max abs Δdepth | max abs Δwidth | max abs ΔV | max Δ`n_eroded` | max rel Δ`u_max` | Δmass |
|---|---|---|---|---|---|---|
| `np = 2` (`2×1×1`) | `0.93 mm` | `0` | `0.014 cm³` | `1` | `1.4e-5` | `0` |
| `np = 4` (`2×2×1`) | `0.99 mm` | `0` | `0.045 cm³` | `0` | `1.7e-5` | `0` |
| `np = 8` (`2×2×2`) | `0.002 mm` | `0` | `0.001 cm³` | `0` | `3.5e-5` | `0` |
| `np = 4`, face-only halo | identical to `np = 4` `Full26` | | | | | |
| **negative control** `np = 2`, SST BC on rank faces | **`3.55 mm`** | **`8.74 mm`** | **`0.28 cm³`** | **`6`** | `3.2e-5` | `0` |

The rank-count runs are **not bit-identical** to serial. The depth differences are single-parcel jumps (`~0.25 sp`) at isolated rows. An Euler and a laminar control with no SST ([`mpi_invariance_euler_laminar.sh`](mpi_invariance_euler_laminar.sh), elizabeth-hpc `x86_64-linux`, `out/mpi_invariance/x86_euler_laminar/`) match `np = 1` exactly through `t = 0.005 s`. At `np = 4` they then differ by up to `0.82 mm` in depth by `t = 0.02 s`, with the same `n_eroded` and volume within `0.3%`. So the remaining spread is round-off amplified by the threshold erosion, not a missing halo. Re-running the same `np = 4` case is deterministic: a second Earth `sp = 2.0 mm` `np = 4` launch reproduced the first run's 12 data rows to `t = 0.055 s` exactly in every column except wall time.

**Long-horizon check against serial** ([`compare_serial_mpi.py`](compare_serial_mpi.py), [`out/mpi_invariance/long_horizon/summary.json`](out/mpi_invariance/long_horizon/summary.json), ![serial vs np=4](plots/mpi_serial_vs_np4_sp2_0mm.png)). The serial `sp = 2.0 mm` runs from `main` (wall-capped at `0.515 s` / `0.410 s`, `Elizabeths-Mac-Mini`) are the reference:

| `sp = 2.0 mm` | window | depth at window end | volume at window end | mean rel ΔV (`t >= 0.1 s`) |
|---|---|---|---|---|
| Earth, `np = 4` fixed | `0–0.515 s` | -6.9% | -2.2% | `1.6%` |
| Earth, `np = 4` before fix | `0–0.515 s` | +32.0% | +41.3% | `26.4%` |
| Hyper-g, `np = 4` fixed | `0–0.410 s` | -0.8% | -22.9% | `23.2%` |
| Hyper-g, `np = 4` before fix | `0–0.410 s` | +119.4% | +64.4% | `36.4%` |

**Where this is weak:**
- No pass band was set before these runs, so the invariance result is a measurement, not a PASS.
- The serial reference was produced by an earlier commit on `main`, before the `mpi-routing` refactor.
- The Hyper-g volume and width comparison is confounded at `t = 0`: serial reports `W = 13.86 cm`, `V = 0.61 cm³` on the unscoured bed, while the 4-rank run reports `0`. Only the Hyper-g depth comparison is clean. The cause (settled-bed surface or the MPI surface reduction) is not isolated.
- The `~3.8 h` serial cost for `t = 1.0 s` is an extrapolation of the serial `0.515 s` / `7150 s` run, not a measurement.
- Timings come from Mac minis shared with other jobs (load 8–50), so they are not a clean speedup measurement. The `< 1 h` target was not met: the 4-rank runs to `t = 1.0 s` took `3652 s` (Hyper-g, mini-1) and `4216 s` (Earth, mini-2).

## How to Run

```bash
# Single 1-g run (writes CSV + centerline slice frames)
cargo run --release --example bench_metzger_scour -- \
    --g 9.81 --u-jet 30.0 --t-end 1.0 --out-csv examples/bench_metzger_scour/out/earth_1g.csv

# Optional MPI-accelerated run (4 ranks, 2×2×1 decomposition)
cargo build --release --features mpi-routing --example bench_metzger_scour
mpirun -np 4 ./target/release/examples/bench_metzger_scour \
    --g 9.81 --u-jet 30.0 --nx 32 --nz 36 --spacing 0.002 --dt-sph 2e-5 \
    --couple-dt 0.005 --cfd-init-substeps 600 --cfd-substeps 20 --t-end 1.0 \
    --half-window --subgrid-shields --partial-porosity-erosion \
    --out-csv examples/bench_metzger_scour/out/earth_1g_half_win_pope_partial_sp2_0mm.csv

# Regenerate all plots, video, and PASS/FAIL summary from out/*.csv
uv run --with matplotlib --with numpy --with scipy --with imageio-ffmpeg \
    python3 examples/bench_metzger_scour/sweep.py
```
