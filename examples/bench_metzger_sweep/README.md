# bench_metzger_sweep — Metzger et al. (2009, 2010) Gas, Height & Diameter Cratering Sweeps

Continuum-regime plume–surface interaction (PSI) parameter-sweep validation
benchmark for `dev_couple_sph_cfd` (`sph_cfd::volfrac`), coupling a 3-D
volume-averaged compressible Euler solver (`dev_field_efvm` + `peri_cfd`) to a
continuum μ(I) granular SPH bed (`dev_soil_sph`, never discrete DEM) of
`100–180 µm` quartz sand via Di Felice (1994) interphase drag and `-V_p ∇p`
pressure-gradient forcing.

No erosion threshold or empirical scour-rate law is hard-coded: crater shape,
growth rate, and parameter scalings emerge directly from two-way interphase
coupling.

## Primary References

1. **P. T. Metzger, C. D. Immer, C. M. Donahue, B. M. Vu, R. C. Latta III, and
   M. Deyo-Svendsen**, *"Jet-induced cratering of a granular surface with
   application to lunar spaceports,"* *J. Aerosp. Eng.* **22**(1):24–32 (2009),
   doi:10.1061/(ASCE)0893-1321(2009)22:1(24), arXiv:0906.0196.
   - Vector-digitised Figure 14 dataset committed under
     [`data/metzger2009_fig14.json`](data/metzger2009_fig14.json) with
     reproducible extraction script [`data/digitise_fig14.py`](data/digitise_fig14.py)
     and full unit-audit provenance in [`data/PROVENANCE.md`](data/PROVENANCE.md).
2. **P. T. Metzger, J. E. Lane, C. D. Immer, J. N. Gamsky, W. Hauslein, X. Li,
   R. C. Latta III, and C. M. Donahue**, *"Scaling of Erosion Rate in Subsonic
   Jet Experiments and Apollo Lunar Module Landings,"* *Earth and Space 2010*
   (ASCE), arXiv:2104.10038.
3. **R. Di Felice**, *"The voidage function for fluid-particle interaction
   systems,"* *Int. J. Multiphase Flow* **20**(1):153–159 (1994).

## Setup & Sweep Matrix

13 full 3-D runs (`11 cm × 11 cm` box, bed depth `H_bed = 5.4 cm`, SPH ceiling
`z_dom_hi = max(H + 0.35 m, 0.50 m)` for exact mass conservation, CFD grid
`24 × 24 × nz` with `nz` scaled to `H` so `dx ≈ dy ≈ dz ≈ 4.5 mm`, SPH
`spacing = 4.5 mm`, `6,912` free parcels, `dt_sph = 5e-5 s`, `couple_dt = 5 ms`,
`t_end = 1.0 s`, `0.4 s` for the severed-drag control):

| Parameter | Value | Provenance |
|---|---|---|
| Gas species (`γ`, `R`, `μ`, `ρ` at `293.15 K, 101.325 kPa`) | **He** (`1.667, 2077.1, 1.96e-5, 0.1665`), **N₂** (`1.400, 296.80, 1.76e-5, 1.1646`), **Ar** (`1.667, 208.13, 2.23e-5, 1.6610`), **CO₂** (`1.289, 188.92, 1.47e-5, 1.8299`) | **CITED** (Metzger 2009 gas suite; NIST ideal-gas/transport properties) |
| Nozzle stand-off height `H` | `6.35, 7.62, 10.16, 12.70 cm` (`2.5–5.0 in`) | **CITED** (Metzger 2009 p. 7 & Fig. 14) |
| Nozzle inner diameter `D` | `0.4572, 0.657, 0.775, 1.02108 cm` (`0.180–0.402 in`) | **CITED** (Metzger 2009 p. 7 & Fig. 14) |
| Jet exit velocity `U` | `40 m/s` baseline; `56 m/s` (He); `50 m/s` (N₂); `37 m/s` (Ar Fig. 12) | **CITED** (Metzger 2009 velocities: `37, 40, 50, 56 m/s`) |
| Sand grain diameter `d_p` | `140 µm` (midpoint of `100–180 µm` Jetty Park quartz sand) | **CITED** (Metzger 2009 p. 7) |
| Grain / bulk density (`ρ_s, ρ_b`) | `2650 kg/m³`, `1590 kg/m³` (`ε_0 = 0.40`) | **ASSUMED** (quartz sand) |
| μ(I) rheology (`μ_s, μ_2, I_0`) | `0.65` (`φ = 33.0°`), `0.91`, `0.28`, cohesion `c = 0` | **ASSUMED** (dry quartz sand) |
| SPH bulk modulus `K` | `5.0e4 Pa` (`c_sph ≈ 5.61 m/s`) | **ASSUMED** (weakly compressible SPH, matching `bench_metzger_scour`) |

## Evidence Tier

**Experiment (vector-digitised Metzger 2009 Fig. 14 & analytical Fig. 12 fit)**
+ **scaling laws (`a ∝ H`, `a³ b ∝ ρ v² D²` independent of `H`)**
+ **morphology check (inner paraboloid + outer angle-of-repose cone)**
+ **mass conservation & severed-drag negative control (`GranularDragLaw::Zero`)**.

## Pre-Registered Pass Bands & Results (Never Relaxed)

Executed in `--release` mode on **`Elizabeths-Mac-Mini`** (`mini-1`) and
**`Elizabeths-Mac-Mini-2`** (`mini-2`), `aarch64-apple-darwin` (~`633–772 s` per
1.0-second run).

| Gate | Observable | Pre-registered pass band | Measured result | Status |
|---|---|---|---|---|
| **Gate 1** | Crater morphology (baseline `gas_n2`, `t = 1.0 s`) | Piecewise paraboloid+cone `R² ≥ 0.90`; `θ_outer ∈ [25.0°, 41.0°]` (`φ = 33.0° ± 8°`); `k > 0` & beats pure cone | **`R² = 0.989`** (**PASS**), `k = 0.90 cm⁻¹`, beats pure cone (`RMSE 0.147` vs `0.375 cm`, **PASS**); **`θ_outer = 56.7°`** (**FAIL** — steep gas-supported cup at `t = 1 s`; wider `gas_ar` reaches `31.6°`) | **FAIL (honest)** |
| **Gate 2** | Length-scale height scaling `a ∝ H` (`6.35–12.70 cm`) | `p_H ∈ [0.65, 1.35]` in `a ∝ H^{p_H}` and `a(H_max) > a(H_min)` | `a = 2.52, 2.78, 3.99, 3.15 cm` (`a(12.7) > a(6.35)` **PASS**); **`p_H = 0.445`** (**FAIL**) | **FAIL (honest)** |
| **Gate 3** | Volumetric rate scaling `a³ b ∝ ρ v² D²` independent of `H` | `p_q ∈ [0.65, 1.35]`, `p_D ∈ [1.40, 2.60]`, `\|p_H\| ≤ 0.50` for `a³ b` | `a³ b`: **`p_H = +0.441`** (**PASS**), `p_q = 1.605` (**FAIL**), `p_D = 5.852` (**FAIL**). *Diagnostic cross-check on direct `dV/dt`*: **`p_q = 1.302`**, **`p_D = 2.345`**, **`p_H = -0.195`** (all 3 inside band) | **FAIL (honest)** |
| **Gate 4** | Quantitative check vs digitised Metzger 2009 Fig. 14 & Fig. 12 | `a(7.62 cm)` within `±35%` of Fig. 14 (`1.151 cm`); Ar `37 m/s` `V(1.0 s)` within `±50%` of Fig. 12 (`9.67 mL`) | `a = 2.783` vs `1.151 cm` (`2.42×`, **FAIL**); `V = 50.30` vs `9.67 mL` (`5.20×`, **FAIL**). *Note*: `b vs ρv²` (`0.87–5.64 s⁻¹`) closely tracks Fig. 14 (`0.26–6.97 s⁻¹`) | **FAIL (honest)** |
| **Gate 5** | Mass conservation & severed-drag negative control | `max \|M(t)-M(0)\|/M(0) ≤ 1e-12` across all 13 runs; `ctrl_severed` `d_max < 1.0 mm` & `max_eroded == 0` | **`0.000e0`** (bit-exact across all 13 runs); `ctrl_severed`: `d_max = 0.000 cm`, `0/6912` eroded | **PASS** |

- **Overall verdict:** **FAIL (honest physics findings; zero pass bands relaxed)**.

## Honest Assessment of Weaknesses & Physical Diagnosis

1. **Inviscid Euler jet (`viscous = false`, no turbulence model) explains both
   Gate 2 (`p_H = 0.445 < 1.0`) and Gate 4 (`a` `2.42×` too deep, `V` `5.20×`
   too large):**
   Metzger (2010) attributes `a ∝ H` directly to linear turbulent spreading of
   a round jet (`r_jet ∝ H`). Without turbulent entrainment, the Euler jet
   delivers undiluted stagnation pressure onto the bed (driving `2.4×` deeper
   `a` and `5.2×` larger `V`, consistent with the `2.73×` offset in
   `bench_metzger_scour`) and spreads only via numerical diffusion, weakening
   the `H`-dependence of `a`.
2. **Early-time (`t = 1.0 s`) gas-supported inner cup vs late-time outer
   angle-of-repose cone (Gate 1):**
   All 12 cratering runs exhibit a clean inner paraboloid (`R² = 0.977–0.9998`,
   beating a pure cone in every case). At `t = 1.0 s`, however, baseline `gas_n2`
   still has a steep gas-supported rim (`θ_outer = 56.7°`), whereas the wider
   `gas_ar` crater (`W = 5.11 cm`) has begun outer-lip collapse and reaches
   `θ_outer = 31.6°` (within `1.4°` of `φ = 33.0°`). Longer physical duration
   (`t = 3–5 s`) is needed for full outer-cone development across all runs.
3. **Why `a³ b` amplifies small-`D` grid under-resolution while direct `dV/dt`
   obeys `ρ v² D² H⁰` (Gate 3):**
   At the smallest nozzle `D = 0.4572 cm`, the CFD cell width `dx = 4.58 mm`
   resolves the pipe across only `~1.0` cell, reducing fitted `a` from `2.78 cm`
   to `0.52 cm`. Because `a³ b` cubes `a`, that `5.3×` drop in `a` becomes a
   `150×` drop in `a³`, inflating the `a³ b` diameter exponent to `D^{5.85}`.
   In contrast, the directly measured volumetric rate `dV/dt` satisfies all
   three Metzger (2010) scalings simultaneously: **`dV/dt ∝ (ρ v²)^{1.30} D^{2.34} H^{-0.19}`**.
4. **Coarse-grained continuum SPH (`spacing = 4.5 mm = 32 d_p`):**
   Bulk Di Felice drag + `-V_p ∇p` drives bulk diffusion-driven shearing rather
   than individual `140 µm` grain saltation, and discrete vertical SPH layers
   cause small stair-stepping in `d(t)`.
5. **3-D Cartesian vs Metzger's half-domain viewing window:**
   Full 3-D periodic-in-x/y domain omits window friction (bounded to `O(10–20%)`
   in `dV/dt` by `bench_metzger_scour`).

## Committed Plots

- ![Crater shape: inner paraboloid + outer cone](plots/crater_shape_paraboloid_cone.png)
- ![Parameter sweeps vs vector-digitised Metzger 2009 Fig. 14](plots/scaling_vs_metzger_fig14.png)
- ![Volumetric rate scaling a³b and dV/dt vs ρv², D, H](plots/volumetric_rate_collapse.png)
- ![Metzger 2009 Fig. 12 Ar 37 m/s volume and gas/control depth traces](plots/fig12_ar37_and_controls.png)

## How to Run

```bash
# Single baseline N2 run
cargo run --release --example bench_metzger_sweep -- \
    --gas N2 --h-cm 7.62 --d-cm 0.775 --u-jet 40.0 --t-end 1.0 \
    --tag gas_n2 --out-csv examples/bench_metzger_sweep/out/gas_n2.csv \
    --out-profile examples/bench_metzger_sweep/out/gas_n2_profile.csv

# Re-extract vector-digitised Metzger 2009 Fig. 14 data
uv run --with pymupdf --with numpy python3 examples/bench_metzger_sweep/data/digitise_fig14.py

# Regenerate all plots and PASS/FAIL summary from out/*.csv
uv run --with matplotlib --with numpy --with scipy python3 examples/bench_metzger_sweep/sweep.py
```
