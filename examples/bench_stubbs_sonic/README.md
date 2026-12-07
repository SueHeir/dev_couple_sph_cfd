# bench_stubbs_sonic — Stubbs Sonic-Nozzle Compressible Cratering

First compressible-jet plume–surface interaction (PSI) crater validation gate
for `dev_couple_sph_cfd` (`sph_cfd::volfrac`), coupling a 3-D volume-averaged
compressible Euler solver (`dev_field_efvm` + `peri_cfd`, HLLC + Minmod +
TVD-RK3, no low-Mach preconditioning) to a continuum μ(I) granular SPH bed
(`dev_soil_sph`, never discrete DEM) via Di Felice (1994) interphase drag and
`-V_p ∇p` pressure-gradient forcing.

No erosion threshold or empirical scour-rate law is hard-coded: crater
excavation emerges directly from interphase drag and pressure-gradient forces
acting on the granular SPH bed.

## Primary References

1. **D. C. Stubbs**, *"An Experimental Investigation of Crater Formation Physics
   During Plume-Surface Interactions Using Non-Intrusive Measurement
   Techniques,"* Ph.D. Dissertation, Auburn University, Aug. 2024, open-access
   ETD: `https://etd.auburn.edu/handle/10415/9325` (Table 2.4 nozzle properties,
   Sec. 2.1.1 sand properties, Ch. 5 Figs. 5.1, 5.13, 5.16, 5.17; digitized
   under [`data/`](data/PROVENANCE.md)).
2. **D. C. Stubbs and M. Mehta**, *"A Data-Derived Scaling Approach for
   Plume-Surface Interaction Crater Formation,"* NASA NTRS `20250011216` (2025),
   Sec. IV.A Fig. 7 (`ṁ = 5.2 / 7.0 / 8.5 g/s`, `h/D = 40–80`, `V̇ ∝ ṁ`,
   `R² = 0.96`; see [`data/PROVENANCE.md`](data/PROVENANCE.md) for the
   verified `1000×` y-axis exponent erratum in NTRS Fig. 7 vs. Stubbs 2024
   Fig. 5.17).
3. **D. C. Stubbs, L. Silwal, V. N. Bhargav, B. S. Thurow, V. Raghav, and D. E.
   Scarborough**, *"The Effect of Reduced Ambient Pressure on Plume-Surface
   Interaction Cratering Dynamics,"* *AIAA Journal* **63**(3):1062–1077 (2025),
   doi:10.2514/1.J064431 (paywalled; atmospheric 101 kPa data and 4.93 mm sonic
   nozzle match Stubbs 2024 Ch. 2 & Ch. 5).
4. **S. Crist, P. M. Sherman, and D. R. Glass**, *AIAA J.* **4**(1):68–71 (1966)
   and **H. Ashkenas and F. S. Sherman**, NASA-CR-60423 (1966) (underexpanded
   Mach-disk correlation `x_M/D = 0.645–0.670 √(p_0/p_a)` for `15 ≤ p_0/p_a ≤ 17,000`).
5. **R. Di Felice**, *Int. J. Multiphase Flow* **20**(1):153–159 (1994).

## Setup & Parameters

| Parameter | Value | Provenance |
|---|---|---|
| Nozzle inner diameter `D` | `4.93 mm` (`A_e = 1.9089e-5 m²`) | **CITED** (Stubbs 2024 Table 2.4; Stubbs & Mehta 2025) |
| Mass flow sweep `ṁ` | `5.2, 7.0, 8.5 g/s` (`30, 40, 50 psia`) | **CITED** (Stubbs & Mehta 2025 Sec. IV.A; Stubbs 2024 Ch. 5) |
| Nozzle exit state `(M_e, u_e, J)` | `(0.635, 210.0 m/s, 1.092 N)`, `(0.833, 268.2 m/s, 1.878 N)`, `(0.987, 310.4 m/s, 2.638 N)` | **DERIVED** (1-D compressible isentropic exit at `T_0 = 294 K`, `p_amb = 101.325 kPa`) |
| Nozzle stand-off sweep `h/D` | `25, 40, 55, 70, 80` (`h = 12.3–39.4 cm`) | **CITED** (Stubbs 2024 Ch. 5) |
| Ambient pressure / stag. temp | `p_amb = 101.325 kPa`, `T_0 = 294.0 K` (dry air, `γ = 1.4`, `R = 287.058`) | **CITED** (Stubbs 2024 Table 2.4) |
| Sand grain diameter `d_p` | `725 µm` (midpoint of `600–850 µm` ASTM C 778 quartz sand) | **CITED** (Stubbs 2024 Sec. 2.1.1) |
| Grain density / bulk density | `ρ_s = 2650 kg/m³`, `ρ_b = 1650 kg/m³` (`ε_0 = 0.377`) | **CITED** (Stubbs 2024 Sec. 2.1.1) |
| μ(I) rheology (`μ_s, μ_2, I_0, c`) | `0.65`, `0.91`, `0.28`, `c = 0` | **ASSUMED** (cohesionless dry quartz sand, matching `bench_metzger_scour`) |
| SPH bulk modulus `K` | `5.0e4 Pa` (`c_sph ≈ 5.5 m/s`) | **ASSUMED** (weakly compressible SPH) |
| Baseline discretization | `20 cm × 20 cm` box, `H_bed = 7.2 cm`, CFD `24×24×(24–38)` (`LowMachPrecond::None`), SPH `sp = 8.0 mm` (`5625` free parcels), `dt_sph = 6e-5 s`, `couple_dt = 5 ms` | Numerical baseline |

## Evidence Tier

**Experiment** (digitized primary `d(t)`, `V(t)`, and `dV/dt` data from Stubbs
2024 Figs. 5.1, 5.13, 5.16, 5.17 across `ṁ = 5.2 / 7.0 / 8.5 g/s` and
`h/D = 25–80`) + **empirical correlation** (Crist 1966 / Ashkenas & Sherman 1966
underexpanded Mach-disk standoff at `NPR = 15`) + **resolution convergence**
(SPH & CFD) + **negative control** (`GranularDragLaw::Zero`).

## Pre-Registered Pass Bands & Results (Never Relaxed)

Executed in `--release` mode on **`Elizabeths-Mac-Mini-2`**
(`aarch64-apple-darwin`, 3/3 unit tests passing).

| Gate | Observable | Pre-registered pass band | Measured result | Status |
|---|---|---|---|---|
| **Gate 1** | Underexpanded sonic jet Mach disk (`NPR = 15.0`, `D = 4.93 mm`) | `M_max > 1.25`, `|x_M/D_eff - ref|/ref ≤ 25%`, `n_nonphys == 0` | `M_max = 3.323`, `x_M/D_eff = 2.686` vs `2.547` (**`5.45%`** err), `min_p = 19.6 kPa`, `n_nonphys = 0` | **PASS** |
| **Gate 2** | Mass-flow scaling `dV/dt ∝ ṁ` (`5.2 / 7.0 / 8.5 g/s` at `h/D = 55, 70`) | Strictly monotonic, linear `R² ≥ 0.90`, power-law `p ∈ [0.65, 1.50]` | Monotonic at both `55D` (`0.0 < 315.2 < 404.3 cm³/s`, `R² = 0.934`) & `70D` (`0.0 < 332.2 < 383.0 cm³/s`, `R² = 0.883`), but `5.2 g/s` is sub-threshold (`0.0 cm³/s` -> `p = NaN`) | **FAIL (honest)** |
| **Gate 3** | Absolute `dV/dt` vs Stubbs (2024) Fig. 5.17 (`83.1 / 153.3 / 228.5 cm³/s`) | Within `±50%` of Stubbs mean for all three `ṁ` at `55D` & `70D` | `5.2 g/s`: `0.0` (`-100%`); `7.0 g/s`: `315 / 332` (`+106% / +117%`); `8.5 g/s`: `404 / 383` (`+77% / +68%`) | **FAIL (honest)** |
| **Gate 4** | Time-resolved `d(t)` & `V(t)` (`8.5 g/s`, `55D & 70D`) + log fit | `d` rel RMSE `≤ 35%`, `V` rel RMSE `≤ 50%`, log `R² ≥ 0.85` | `V(t)` rel RMSE **`28.4%`** at `55D` (**PASS** sub-band) and `50.4%` at `70D`; `d(t)` rel RMSE `109% / 233%` (hits `63.3 mm` bed floor); log `R² = 0.80 / 0.79` | **FAIL (honest)** |
| **Gate 5** | Height sweep `h/D ∈ {25, 40, 55, 70, 80}` (`8.5 g/s`) | Monotonic `d(h/D)` decrease at `t_cmp`, `CV(dV/dt) ≤ 35%` over `55–80D` | **`CV(dV/dt) = 9.45%`** (**PASS** sub-band); early `d(0.50 s)` decreases `63.3 > 58.9 > 50.9 = 50.9 > 26.9 mm`, but all 5 hit `63.3 mm` floor by `t_cmp = 0.92 s` | **FAIL (honest)** |
| **Gate 6** | SPH (`10/8/6.5 mm`) & CFD (`16/24/32`) convergence (`t = 0.6 s`) & mass | Fine-med `≤ 25%`; `max_mass_err ≤ 1e-12` across all 14 runs | SPH `0.04%`, CFD `0.00%` (floor-saturated at `63.3 mm`); bit-exact `0.000e0` mass on 9/14 runs, 1-parcel escape (`1.78e-4`) on 4 runs, `1.52e-3` on `conv_sph_fine` | **FAIL (honest)** |
| **Gate 7** | Severed-drag negative control (`GranularDragLaw::Zero`, `8.5 g/s, 55D`) | `d_max < 1.0 mm` and `max_eroded == 0` | Volume drops **300×** (`265.9 → 0.88 cm³`), depth drops **22×** (`63.3 → 2.92 mm`), `mass_err = 0.000e0`, but `-V_p ∇p` alone indents `2.92 mm` | **FAIL (honest)** |

- **Overall verdict:** **FAIL (honest physics & domain-depth findings; no pass band relaxed)**.

## Honest Assessment of Weaknesses & Physical Diagnosis

1. **Continuum μ(I) bulk-yield threshold blocks `5.2 g/s` (`0.0 cm³/s` vs Stubbs `83.1 cm³/s`):**
   Consistent with Gate 6 (`bench_vf_wall_jet_shields`), coarse-grained continuum
   μ(I) SPH (`sp = 8 mm = 11 d_p`) requires bulk sheet-yield shear (`θ_cr ≈ 0.27`)
   rather than single-grain Shields saltation (`θ_cr ≈ 0.04`). At `5.2 g/s`
   (`J = 1.09 N`), the impinging jet sits above physical saltation onset but
   below continuum μ(I) bulk yield.
2. **Above threshold (`7.0–8.5 g/s`), bulk shearing excavates deeper than surface saltation and hits the `7.2 cm` bed floor:**
   Once continuum yield is exceeded (`t ≈ 0.3–0.4 s`), stagnation `-V_p ∇p` plus
   Di Felice drag rapidly excavates a narrow core down to the rigid bed floor
   (`63.3 mm`), saturating `d(t)` across `h/D = 25–80` by `t = 0.92 s` and
   confounding Gate 4 (`d(t)`), Gate 5 (`mono_depth`), and Gate 6 (`t = 0.6 s`
   convergence). Remarkably, total crater **volume** `V(t)` at `8.5 g/s, 55D`
   still tracks Stubbs (2024) Fig. 5.13 to **`28.4%` rel RMSE** and shows
   height-independent `dV/dt` (`CV = 9.45%` across `55–80D`).
3. **Inviscid Euler jet (`viscous = false`, no turbulence model) & sub-cell Cartesian nozzle (`D/dx ≈ 0.6`):**
   Although the `ZHi` nozzle BC conserves exact compressible jet thrust `J`,
   inviscid Euler lacks turbulent mixing-layer entrainment over `h/D = 25–80`,
   delivering higher centerline dynamic pressure onto the bed than a real
   turbulent jet (the same mechanism diagnosed in `bench_metzger_scour`).
4. **Severed-drag control (`Gate 7`) still retains `-V_p ∇p`:**
   Zeroing `GranularDragLaw` reduces excavated volume by **300×** (`265.9 → 0.88 cm³`),
   confirming interphase drag drives >99.6% of excavation, while the remaining
   `2.92 mm` dent is caused by `include_pressure_grad: true` applying the sonic
   jet's stagnation pressure gradient directly.
5. **Single-parcel escape & fine-SPH timestep:**
   Four `8.5 / 7.0 g/s` runs lost 1 of 5625 parcels (`1.78e-4`), and
   `conv_sph_fine` (`sp = 6.5 mm` at `dt_sph = 6e-5 s`) experienced mild
   explicit-CFL bounce (`15/9900` parcels, `1.52e-3`). Deeper beds (`H_bed = 12 cm`)
   and smaller `dt_sph` scaled with `sp` are tracked as follow-ups.

## Committed Plots

- ![Underexpanded sonic jet Mach disk (Gate 1)](plots/underexpanded_mach_disk.png)
- ![Erosion rate vs mass flow rate (Gates 2 & 3)](plots/mdot_scaling_vs_stubbs.png)
- ![Time-resolved d(t) and V(t) vs Stubbs 2024 (Gate 4)](plots/crater_dt_vt_vs_stubbs.png)
- ![Height sweep, resolution convergence, and negative control (Gates 5–7)](plots/height_sweep_and_convergence.png)

## How to Run

```bash
# Unit tests
cargo test --release --example bench_stubbs_sonic

# Gate 1: Underexpanded sonic Mach-disk check (NPR = 15)
cargo run --release --example bench_stubbs_sonic -- \
    --underexpanded-check --npr 15.0 \
    --out-csv examples/bench_stubbs_sonic/out/underexpanded_mach.csv \
    --out-json examples/bench_stubbs_sonic/out/underexpanded_check.json

# Single coupled sonic-jet crater run (8.5 g/s, h/D = 55)
cargo run --release --example bench_stubbs_sonic -- \
    --mdot-gs 8.5 --h-over-d 55 --t-end 1.0 \
    --out-csv examples/bench_stubbs_sonic/out/mdot8p5_h55D.csv

# Regenerate all plots and PASS/FAIL summary
uv run --with matplotlib --with numpy --with scipy \
    python3 examples/bench_stubbs_sonic/sweep.py
```
