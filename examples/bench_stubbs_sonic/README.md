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
| Nozzle exit state `(M_e, u_e, J)` | Exit at ambient pressure: `M_e = 0.635 / 0.833 / 0.987`, `u_e = 210 / 268 / 310 m/s`, `J = 1.092 / 1.878 / 2.638 N`. **The recorded runs used** `M_e = 1`, `313.8 m/s`, `1.632 / 2.197 / 2.667 N` | **DERIVED** from `ṁ`, `D` and `T_0`; departs from the source, [see below](#nozzle-exit-state) |
| Nozzle stand-off sweep `h/D` | `25, 40, 55, 70, 80` (`h = 12.3–39.4 cm`) | **CITED** (Stubbs 2024 Ch. 5) |
| Ambient pressure / stag. temp | `p_amb = 101.325 kPa`, `T_0 = 294.0 K` (dry air, `γ = 1.4`, `R = 287.058`) | **CITED** (Stubbs 2024 Table 2.4) |
| Sand grain diameter `d_p` | `725 µm` (midpoint of `600–850 µm` ASTM C 778 quartz sand) | **CITED** (Stubbs 2024 Sec. 2.1.1) |
| Grain density / bulk density | `ρ_s = 2650 kg/m³`, `ρ_b = 1650 kg/m³` (`ε_0 = 0.377`) | **CITED** (Stubbs 2024 Sec. 2.1.1) |
| μ(I) rheology (`μ_s, μ_2, I_0, c`) | `0.65`, `0.91`, `0.28`, `c = 0` | **ASSUMED** (cohesionless dry quartz sand, matching `bench_metzger_scour`) |
| SPH bulk modulus `K` | `5.0e4 Pa` (`c_sph ≈ 5.5 m/s`) | **ASSUMED** (weakly compressible SPH) |
| Baseline discretization | `20 cm × 20 cm` box, `H_bed = 7.2 cm`, CFD `24×24×(24–38)` (`LowMachPrecond::None`), SPH `sp = 8.0 mm` (`5625` free parcels), `dt_sph = 6e-5 s`, `couple_dt = 5 ms` | Numerical baseline |

## Nozzle exit state

The driver takes the exit state that passes the given flow at a stagnation temperature of `294 K`: subsonic at ambient pressure up to `8.63 g/s`, sonic with raised pressure above. **This departs from the source.** Stubbs (2024, Table 2.4) assumes a choked exit at every flow rate, and does not measure it.

- **Why the exit is not choked below `8.63 g/s`:** sonic flow at ambient pressure through this nozzle carries `8.63 g/s`. A choked exit at `5.2 g/s` would need `61 kPa` there, below the surrounding air.
- **Why the source assumes it:** the supply pressure is high enough. But the nozzle is a tube `356 mm` long, and friction uses up the pressure on the way. The source's own friction calculation gives `101 kPa` at the exit at `8.62 g/s`, so the exit is only just choked at the highest setting.
- **The measurements agree better:** erosion rate over thrust is `76, 82, 87 cm³/s` per newton at `5.2, 7.0, 8.5 g/s`. Over mass flow it is `16, 22, 27 cm³/g`.

**The recorded runs keep the old state.** Their thrust is `49 %` too high at `5.2 g/s`, `17 %` at `7.0 g/s` and `1 %` at `8.5 g/s`. They have not been repeated, and the present driver cannot reproduce them.

**Gate 2 loses its stated reason, not its band.** Stubbs & Mehta (2025, Eq. 21) expect erosion to be linear in mass flow because the exit speed is constant. Below choking the speed grows with the flow, so thrust grows faster than the flow. The gate still compares with the measured rates, which are close to linear over this range (`R² = 0.995`), so its band stays.

## Evidence Tier

**Experiment** (digitized primary `d(t)`, `V(t)`, and `dV/dt` data from Stubbs
2024 Figs. 5.1, 5.13, 5.16, 5.17 across `ṁ = 5.2 / 7.0 / 8.5 g/s` and
`h/D = 25–80`) + **empirical correlation** (Crist 1966 / Ashkenas & Sherman 1966
underexpanded Mach-disk standoff at `NPR = 15`) + **resolution convergence**
(SPH & CFD) + **negative control** (`GranularDragLaw::Zero`).

## Pre-Registered Pass Bands & Results (Never Relaxed)

Executed in `--release` mode on **`Elizabeths-Mac-Mini`** (`mini-1`) and
**`Elizabeths-Mac-Mini-2`** (`mini-2`, `aarch64-apple-darwin`, 3/3 unit tests passing).

> **WITHDRAWN (2026-12-26), pending a re-run:** every passing part of Gates 2 to 6 that rests on the crater. The values stay as a record and support no verdict. The bed was released before the jet had settled, the gas force on it was off by about `100 %`, and the depth reading scatters by up to `1.24 cm` between runs that differ only in round-off. In this case the jet is also wrong: it does not spread on its way to the bed, and because the nozzle is narrower than one gas cell its speed depends on the gas grid. The driver also takes the nozzle as choked at every flow rate, which makes the thrust 49 % too high at `5.2 g/s` and 17 % at `7.0 g/s`. In the convergence runs the gas cells do not fit the parcel spacing, so a uniform bed looks patchy to the gas. The recorded FAILs stay. Gate 1 has no bed and stands. Details: [`VALIDATION.md`](../VALIDATION.md#withdrawal-2026-12-26-crater-contact-and-landing-passes).

> **Gas and bed cover different times.** Each exchange advances the gas `0.078 ms` but the bed `4.98 ms`, so parcels receive about `64×` the impulse and drag work the gas loses. This is a quasi-steady shortcut, and the gas is not settled when the bed is released: at `8.5 g/s, 55 D`, a longer start-up moves crater onset from `0.295` to `0.010 s`. The growth of onset time with `h/D` is the slowed flight of the jet. Depths, onset times and rates below carry that lag. Measured intervals are printed as `EXCHANGE` lines. Details: [`VALIDATION.md`](../VALIDATION.md#addendum-2026-12-25-time-covered-per-exchange-in-the-hand-driven-loops).

> **Recorded times are 0.4 % long.** These runs counted `5.00 ms` per exchange while the bed advanced `4.98 ms`. The clock is corrected.

> **Recorded before the 2026-12-26 move to corrected solver versions.** The runs here have not been repeated. In one short run the move changes crater depth from `5.90` to `6.34 cm` and volume from `246` to `249 cm³` at `0.45 s` (`8.5 g/s`, `55 D`); the depth change is within the round-off scatter given below. Details: [`VALIDATION.md`](../VALIDATION.md#addendum-2026-12-26-move-to-the-corrected-solver-versions).

> **Measured gas-force error.** With the shipped 24 steps per exchange, the gas force on the parcels at `0.10 s` is off by `100 %`, relative to the force after 8,000 more gas steps on a frozen bed (`8.5 g/s`, `55 D`). The net vertical force is `+0.25 N` instead of `-1.69 N`. **The crater-depth reading has up to `1.24 cm` round-off scatter:** six runs whose starting positions differ by at most `1e-9` of a spacing spread that far. Details: [`VALIDATION.md`](../VALIDATION.md#addendum-2026-12-26-move-to-the-corrected-solver-versions).

| Gate | Observable | Pre-registered pass band | Measured result | Status |
|---|---|---|---|---|
| **Gate 1** | Underexpanded sonic jet Mach disk (`NPR = 15.0`, `D = 4.93 mm`) | `M_max > 1.25`, `|x_M/D_eff - ref|/ref ≤ 25%`, `n_nonphys == 0` | `M_max = 3.323`, `x_M/D_eff = 2.686` vs `2.547` (**`5.45%`** err), `min_p = 19.6 kPa`, `n_nonphys = 0` | **PASS** |
| **Gate 2** | Linear mass-flow scaling `dV/dt = k·ṁ + b` (`5.2 / 7.0 / 8.5 g/s` at `h/D = 55, 70`; Stubbs & Mehta Eq. 21, [an empirical fit here](#nozzle-exit-state)) | `0 < dV/dt(5.2) < dV/dt(7.0) < dV/dt(8.5)`, linear `R² ≥ 0.90`, `|k - k_exp|/k_exp ≤ 50%` (`k_exp = 43.91 cm³/g`; Stubbs exp passes) | Positive & monotonic at both `55D` (`307.7 < 325.9 < 389.9 cm³/s`, `k = 24.4` [`-44.4%`, **WITHDRAWN**, was PASS], `R² = 0.874`) & `70D` (`300.6 < 381.6 < 525.1 cm³/s`, `R² = 0.956` [**WITHDRAWN**, was PASS], `k = 67.3` [`+53.2%`]) | **FAIL (honest)** |
| **Gate 3** | Absolute `dV/dt` vs Stubbs (2024) Fig. 5.17 (`83.1 / 153.3 / 228.5 cm³/s`) | Within `±50%` of Stubbs mean for all three `ṁ` at `55D` & `70D` | `5.2 g/s`: `308 / 301` (`+270% / +262%`); `7.0 g/s`: `326 / 382` (`+113% / +149%`); `8.5 g/s`: `390 / 525` (`+71% / +130%`) | **FAIL (honest)** |
| **Gate 4** | Time-resolved `d(t)` & `V(t)` (`8.5 g/s`, `55D & 70D`) + log fit | `d` rel RMSE `≤ 35%`, `V` rel RMSE `≤ 50%`, log `R² ≥ 0.85` | `V(t)` rel RMSE **`44.4%`** at `55D` (**WITHDRAWN**, was a PASS sub-band) and `93.3%` at `70D`; `d(t)` rel RMSE `122% / 275%` (hits `63.3 mm` bed floor); log `R² = 0.78 / 0.77` | **FAIL (honest)** |
| **Gate 5** | Height sweep `h/D ∈ {25, 40, 55, 70, 80}` (`8.5 g/s`) | Monotonic `d(h/D)` decrease at `t_cmp`, `CV(dV/dt) ≤ 35%` over `55–80D` | **`CV(dV/dt) = 15.0%`** (**WITHDRAWN**, was a PASS sub-band); early `d(0.30 s)` decreases `63.3 > 50.9 > 10.9 > 0.0 = 0.0 mm`, but all 5 hit `63.3 mm` floor by `t_cmp = 0.88 s` | **FAIL (honest)** |
| **Gate 6** | SPH (`10/8/6.5 mm`) & CFD (`16/24/32`) convergence (`t = 0.415 s`) & mass | Fine-med `≤ 25%`; `max_mass_err ≤ 1e-12` across all 14 runs | SPH `0.04%`, CFD `0.00%` (**WITHDRAWN**, was inside the band: all runs sit on the floor at `63.3 mm`); bit-exact `0.000e0` mass on 8/14 runs (incl. `conv_sph_fine`), 1–4 parcel escape (`1.78e-4`–`7.11e-4`) on 6 high-energy runs | **FAIL (honest)** |
| **Gate 7** | Severed-drag negative control (`GranularDragLaw::Zero`, `8.5 g/s, 55D`) | `d_max < 1.0 mm` and `max_eroded == 0` | Final volume drops **283×** (`249.4 → 0.88 cm³`, peak `4.01 cm³`), depth drops **5.8×** (`63.3 → 10.92 mm`), `mass_err = 0.000e0`, but `-V_p ∇p` alone indents `10.92 mm` | **FAIL (honest)** |

- **Overall verdict:** **FAIL (honest physics & domain-depth findings; no pass band relaxed)**. Standing: Gate 1 PASS, Gates 2 to 7 FAIL. Agreement with Stubbs quoted in items 1 and 2 below is withdrawn.

## Honest Assessment of Weaknesses & Physical Diagnosis

1. **Inviscid Euler jet (`viscous = false`, no turbulence model) over-delivers centerline dynamic pressure over `h/D = 25–80`:**
   With the choked sonic exit that the source assumes (`M_e = 1.0`, `u_e = 313.8 m/s`, `J = ṁ u_e = 1.632 / 2.197 / 2.667 N`) and exact discrete momentum-flux conservation on `ZHi`, all three mass flow rates (`5.2 / 7.0 / 8.5 g/s`) actively excavate craters (`dV/dt = 308 / 326 / 390 cm³/s` at `55D` and `301 / 382 / 525 cm³/s` at `70D`) and are strictly monotonic with `ṁ`. However, because inviscid Euler lacks turbulent mixing-layer entrainment and jet spreading over `h/D = 25–80`, centerline dynamic pressure at the bed is too high, overpredicting `dV/dt` by `1.7–3.7×` (the same mechanism diagnosed in `bench_metzger_scour`).
2. **Bulk shearing excavates rapidly to the `7.2 cm` bed floor (`63.3 mm`):**
   Across all `ṁ` and `h/D = 25–80`, stagnation `-V_p ∇p` plus Di Felice drag excavates a narrow core down to the rigid bed floor (`63.3 mm`), saturating `d(t)` before `t = 0.9 s` and confounding Gate 4 (`d(t)`), Gate 5 (`mono_depth`), and Gate 6 (`t = 0.415 s` convergence). Even so, total crater **volume** `V(t)` at `8.5 g/s, 55D` tracks Stubbs (2024) Fig. 5.13 to **`44.4%` rel RMSE** (inside the `50%` sub-band), `dV/dt` across `55–80D` is nearly height-independent (`CV = 15.0% ≤ 35%`), and linear scaling slopes bracket Stubbs (`-44.4%` at `55D`, `+53.2%` at `70D`; `R² = 0.874 / 0.956`).
3. **Sub-cell Cartesian nozzle (`D/dx ≈ 0.6`):**
   The `ZHi` nozzle BC solves for exact discrete thrust `J = sum((ρ w² + Δp) Δx Δy) = ṁ u_e` to `< 1e-9`, but spreading `D = 4.93 mm` over 4 cells (`dx = 8.33 mm`) replaces the near-field sonic core with a broader subsonic momentum-equivalent patch (`w ≈ 70–89 m/s`); near-field shock cells are verified separately in Gate 1 (`4 cells/D`, `5.45%` Mach-disk error).
4. **Severed-drag control (`Gate 7`) still retains `-V_p ∇p`:**
   Zeroing `GranularDragLaw` reduces final excavated volume by **283×** (`249.4 → 0.88 cm³`, peak `4.01 cm³`), confirming interphase drag drives >99% of net excavation, while the remaining `10.92 mm` transient dent is caused by `include_pressure_grad: true` applying the `2.667 N` jet's stagnation pressure gradient directly.
5. **Minor parcel escape in 6 high-energy runs:**
   Bit-exact `0.000e0` mass conservation holds on 8/14 runs (including all 4 convergence runs and `ctrl_severed`), while 6 high-energy `7.0–8.5 g/s` runs lose 1–4 of 5625 parcels (`1.78e-4`–`7.11e-4`) through the top `z` boundary during vigorous ejecta lofting. Deeper beds (`H_bed = 12 cm`), turbulent jet mixing (RANS/LES), and higher-ceiling ejecta capture are tracked as follow-ups.

## Committed Plots

The three crater figures below the first are **WITHDRAWN** as evidence.

- ![Underexpanded sonic jet Mach disk (Gate 1)](plots/underexpanded_mach_disk.png)
- ![Erosion rate vs mass flow rate (Gates 2 & 3)](plots/mdot_scaling_vs_stubbs.png)
- ![Time-resolved d(t) and V(t) vs Stubbs 2024 (Gate 4)](plots/crater_dt_vt_vs_stubbs.png)
- ![Height sweep, resolution convergence, and negative control (Gates 5–7)](plots/height_sweep_and_convergence.png)

## Erosion pilot

`--pilot` imposes a jet from published measurements, releases the bed only once that jet is established, and averages the force over 1 ms exchanges. It tests erosion, not the jet, and has not been run beyond smoke tests. Settings, runs and the requirements fixed in advance: [`PILOT.md`](PILOT.md).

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
