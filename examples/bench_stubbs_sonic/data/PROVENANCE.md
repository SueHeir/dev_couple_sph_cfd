# Provenance of Digitized Reference Data (`bench_stubbs_sonic`)

All experimental reference curves and scalar rates in this directory were
extracted directly from the open-access primary dissertation of **Daniel C.
Stubbs (Aug. 2024)** and cross-checked against the NASA NTRS report of **Stubbs
& Mehta (2025)**.

## Primary Sources

1. **D. C. Stubbs**, *"An Experimental Investigation of Crater Formation Physics
   During Plume-Surface Interactions Using Non-Intrusive Measurement
   Techniques,"* Ph.D. Dissertation, Auburn University, Aug. 2024, open-access
   ETD: `https://etd.auburn.edu/handle/10415/9325`
   (`Stubbs_PhD_Dissertation.pdf`, 62,180,027 bytes).
   - **Nozzle properties:** Ch. 2 Sec. 2.5, Table 2.4 (PDF p. 103): `D = 4.93 mm`,
     `A = 1.9089e-5 m²`, `T_0 = 294 K`, `γ = 1.4`, `R = 287 J/(kg·K)`, choked
     exit `M_2 = 1.0`, `T_2 = 245 K`, `u_2 = 313.8 m/s`, `P_{0,1} = 354.53 kPa`,
     `ṁ = 8.62 g/s` (also atmospheric facility Table 2.1, PDF p. 64: `D = 4.57 mm`,
     `P_{0,1} = 355 kPa`, `ṁ = 8.5 g/s`, `u_2 = 314 m/s`, `P_2 = 110 kPa`).
   - **Granular simulant:** Ch. 2 Sec. 2.1.1 (PDF pp. 65–66): ASTM C 778
     cohesionless, naturally rounded quartz sand, `d_p = 600–850 µm` (midpoint
     `725 µm`), grain mineral density `ρ_s = 2650 kg/m³`, bulk density
     `ρ_b = 1650 kg/m³` (`ε_0 = 0.377`, packing fraction `~0.6`).
   - **Atmospheric `d(t)` curves:** Ch. 5 Fig. 5.1 (PDF p. 151, embedded
     `4208×2676` / `4208×2310` PNGs), `30 / 40 / 50 psia` (`5.2 / 7.0 / 8.5 g/s`),
     `h/D = 25–80`.
   - **Atmospheric `V(t)` curves:** Ch. 5 Fig. 5.13 (PDF p. 167, embedded
     `4258×2689` / `4258×2310` PNGs), `30 / 40 / 50 psia`, `h/D = 25–80`.
   - **Mean volumetric erosion rates `dV/dt`:** Ch. 5 Fig. 5.16 (`0–2 s` mean,
     `h/D = 25–80`) and Fig. 5.17 (`0.6–2.0 s` post-transient mean, `h/D = 40–80`,
     PDF p. 171, embedded `1928×1473` PNGs).

2. **D. C. Stubbs and M. Mehta**, *"A Data-Derived Scaling Approach for
   Plume-Surface Interaction Crater Formation,"* NASA NTRS `20250011216` (2025),
   local archive `nas_pdfs/ntrs_20250011216.pdf` and `nas_txt/ntrs_20250011216.txt`.
   - Sec. IV.A & Fig. 7 (PDF p. 10): explicitly maps the three atmospheric
     operating conditions of Stubbs (2024) to `ṁ = 5.2, 7.0, 8.5 g/s` with the
     `4.93 mm` sonic nozzle on `600–850 µm` sand at `101 kPa`, and fits
     `V̇ ∝ ṁ` (`R² = 0.96`) across `h/D = 40–80`.
   - **Verified unit-exponent erratum in NTRS Fig. 7:** NTRS Fig. 7 labels the
     y-axis `V̇ [m³/s]` with a `1e-7` top multiplier (`0.60–2.38 × 10⁻⁷ m³/s`),
     which is **1000× too small** compared to the primary Stubbs (2024) data:
     Fig. 5.13 shows `V(2 s) ≈ 400–470 mL` at `50 psia`, and Fig. 5.17 plots
     the identical numerical values (`0.059–0.237`) in **`mL/ms`**
     (`1 mL/ms = 1000 cm³/s = 10⁻³ m³/s`, so `0.23 mL/ms = 230 cm³/s = 2.3 × 10⁻⁴ m³/s`).
     NTRS Fig. 7 evidently multiplied `mL/ms` by `10⁻⁶` instead of `10⁻³`. All
     rates in `stubbs_2024_erosion_rates.csv` use the verified primary units
     (`cm³/s = mL/s`, confirmed directly by differentiating `V(t)` in Fig. 5.13).

3. **D. C. Stubbs, L. Silwal, V. N. Bhargav, B. S. Thurow, V. Raghav, and D. E.
   Scarborough**, *"The Effect of Reduced Ambient Pressure on Plume-Surface
   Interaction Cratering Dynamics,"* *AIAA Journal* **63**(3):1062–1077 (2025),
   doi:10.2514/1.J064431.
   - **Access status:** Paywalled; not directly accessible for figure
     extraction. The 101 kPa atmospheric sonic-jet dataset and 4.93 mm nozzle
     hardware are covered in full by Stubbs (2024) Ch. 2 & Ch. 5 above.

## Digitization Method & Accuracy

- Embedded full-resolution PNGs were extracted directly from
  `Stubbs_PhD_Dissertation.pdf` using PyMuPDF (no lossy re-rendering).
- Plot axis bounding boxes were located from the dark MATLAB axis lines and
  major tick marks to `±1 px` (`0.5 ms` in time, `< 0.05 mm` in depth, `< 0.25 cm³`
  in volume, `< 0.5 cm³/s` in erosion rate).
- Each data series was segmented by exact RGB Euclidean distance against the
  sampled legend marker colors, with connected-component centroid extraction and
  12 ms de-duplication binning.

## Committed Files

- `stubbs_2024_erosion_rates.csv` — Digitized Fig. 5.16 (`0–2 s` mean `dV/dt`)
  and Fig. 5.17 (`0.6–2.0 s` post-transient mean `dV/dt`) in `cm³/s` for
  `30/40/50 psia` (`5.2/7.0/8.5 g/s`), `h/D = 25–80`.
- `stubbs_2024_depth_curves.csv` — Digitized Fig. 5.1 `d(t)` (`mm`) for
  `h/D ∈ {25, 40, 55, 70, 80}` across `30/40/50 psia`.
- `stubbs_2024_volume_curves.csv` — Digitized Fig. 5.13 `V(t)` (`cm³ = mL`) for
  `h/D ∈ {25, 40, 55, 70, 80}` across `30/40/50 psia`.
