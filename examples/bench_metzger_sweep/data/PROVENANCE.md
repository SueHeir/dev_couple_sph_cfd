# Digitised Experimental Reference Provenance (`metzger2009_fig14.json`)

## Primary Sources

1. **P. T. Metzger, C. D. Immer, C. M. Donahue, B. M. Vu, R. C. Latta III, and M. Deyo-Svendsen**, *"Jet-induced cratering of a granular surface with application to lunar spaceports,"* *J. Aerosp. Eng.* **22**(1):24–32 (2009), doi:10.1061/(ASCE)0893-1321(2009)22:1(24), arXiv:0906.0196v1.
2. **P. T. Metzger, J. E. Lane, C. D. Immer, J. N. Gamsky, W. Hauslein, X. Li, R. C. Latta III, and C. M. Donahue**, *"Scaling of Erosion Rate in Subsonic Jet Experiments and Apollo Lunar Module Landings,"* *Earth and Space 2010* (ASCE), arXiv:2104.10038v1.

## Digitisation Method (Vector-Exact Extraction)

Inspection of `0906.0196v1.pdf` (page 11, Figure 14) with PyMuPDF confirms that Figure 14 is stored as **100% vector graphics** (1,181 vector drawing paths, 0 raster images). Rather than manual pixel-clicking on a rasterized screenshot, [`digitise_fig14.py`](digitise_fig14.py) directly extracts:

1. The 12 vector axis line segments to obtain each subplot's exact origin `(x₀, y₀)` in PDF points.
2. The tick-label text-box centroids to fit linear coordinate-to-value calibrations for each panel's x- and y-axes. All 12 axis calibrations achieve maximum residual `≤ 0.42 pt` (typically `0.05–0.19 pt`, corresponding to `< 0.4%` of full axis span).
3. The geometric centroids of all filled black data-point circles inside each panel (deduplicated within `0.6 pt` for double-stroked markers).

Source PDF SHA-256 is recorded inside [`metzger2009_fig14.json`](metzger2009_fig14.json) alongside both raw PDF-axis values and SI-converted values.

## Audited Unit Discrepancy in Metzger (2009) Figure 14

The caption of Figure 14 in `0906.0196v1.pdf` states *"Middle two frames: versus nozzle height in cm. Bottom two frames: versus nozzle inner diameter in cm."* Auditing the actual numeric tick labels against the paper text (p. 7: `H = 6.35 to 12.70 cm`, `D = 0.4572 to 1.02108 cm`) and Figure 10 (y-axis labeled `depth (in)`) proves:

| Panel | Raw PDF axis | Verified physical unit | Converted SI range |
|---|---|---|---|
| Top-left (`a` vs `ρv²`) | `x ∈ [256, 5709]`, `y ∈ [1.11, 1.24]` | `x` in Pa (`ρv²`), `y` in **cm** (`0.44 in = 1.12 cm`) | `256–5709 Pa`, `a = 1.11–1.24 cm` |
| Top-right (`b` vs `ρv²`) | `x ∈ [257, 5724]`, `y ∈ [0.26, 6.97]` | `x` in Pa, `y` in `s⁻¹` | `257–5724 Pa`, `b = 0.26–6.97 s⁻¹` |
| Mid-left (`a` vs `H`) | `x ∈ [2.49, 4.99]`, `y ∈ [0.41, 0.66]` | `x` in **inches** (`2.5–5.0 in`), `y` in **inches** | `H = 6.33–12.68 cm`, `a = 1.05–1.66 cm` |
| Mid-right (`b` vs `1/H³`) | `x ∈ [0.0081, 0.0640]`, `y ∈ [3.90, 21.89]` | `x` in **in⁻³** (`1/5³..1/2.5³`), `y` in `s⁻¹` | `1/H³ = 4.9×10⁻⁴..3.9×10⁻³ cm⁻³`, `b = 3.9–21.9 s⁻¹` |
| Bot-left (`a` vs `ID`) | `x ∈ [0.180, 0.402]`, `y ∈ [0.41, 0.47]` | `x` in **inches** (`0.180–0.402 in`), `y` in **inches** | `D = 0.457–1.022 cm`, `a = 1.05–1.20 cm` |
| Bot-right (`b` vs `ID`) | `x ∈ [0.180, 0.401]`, `y ∈ [7.91, 40.18]` | `x` in **inches**, `y` in `s⁻¹` | `D = 0.458–1.019 cm`, `b = 7.91–40.18 s⁻¹` |

Note also that in the top-right panel (`b` vs `ρv²`), 15 distinct markers are resolved (vs 16 in top-left) because the lowest two Helium points near the origin overlap within `0.6 pt`.

## Additional Analytical Reference (Metzger 2009 Fig. 12)

From `0906.0196v1.txt` (p. 9–10, Fig. 12): for **Argon at `37 m/s`, `H = 7.62 cm`, `D = 1.02108 cm`** on `100–180 µm` Jetty Park sand, the published crater-volume power-law fit is:

$$V(t) = \beta \, t^{\alpha}, \qquad \beta \approx 9.67\ \text{mL}, \qquad \alpha \approx 0.85.$$
