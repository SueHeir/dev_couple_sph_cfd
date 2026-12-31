# bench_vf_wall_jet_shields (Gate 6)

Emergent incipient motion of surface grains in a granular SPH bed
(`dev_soil_sph`, μ(I) rheology, `d = 2 mm`, `μ_s = 0.38`, `ρ_s = 2500 kg/m³`)
under a tangential compressible wall jet (`dev_field_efvm` + `sph_cfd::volfrac`,
Di Felice 1994 drag + `-V_p ∇p`), compared against the Shields (1936) / Soulsby
& Whitehouse (1997) threshold-of-motion criterion.

No erosion threshold is hard-coded: grain mobilization emerges directly from
interphase drag and pressure-gradient forces overcoming gravitational weight and
μ(I) granular friction.

## References

- A. Shields, *Anwendung der Ähnlichkeitsmechanik und der Turbulenzforschung auf
  die Geschiebebewegung*, Mitt. Preuß. Versuchsanst. Wasserbau Schiffbau **26**,
  Berlin (1936).
- R. L. Soulsby & R. J. S. Whitehouse, "Threshold of sediment motion in coastal
  environments," *Proc. Pacific Coasts and Ports '97*, Christchurch, pp. 149–154
  (1997): `θ_cr(D_*) = 0.30 / (1 + 1.2 D_*) + 0.055 * (1 - exp(-0.020 D_*))`.
- R. Di Felice, *Int. J. Multiphase Flow* **20**(1):153–159 (1994).

## Evidence tier

Published empirical threshold-of-motion curve (Shields 1936 / Soulsby &
Whitehouse 1997) + dimensional gravity-scaling law + executable negative
controls.

## Pre-registered pass bands (never relaxed)

- Gravity scaling of critical bed shear stress `τ_{b,cr} ∝ g^p` across Moon
  (`1.62`), Mars (`3.72`), Earth (`9.81 m/s²`): `p ∈ [0.80, 1.20]` (Shields
  theory: `p = 1.0`).
- Measured critical Shields parameter `θ_{cr,meas}` within
  `[0.5, 3.5] × θ_{cr,SW}` at each gravity level.
- Sub-threshold (`0.5 × U_cr`) stays static (`frac_mob <= 0.05`);
  super-threshold (`1.8 × U_cr`) erodes (`frac_mob >= 0.50`).
- Negative controls: severed drag (`GranularDragLaw::Zero`) at `1.8 × U_cr`
  yields `frac_mob == 0`; low-friction bed (`μ_s = 0.08` vs. `0.38`) lowers
  `τ_{b,cr}` by at least `40 %`.

## Result (recorded honestly — band not relaxed)

> **Refreshed on 2026-12-31** for the new wall law of `dev_soil_sph` (`c594a9d`). The bed starts on a wall that now carries its full friction, so the threshold rises. **No withdrawn result is restored**, and Mars now misses its band. Old and new values: [`VALIDATION.md`](../VALIDATION.md#addendum-2026-12-31-new-wall-law-and-missing-layers-in-dev_soil_sph).

> **WITHDRAWN (2026-12-26), pending a re-run:** every PASS that reads the onset of motion: gravity scaling, onset bracketing, the low-friction control, and the Shields number for Mars and Earth. The values stay as a record and support no verdict. The gate starts the jet on a bed that is still bouncing, which lowers the measured threshold (by about half when that was tested, before the new wall law). The FAIL for the Moon and the overall FAIL stay. The control without drag stands: with no drag nothing moves, whatever the threshold. Details: [`VALIDATION.md`](../VALIDATION.md#withdrawal-2026-12-26-crater-contact-and-landing-passes).

- **Platform:** `x86_64-linux`, `--release`, 2026-12-31
- **Shields gravity scaling (`Moon / Mars / Earth`):**
  `τ_{b,cr} = 1.33 / 2.97 / 8.12 Pa`, fitted exponent **`p = 1.0053`** vs.
  `1.0000` (`[0.80, 1.20]`) — **WITHDRAWN** (recorded: PASS).
- **Onset bracketing (Earth):** `0.5 × U_cr` → **`0.0 %`** mobilized;
  `1.8 × U_cr` → **`100.0 %`** mobilized — **WITHDRAWN** (recorded: PASS).
- **Negative controls:**
  - Severed drag (`GranularDragLaw::Zero`): `surf_vx = 8.36e-20 m/s`, **`0.0 %`**
    mobilized — **PASS**.
  - Low friction (`μ_s = 0.08` vs. `0.38`): `τ_{b,cr}` drops **`65.7 %`**
    (`8.12 → 2.78 Pa`, `>= 40 %`) — **WITHDRAWN** (recorded: PASS).
- **Absolute `θ_{cr,meas}` vs. single-grain Shields (1936) / Soulsby &
  Whitehouse (1997):**
  - Moon (`D_* = 49.3`): `θ_{cr,meas} = 0.1644` vs. `θ_{cr,SW} = 0.0395` (`4.16×`) — **FAIL**.
  - Mars (`D_* = 65.1`): `θ_{cr,meas} = 0.1599` vs. `θ_{cr,SW} = 0.0438` (`3.65×`) — **FAIL** (was a PASS until 2026-12-31, **WITHDRAWN** since 2026-12-26).
  - Earth (`D_* = 89.9`): `θ_{cr,meas} = 0.1657` vs. `θ_{cr,SW} = 0.0486` (`3.41×`) — **WITHDRAWN** (recorded: PASS).
- **Overall gate verdict:** **FAIL** (band not relaxed). With a settled bed the Shields number fails on all three bodies, as shown below.

### The values above come from a bed that is still bouncing

**This comparison was made before the new wall law and has not been repeated.** Its
"as shipped" columns are the earlier record, and the settled values would move too.

The gate settles the bed for `0.6 ms` without damping. The acoustic period of the
bed is `0.96 ms`, so the jet starts on a bed that is not at rest. The same case
with a damped settle first (`1.44 ms` damped, `0.24 ms` free) gives:

| Body | `τ_{b,cr}` [Pa], as shipped | settled | `θ_{cr}`, as shipped | settled | settled `θ_{cr} / θ_{cr,SW}` | settled, band `[0.5, 3.5]` |
|---|---|---|---|---|---|---|
| Moon | `1.20` | `2.08` | `0.148` | `0.257` | `6.52` | **FAIL** |
| Mars | `2.60` | `4.67` | `0.140` | `0.251` | `5.73` | **FAIL** |
| Earth | `6.42` | `12.05` | `0.131` | `0.246` | `5.05` | **FAIL** |

Settling for `6 ms` damped and `1 ms` free gives the same values to five digits.
Gravity scaling (`p = 0.9745`), onset bracketing and both negative controls were
inside their bands from the settled bed too. That was a study run, so it restores no
verdict. The gate itself and `results.csv` still use the
undamped settle.

**Why the record of 2026-12-07 differs.** It gave `θ_{cr,meas} = 0.268–0.278`.
Changes to `dev_soil_sph` later that day moved the result: a new floor treatment
and damping (`c363edc`), then density diffusion (`c7eb969`, `d74c34c`). They mainly
change how the bed bounces. The version used for the record (`1c41f68`) reproduces it;
from a settled bed that version gives `0.299` for the Moon.

### Offset from the single-grain curve

The settled `θ_{cr}` of `0.246–0.257` varies little with `g` and is close to the
**μ(I) Coulomb sheet-yield** estimate for a surface layer of thickness
`h_s ≈ 1.2 d`:

```text
  θ_{cr,Coulomb} = μ_s (1 - ε) (h_s / d) ≈ 0.38 × 0.60 × 1.2 ≈ 0.274.
```

Shields (1936) / Soulsby & Whitehouse (1997) measure **individual exposed
spheres** rolling out of a surface pocket (`θ_{cr,SW} ≈ 0.04–0.05`). A continuum
μ(I) bed has no protruding spheres, so the surface sheet must yield as a whole.
Rolling at `θ_{cr} ≈ 0.045` requires discrete surface grains or a sub-grain
entrainment closure.

The figure shows the values as shipped, which are **WITHDRAWN**, not the settled ones.
`results.csv` is the raw output and still says PASS.

![Wall-jet incipient motion vs Shields (1936)](plots/wall_jet_shields.png)

## How to run

```bash
cargo run --release --example bench_vf_wall_jet_shields
uv run --with matplotlib --with numpy python3 examples/bench_vf_wall_jet_shields/sweep.py
```
