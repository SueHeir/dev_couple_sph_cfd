# bench_vf_umf_fluidization (Gate 4 + Fluidization Video)

Minimum-fluidization velocity `U_mf` and live two-way coupled bed fluidization
for a granular SPH bed (`dev_soil_sph`, `d = 0.5 mm`, `ρ_s = 2500 kg/m³`,
`ε_bed = 0.400`, exact `examples/plume_surface/config.toml` parameters) coupled
to the volume-averaged compressible Euler solver (`dev_field_efvm` +
`sph_cfd::volfrac` + `peri_cfd`).

## References

- C. Y. Wen & Y. H. Yu, "A generalized method for predicting the minimum
  fluidization velocity," *AIChE J.* **12**:610–612 (1966)
  (`U_mf = 0.1885 m/s`, `Ar = 11349`, `Re_mf = 6.28`).
- Recovered [`plume_surface`](../plume_surface/README.md) imposed-flow result
  (`U_mf = 0.1831 m/s`).
- S. Ergun, *Chem. Eng. Prog.* **48**(2):89–94 (1952).
- D. Gidaspow, *Multiphase Flow and Fluidization*, Academic Press (1994).

## Evidence tier

Published empirical correlation (Wen & Yu 1966) + cross-comparison vs. recovered
`plume_surface` + executable negative control (omit `-V_p ∇p`) + live two-way
coupled dynamical fluidization sweep.

## Pass bands

- `|U_mf_VF - U_mf_WenYu| / U_mf_WenYu <= 20 %`
- `|U_mf_VF - U_mf_plume_surface| / U_mf_plume_surface <= 15 %`
- Negative control (`include_pressure_grad = false`): error vs. Wen–Yu `> 20 %`
- Live two-way dynamical sweep: stays packed below `U_mf` (`|v_z| < 1e-3 m/s`,
  `p_c / p_{c,0} > 0.10`) and fluidizes above `U_mf` (`v_z > 1e-3 m/s`,
  `p_c / p_{c,0} < 0.05`).

## Result

> **Refreshed on 2026-12-31** for the new wall law of `dev_soil_sph` (`c594a9d`). `U_mf` does not change; only the live sweep moves. Old and new values: [`VALIDATION.md`](../VALIDATION.md#addendum-2026-12-31-new-wall-law-and-missing-layers-in-dev_soil_sph).

- **Platform:** `x86_64-linux`, `--release`, 2026-12-31
- **Volume-fraction `Gidaspow` `U_mf`:** **`0.2026 m/s`** (`7.44 %` vs. Wen–Yu
  `0.1885 m/s`, `10.62 %` vs. `plume_surface` `0.1831 m/s`) — **PASS**.
- **Volume-fraction `MacDonald` `U_mf`:** **`0.1739 m/s`** (`7.73 %` vs. Wen–Yu,
  `5.00 %` vs. `plume_surface`) — **PASS**.
- **Negative control (omit `-V_p ∇p`):** **`0.4433 m/s`** (`+135.2 %` vs.
  Wen–Yu) — **PASS**.
- **Live two-way dynamical sweep (`0.5×, 0.8×, 1.2×, 1.6× U_mf`):**
  - Below onset (`0.5×`, `0.8×`): `v_z = 1.50e-4 / 1.67e-4 m/s`,
    `p_c / p_{c,0} = 27.9 % / 16.5 %` (packed) — **PASS**.
  - Above onset (`1.2×`, `1.6×`): `v_z = 1.21e-2 / 2.81e-2 m/s`,
    `p_c / p_{c,0} = 0.38 % / 0.62 %` (fluidized, grain-contact pressure
    collapsed) — **PASS**.

![Minimum fluidization velocity and live dynamical sweep](plots/umf_fluidization.png)

## Video: 2-D bed fluidizing under upward flow

A 1080p MP4 video of a 2-D granular SPH bed (`780` free grains) fluidizing as
the upward compressible gas velocity ramps from `0.4 × U_mf` to `2.2 × U_mf`
is committed at [`plots/bed_fluidization.mp4`](plots/bed_fluidization.mp4).

## How to run

```bash
cargo run --release --example bench_vf_umf_fluidization
uv run --with matplotlib --with numpy python3 examples/bench_vf_umf_fluidization/sweep.py

# Regenerate 1080p bed-fluidization video:
cargo run --release --example bench_vf_umf_fluidization -- --video examples/bench_vf_umf_fluidization/frames
uv run --with matplotlib --with numpy --with imageio --with imageio-ffmpeg \
    python3 examples/bench_vf_umf_fluidization/render_video.py \
    examples/bench_vf_umf_fluidization/frames \
    examples/bench_vf_umf_fluidization/plots/bed_fluidization.mp4
```

## Where this gate is weak

The 1-D `U_mf` bisection uses `NearestCell` deposition on a 20-layer column; the
2-D video uses `Trilinear` deposition on a thin slab with periodic lateral
boundaries rather than a full 3-D cylindrical fluidized-bed column with wall
friction.
