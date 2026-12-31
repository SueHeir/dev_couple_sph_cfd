# bench_vf_ergun_pressure_drop (Gate 3)

Steady packed-bed pressure drop through a settled granular SPH bed
(`dev_soil_sph`, `d = 2 mm`, `ε_bed = 0.450`, `L_bed = 40.00 mm`) coupled via
conservative volume fraction (`sph_cfd::volfrac` + `peri_cfd`) against the
compressible Ergun (1952) momentum integral across ~3 decades of particle
Reynolds number (`Re_p ∈ [1.05, 542]`).

## References

- S. Ergun, "Fluid flow through packed columns," *Chem. Eng. Prog.*
  **48**(2):89–94 (1952).
- I. F. MacDonald et al., *Ind. Eng. Chem. Fundam.* **18**(3):199–208 (1979).
- D. Gidaspow, *Multiphase Flow and Fluidization*, Academic Press (1994).
- R. Di Felice, *Int. J. Multiphase Flow* **20**(1):153–159 (1994).

## Evidence tier

Published empirical correlation / analytical compressible momentum integral +
mesh refinement + executable negative control.

## Pass bands

- `ERGUN_SWEEP` (8 points, `Re_p ∈ [1.05, 542]`): max relative `Δp` error
  `<= 5.0 %`.
- `CLOSURE_CMP`: `Gidaspow` matches `Ergun` in dense regime (`ε <= 0.8`) to
  `<= 1e-10`.
- `NEG_CTRL` (`corrupt_eps_power = true`): relative `Δp` error `>= 25 %`.

## Result

> **Refreshed on 2026-12-31** for the new wall law of `dev_soil_sph` (`c594a9d`). **The bed was one layer short before:** rounding dropped one of its 32 layers. It now has `512` instead of `496` parcels. Old and new values: [`VALIDATION.md`](../VALIDATION.md#addendum-2026-12-31-new-wall-law-and-missing-layers-in-dev_soil_sph).

- **Platform:** `x86_64-linux`, `--release`, 2026-12-31
- **Ergun Re sweep (8/8 points):** max relative error **`1.04 %`**
  (`0.054 % – 1.04 %`) across `Re_p ∈ [1.14, 543]` — **PASS**.
- **`Gidaspow` vs `Ergun`:** relative difference **`0.000e+00`** — **PASS**.
- **Mesh refinement (`N_z = 20, 40, 80` at `Re_p = 52.8`):** error drops
  monotonically `15.60 % → 7.46 % → 0.49 %`.
- **Negative control (`corrupt_eps_power`):** relative error **`121.3 %`**
  (`>= 25 %`) — **PASS**.

![Packed-bed pressure drop vs Ergun over Re sweep](plots/ergun_re_sweep.png)

## How to run

```bash
cargo run --release --example bench_vf_ergun_pressure_drop
uv run --with matplotlib --with numpy python3 examples/bench_vf_ergun_pressure_drop/sweep.py
```

## Where this gate is weak

Clamped stationary SPH bed in 1-D vertical throughflow; bed mobilization and
expansion are tested in Gates 4 and 6.
