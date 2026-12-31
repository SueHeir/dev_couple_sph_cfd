# bench_vf_still_bed_uniform_gas (Gate 2)

Verifies that a still granular SPH bed (`dev_soil_sph`) deposited conservatively
onto the CFD mesh preserves a uniform gas state to floating-point round-off
under the well-balanced volume-averaged compressible Euler operator
(`peri_cfd::euler_porous`) with active granular drag (`Gidaspow`, `DiFelice`).

## Evidence tier

Analytical / well-balancing verification + executable negative control.

## Pass bands

- **Positive cases** (quiescent gas with `Gidaspow` and `DiFelice` drag; uniform
  parallel gas `u_x = 10 m/s` with `u · ∇ε = 0`; 1st-order and 2nd-order MUSCL;
  100 RK3 steps):
  `max |Δρ|/ρ_0 <= 1e-12`, `max |Δp|/p_0 <= 1e-12`, `max |Δu| <= 1e-10 m/s`.
- **Negative controls** (`enable_nozzle_term = false`, omitting `p ∇ε`):
  `max |Δp|/p_0 >= 1e-2`.

## Result

> **Refreshed on 2026-12-31** for the new wall law of `dev_soil_sph` (`c594a9d`). The errors stay at round-off. Old and new values: [`VALIDATION.md`](../VALIDATION.md#addendum-2026-12-31-new-wall-law-and-missing-layers-in-dev_soil_sph).

- **Platform:** `x86_64-linux`, `--release`, 2026-12-31
- **Positive cases (5/5):** `max |Δρ|/ρ_0 <= 5.74e-15`,
  `max |Δp|/p_0 <= 2.19e-15`, `max |Δu| <= 6.48e-13 m/s` — **PASS**.
- **Negative controls (2/2):** `|Δp|/p_0 = 80.6%` (1st-order) and `76.6%`
  (MUSCL), `|Δu| = 88.3 / 58.9 m/s` — **PASS**.

![Still bed uniform gas preservation vs negative control](plots/still_bed_uniform_gas.png)

## How to run

```bash
cargo run --release --example bench_vf_still_bed_uniform_gas
uv run --with matplotlib --with numpy python3 examples/bench_vf_still_bed_uniform_gas/sweep.py
```

## Where this gate is weak

Tests stationary grains (`u_s = 0`) in a uniform gas state (`∇p = 0`). Moving
grains with non-uniform pressure gradients are verified separately in Gates 3–6.
