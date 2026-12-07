# bench_vf_momentum_conservation (Gate 5)

Verifies exact two-way gas + granular-SPH total momentum conservation in a
closed periodic 3-D domain with moving SPH particles crossing cell boundaries
and non-zero pressure gradients (`p ∇ε` and `-V_p ∇p` both active).

## Evidence tier

Analytical conservation law + executable negative control.

## Pass bands

- **Positive cases** (`Ergun`, `Gidaspow`, `DiFelice` × `TvdRk3`/`ForwardEuler`
  × `PointImplicit`/`Explicit` × `Trilinear`/`QuadraticBSpline`, 40 coupled
  steps): relative total-momentum error `|ΔP_tot| / |P_0| <= 1e-12`.
- **Negative control** (`include_pressure_grad = false`, omitting `-V_p ∇p`):
  `|ΔP_tot| / |P_0| >= 1e-3`.

## Result

- **Host:** `Elizabeths-Mac-Mini` (`aarch64-apple-darwin`), `--release`
- **All 5 positive cases:** `4.70e-16 – 6.39e-16` (machine epsilon!) — **PASS**.
- **Negative control (omit `-V_p ∇p`):** `1.854e-3` (`>= 1e-3`, 12+ orders of
  magnitude above positive cases) — **PASS**.

![Two-way gas + SPH momentum conservation](plots/momentum_conservation.png)

## How to run

```bash
cargo run --release --example bench_vf_momentum_conservation
uv run --with matplotlib --with numpy python3 examples/bench_vf_momentum_conservation/sweep.py
```

## Where this gate is weak

Periodic 3-D domain without walls; open-boundary momentum balance is exercised
via pressure drop and fluidization force balance in Gates 3 and 4.
