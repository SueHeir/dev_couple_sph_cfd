# Stubbs erosion pilot

**Status: prepared, not run.** Only short smoke tests were made. The pilot waits for the floor fix in `dev_soil_sph`. It decides whether the full 14-run set is worth running. It is not a gate, and no pass band changes.

## What it tests

The recorded runs let the solver make the jet, and that jet is wrong: the gas is inviscid, so the jet does not widen, and the nozzle is narrower than one cell. The pilot **imposes the jet from published measurements**. So it tests erosion under a given jet. **It says nothing about whether the solver can predict the jet.** Gate 1 stays the only jet test here.

All of this needs `--pilot`. Without it the driver gives the same output as before.

| Setting | Recorded runs | `--pilot` |
|---|---|---|
| Jet | Nozzle patch, about 1 cell wide | Imposed profile, below |
| Top boundary beside the jet | Entering air keeps the speed of the cell below, which feeds the jet | Entering air starts from rest |
| Gas before release | 160 steps, about 0.5 ms | 8,000 steps, 27 ms, with the jet in place from the start |
| Gas steps per exchange | 24 at most | 150, always |
| Exchange | 5 ms | 1 ms (17 bed steps, 1.02 ms) |
| Force on the bed | Last gas step | Mean over the exchange |
| Depth | Lowest of 4 centre columns | The same, and next to it the solid missing from the centre cylinder |
| Erosion of single grains | None | None, or `--erosion` |

- **Why the jet starts in place:** a jet started in still air pushes a vortex ring ahead of it. In the first smoke test the ring reached the bed after about 13 ms, just when the bed was released.
- **`--erosion`** adds the sub-grid Shields erosion of `bench_metzger_scour`, with the continuous drag blend: the loose share of a parcel feels drag as loose grains, so the force does not jump when a parcel is fully eroded. The blend has no effect without `--erosion`.

## The imposed jet

Source: Hussein, Capp & George, *J. Fluid Mech.* **258**, 31–75 (1994), [doi:10.1017/S002211209400323X](https://doi.org/10.1017/S002211209400323X), a free air jet at Reynolds number 1e5 (Stubbs: 1.4e5).

- **Distance:** the profile is the one a free jet has at the original bed surface, 55 D from the nozzle. It is imposed on the top boundary because this gas cannot widen a jet on the way down.
- **Half-width:** `0.094 (x - 4 D)` = 23.6 mm. The virtual origin is 4 D downstream of the nozzle.
- **Shape:** Gaussian, cut at a thousandth of the centre speed.
- **Strength:** all of the thrust, 2.667 N, goes into the mean flow. In the measurements the mean flow carries 85 % and turbulence most of the rest. The centre speed is therefore 41.9 m/s, 8 % above the measured 38.8 m/s. The impact pressure is 17 % higher.
- **Not included:** turbulence, the slow deepening of the stand-off as the crater grows, and the effect of the bed on the jet higher up.
- **Range for the width test:** half-width factors 0.086 (Wygnanski & Fiedler 1969) and 0.102 (stationary hot wire), both as quoted in the same paper.

## Smoke tests

`8.5 g/s`, `55 D`, `x86_64-linux`:

| Settled jet at half height | Imposed | `24×24×32` cells | `32×32×43` cells |
|---|---|---|---|
| Momentum flux | 2.667 N | 2.662 N | 2.664 N |
| Half-width | 23.6 mm | 24.1 mm | 23.9 mm |
| Centre speed | 41.9 m/s | 41.1 m/s | 41.4 m/s |
| Net gas force on the bed, gas time 16, 20 and 24 ms | | -1.31, -1.17, -1.11 N | -0.70, -0.67, -0.67 N |

- **The jet no longer depends on the gas grid** (1 % or better). After 24 ms the force on the base grid changes by less than 2 % up to 32 ms. The finer run was stopped at 24 ms.
- **Warning: the net force on the bed still does**, by 40 %. It is what is left when the push of the jet and the lift from gas under the bed nearly cancel. Requirement 3 tests whether the crater depends on it too.
- `--erosion`, `--severed-drag` and the refined parcels start and run for 3 to 5 exchanges without errors. The first two were run with the earlier start-up, so no result is quoted.

- **Default mode:** 11 exchanges are identical to `main` in every column except wall time.

## Runs

`8.5 g/s` and `55 D` only, because there the thrust is certain (see the last section).

| Run | Flags beside `--pilot` | Bed time | Core-hours |
|---|---|---|---|
| 1 Base | `--t-end 0.5` | 0.5 s | 3.3 |
| 2 Finer gas grid | `--nx 32 --nz 43 --cfd-init-substeps 10600 --cfd-substeps 200` | 0.2 s | 3.8 |
| 3 Finer gas grid and parcels | as run 2, `--spacing 0.00625 --dt-sph 4.5e-5` | 0.2 s | 4.5 |
| 4 Narrow jet | `--jet-spread 0.086` | 0.2 s | 1.5 |
| 5 Wide jet | `--jet-spread 0.102` | 0.2 s | 1.5 |
| 6 Gas time equal to bed time | `--cfd-substeps 300` | 0.2 s | 2.7 |
| 7 Single-grain erosion | `--erosion` | 0.2 s | 1.7 |
| 8 Control without drag | `--severed-drag` | 0.2 s | 1.4 |
| **Total** | | | **about 20** |

The core-hours are computed from the speeds of the smoke tests on `elizabeth-hpc` (0.14 s per gas step on the base grid, 0.27 s on the finer one; run 3 is a rougher estimate). With 4 runs at once this takes about 6 hours.

## What the pilot must show

Fixed before any pilot run. **Not blind:** earlier study runs with nearly the same jet were already seen. They gave 23 cm³ and 1.40 cm at 0.10 s, and 41 cm³ and 1.89 cm at 0.14 s.

**Onset rule.** Onset is when the crater volume first reaches **10 cm³**, by linear interpolation, in the model and in the experiment. All comparisons use the time after onset. The shift is never fitted. In the experiment onset is at 0.105 s, because the valve needs time to open; the model has no valve. 10 cm³ is about 20 parcels.

| # | Requirement | Limit |
|---|---|---|
| 1 | **Jet:** momentum flux at half height against the thrust; half-width and centre speed between the two gas grids | 5 % |
| 2 | **Established before release:** mean force on the bed in the last two eighths of the start-up | within 10 % of each other, on every grid |
| 3 | **Gas grid** (run 1 against 2): centre depth and volume at 0.04 and 0.08 s after onset | 25 %, the band of Gate 6 |
| 4 | **Gas grid and parcels together** (run 2 against 3): the same readings | 25 % |
| 5 | **Coupling** (run 1 against 6): the same readings | 10 % |
| 6 | **Width** (runs 4 and 5 against 1): volume at 0.08 s after onset | 25 % each. This is half the 50 % band of Gates 3 and 4: a larger change means the gates would test our choice of jet width, not erosion |
| 7 | **Onset rule:** run 1 with onset at 5 and at 20 cm³, volume at 0.08 s after onset | 15 % |
| 8 | **Floor:** centre depth in run 1 at 0.5 s | below 4.8 cm, about two parcels above the floor |
| 9 | **Sound runs:** mass error, positivity | 1e-12, no bad cell, in all runs |

**Decision:**

- **All nine hold:** run the full set.
- **1, 2, 5 or 9 fails:** fix the set-up and repeat the pilot.
- **3 or 4 fails:** the crater is not resolved. No full set; try a finer pair first.
- **6 or 7 fails:** the experiment cannot judge the erosion model with an imposed jet. No full set in this form.
- **8 fails:** deepen the bed, or compare only before the crater reaches the floor. The owner chooses before the full set.

**Agreement with the experiment is not a requirement.** The pilot reports it but does not use it, so that the set-up is not tuned to the answer. Measured, after onset: 27 cm³ at 0.04 s, 44 cm³ at 0.08 s, and 5.6 mm of further depth in those 0.08 s.

**Runs 7 and 8 are reported only.** Run 7 decides nothing by itself: whether the full set includes single-grain erosion is the owner's choice. Run 8 is expected to fail Gate 7 again, because that control keeps the pressure force.

## Before the full set

- **The thrust at the two lower flow rates is wrong in the driver.** It takes sonic flow at every flow rate. With the exit at ambient pressure, `5.2` and `7.0 g/s` are subsonic (Mach 0.64 and 0.83). Their thrust is then `1.09` and `1.88 N`, not `1.63` and `2.20 N`, so the driver is 49 % and 17 % too strong. At `8.5 g/s` it is right within 1 %. This assumes the full exit area and a stagnation temperature of 294 K. It affects Gates 2 and 3 and must be settled first.
- **Cost of the full set** with these settings: about 95 core-hours for 14 runs of 1 s, computed the same way.
