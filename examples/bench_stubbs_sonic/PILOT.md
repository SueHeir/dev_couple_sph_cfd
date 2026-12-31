# Stubbs erosion pilot

**Status: prepared, not run.** Only short smoke tests were made. The pilot waits for the floor fix in `dev_soil_sph`. It decides whether the full set is worth running. It is not a gate, and no pass band changes.

## What it tests

The recorded runs let the solver make the jet, and that jet is wrong: the gas is inviscid, so the jet does not widen, and the nozzle is narrower than one cell. The pilot **imposes the jet from published measurements**. So it tests erosion under a given jet. **It says nothing about whether the solver can predict the jet.** Gate 1 stays the only jet test here.

All of this needs `--pilot`. Without it the driver works as before, except that every run now uses the [corrected nozzle state](README.md#nozzle-exit-state).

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
| Gas cells that do not fit the parcel spacing | Printed as a warning | Refused above 0.10 from the mean porosity, notice above 0.05 |
| Box and bed | 200 x 200 x 72 mm | The same, or `--half-xy` and `--h-bed`, in whole parcels |

- **Why the jet starts in place:** a jet started in still air pushes a vortex ring ahead of it. In the first smoke test the ring reached the bed after about 13 ms, just when the bed was released.
- **`--erosion`** adds the sub-grid Shields erosion of `bench_metzger_scour`, with the continuous drag blend: the loose share of a parcel feels drag as loose grains, so the force does not jump when a parcel is fully eroded. The blend has no effect without `--erosion`.

## The imposed jet

Source: Hussein, Capp & George, *J. Fluid Mech.* **258**, 31–75 (1994), [doi:10.1017/S002211209400323X](https://doi.org/10.1017/S002211209400323X), a free air jet at Reynolds number 1e5 (Stubbs: 1.4e5).

- **Distance:** the profile is the one a free jet has at the original bed surface, 55 D from the nozzle. It is imposed on the top boundary because this gas cannot widen a jet on the way down.
- **Half-width:** `0.094 (x - 4 D)` = 23.6 mm. The virtual origin is 4 D downstream of the nozzle.
- **Shape:** Gaussian, cut at a thousandth of the centre speed.
- **Strength:** all of the thrust, 2.638 N, goes into the mean flow. In the measurements the mean flow carries 85 % and turbulence most of the rest. The centre speed is therefore 41.7 m/s, 8 % above the measured 38.6 m/s. The impact pressure is 17 % higher.
- **Not included:** turbulence, the slow deepening of the stand-off as the crater grows, and the effect of the bed on the jet higher up.
- **Range for the width test:** half-width factors 0.086 (Wygnanski & Fiedler 1969) and 0.102 (stationary hot wire), both as quoted in the same paper.

## Smoke tests

Each set-up below ran its full start-up and at most 6 exchanges, with the wall fix of `dev_soil_sph` that the pilot waits for. No crater result is quoted.

| Set-up (run) | Porosity in the bed at rest | Momentum flux | Half-width | Centre speed | Net gas force, last two eighths |
|---|---|---|---|---|---|
| Imposed | 0.38 | 2.638 N | 23.6 mm | 41.7 m/s | |
| Base (1) | 0.33 to 0.42 | 2.632 N | 24.1 mm | 40.9 m/s | -1.10, -1.11 N |
| Gas cells and parcels refined (2) | 0.37 to 0.38 | 2.635 N | 23.9 mm | 41.1 m/s | -1.03, -1.00 N |
| Parcels refined (3) | 0.31 to 0.46 | 2.632 N | 24.1 mm | 40.9 m/s | -0.87, -0.86 N |
| Box of 304 mm (7) | 0.30 to 0.42 | 2.627 N | 24.0 mm | 40.9 m/s | -1.01, -1.04 N |
| Bed of 144 mm (8) | 0.29 to 0.42 | 2.631 N | 24.0 mm | 40.9 m/s | -2.35, -2.31 N |
| Single-grain erosion (9) | 0.33 to 0.42 | 2.632 N | 24.1 mm | 40.9 m/s | -1.17, -1.19 N |
| Quadratic kernel, refined (11) | 0.37 to 0.38 | 2.635 N | 23.9 mm | 41.1 m/s | -1.10, -1.09 N |

- **All set-ups are steady before release**, within 4 %.
- **The beds settle in time.** Without a jet, the base, refined and deep beds move at 0.6 to 0.7 mm/s when they are released and stay below 2 mm/s for 0.15 s. It is the same with the present and the new wall law. No parcel moves faster than 50 mm/s and no crater forms.
- **The new wall law does ring longer when a bed starts out of balance**, but the damped settling of these beds avoids that.
- **The net force is a weak measure.** It is the small remainder of the push of the jet and the lift from gas under the bed. On the fitting grids it spreads from -0.86 to -1.11 N, and it depends on the size of the bed. An independent seepage estimate gives -1.17 N. It is used only for requirement 2.
- **The refined runs have one gas cell per parcel in height, too.** With 43 layers of cells instead of 55, a cell held 1.29 parcels, and the force jumped from one parcel layer to the next. Downward force within 2 cm of the axis at the end of the start-up, from the surface down [kN/m3]:

| Set-up | Parcel layers 1 to 8 |
|---|---|
| Base, `--nz 32` | 2, 33, 19, 10, 6, 5, 3, 1 |
| Refined, `--nz 43`, dropped | 6, 21, **44, 1, 14**, 9, **3, 7** |
| Refined, `--nz 55` | 10, 37, 16, 16, 8, 7, 4, 4 |
| Refined, `--nz 55`, quadratic kernel | 12, 32, 19, 16, 9, 7, 5, 4 |

With 55 layers the force falls steadily below the second layer, as in the base run. The surface layer is pushed less than the second in every set-up; the cause is not known.
- **The first version of this plan** used 6.25 mm cells with 8 mm parcels. That gave a porosity of 0.01 to 0.47 and -0.67 N. The driver now refuses it.

## Runs

All at `8.5 g/s` and `55 D`.

| Run | Flags beside `--pilot` | Bed time | Core-hours |
|---|---|---|---|
| 1 Base | `--t-end 0.5` | 0.5 s | 2.1 |
| 2 Gas cells and parcels refined together | `--nx 32 --nz 55 --spacing 0.00625 --dt-sph 4.5e-5 --h-bed 0.075 --cfd-init-substeps 10600 --cfd-substeps 200` | 0.2 s | 3.9 |
| 3 Parcels refined alone | `--spacing 0.00625 --dt-sph 4.5e-5 --h-bed 0.075` | 0.2 s | 1.6 |
| 4 Narrow jet | `--jet-spread 0.086` | 0.2 s | 1.0 |
| 5 Wide jet | `--jet-spread 0.102` | 0.2 s | 1.0 |
| 6 Gas time equal to bed time | `--cfd-substeps 300` | 0.2 s | 1.7 |
| 7 Wider box, 304 mm | `--half-xy 0.152 --nx 36 --t-end 0.4` | 0.4 s | 5.3 |
| 8 Deeper bed, 144 mm | `--h-bed 0.144 --nz 39 --t-end 0.4` | 0.4 s | 2.8 |
| 9 Single-grain erosion | `--erosion` | 0.2 s | 1.0 |
| 10 Control without drag | `--severed-drag` | 0.2 s | 1.0 |
| 11 Wider exchange kernel on the refined grid | as run 2, `--quadratic-kernel` | 0.2 s | 5.1 |
| **Total** | | | **about 27** |

- The real sandbox is 584 x 584 x 203 mm (Stubbs 2024, Section 2.2). The box of run 7 is 304 and not 300 mm so that a whole number of 8 mm parcels fits. For the same reason the runs with 6.25 mm parcels use a bed of 75 mm (12 layers) instead of 72 mm. `--pilot` refuses a bed or box that does not hold whole parcels.
- The core-hours are computed from the smoke-test speeds of each set-up on a 32-thread x86_64 Linux machine; runs 4, 5, 6, 9 and 10 use the speed of the base grid. With 3 runs at once stage 1 takes about 4 hours and stage 2 about 7. On a busier machine the same set-ups were up to 1.6 times slower.

### Two stages

Start from the root of the repository:

| Command | What it does | Core-hours |
|---|---|---|
| `examples/bench_stubbs_sonic/run_pilot.sh` | Stage 1: runs 1, 2 and 3. Then it prints requirements 1 to 4 and stops | about 8 |
| `examples/bench_stubbs_sonic/run_pilot.sh stage2` | Stage 2: runs 4 to 11, only once stage 1 is finished | about 19 |

- **Look at stage 1 first.** If requirement 3 or 4 fails, the crater is not resolved and stage 2 is not worth its cost.
- A number at the end sets how many runs go at once (default 3). Output goes to `out/pilot/`.
- **It can be interrupted.** Started again, it skips finished runs and repeats the others from the beginning. It refuses to mix runs of different builds.
- **A run has 12 hours.** One that is cut off is reported as INCOMPLETE and does not count as finished. `MAX_HOURS=20` in front of the command raises the limit.
- A run that reaches onset too late is repeated with a later end: delete its `.log` in `out/pilot/` and start with, for example, `T_END=0.4`.

## Before it starts

**Done on 2026-12-31.** The pilot needs the wall law of `dev_soil_sph` in which a granular wall carries its full friction. The lock now holds `c594a9d`, which has it. `run_pilot.sh` checks this: it looks for the function `no_slip_wall_gradient` in the locked source, which only the new law has.

- **Only the five `soil_sph` entries of `Cargo.lock` changed.**
- **The smoke tests still describe the runs.** They were made with an earlier commit of that branch (`55c9d7e`). Since then only the insertion of parcels changed: it no longer loses a layer to rounding. The settled beds of runs 1 to 3 are the same as in the smoke tests: parcel counts, porosity, surface height and, to every printed digit, the kinetic energy while they settle. For run 1 the first eighth of the start-up was compared too and is the same.

| Run | Parcels | Of these free | Porosity |
|---|---|---|---|
| 1 | 6,875 | 5,625 | 0.330 to 0.418 |
| 2 | 14,336 | 12,288 | 0.370 to 0.376 |
| 3 | 14,336 | 12,288 | 0.315 to 0.462 |

- Workspace tests, clippy, the documentation build and eight MPI tests on 1, 2 and 4 ranks pass.
- The small-gate records were refreshed with the lock: [old and new values](../VALIDATION.md#addendum-2026-12-31-new-wall-law-and-missing-layers-in-dev_soil_sph). No standing verdict changes.

## What the pilot must show

**Changed on 2026-12-26 after an independent review, before any pilot run.** The first version is in commit `bbcc20a`. The changes:

- The run with finer gas cells but unchanged parcels is gone. Its cells did not fit the parcels, see the smoke tests. Requirement 3 rested on it and now compares the refined pair.
- Requirement 4 was named "gas grid and parcels together" but varied only the parcels. It is now named for that, on the base gas grid.
- Requirement 8 read the depth at 0.5 s. It now reads it at the end time of the full set.
- Requirement 9, box and bed size, is new. After a second review it is read at 0.3 s after onset, where the full set ends, instead of 0.08 s, when the crater is still small.
- Run 11, with the wider kernel, is new and reported only.
- **The beds of runs 2, 3 and 8 were built wrongly** in the earlier smoke tests: a rounding error left out one of the two frozen floor layers, and 72 mm does not hold whole layers of 6.25 mm parcels. Both are repaired, and the smoke tests below are new.
- **Runs 2 and 11 use `--nz 55` instead of `--nz 43`**, after a third review on 2026-12-27 and before any pilot run. The reason is the force jumps between parcel layers shown in the smoke tests. They could shake parcels loose at the surface of the fine run, and requirement 3 would then fail for a numerical reason.
- The runs are started in two stages, so that stage 2 is spent only if the crater is resolved.
- The onset rule now says what happens if a run reaches it late or never.
- The jet has 1 % less thrust, from the corrected nozzle state.

**One requirement became easier:** requirement 8 keeps its limit but is read earlier, at about 0.37 s instead of 0.5 s. No number in the table was raised. **Not blind:** earlier study runs with nearly the same jet were already seen. They gave 23 cm³ and 1.40 cm at 0.10 s, and 41 cm³ and 1.89 cm at 0.14 s.

**Onset rule.** Onset is when the crater volume first reaches **10 cm³**, by linear interpolation, in the model and in the experiment. All comparisons use the time after onset. The shift is never fitted. In the experiment onset is at 0.105 s, because the valve needs time to open; the model has no valve. 10 cm³ is about 20 parcels of the base run.

- Differences between runs are relative to run 1.
- A run that reaches onset too late for its reading is repeated with a later end time.
- A run without onset by 0.3 s fails every requirement that reads it.

| # | Requirement | Limit |
|---|---|---|
| 1 | **Jet:** momentum flux at half height against the thrust; half-width and centre speed of run 1 against run 2 | 5 % |
| 2 | **Established before release:** mean force on the bed in the last two eighths of the start-up | within 10 % of each other, in every run |
| 3 | **Gas cells and parcels refined together** (run 1 against 2): centre depth and volume at 0.04 and 0.08 s after onset | 25 %, the band of Gate 6 |
| 4 | **Parcels alone** (run 1 against 3): the same readings | 25 % |
| 5 | **Coupling** (run 1 against 6): the same readings | 10 % |
| 6 | **Width** (runs 4 and 5 against 1): volume at 0.08 s after onset | 25 % each. This is half the 50 % band of Gates 3 and 4: a larger change means the gates would test our choice of jet width, not erosion |
| 7 | **Onset rule:** run 1 with onset at 5 and at 20 cm³, volume at 0.08 s after onset | 15 % |
| 8 | **Floor:** centre depth in run 1 at 0.3 s after onset, where the full set ends | below 4.8 cm, three parcels above the floor |
| 9 | **Box and bed size** (runs 7 and 8 against 1): centre depth and volume at 0.3 s after onset | 10 % each |
| 10 | **Sound runs:** mass error, positivity | 1e-12, no bad cell, in all runs |

**Decision:**

- **All ten hold:** run the full set below in the 200 mm box.
- **1, 2, 5 or 10 fails:** fix the set-up and repeat the pilot.
- **3 or 4 fails:** the crater is not resolved. No full set; try a finer pair first.
- **6 or 7 fails:** the experiment cannot judge the erosion model with an imposed jet. No full set in this form.
- **8 fails:** use a deeper bed, or end the comparison before the crater reaches the floor. The owner chooses before the full set.
- **9 fails:** use the larger size in the full set, after one more run shows that it is large enough.

**Agreement with the experiment is not a requirement.** The pilot reports it but does not use it, so that the set-up is not tuned to the answer. Measured, after onset: 27 cm³ at 0.04 s, 44 cm³ at 0.08 s, and 5.6 mm of further depth in those 0.08 s.

**Runs 9, 10 and 11 are reported only.** Run 9 decides nothing by itself: whether the full set includes single-grain erosion is the owner's choice. Run 10 is expected to fail Gate 7 again, because that control keeps the pressure force. Run 11 spreads each parcel over three cells instead of two, which hides the pattern of the parcels but blurs the bed surface. If its volume at 0.08 s after onset differs from run 2 by more than 25 %, the exchange between gas and bed is not resolved, whatever requirement 3 says, and the owner should know that before the full set.

## The full set: a proposal

**Nothing here is agreed. The owner decides before any of it runs.** `sweep.py` still scores the recorded set.

**Seven short runs:** `5.2`, `7.0` and `8.5 g/s` at `55 D` and `70 D`, and the refined partner of `8.5 g/s`, `55 D`. They are judged up to 0.3 s after onset. Later the crater comes close to the sides of a 200 mm box: its radius in the experiment, estimated from volume and depth, is 54 to 84 mm at 0.3 s after onset, and the box ends at 100 mm.

**One long run:** `8.5 g/s`, `55 D`, to 1 s in the 304 mm box, against the original late rate.

| | Core-hours |
|---|---|
| Seven short runs, 200 mm box | about 32 |
| The same in the 304 mm box, if requirement 9 asks for it | about 72 |
| One long run | about 13 |
| **Total** | **about 45, or 85** |

Estimated from the slower speeds of the first smoke tests, for 0.5 s of bed time per short run. The low flow rates may start later and need more. The long run needs `--max-secs 86400`.

### Gates

**The early rates get their own gates.** The recorded Gates 2 and 3 read the measured rate between 0.6 and 2.0 s. The short runs do not reach that window.

| Gate | Reads | Status |
|---|---|---|
| **2, 3** | Late rate, 0.6 to 2.0 s, as before | **Stay FAIL and open.** The long run tests one of the six points of Gate 3 and cannot pass either gate |
| **2e, 3e** "early rate" | Rates over the first 0.3 s after onset, with the bands of Gates 2 and 3 | New. A pass here is **not** a pass of Gate 2 or 3 |
| 4e | Depth and volume over the same 0.3 s, with the bands of Gate 4 | New. Gate 4 stays FAIL and open |
| 5 | Five heights | Stays FAIL and open; two heights cannot judge it |
| 6 | Refined pair, SPH mass | The owner decides whether a pair can replace three grids of each kind |
| 7 | Control without drag, run 10 of the pilot | As before |

### The window decides the verdict

| Measured rate [cm³/s] | 5.2 g/s | 7.0 g/s | 8.5 g/s |
|---|---|---|---|
| `55 D`, first 0.3 s after onset | 108 | 221 | 378 |
| `55 D`, 0.6 to 2.0 s | 103 | 149 | 232 |
| `70 D`, first 0.3 s after onset | 65 | 147 | 259 |
| `70 D`, 0.6 to 2.0 s | 76 | 160 | 237 |

- **At `55 D` the early rate is higher, most of all at `8.5 g/s`.** At `70 D` the two are close, and at the two lower flow rates the late one is higher.
- **Known before this proposal was written:** study runs with nearly this jet gave **about 450 cm³/s** at `8.5 g/s`, `55 D` (23 cm³ at 0.10 s, 41 cm³ at 0.14 s). That is 19 % above the early rate and would pass a 50 % band. It is 94 % above the late rate and would fail. **So the choice of window can decide the verdict, and it was not made blind.**
- **Why the early window all the same:** the rate falls as a crater grows. The model's first 0.3 s must be compared with the experiment's first 0.3 s.
- **What the long run adds:** if 3e passes and the late rate fails, the model has the start right and the later slowing wrong.
- The measured slope for Gate 2e is 81 cm³/g at `55 D` and 58 at `70 D`, instead of 44 for the late rate.
