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
| Gas cells that do not fit the parcel spacing | Printed as a warning | Refused |
| Box and bed | 200 x 200 x 72 mm | The same, or `--half-xy` and `--h-bed` |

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

Each set-up below ran its full start-up and at most 5 exchanges. No crater result is quoted.

| Set-up (run) | Porosity in the bed at rest | Momentum flux | Half-width | Centre speed | Net gas force, last two eighths |
|---|---|---|---|---|---|
| Imposed | 0.38 | 2.638 N | 23.6 mm | 41.7 m/s | |
| Base (1), with the earlier thrust of 2.667 N | 0.33 to 0.42 | 2.662 N | 24.1 mm | 41.1 m/s | -1.13, -1.13 N |
| Gas cells and parcels refined (2) | 0.30 to 0.42 | 2.634 N | 23.9 mm | 41.2 m/s | -1.16, -1.17 N |
| Parcels refined (3) | 0.32 to 0.46 | 2.633 N | 24.1 mm | 40.9 m/s | -1.24, -1.25 N |
| Box of 304 mm (7) | 0.30 to 0.42 | 2.627 N | 24.0 mm | 40.9 m/s | -1.01, -1.03 N |
| Bed of 144 mm (8) | 0.29 to 0.42 | 2.635 N | 24.1 mm | 40.9 m/s | -1.92, -1.89 N |

- **Same bed, three fitting grids:** the net force agrees within 11 %. An independent seepage estimate gives -1.17 N.
- **The first version of this plan** used 6.25 mm cells with 8 mm parcels. That gave a porosity of 0.01 to 0.47 and only -0.67 N. The driver now refuses it.
- **All set-ups are steady before release**, within 2 %.
- **The net force depends on the size of the bed**, because it is the small remainder of the push of the jet and the lift from gas under the bed. It is not used to judge anything beyond requirement 2.

## Runs

All at `8.5 g/s` and `55 D`.

| Run | Flags beside `--pilot` | Bed time | Core-hours |
|---|---|---|---|
| 1 Base | `--t-end 0.5` | 0.5 s | 3.3 |
| 2 Gas cells and parcels refined together | `--nx 32 --nz 43 --spacing 0.00625 --dt-sph 4.5e-5 --cfd-init-substeps 10600 --cfd-substeps 200` | 0.2 s | 4.1 |
| 3 Parcels refined alone | `--spacing 0.00625 --dt-sph 4.5e-5` | 0.2 s | 2.0 |
| 4 Narrow jet | `--jet-spread 0.086` | 0.2 s | 1.5 |
| 5 Wide jet | `--jet-spread 0.102` | 0.2 s | 1.5 |
| 6 Gas time equal to bed time | `--cfd-substeps 300` | 0.2 s | 2.7 |
| 7 Wider box, 304 mm | `--half-xy 0.152 --nx 36` | 0.2 s | 3.1 |
| 8 Deeper bed, 144 mm | `--h-bed 0.144 --nz 39` | 0.2 s | 2.1 |
| 9 Single-grain erosion | `--erosion` | 0.2 s | 1.7 |
| 10 Control without drag | `--severed-drag` | 0.2 s | 1.4 |
| **Total** | | | **about 23** |

- The real sandbox is 584 x 584 x 203 mm (Stubbs 2024, Section 2.2). The box of run 7 is 304 and not 300 mm so that a whole number of 8 mm parcels fits.
- The core-hours are computed from the smoke-test speeds of each set-up on `elizabeth-hpc`; runs 4, 5, 6, 9 and 10 use the speed of the base grid. With 4 runs at once this takes about 7 hours.

## What the pilot must show

**Changed on 2026-12-26 after an independent review, before any pilot run.** The first version is in commit `bbcc20a`. The changes:

- The run with finer gas cells but unchanged parcels is gone. Its cells did not fit the parcels, see the smoke tests. Requirement 3 rested on it and now compares the refined pair.
- Requirement 4 was named "gas grid and parcels together" but varied only the parcels. It is now named for that, on the base gas grid.
- Requirement 8 read the depth at 0.5 s. It now reads it at the end time of the full set.
- Requirement 9, box and bed size, is new.
- The onset rule now says what happens if a run reaches it late or never.
- The jet has 1 % less thrust, from the corrected nozzle state.

No limit was loosened. **Not blind:** earlier study runs with nearly the same jet were already seen. They gave 23 cm³ and 1.40 cm at 0.10 s, and 41 cm³ and 1.89 cm at 0.14 s.

**Onset rule.** Onset is when the crater volume first reaches **10 cm³**, by linear interpolation, in the model and in the experiment. All comparisons use the time after onset. The shift is never fitted. In the experiment onset is at 0.105 s, because the valve needs time to open; the model has no valve. 10 cm³ is about 20 parcels of the base run.

- A run that reaches onset too late to read 0.08 s after it is extended until it can.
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
| 9 | **Box and bed size** (runs 7 and 8 against 1): centre depth and volume at 0.08 s after onset | 10 % each |
| 10 | **Sound runs:** mass error, positivity | 1e-12, no bad cell, in all runs |

**Decision:**

- **All ten hold:** run the full set below in the 200 mm box.
- **1, 2, 5 or 10 fails:** fix the set-up and repeat the pilot.
- **3 or 4 fails:** the crater is not resolved. No full set; try a finer pair first.
- **6 or 7 fails:** the experiment cannot judge the erosion model with an imposed jet. No full set in this form.
- **8 fails:** use a deeper bed, or end the comparison before the crater reaches the floor. The owner chooses before the full set.
- **9 fails:** use the larger size in the full set, after one more run shows that it is large enough.

**Agreement with the experiment is not a requirement.** The pilot reports it but does not use it, so that the set-up is not tuned to the answer. Measured, after onset: 27 cm³ at 0.04 s, 44 cm³ at 0.08 s, and 5.6 mm of further depth in those 0.08 s.

**Runs 9 and 10 are reported only.** Run 9 decides nothing by itself: whether the full set includes single-grain erosion is the owner's choice. Run 10 is expected to fail Gate 7 again, because that control keeps the pressure force.

## The full set

**Seven runs:** `5.2`, `7.0` and `8.5 g/s` at `55 D` and `70 D`, and the refined partner of `8.5 g/s`, `55 D`. **They are judged up to 0.3 s after onset, not to 1 s.** Later the crater would come close to the sides of the box: in the experiment its radius is about 54 to 68 mm at 0.3 s after onset, and the box ends at 100 mm.

| Box | Core-hours |
|---|---|
| 200 mm | about 31 |
| 304 mm, if requirement 9 asks for it | about 70 |

Estimated as above for 0.5 s of bed time per run. The low flow rates may start later and need more. For comparison, the earlier 14 runs to 1 s would take about 95 in the small box and 210 in the larger one.

**What this changes in the gates.** No band changes, but some readings do:

- **Gates 2 and 3** compare erosion rates. The recorded comparison takes the measured rate from 0.6 to 2.0 s. In the shorter window the measured rate must come from the same 0.3 s after onset, where it is higher:

| Measured rate [cm³/s] | 5.2 g/s | 7.0 g/s | 8.5 g/s |
|---|---|---|---|
| `55 D`, first 0.3 s after onset | 108 | 221 | 378 |
| `55 D`, 0.6 to 2.0 s | 103 | 149 | 232 |
| `70 D`, first 0.3 s after onset | 65 | 147 | 259 |

- **Gate 4** compares the curves over the same 0.3 s.
- **Gate 5** needs five heights and cannot be judged from two. It stays open.
- **Gate 6** uses the refined pair instead of three grids of each kind.
- **Gate 7** uses run 10 of the pilot.

`sweep.py` still scores the recorded set. It has to be adapted, and the owner has to agree to these readings, before the full set runs.
