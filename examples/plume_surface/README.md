# plume_surface

This example validates the coupled SPH-CFD packed-bed seam at the dynamic
minimum-fluidization limit. It measures the SPH-continuum `U_mf` from the live
coupling, compares it with the same-seam DEM-CFD reference and the Wen & Yu
(1966) correlation, runs two negative controls that must move outside tolerance,
and sweeps the live coupled bed through onset.

![plume_surface validation result](plots/plume_surface_validation.svg)

The plot is generated from `sweep.py`, which runs the example and parses its own
reported `U_mf` values, tolerance checks, negative controls, and dynamic pressure
sweep. Against the current `dev_soil_sph` / `dev_field_efvm` stack, the gate
reports `VALIDATION: PASS` (`U_mf` SPH `0.1831 m/s` vs DEM `0.1831 m/s`
(`0.0% <= 10%` cross-method consistency) and Wen & Yu `0.1885 m/s`
(`2.9% <= 20%`); negative controls shift `+118%` / `-59%`; two-way momentum
residual `2.28e-13`; live continuum fluidizes above `U_mf` and stays packed
below).

```bash
python3 examples/plume_surface/sweep.py
```

## Provenance and scope

Originally authored by **Liz Suehr** (2026-07-10, commit `c2b9a4b` on
`rescue/dev_soil_sph-cfd-plume-coupling`) and recovered onto current `main` with
the `sph_cfd` seam layout and updated `dev_soil_sph` / `dev_field_efvm` /
`field` / `soil` APIs.

This check validates the imposed-flow minimum-fluidization seam (`U_mf`), not
an advancing-CFD impinging jet or experimental crater-growth series.
