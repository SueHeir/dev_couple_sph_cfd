# Retired legacy surface-seam prototypes

This is a scope and provenance record, not a validation result.

With explicit approval on 2026-12-08 (Wave 2 DIRT-layout cleanup), three
superseded legacy surface-seam prototypes were removed from `examples/` and
`Cargo.toml`:

| Retired example | Last commit containing directory | Key historical commits | Superseded by |
|---|---|---|---|
| `examples/uniform_inflow_surface_seam/` | `5971cde` | `3287127` (2026-12-07), `8840d04` (2026-07-14) | `bench_vf_wall_jet_shields` (Gate 6), `bench_metzger_scour` |
| `examples/plume_surface/` | `5971cde` | `3287127` (2026-12-07), `1697f48` (2026-07-14) | `bench_vf_umf_fluidization` (Gate 4), `bench_vf_ergun_pressure_drop` (Gate 3) |
| `examples/jet_crater/` | `5971cde` | `3287127` (2026-12-07) | `bench_metzger_scour`, `bench_stubbs_sonic`, `bench_rocket_landing` |

## Why they were retired

The three prototypes were early one-way/surface-sampling or imposed-flow seam
explorations predating the conservative two-way volume-fraction coupling layer
(`crates/sph_cfd/src/volfrac.rs`):

1. **`plume_surface`** imposed a homogeneous interstitial gas velocity without
   an advancing compressible CFD solve. It is superseded by the live
   volume-averaged compressible CFD fluidization and packed-bed gates
   [`bench_vf_umf_fluidization`](bench_vf_umf_fluidization/README.md) (Gate 4,
   including negative controls and live two-way fluidization) and
   [`bench_vf_ergun_pressure_drop`](bench_vf_ergun_pressure_drop/README.md)
   (Gate 3).
2. **`uniform_inflow_surface_seam`** sampled a planar slab gas velocity onto
   free-surface parcels with an ad-hoc mobilization rule and had no matched
   experimental observable (explicitly flagged `INELIGIBLE` against Metzger et
   al. 2009). It is superseded by
   [`bench_vf_wall_jet_shields`](bench_vf_wall_jet_shields/README.md) (Gate 6,
   testing Shields / Soulsby–Whitehouse incipient motion across Moon/Mars/Earth
   gravity with negative controls) and
   [`bench_metzger_scour`](bench_metzger_scour/README.md).
3. **`jet_crater`** was an explicitly exploratory planar 2-D slab impinging-jet
   prototype using surface-only aerodynamic drag without conservative porosity
   deposition or two-way volume-averaged Euler coupling. It is superseded by the
   full 3-D volume-fraction PSI benchmarks
   [`bench_metzger_scour`](bench_metzger_scour/README.md) (22 Zenodo
   `doi:10.5281/zenodo.10611667` reduced-gravity runs),
   [`bench_stubbs_sonic`](bench_stubbs_sonic/README.md) (compressible sonic
   nozzle vs. Stubbs 2024 / Stubbs & Mehta 2025), and
   [`bench_rocket_landing`](bench_rocket_landing/README.md) (3-D supersonic
   plume + moving-IBM lander + 4-footpad touchdown).

Retaining these three prototypes duplicated ~12 structs and 10+ helper functions
across `examples/` without adding unique physical validation coverage.

## Retained legacy artifacts

- [`examples/packed_bed_seam/`](packed_bed_seam/README.md) — **retained** as
  the minimal imposed-flow smoke case, along with its held-out evidence
  contract [`EXTERNAL_VALIDATION.md`](packed_bed_seam/EXTERNAL_VALIDATION.md)
  and citation-maintenance script
  [`audit_public_records.py`](packed_bed_seam/audit_public_records.py).
- [`examples/routed_sph_cfd/`](routed_sph_cfd/main.rs) — **retained** as the
  same-binary local and 3+2 split-MPI routing contract gate in CI.

## Independent reproduction from Git history

All files, data, and plots from the retired prototypes remain permanently
inspectable in Git history prior to removal:

```bash
git ls-tree -r --name-only 5971cde -- \
  examples/uniform_inflow_surface_seam \
  examples/plume_surface \
  examples/jet_crater
git show 5971cde:examples/plume_surface/README.md
git show 5971cde:examples/jet_crater/README.md
git show 5971cde:examples/uniform_inflow_surface_seam/README.md
```
