# Rank-invariance protocol v2 (pre-registered 2026-12-09, committed before any v2 run)

The first attempt set no band before running, so its invariance result was only
a measurement. This protocol fixes the band **before** the runs below exist.

## Why not bit-exact

The coupled run is not bit-reproducible across rank counts: SPH neighbour sums,
halo-reduced stencil partials (`evaluate_subgrid_shields_erosion_mpi`, the MPI
porosity deposit) and all-reduces add the same terms in a different order. The
erosion law then makes threshold decisions (`τ_b > τ_cr`, surface `ε`) on those
values, so a last-bit difference can flip one parcel and the trajectories
separate. Bit-exactness is therefore tested where it is a fair requirement —
the library function in isolation (`crates/sph_cfd/tests/mpi_shields_erosion_eval.rs`,
band `1e-12`) — and the coupled run is tested against the **intrinsic
round-off sensitivity of the serial solver**, measured by an ensemble.

## Ensemble (the reference spread)

Serial (`np = 1`) runs identical to the reference except `--u-jet` perturbed by
a relative `1e-12` (`30.00000000003`), `-1e-12` (`29.99999999997`) and `2e-12`
(`30.00000000006`). These change the inflow only at round-off level. A
decomposition that is correct should move the trajectory no further than such a
perturbation does.

## Statistic and band

For each run `r` and metric `m ∈ {depth_m, volume_m3}`:
`D_r(m) = RMS over all common output rows of |m_r(t) − m_np1(t)|`.
`E(m) = max over the three perturbed serial members of D(m)`.

**PASS** for a rank count `np = k` iff, for both metrics, `D_k(m) <= 2 E(m)`,
**and** `mass_free_kg` is identical to `np = 1` on every row (Gate 6 is exact),
**and** the run produced the same number of rows. Otherwise **FAIL**. If
`E(m) = 0` the band collapses to bit-exactness and almost certainly FAILs; that
outcome is reported as is. The factor 2 allows for a three-member ensemble
underestimating the spread; it is not tuned after seeing data.

`n_eroded`, width and `u_max_gas` are reported but not gated (width is a
thresholded column count, `n_eroded` an instantaneous count).

## Cases

1. **Short, `sp = 4.0 mm`** (the `mpi_invariance.sh` case extended to
   `t_end = 0.30 s`): `np = 1` reference, `np = 2` (`2×1×1`), `np = 4` (`2×2×1`),
   the three perturbed serial members, and an `np = 4` perturbed member
   (`+1e-12`, reported only). All on one host.
2. **Long, `sp = 2.0 mm` Hyper-g** (the case whose 4-rank volume differed
   by `−23%` from the old-commit serial run): same-commit, same-host `np = 1`,
   `np = 4`, and the `np = 4` `+1e-12` member, each wall-capped. Compared over
   the common window. Band for `np = 4`: `D_np4(m) <= 2 D_np4pert(m)`, where
   `D_np4pert` is the `np = 4` perturbed member's RMS distance **from `np = 4`**
   (the only ensemble that fits the time budget at this resolution), plus the
   same exact-mass and row requirements.

The `sp = 2.0 mm` 4-rank runs to `t = 1.0 s` are used as validation rows **only
if** both cases PASS; otherwise they stay supplementary and the serial rows
remain the validation rows.
