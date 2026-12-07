#![cfg(feature = "mpi-routing")]
//! Live multi-rank OpenMPI integration test for MPI-distributed granular drag
//! exchange (`assemble_granular_exchange_mpi_with_dt`) against the serial
//! oracle (`assemble_granular_exchange_with_dt`).
//!
//! Verifies exact per-point force (`drag` + `-V_p ∇p`), per-cell CFD `rhs`,
//! and global drag-pair momentum symmetry across all five `GranularDragLaw`
//! closures (`Ergun`, `MacDonald`, `WenYu`, `Gidaspow`, `DiFelice`), both
//! `PointImplicit` and `Explicit` integration, and both `Trilinear` and
//! `QuadraticBSpline` kernels on 1, 2, and 4 ranks with uneven point
//! ownership misaligned with CFD subdomains.

use std::f64::consts::PI;

use cfd_eos::{Eos, IdealGas};
use cfd_state::{CfdState, ConsVar, PrimVar};
use field_core::{FvMesh, StructuredMesh, UniformMesh, UniformMeshConfig};
use grass_mpi::{get_mpi_world, CommBackend, MpiCommBackend};
use sph_cfd::volfrac::*;

fn rank_pos(rank: i32, d: [i32; 3]) -> [i32; 3] {
    [rank % d[0], (rank / d[0]) % d[1], rank / (d[0] * d[1])]
}

fn decomp_for_size(size: i32) -> [i32; 3] {
    match size {
        1 => [1, 1, 1],
        2 => [2, 1, 1],
        4 => [2, 2, 1],
        8 => [2, 2, 2],
        n => [n, 1, 1],
    }
}

fn uneven_range(n_total: usize, rank: usize, size: usize) -> std::ops::Range<usize> {
    if size <= 1 {
        return 0..n_total;
    }
    let mut cursor = 0usize;
    for r in 0..size {
        let count = if r + 1 == size {
            n_total - cursor
        } else {
            let base = n_total / size;
            if r == 0 && base > 3 {
                base - 3
            } else {
                base
            }
        };
        if r == rank {
            return cursor..(cursor + count);
        }
        cursor += count;
    }
    n_total..n_total
}

fn norm3(v: [f64; 3]) -> f64 {
    (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt()
}

#[test]
fn mpi_granular_drag_matches_serial_oracle_across_closures_and_kernels() {
    let comm = MpiCommBackend::new(get_mpi_world());
    let rank = comm.rank();
    let size = comm.size();
    let decomp = decomp_for_size(size);
    let rpos = rank_pos(rank, decomp);

    let lx = 0.04;
    let cfg = UniformMeshConfig {
        nx: 8,
        ny: 8,
        nz: 8,
        ng: 2,
        bounds_lo: [0.0, 0.0, 0.0],
        bounds_hi: [lx, lx, lx],
        ..Default::default()
    };
    let global = GlobalUniformGrid::from_mesh_config(&cfg);
    let full_mesh = UniformMesh::from_config(&cfg);
    let sub_mesh = UniformMesh::from_config_decomposed(&cfg, decomp, rpos);
    let offset = global.local_offset(&sub_mesh);
    let ldims = sub_mesh.dims();
    let ng = sub_mesh.n_ghost();

    // Deterministic 3D cloud of 36 points with varied positions, velocities, and volumes.
    let mut all_pts = Vec::with_capacity(36);
    let mut id = 1u64;
    for iz in 0..3 {
        for iy in 0..3 {
            for ix in 0..4 {
                let x = (0.004 + ix as f64 * 0.0103 + 0.0017 * iy as f64).rem_euclid(lx);
                let y = (0.003 + iy as f64 * 0.0131 + 0.0021 * iz as f64).rem_euclid(lx);
                let z = (0.005 + iz as f64 * 0.0127 + 0.0013 * ix as f64).rem_euclid(lx);
                all_pts.push(PeriPoint {
                    id,
                    pos: [x, y, z],
                    vel: [
                        -1.5 + 0.4 * ix as f64,
                        2.1 - 0.5 * iy as f64,
                        -0.8 + 0.6 * iz as f64,
                    ],
                    volume: 1.5e-8 * (1.0 + 0.1 * (id % 5) as f64),
                });
                id += 1;
            }
        }
    }
    let my_range = uneven_range(all_pts.len(), rank as usize, size as usize);
    let local_pts = &all_pts[my_range.clone()];

    let eos = IdealGas::air();
    let mut mpi_bufs = MpiCouplingBuffers::default();
    let mut granular_bufs = GranularMpiBuffers::default();

    for kernel in [DepositionKernel::Trilinear, DepositionKernel::QuadraticBSpline] {
        let pcfg = PorosityConfig {
            kernel,
            wrap: BoundaryWrap::ALL,
            eps_min: 1e-6,
        };

        // Deposit porosity on serial oracle and MPI subdomain.
        let mut full_por = PorosityField::default();
        deposit_solid_fraction(&full_mesh, &all_pts, &mut full_por, pcfg);
        let mut sub_por = PorosityField::default();
        let (_stats, global_vol) = deposit_solid_fraction_mpi(
            &sub_mesh,
            &global,
            local_pts,
            &mut sub_por,
            pcfg,
            &comm,
            &mut mpi_bufs,
        );
        let expected_vol: f64 = all_pts.iter().map(|p| p.volume).sum();
        assert!(
            relative_volume_error(global_vol, expected_vol) < 1e-13,
            "rank {rank}/{size} kernel={kernel:?}: volume mismatch"
        );

        // Fill periodic ghost layers of porosity on both meshes from interior.
        let fill_periodic_por = |mesh: &UniformMesh, por: &mut PorosityField, src_eps: &[f64], off: [usize; 3]| {
            let d = mesh.dims();
            let ng_m = mesh.n_ghost();
            let full_ng = full_mesh.n_ghost();
            for lk in 0..(d[2] + 2 * ng_m) {
                let gk = (off[2] as isize + lk as isize - ng_m as isize).rem_euclid(cfg.nz as isize) as usize;
                for lj in 0..(d[1] + 2 * ng_m) {
                    let gj = (off[1] as isize + lj as isize - ng_m as isize).rem_euclid(cfg.ny as isize) as usize;
                    for li in 0..(d[0] + 2 * ng_m) {
                        let gi = (off[0] as isize + li as isize - ng_m as isize).rem_euclid(cfg.nx as isize) as usize;
                        let c_dst = mesh.idx_raw(li, lj, lk);
                        let c_src = full_mesh.idx_raw(gi + full_ng, gj + full_ng, gk + full_ng);
                        por.eps[c_dst] = src_eps[c_src];
                    }
                }
            }
        };
        let full_eps_snapshot = full_por.eps.clone();
        fill_periodic_por(&full_mesh, &mut full_por, &full_eps_snapshot, [0, 0, 0]);
        fill_periodic_por(&sub_mesh, &mut sub_por, &full_eps_snapshot, offset);

        // Build spatially varying gas state + non-zero initial rhs.
        let make_state = |mesh: &UniformMesh, por: &PorosityField, off: [usize; 3]| -> CfdState {
            let n = mesh.n_cells_total();
            let mut st = CfdState {
                u: vec![ConsVar::ZERO; n],
                u0: vec![ConsVar::ZERO; n],
                rhs: vec![ConsVar::ZERO; n],
            };
            let d = mesh.dims();
            let ng_m = mesh.n_ghost();
            for lk in 0..(d[2] + 2 * ng_m) {
                let gk = (off[2] as isize + lk as isize - ng_m as isize).rem_euclid(cfg.nz as isize) as usize;
                let z = (gk as f64 + 0.5) * (lx / cfg.nz as f64);
                for lj in 0..(d[1] + 2 * ng_m) {
                    let gj = (off[1] as isize + lj as isize - ng_m as isize).rem_euclid(cfg.ny as isize) as usize;
                    let y = (gj as f64 + 0.5) * (lx / cfg.ny as f64);
                    for li in 0..(d[0] + 2 * ng_m) {
                        let gi = (off[0] as isize + li as isize - ng_m as isize).rem_euclid(cfg.nx as isize) as usize;
                        let x = (gi as f64 + 0.5) * (lx / cfg.nx as f64);
                        let c = mesh.idx_raw(li, lj, lk);
                        let p = 1.0e5 + 1.2e4 * (2.0 * PI * x / lx).sin()
                            - 6.0e3 * (2.0 * PI * y / lx).cos();
                        let rho = 1.2 * (1.0 + 0.08 * (2.0 * PI * z / lx).sin());
                        let ux = 12.0 + 2.5 * (2.0 * PI * y / lx).sin();
                        let uy = -7.0 + 1.5 * (2.0 * PI * z / lx).cos();
                        let uz = 4.0 - 1.2 * (2.0 * PI * x / lx).cos();
                        let t = p / (rho * R_GAS);
                        let ec = por.eps[c];
                        st.u[c] = eos.prim_to_cons(&PrimVar::new(rho, ux, uy, uz, p, t)) * ec;
                        st.rhs[c] = ConsVar {
                            rho: 0.5 * (2.0 * PI * x / lx).cos(),
                            rho_u: -15.0 * (2.0 * PI * y / lx).sin(),
                            rho_v: 10.0 * (2.0 * PI * z / lx).cos(),
                            rho_w: -8.0 * (2.0 * PI * x / lx).sin(),
                            rho_e: 120.0,
                        };
                    }
                }
            }
            st
        };

        let laws = [
            GranularDragLaw::Ergun { diameter: 5e-4 },
            GranularDragLaw::MacDonald { diameter: 5e-4 },
            GranularDragLaw::WenYu { diameter: 5e-4 },
            GranularDragLaw::Gidaspow { diameter: 5e-4 },
            GranularDragLaw::DiFelice { diameter: 5e-4 },
        ];

        for law in laws {
            for integration in [DragIntegration::PointImplicit, DragIntegration::Explicit] {
                let dcfg = GranularDragConfig {
                    viscosity: 1.8e-5,
                    include_pressure_grad: true,
                    include_drag_work: true,
                    stage_weights: StageWeightScheme::TvdRk3,
                    integration,
                    corrupt_eps_power: false,
                };
                let dt = 2.0e-5;
                let mut full_state = make_state(&full_mesh, &full_por, [0, 0, 0]);
                let mut sub_state = make_state(&sub_mesh, &sub_por, offset);
                let mut serial_forces = Vec::new();
                let mut mpi_forces = Vec::new();

                let serial_totals = assemble_granular_exchange_with_dt(
                    &full_mesh,
                    &mut full_state,
                    &full_por,
                    &eos,
                    &all_pts,
                    &PointGranularDrag::uniform(law),
                    pcfg,
                    dcfg,
                    dt,
                    &mut serial_forces,
                );
                let mpi_totals = assemble_granular_exchange_mpi_with_dt(
                    &sub_mesh,
                    &global,
                    &mut sub_state,
                    &sub_por,
                    &eos,
                    local_pts,
                    &PointGranularDrag::uniform(law),
                    pcfg,
                    dcfg,
                    dt,
                    &comm,
                    &mut mpi_bufs,
                    &mut granular_bufs,
                    true,
                    &mut mpi_forces,
                );

                // 1. Exact global drag-pair symmetry.
                let force_scale = norm3(mpi_totals.pd_drag_force).max(1e-30);
                let pair_err = norm3([
                    mpi_totals.cfd_drag_sink[0] + mpi_totals.pd_drag_force[0],
                    mpi_totals.cfd_drag_sink[1] + mpi_totals.pd_drag_force[1],
                    mpi_totals.cfd_drag_sink[2] + mpi_totals.pd_drag_force[2],
                ]) / force_scale;
                assert!(
                    pair_err < 1e-13,
                    "rank {rank}/{size} {kernel:?} {law:?} {integration:?}: pair_err={pair_err:.3e}"
                );

                // 2. Global totals match serial oracle.
                let tot_err = norm3([
                    mpi_totals.pd_drag_force[0] - serial_totals.pd_drag_force[0],
                    mpi_totals.pd_drag_force[1] - serial_totals.pd_drag_force[1],
                    mpi_totals.pd_drag_force[2] - serial_totals.pd_drag_force[2],
                ]) / force_scale;
                assert!(
                    tot_err < 1e-12,
                    "rank {rank}/{size} {kernel:?} {law:?} {integration:?}: tot_err={tot_err:.3e}"
                );

                // 3. Per-point forces on owned points match serial oracle.
                assert_eq!(mpi_forces.len(), local_pts.len());
                for (k, g_idx) in my_range.clone().enumerate() {
                    let sf = serial_forces[g_idx];
                    let mf = mpi_forces[k];
                    let d_scale = norm3(sf.drag).max(1e-30);
                    let d_err = norm3([
                        mf.drag[0] - sf.drag[0],
                        mf.drag[1] - sf.drag[1],
                        mf.drag[2] - sf.drag[2],
                    ]) / d_scale;
                    assert!(
                        d_err < 1e-12,
                        "rank {rank}/{size} pt {g_idx} {kernel:?} {law:?} {integration:?}: drag_err={d_err:.3e}"
                    );
                    let p_scale = norm3(sf.pressure_grad).max(1e-30);
                    let p_err = norm3([
                        mf.pressure_grad[0] - sf.pressure_grad[0],
                        mf.pressure_grad[1] - sf.pressure_grad[1],
                        mf.pressure_grad[2] - sf.pressure_grad[2],
                    ]) / p_scale;
                    assert!(
                        p_err < 1e-12,
                        "rank {rank}/{size} pt {g_idx} {kernel:?} {law:?} {integration:?}: pgrad_err={p_err:.3e}"
                    );
                }

                // 4. Per-cell CFD rhs on all owned cells matches serial oracle.
                let full_ng = full_mesh.n_ghost();
                for lk in 0..ldims[2] {
                    for lj in 0..ldims[1] {
                        for li in 0..ldims[0] {
                            let c_sub = sub_mesh.idx_raw(li + ng, lj + ng, lk + ng);
                            let c_full = full_mesh.idx_raw(
                                offset[0] + li + full_ng,
                                offset[1] + lj + full_ng,
                                offset[2] + lk + full_ng,
                            );
                            let sr = full_state.rhs[c_full];
                            let mr = sub_state.rhs[c_sub];
                            let sc = (sr.rho_u * sr.rho_u + sr.rho_v * sr.rho_v + sr.rho_w * sr.rho_w)
                                .sqrt()
                                .max(1.0);
                            let err = ((mr.rho_u - sr.rho_u).powi(2)
                                + (mr.rho_v - sr.rho_v).powi(2)
                                + (mr.rho_w - sr.rho_w).powi(2))
                            .sqrt()
                                / sc;
                            assert!(
                                err < 1e-12,
                                "rank {rank}/{size} cell ({li},{lj},{lk}) {kernel:?} {law:?} {integration:?}: rhs_err={err:.3e}"
                            );
                            let e_err = (mr.rho_e - sr.rho_e).abs() / sr.rho_e.abs().max(1.0);
                            assert!(
                                e_err < 1e-12,
                                "rank {rank}/{size} cell ({li},{lj},{lk}) {kernel:?} {law:?} {integration:?}: rhs_e_err={e_err:.3e}"
                            );
                        }
                    }
                }
            }
        }
    }

    grass_mpi::finalize_mpi();
}
