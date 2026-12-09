#![cfg(feature = "mpi-routing")]
//! Serial/MPI parity test for the collective cell-level momentum positivity
//! guard in the point-implicit sub-grid Shields reaction sink.
//!
//! [`assemble_subgrid_shields_sink_global_with_dt`] rescales every eroding
//! parcel whose stencil touches a cell where the summed reaction sink would
//! overshoot the predicted cell momentum (`dt * |S_mom| > 0.9 * |p_pred|`).
//! [`assemble_subgrid_shields_sink_mpi_with_dt`] must apply the same guard on
//! a decomposed mesh, where a parcel's stencil spans cells owned by several
//! ranks.
//!
//! Case: a periodic-in-x/y `8×8×12` slab with a cylindrical crater dug three
//! parcel layers into a `0.004 m`-spaced bed, gas moving at `20 m/s` in `+x`
//! (`+2 m/s` in `z`), and a large `dt`. In the deep-crater cells the flux
//! residual removes 95 % of the cell momentum over one stage (`p_pred = 0.05 p`),
//! so the per-parcel point-implicit limit alone lets several overlapping
//! parcels drain more momentum than the cell holds and the guard must engage.
//!
//! Every rank builds the full serial reference on the undecomposed mesh, runs
//! the serial assembler, then copies the identical global fields onto its own
//! decomposed [`UniformMesh`] block (ghosts included) and runs the MPI
//! assembler on its owned parcels. It checks, per owned cell and owned parcel:
//!
//! - the clamped momentum/energy sink and parcel forces match serial to
//!   `1e-12` of the largest value (round-off from reduction order only);
//! - the number of guard-clamped cells matches serial exactly (> 0);
//! - positivity: `dt * |S_mom| <= 0.9 * |p_pred| (1 + 1e-12)` and the updated
//!   cell momentum never reverses (`p_new · p_pred > 0`) on every cell,
//!   including the deep-crater cells;
//! - global Newton's 3rd law to `1e-13`.
//!
//! Run via:
//! ```bash
//! cargo test --release -p sph_cfd --features mpi-routing --test mpi_shields_positivity_guard --no-run
//! mpirun --oversubscribe -np 1 <test-bin> --nocapture
//! mpirun --oversubscribe -np 2 <test-bin> --nocapture
//! mpirun --oversubscribe -np 4 <test-bin> --nocapture
//! mpirun --oversubscribe -np 8 <test-bin> --nocapture
//! ```

use cfd_eos::{Eos, IdealGas};
use cfd_state::{CfdState, ConsVar, PrimVar};
use field_core::{
    CommPlugin, FieldRegistryPlugin, FvMesh, HaloPeriodicity, StructuredMesh, UniformMesh,
    UniformMeshConfig, UniformMeshPlugin,
};
use grass_app::prelude::*;
use sph_cfd::volfrac::{
    assemble_subgrid_shields_sink_global_with_dt, assemble_subgrid_shields_sink_mpi_with_dt,
    deposit_solid_fraction, BoundaryWrap, CommHandle, DepositionKernel, GlobalUniformGrid,
    MpiCouplingBuffers, PeriPoint, PorosityConfig, PorosityField, SubgridShieldsConfig,
    SubgridShieldsScratch,
};

const SP: f64 = 0.004;
const DT: f64 = 2.0e-4;
const CRATER_C: [f64; 2] = [0.016, 0.016];
const CRATER_R: f64 = 0.009;

fn mesh_config() -> UniformMeshConfig {
    UniformMeshConfig {
        nx: 8,
        ny: 8,
        nz: 12,
        ng: 2,
        bounds_lo: [0.0, 0.0, -0.024],
        bounds_hi: [0.032, 0.032, 0.024],
        ..Default::default()
    }
}

fn porosity_config() -> PorosityConfig {
    PorosityConfig {
        kernel: DepositionKernel::Trilinear,
        wrap: BoundaryWrap {
            periodic: [true, true, false],
        },
        eps_min: 0.25,
    }
}

fn in_crater(x: f64, y: f64) -> bool {
    let dx = x - CRATER_C[0];
    let dy = y - CRATER_C[1];
    dx * dx + dy * dy < CRATER_R * CRATER_R
}

/// Six-layer bed (`z = -0.022 .. -0.002`) with the top three layers removed
/// inside the crater, so the crater floor sits at `z = -0.014`.
fn global_points() -> Vec<PeriPoint> {
    let v_solid = 0.60 * SP * SP * SP;
    let mut pts = Vec::new();
    let mut id = 1u64;
    for iz in 0..6 {
        let z = -0.022 + (iz as f64) * SP;
        for iy in 0..8 {
            let y = 0.002 + (iy as f64) * SP;
            for ix in 0..8 {
                let x = 0.002 + (ix as f64) * SP;
                if !(iz >= 3 && in_crater(x, y)) {
                    pts.push(PeriPoint {
                        id,
                        pos: [x, y, z],
                        // Small creep velocity so the reaction work `F·v_p`
                        // (energy sink) is non-zero and also checked.
                        vel: [0.05, -0.02, 0.01],
                        volume: v_solid,
                    });
                }
                id += 1;
            }
        }
    }
    pts
}

/// Serial reference fields on the undecomposed mesh: deposited porosity with
/// periodic-x/y and zero-gradient-z ghosts, `U_eps = eps * U(20, 0, 2 m/s)`,
/// and a flux residual that drains 95 % of deep-crater cell momentum per stage.
fn serial_fields(
    mesh: &UniformMesh,
    points: &[PeriPoint],
    pcfg: PorosityConfig,
    eos: &IdealGas,
) -> (PorosityField, CfdState) {
    let n_cells = mesh.n_cells_total();
    let mut por = PorosityField {
        eps: vec![1.0; n_cells],
        ..PorosityField::default()
    };
    let _ = deposit_solid_fraction(mesh, points, &mut por, pcfg);
    let [nx, ny, nz] = mesh.dims();
    let ng = mesh.n_ghost();
    for iz in 0..nz {
        for iy in 0..ny {
            for g in 0..ng {
                let c_lo = mesh.idx_raw(g, iy + ng, iz + ng);
                por.eps[c_lo] = por.eps[mesh.idx_raw(nx + g, iy + ng, iz + ng)];
                let c_hi = mesh.idx_raw(nx + ng + g, iy + ng, iz + ng);
                por.eps[c_hi] = por.eps[mesh.idx_raw(ng + g, iy + ng, iz + ng)];
            }
        }
    }
    for iz in 0..nz {
        for ix in 0..(nx + 2 * ng) {
            for g in 0..ng {
                let c_lo = mesh.idx_raw(ix, g, iz + ng);
                por.eps[c_lo] = por.eps[mesh.idx_raw(ix, ny + g, iz + ng)];
                let c_hi = mesh.idx_raw(ix, ny + ng + g, iz + ng);
                por.eps[c_hi] = por.eps[mesh.idx_raw(ix, ng + g, iz + ng)];
            }
        }
    }
    for iy in 0..(ny + 2 * ng) {
        for ix in 0..(nx + 2 * ng) {
            let e_bot = por.eps[mesh.idx_raw(ix, iy, ng)];
            let e_top = por.eps[mesh.idx_raw(ix, iy, nz + ng - 1)];
            for g in 0..ng {
                por.eps[mesh.idx_raw(ix, iy, g)] = e_bot;
                por.eps[mesh.idx_raw(ix, iy, nz + ng + g)] = e_top;
            }
        }
    }

    let u_intr = eos.prim_to_cons(&PrimVar::new(1.205, 20.0, 0.0, 2.0, 101_325.0, 293.0));
    let mut state = CfdState {
        u: vec![ConsVar::default(); n_cells],
        rhs: vec![ConsVar::default(); n_cells],
        ..CfdState::default()
    };
    let lo = mesh_config().bounds_lo;
    for k in 0..(nz + 2 * ng) {
        let zc = lo[2] + (k as f64 - ng as f64 + 0.5) * SP;
        for j in 0..(ny + 2 * ng) {
            let yc = lo[1] + (j as f64 - ng as f64 + 0.5) * SP;
            for i in 0..(nx + 2 * ng) {
                let xc = lo[0] + (i as f64 - ng as f64 + 0.5) * SP;
                let c = mesh.idx_raw(i, j, k);
                state.u[c] = u_intr * por.eps[c];
                let deep = zc > -0.016 && zc < -0.004 && in_crater(xc, yc);
                if deep {
                    state.rhs[c].rho_u = -0.95 * state.u[c].rho_u / DT;
                    state.rhs[c].rho_v = -0.95 * state.u[c].rho_v / DT;
                    state.rhs[c].rho_w = -0.95 * state.u[c].rho_w / DT;
                }
            }
        }
    }
    (por, state)
}

fn copy_state(s: &CfdState) -> CfdState {
    CfdState {
        u: s.u.clone(),
        rhs: s.rhs.clone(),
        u0: s.u0.clone(),
    }
}

#[test]
fn mpi_shields_sink_positivity_guard_matches_serial_on_deep_crater() {
    let comm = CommHandle::new();
    let backend = comm.try_backend().expect("MPI-backed CommHandle");
    let size = comm.size();
    let pcfg = porosity_config();
    let eos = IdealGas::air();

    // Serial reference on the undecomposed mesh (computed identically on every rank).
    let g_mesh = UniformMesh::from_config(&mesh_config());
    let global = GlobalUniformGrid::from_mesh_config(&mesh_config());
    let all_points = global_points();
    let (g_por, g_state0) = serial_fields(&g_mesh, &all_points, pcfg, &eos);

    // Decomposed local mesh from the standard FIELD comm + mesh plugins.
    let mut app = App::new();
    app.add_plugins(CommPlugin)
        .add_plugins(FieldRegistryPlugin)
        .add_plugins(UniformMeshPlugin::new(mesh_config()).with_halo_periodicity(
            HaloPeriodicity {
                axes: [true, true, false],
            },
        ));
    app.prepare();
    let l_mesh_ref = app.get_resource_ref::<UniformMesh>().unwrap();
    let l_mesh: &UniformMesh = &l_mesh_ref;
    let offset = global.local_offset(l_mesh);
    let ldims = l_mesh.dims();
    let ng = l_mesh.n_ghost();
    assert_eq!(ng, g_mesh.n_ghost());

    // Local raw (ghost-inclusive) cell (i, j, k) -> global raw cell
    // (offset + i, offset + j, offset + k): both meshes carry `ng` ghosts on
    // every side, and the serial ghosts already hold the periodic/zero-gradient
    // images a halo exchange would deliver.
    let g_of = |i: usize, j: usize, k: usize| -> usize {
        g_mesh.idx_raw(offset[0] + i, offset[1] + j, offset[2] + k)
    };
    let n_local_cells = l_mesh.n_cells_total();
    let mut l_por = PorosityField {
        eps: vec![1.0; n_local_cells],
        ..PorosityField::default()
    };
    let mut l_state0 = CfdState {
        u: vec![ConsVar::default(); n_local_cells],
        rhs: vec![ConsVar::default(); n_local_cells],
        ..CfdState::default()
    };
    for k in 0..(ldims[2] + 2 * ng) {
        for j in 0..(ldims[1] + 2 * ng) {
            for i in 0..(ldims[0] + 2 * ng) {
                let c = l_mesh.idx_raw(i, j, k);
                let gc = g_of(i, j, k);
                l_por.eps[c] = g_por.eps[gc];
                l_state0.u[c] = g_state0.u[gc];
                l_state0.rhs[c] = g_state0.rhs[gc];
            }
        }
    }

    let owns = |p: &PeriPoint| -> bool {
        (0..3).all(|d| {
            let gi = ((p.pos[d] - global.bounds_lo[d]) / SP).floor() as usize;
            gi >= offset[d] && gi < offset[d] + ldims[d]
        })
    };
    let local_idx: Vec<usize> = (0..all_points.len())
        .filter(|&i| owns(&all_points[i]))
        .collect();
    let local_points: Vec<PeriPoint> = local_idx.iter().map(|&i| all_points[i]).collect();
    let n_global = comm.all_reduce_sum(local_points.len() as f64).round() as usize;
    assert_eq!(n_global, all_points.len(), "every parcel owned by exactly one rank");

    for (label, partial, xi0) in [("discrete_xi1", false, 1.0_f64), ("partial_xi095", true, 0.95_f64)] {
        let cfg = SubgridShieldsConfig {
            apply_cfd_reaction: true,
            partial_porosity_erosion: partial,
            ..SubgridShieldsConfig::default()
        };

        // Serial reference.
        let mut g_state = copy_state(&g_state0);
        let mut g_scratch = SubgridShieldsScratch::default();
        let mut g_forces = Vec::new();
        let g_progress = vec![xi0; all_points.len()];
        let g_diag = assemble_subgrid_shields_sink_global_with_dt(
            &g_mesh,
            &global,
            &mut g_state,
            &g_por,
            &eos,
            &all_points,
            &g_progress,
            pcfg,
            &cfg,
            DT,
            true,
            true,
            &mut g_scratch,
            &mut g_forces,
        );

        // MPI path on the decomposed block.
        let mut l_state = copy_state(&l_state0);
        let mut l_scratch = SubgridShieldsScratch::default();
        let mut l_forces = Vec::new();
        let mut bufs = MpiCouplingBuffers::default();
        let mut ref_bufs = MpiCouplingBuffers::default();
        let l_progress = vec![xi0; local_points.len()];
        let l_diag = assemble_subgrid_shields_sink_mpi_with_dt(
            l_mesh,
            &global,
            &mut l_state,
            &l_por,
            &eos,
            &local_points,
            &l_progress,
            pcfg,
            &cfg,
            DT,
            true,
            true,
            backend,
            &mut bufs,
            &mut ref_bufs,
            &mut l_scratch,
            true,
            &mut l_forces,
        );

        // The guard must actually engage on this case, identically in both paths.
        assert!(
            g_diag.n_guard_clamped_cells > 0,
            "{label}: deep-crater case must engage the serial positivity guard"
        );
        assert_eq!(
            l_diag.n_guard_clamped_cells, g_diag.n_guard_clamped_cells,
            "{label}: np={size}: clamped cell count must match serial"
        );
        assert_eq!(l_diag.n_eroding, g_diag.n_eroding, "{label}: n_eroding");
        assert_eq!(l_diag.n_surface, g_diag.n_surface, "{label}: n_surface");

        // Per-parcel clamped forces.
        let f_scale = g_forces
            .iter()
            .map(|f| f[0].abs().max(f[1].abs()).max(f[2].abs()))
            .fold(0.0f64, f64::max);
        assert!(f_scale > 0.0, "{label}: some parcel must erode");
        let mut max_df = 0.0f64;
        for (k, &gi) in local_idx.iter().enumerate() {
            for d in 0..3 {
                max_df = max_df.max((l_forces[k][d] - g_forces[gi][d]).abs());
            }
        }
        let max_df = comm.all_reduce_max(max_df);

        // Per-cell clamped sinks, positivity, and deep-crater coverage on owned cells.
        let mut s_scale = 0.0f64;
        for (r, r0) in g_state.rhs.iter().zip(g_state0.rhs.iter()) {
            let s = [r0.rho_u - r.rho_u, r0.rho_v - r.rho_v, r0.rho_w - r.rho_w];
            s_scale = s_scale.max(s[0].abs().max(s[1].abs()).max(s[2].abs()));
        }
        let e_scale = g_state
            .rhs
            .iter()
            .zip(g_state0.rhs.iter())
            .map(|(r, r0)| (r0.rho_e - r.rho_e).abs())
            .fold(0.0f64, f64::max);
        let mut max_ds = 0.0f64;
        let mut max_de = 0.0f64;
        let mut max_ratio = 0.0f64;
        let mut min_dot = f64::INFINITY;
        let mut n_deep_sinked = 0usize;
        let lo = global.bounds_lo;
        for k in ng..(ldims[2] + ng) {
            for j in ng..(ldims[1] + ng) {
                for i in ng..(ldims[0] + ng) {
                    let c = l_mesh.idx_raw(i, j, k);
                    let gc = g_of(i, j, k);
                    let r = l_state.rhs[c];
                    let r0 = l_state0.rhs[c];
                    let gr = g_state.rhs[gc];
                    max_ds = max_ds
                        .max((r.rho_u - gr.rho_u).abs())
                        .max((r.rho_v - gr.rho_v).abs())
                        .max((r.rho_w - gr.rho_w).abs());
                    max_de = max_de.max((r.rho_e - gr.rho_e).abs());

                    let u = l_state0.u[c];
                    let pp = [
                        u.rho_u + DT * r0.rho_u,
                        u.rho_v + DT * r0.rho_v,
                        u.rho_w + DT * r0.rho_w,
                    ];
                    let s = [r0.rho_u - r.rho_u, r0.rho_v - r.rho_v, r0.rho_w - r.rho_w];
                    let s_mag = (s[0] * s[0] + s[1] * s[1] + s[2] * s[2]).sqrt();
                    if s_mag == 0.0 {
                        continue;
                    }
                    let pp_mag = (pp[0] * pp[0] + pp[1] * pp[1] + pp[2] * pp[2]).sqrt();
                    max_ratio = max_ratio.max(DT * s_mag / pp_mag);
                    let pn = [
                        u.rho_u + DT * r.rho_u,
                        u.rho_v + DT * r.rho_v,
                        u.rho_w + DT * r.rho_w,
                    ];
                    let dot = (pn[0] * pp[0] + pn[1] * pp[1] + pn[2] * pp[2]) / (pp_mag * pp_mag);
                    min_dot = min_dot.min(dot);
                    let gi = offset[0] + i - ng;
                    let gj = offset[1] + j - ng;
                    let gk = offset[2] + k - ng;
                    let xc = lo[0] + (gi as f64 + 0.5) * SP;
                    let yc = lo[1] + (gj as f64 + 0.5) * SP;
                    let zc = lo[2] + (gk as f64 + 0.5) * SP;
                    if zc > -0.016 && zc < -0.004 && in_crater(xc, yc) {
                        n_deep_sinked += 1;
                    }
                }
            }
        }
        let max_ds = comm.all_reduce_max(max_ds);
        let max_de = comm.all_reduce_max(max_de);
        let max_ratio = comm.all_reduce_max(max_ratio);
        let min_dot = comm.all_reduce_min(min_dot);
        let n_deep_sinked = comm.all_reduce_sum(n_deep_sinked as f64).round() as usize;

        if comm.is_root() {
            println!(
                "MPI_SHIELDS_GUARD,case={label},np={size},n_eroding={},n_clamped_serial={},n_clamped_mpi={},n_deep_sinked={},rel_df={:.3e},rel_ds={:.3e},rel_de={:.3e},max_dt_s_over_ppred={:.15e},min_pnew_dot_ppred_over_ppred2={:.6e},fx={:.15e},fz={:.15e}",
                l_diag.n_eroding,
                g_diag.n_guard_clamped_cells,
                l_diag.n_guard_clamped_cells,
                n_deep_sinked,
                max_df / f_scale,
                max_ds / s_scale,
                max_de / e_scale.max(1e-300),
                max_ratio,
                min_dot,
                l_diag.total_sph_force[0],
                l_diag.total_sph_force[2],
            );
        }

        assert!(n_deep_sinked > 0, "{label}: deep-crater cells must receive a sink");
        assert!(
            max_df <= 1e-12 * f_scale,
            "{label}: np={size}: clamped parcel force mismatch vs serial: {:.3e} (scale {:.3e})",
            max_df,
            f_scale
        );
        assert!(
            max_ds <= 1e-12 * s_scale,
            "{label}: np={size}: clamped momentum sink mismatch vs serial: {:.3e} (scale {:.3e})",
            max_ds,
            s_scale
        );
        assert!(
            max_de <= 1e-12 * e_scale.max(1e-300),
            "{label}: np={size}: energy sink mismatch vs serial: {:.3e} (scale {:.3e})",
            max_de,
            e_scale
        );
        assert!(
            max_ratio <= 0.9 * (1.0 + 1e-12),
            "{label}: np={size}: positivity bound violated: max dt|S|/|p_pred| = {max_ratio:.15e}"
        );
        assert!(
            min_dot > 0.0,
            "{label}: np={size}: cell momentum reversed: min p_new.p_pred/|p_pred|^2 = {min_dot:.6e}"
        );
        for d in 0..3 {
            let err = (l_diag.total_cfd_sink[d] + l_diag.total_sph_force[d]).abs();
            let scale = l_diag.total_sph_force[d].abs().max(1e-12);
            assert!(
                err / scale < 1e-13,
                "{label}: np={size}: Newton-3rd mismatch dim {d}: err={err:.3e}"
            );
            let dg = (l_diag.total_sph_force[d] - g_diag.total_sph_force[d]).abs();
            assert!(
                dg <= 1e-12 * f_scale * all_points.len() as f64,
                "{label}: np={size}: total SPH force mismatch dim {d}: {dg:.3e}"
            );
        }
    }
    drop(l_mesh_ref);
    drop(app);
    comm.finalize();
}
