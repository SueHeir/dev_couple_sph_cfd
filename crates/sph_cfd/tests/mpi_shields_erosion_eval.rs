#![cfg(feature = "mpi-routing")]
//! Serial-vs-MPI equivalence test for
//! [`sph_cfd::volfrac::shields_erosion::evaluate_subgrid_shields_erosion_mpi`].
//!
//! Every rank builds the **serial** reference (full `8×8×12` mesh, all 384
//! parcels) and runs [`evaluate_subgrid_shields_erosion`] on it. It then builds
//! its decomposed local mesh through `CommPlugin` + `UniformMeshPlugin`, copies
//! porosity and gas state (interior **and** ghost cells) from the serial arrays
//! by global raw index, so the function under test sees exactly the serial
//! input, and runs `evaluate_subgrid_shields_erosion_mpi` on the parcels whose
//! position lies in its subdomain. Ghost data are copied rather than
//! halo-exchanged on purpose: this isolates the function's own routing and
//! reduction from the halo machinery, which has its own tests.
//!
//! Three regimes (discrete `ξ = 1` detachment, partial-porosity erosion,
//! partial + decoupled pinned sink) are advanced over three calls with reused
//! `MpiCouplingBuffers` / `SubgridShieldsScratch`, so the cached-routing path is
//! exercised as well as the first-call path.
//!
//! Pass band, fixed before the first run (2026-12-09): surface / eroding /
//! detaching counts identical to serial; per-parcel `|Δξ| <= 1e-12`; per-parcel
//! force and per-cell `state.rhs` momentum within `1e-12 × max|serial|`;
//! diagnostic force totals within `1e-12` relative. The only expected source of
//! difference is the summation order of stencil partials reduced across ranks.
//!
//! ```bash
//! cargo test --release -p sph_cfd --features mpi-routing --test mpi_shields_erosion_eval --no-run
//! mpirun -np 1 <test-bin> --nocapture
//! mpirun -np 2 <test-bin> --nocapture
//! mpirun -np 4 <test-bin> --nocapture
//! mpirun -np 8 <test-bin> --nocapture
//! ```

use cfd_eos::{Eos, IdealGas};
use cfd_state::{CfdState, ConsVar, PrimVar};
use field_core::{
    CommPlugin, FieldRegistryPlugin, FvMesh, HaloPeriodicity, StructuredMesh, UniformMesh,
    UniformMeshConfig, UniformMeshPlugin,
};
use grass_app::prelude::*;
use sph_cfd::volfrac::shields_erosion::evaluate_subgrid_shields_erosion_mpi;
use sph_cfd::volfrac::{
    deposit_solid_fraction, evaluate_subgrid_shields_erosion, BoundaryWrap, CommHandle,
    DepositionKernel, GlobalUniformGrid, MpiCouplingBuffers, PeriPoint, PorosityConfig,
    PorosityField, SubgridShieldsConfig, SubgridShieldsScratch,
};

const TOL: f64 = 1e-12;

fn mesh_cfg() -> UniformMeshConfig {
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

/// 384 parcels in 6 layers with a deterministic sub-cell jitter so no parcel
/// sits on a cell face, plus a top-layer subset moving at 0.3 m/s.
fn all_points() -> Vec<PeriPoint> {
    let sp = 0.004;
    let v_solid = 0.60 * sp * sp * sp;
    let mut pts = Vec::new();
    let mut id = 1u64;
    for iz in 0..6 {
        for iy in 0..8 {
            for ix in 0..8 {
                let h = ((id.wrapping_mul(2_654_435_761) >> 7) % 1000) as f64 / 1000.0 - 0.5;
                let x = 0.002 + (ix as f64) * sp + 0.3e-3 * h;
                let y = 0.002 + (iy as f64) * sp - 0.2e-3 * h;
                let z = -0.022 + (iz as f64) * sp + 0.1e-3 * h;
                let vel = if iz == 5 && (ix + iy) % 3 == 0 {
                    [0.3, 0.0, 0.05]
                } else {
                    [0.0; 3]
                };
                pts.push(PeriPoint {
                    id,
                    pos: [x, y, z],
                    vel,
                    volume: v_solid,
                });
                id += 1;
            }
        }
    }
    pts
}

fn init_progress(p: &PeriPoint, mixed: bool, xi0: f64) -> f64 {
    if !mixed {
        return xi0;
    }
    if p.pos[2] > -0.004 {
        1.0
    } else if p.pos[2] > -0.008 {
        xi0
    } else {
        0.0
    }
}

/// Serial porosity + non-uniform gas state, ghosts filled periodic in x/y and
/// zero-gradient in z (the same convention as the in-crate slab unit test).
fn serial_fields(
    mesh: &UniformMesh,
    pts: &[PeriPoint],
    pcfg: PorosityConfig,
) -> (PorosityField, CfdState) {
    let n = mesh.n_cells_total();
    let mut por = PorosityField {
        eps: vec![1.0; n],
        ..PorosityField::default()
    };
    let _ = deposit_solid_fraction(mesh, pts, &mut por, pcfg);
    let [nx, ny, nz] = mesh.dims();
    let ng = mesh.n_ghost();
    for iz in 0..nz {
        for iy in 0..ny {
            for g in 0..ng {
                por.eps[mesh.idx_raw(g, iy + ng, iz + ng)] =
                    por.eps[mesh.idx_raw(nx + g, iy + ng, iz + ng)];
                por.eps[mesh.idx_raw(nx + ng + g, iy + ng, iz + ng)] =
                    por.eps[mesh.idx_raw(ng + g, iy + ng, iz + ng)];
            }
        }
    }
    for iz in 0..nz {
        for ix in 0..(nx + 2 * ng) {
            for g in 0..ng {
                por.eps[mesh.idx_raw(ix, g, iz + ng)] = por.eps[mesh.idx_raw(ix, ny + g, iz + ng)];
                por.eps[mesh.idx_raw(ix, ny + ng + g, iz + ng)] =
                    por.eps[mesh.idx_raw(ix, ng + g, iz + ng)];
            }
        }
    }
    for iy in 0..(ny + 2 * ng) {
        for ix in 0..(nx + 2 * ng) {
            let bot = por.eps[mesh.idx_raw(ix, iy, ng)];
            let top = por.eps[mesh.idx_raw(ix, iy, nz + ng - 1)];
            for g in 0..ng {
                por.eps[mesh.idx_raw(ix, iy, g)] = bot;
                por.eps[mesh.idx_raw(ix, iy, nz + ng + g)] = top;
            }
        }
    }

    let eos = IdealGas::air();
    let mut state = CfdState {
        u: vec![ConsVar::default(); n],
        rhs: vec![ConsVar::default(); n],
        ..CfdState::default()
    };
    let two_pi = 2.0 * std::f64::consts::PI;
    for kr in 0..(nz + 2 * ng) {
        for jr in 0..(ny + 2 * ng) {
            for ir in 0..(nx + 2 * ng) {
                let c = mesh.idx_raw(ir, jr, kr);
                let ux = 15.0 + 3.0 * (two_pi * ir as f64 / nx as f64).sin();
                let uy = 1.5 * (two_pi * jr as f64 / ny as f64).cos();
                let prim = PrimVar::new(1.205, ux, uy, 0.0, 101_325.0, 293.0);
                state.u[c] = eos.prim_to_cons(&prim) * por.eps[c];
            }
        }
    }
    (por, state)
}

#[test]
fn mpi_shields_erosion_eval_matches_serial_per_parcel() {
    let comm = CommHandle::new();
    let cfg_mesh = mesh_cfg();
    let global = GlobalUniformGrid::from_mesh_config(&cfg_mesh);
    let pcfg = PorosityConfig {
        kernel: DepositionKernel::Trilinear,
        wrap: BoundaryWrap {
            periodic: [true, true, false],
        },
        eps_min: 0.25,
    };
    let eos = IdealGas::air();
    let pts = all_points();

    let mut app = App::new();
    app.add_plugins(CommPlugin)
        .add_plugins(FieldRegistryPlugin)
        .add_plugins(
            UniformMeshPlugin::new(cfg_mesh.clone()).with_halo_periodicity(HaloPeriodicity {
                axes: [true, true, false],
            }),
        );
    app.prepare();
    let local_mesh = app.get_resource_ref::<UniformMesh>().unwrap();
    let serial_mesh = UniformMesh::from_config(&cfg_mesh);
    let offset = global.local_offset(&local_mesh);
    let ldims = local_mesh.dims();
    let ng = local_mesh.n_ghost();
    let dx = [
        (cfg_mesh.bounds_hi[0] - cfg_mesh.bounds_lo[0]) / cfg_mesh.nx as f64,
        (cfg_mesh.bounds_hi[1] - cfg_mesh.bounds_lo[1]) / cfg_mesh.ny as f64,
        (cfg_mesh.bounds_hi[2] - cfg_mesh.bounds_lo[2]) / cfg_mesh.nz as f64,
    ];

    // Owned parcels: those whose global cell lies in this rank's subdomain.
    let owned: Vec<usize> = (0..pts.len())
        .filter(|&i| {
            (0..3).all(|d| {
                let g = ((pts[i].pos[d] - cfg_mesh.bounds_lo[d]) / dx[d]).floor() as usize;
                g >= offset[d] && g < offset[d] + ldims[d]
            })
        })
        .collect();
    let n_owned_global = comm.all_reduce_sum(owned.len() as f64).round() as usize;
    assert_eq!(n_owned_global, pts.len(), "parcel ownership must partition the bed");
    let local_pts: Vec<PeriPoint> = owned.iter().map(|&i| pts[i]).collect();

    // Local raw cell -> serial raw cell (ghost layers included).
    let lmap: Vec<usize> = {
        let mut m = vec![usize::MAX; local_mesh.n_cells_total()];
        for kr in 0..(ldims[2] + 2 * ng) {
            for jr in 0..(ldims[1] + 2 * ng) {
                for ir in 0..(ldims[0] + 2 * ng) {
                    m[local_mesh.idx_raw(ir, jr, kr)] =
                        serial_mesh.idx_raw(ir + offset[0], jr + offset[1], kr + offset[2]);
                }
            }
        }
        m
    };

    let mut worst = [0.0f64; 3]; // [progress abs, force rel, rhs rel]
    for (label, partial, decouple, xi0, mixed) in [
        ("discrete_xi1", false, false, 1.0_f64, false),
        ("partial_xi025", true, false, 0.25_f64, false),
        ("partial_decoupled_mixed", true, true, 0.25_f64, true),
    ] {
        let cfg = SubgridShieldsConfig {
            apply_cfd_reaction: true,
            partial_porosity_erosion: partial,
            decouple_pinned_detach_sink: decouple,
            ..SubgridShieldsConfig::default()
        };
        let deposit_pts: Vec<PeriPoint> = pts
            .iter()
            .map(|p| PeriPoint {
                volume: p.volume * (1.0 - init_progress(p, mixed, xi0)).clamp(0.0, 1.0),
                ..*p
            })
            .collect();
        let (s_por, mut s_state) = serial_fields(&serial_mesh, &deposit_pts, pcfg);
        let l_por = PorosityField {
            eps: lmap.iter().map(|&c| s_por.eps[c]).collect(),
            ..PorosityField::default()
        };
        let mut l_state = CfdState {
            u: lmap.iter().map(|&c| s_state.u[c]).collect(),
            rhs: vec![ConsVar::default(); lmap.len()],
            ..CfdState::default()
        };

        let mut s_prog: Vec<f64> = pts.iter().map(|p| init_progress(p, mixed, xi0)).collect();
        let mut l_prog: Vec<f64> = owned.iter().map(|&i| s_prog[i]).collect();
        let mut s_scratch = SubgridShieldsScratch::default();
        let mut l_scratch = SubgridShieldsScratch::default();
        let mut mpi_bufs = MpiCouplingBuffers::default();
        let mut ref_bufs = MpiCouplingBuffers::default();
        let mut s_f = Vec::new();
        let mut l_f = Vec::new();

        let mut any_eroding = false;
        for call in 0..3 {
            s_state.rhs.iter_mut().for_each(|r| *r = ConsVar::default());
            l_state.rhs.iter_mut().for_each(|r| *r = ConsVar::default());
            let sd = evaluate_subgrid_shields_erosion(
                &serial_mesh,
                &mut s_state,
                &s_por,
                &eos,
                &pts,
                pcfg,
                &cfg,
                0.02,
                &mut s_prog,
                &mut s_scratch,
                &mut s_f,
            );
            let md = match comm.try_backend() {
                Some(backend) => evaluate_subgrid_shields_erosion_mpi(
                    &local_mesh,
                    &global,
                    &mut l_state,
                    &l_por,
                    &eos,
                    &local_pts,
                    pcfg,
                    &cfg,
                    0.02,
                    &mut l_prog,
                    backend,
                    &mut mpi_bufs,
                    &mut ref_bufs,
                    &mut l_scratch,
                    &mut l_f,
                ),
                None => evaluate_subgrid_shields_erosion(
                    &local_mesh,
                    &mut l_state,
                    &l_por,
                    &eos,
                    &local_pts,
                    pcfg,
                    &cfg,
                    0.02,
                    &mut l_prog,
                    &mut l_scratch,
                    &mut l_f,
                ),
            };
            any_eroding |= sd.n_eroding > 0;

            // Diagnostics are global under MPI.
            assert_eq!(md.n_surface, sd.n_surface, "{label} call {call}: n_surface");
            assert_eq!(md.n_eroding, sd.n_eroding, "{label} call {call}: n_eroding");
            assert_eq!(md.n_detaching, sd.n_detaching, "{label} call {call}: n_detaching");
            for d in 0..3 {
                for (m, s, what) in [
                    (md.total_sph_force[d], sd.total_sph_force[d], "total_sph_force"),
                    (md.total_cfd_sink[d], sd.total_cfd_sink[d], "total_cfd_sink"),
                ] {
                    let e = (m - s).abs() / s.abs().max(1e-30);
                    assert!(
                        (m == s) || e <= TOL,
                        "{label} call {call}: {what}[{d}] mpi={m:.17e} serial={s:.17e} rel={e:.3e}"
                    );
                }
            }

            // Per-parcel progress and force.
            let fscale = s_f
                .iter()
                .flat_map(|f| f.iter().map(|x| x.abs()))
                .fold(0.0f64, f64::max)
                .max(1e-30);
            for (k, &i) in owned.iter().enumerate() {
                let dp = (l_prog[k] - s_prog[i]).abs();
                worst[0] = worst[0].max(dp);
                assert!(dp <= TOL, "{label} call {call}: parcel id {} xi mpi={} serial={}", pts[i].id, l_prog[k], s_prog[i]);
                for d in 0..3 {
                    let e = (l_f[k][d] - s_f[i][d]).abs() / fscale;
                    worst[1] = worst[1].max(e);
                    assert!(e <= TOL, "{label} call {call}: parcel id {} F[{d}] mpi={:.17e} serial={:.17e}", pts[i].id, l_f[k][d], s_f[i][d]);
                }
            }

            // Per-cell CFD momentum sink on owned (interior) cells.
            let rscale = s_state
                .rhs
                .iter()
                .map(|r| r.rho_u.abs().max(r.rho_v.abs()).max(r.rho_w.abs()))
                .fold(0.0f64, f64::max)
                .max(1e-30);
            for c in 0..local_mesh.n_cells_total() {
                if !local_mesh.is_local_cell(c) {
                    continue;
                }
                let (l, s) = (l_state.rhs[c], s_state.rhs[lmap[c]]);
                for (a, b) in [(l.rho_u, s.rho_u), (l.rho_v, s.rho_v), (l.rho_w, s.rho_w)] {
                    let e = (a - b).abs() / rscale;
                    worst[2] = worst[2].max(e);
                    assert!(e <= TOL, "{label} call {call}: rhs cell {c} mpi={a:.17e} serial={b:.17e}");
                }
            }
        }
        assert!(any_eroding, "{label}: the case must actually erode");
    }

    let w = [
        comm.all_reduce_max(worst[0]),
        comm.all_reduce_max(worst[1]),
        comm.all_reduce_max(worst[2]),
    ];
    if comm.is_root() {
        println!(
            "MPI_SHIELDS_EROSION_EVAL,np={},max_abs_dxi={:.3e},max_rel_dF={:.3e},max_rel_drhs={:.3e},band={:.0e}",
            comm.size(),
            w[0],
            w[1],
            w[2],
            TOL
        );
    }
    drop(local_mesh);
    comm.finalize();
}
