//! MPI decomposition invariance test for the `PostFlux` RK-stage sub-grid Shields
//! momentum-reaction sink (`SubgridShieldsSinkPlugin` / `subgrid_shields_sink_mpi_system`).
//!
//! Run under 1/2/4/8 ranks on a 3-D flat bed slab (`8×8×12`, `z ∈ [-0.024, 0.024]`)
//! where the 8-rank `2×2×2` decomposition cuts directly along `z = 0` — placing
//! every top-layer surface parcel (`z = -0.002`) on the lower z-rank while its
//! wall-normal gas sample `pos_ref = p.pos + z_ref n̂` (`z = +0.002`) lies on the
//! upper z-rank:
//!
//! ```bash
//! cargo test --release -p sph_cfd --features mpi-routing --test mpi_shields_sink --no-run
//! mpirun -np 1 <test-bin> --nocapture
//! mpirun -np 2 <test-bin> --nocapture
//! mpirun -np 4 <test-bin> --nocapture
//! mpirun -np 8 <test-bin> --nocapture
//! ```

#[cfg(feature = "mpi-routing")]
#[test]
fn mpi_postflux_shields_sink_conserves_momentum_and_reports_invariance_hash() {
    use std::any::TypeId;

    use cfd_boundary::{BoundaryRegistry, Periodic, SlipWall};
    use cfd_eos::{Eos, IdealGas};
    use cfd_riemann::Hllc;
    use cfd_solver::{
        CfdStatePlugin, IdealGasPlugin, IntegratorPlugin, SolverConfig, SolverPlugin,
    };
    use cfd_state::{CfdState, PrimVar};
    use field_core::{
        BoundarySide, CommPlugin, FieldRegistry, FieldRegistryPlugin, FvMesh, HaloPeriodicity,
        StructuredMesh, UniformMesh, UniformMeshConfig, UniformMeshPlugin, Vec3,
    };
    use grass_app::prelude::*;
    use sph_cfd::volfrac::{
        deposit_solid_fraction_mpi, BoundaryWrap, CommHandle, DepositionKernel, GlobalUniformGrid,
        GranularDragConfig, GranularDragLaw, GranularDragPlugin, IntrinsicLimiter,
        MpiCouplingBuffers, PeriPoint, PeriPointSet, PorosityConfig, PorosityField, PorosityPlugin,
        SubgridShieldsConfig, SubgridShieldsSinkField, SubgridShieldsSinkPlugin,
        VolumeAveragedBoundaryPlugin, VolumeAveragedMusclPlugin,
    };

    let comm = CommHandle::new();

    // Run discrete detachment (xi = 1.0), continuous partial-porosity erosion
    // (xi = 0.25 < 1.0), and decoupled pinned-detach mixed-layer erosion
    // (top layer pinned xi = 1.0 with zero intact volume, second layer xi = 0.25)
    // through the full MPI PostFlux RK3 sink path to verify Newton's 3rd law and
    // multi-rank invariance in all three regimes.
    for (label, partial_porosity_erosion, decouple_pinned_detach_sink, init_xi, mixed_layers) in [
        ("discrete_xi1", false, false, 1.0_f64, false),
        ("partial_xi025", true, false, 0.25_f64, false),
        ("partial_decoupled_mixed", true, true, 0.25_f64, true),
    ] {
        let cfg_mesh = UniformMeshConfig {
            nx: 8,
            ny: 8,
            nz: 12,
            ng: 2,
            bounds_lo: [0.0, 0.0, -0.024],
            bounds_hi: [0.032, 0.032, 0.024],
            ..Default::default()
        };
        let global = GlobalUniformGrid::from_mesh_config(&cfg_mesh);
        let pcfg = PorosityConfig {
            kernel: DepositionKernel::Trilinear,
            wrap: BoundaryWrap {
                periodic: [true, true, false],
            },
            eps_min: 0.25,
        };

        let mut bcs = BoundaryRegistry::default();
        bcs.set(BoundarySide::XLo, Periodic);
        bcs.set(BoundarySide::XHi, Periodic);
        bcs.set(BoundarySide::YLo, Periodic);
        bcs.set(BoundarySide::YHi, Periodic);
        bcs.set(BoundarySide::ZLo, SlipWall);
        bcs.set(BoundarySide::ZHi, SlipWall);

        let init_gas = |_x: Vec3| {
            let eos = IdealGas::air();
            eos.prim_to_cons(&PrimVar::new(1.205, 15.0, 0.0, 0.0, 101_325.0, 293.0))
        };

        let shields_cfg = SubgridShieldsConfig {
            apply_cfd_reaction: true,
            partial_porosity_erosion,
            decouple_pinned_detach_sink,
            ..SubgridShieldsConfig::default()
        };

        let mut app = App::new();
        app.add_plugins(CommPlugin)
            .add_plugins(FieldRegistryPlugin)
            .add_plugins(UniformMeshPlugin::new(cfg_mesh).with_halo_periodicity(HaloPeriodicity {
                axes: [true, true, false],
            }))
            .add_plugins(CfdStatePlugin::new(init_gas))
            .add_plugins(IdealGasPlugin)
            .add_plugins(PorosityPlugin::pure_gas())
            .add_plugins(VolumeAveragedBoundaryPlugin::<UniformMesh>::new(bcs))
            .add_plugins(IntegratorPlugin::rk3())
            .add_plugins(VolumeAveragedMusclPlugin::<UniformMesh>::new(
                Hllc,
                IntrinsicLimiter::Minmod,
            ))
            .add_plugins(GranularDragPlugin::uniform(
                GranularDragConfig::default(),
                GranularDragLaw::Zero,
            ))
            .add_plugins(SubgridShieldsSinkPlugin::new(shields_cfg))
            .add_plugins(SolverPlugin::<UniformMesh>::new(SolverConfig {
                cfl: 0.4,
                fixed_dt: Some(5e-6),
                viscous: false,
            }));

        app.add_resource(pcfg);
        app.add_resource(PeriPointSet::default());
        app.prepare();

        // Partition the exact 384-parcel bed deterministically by owning local mesh cell range.
        let local_points: Vec<PeriPoint> = {
            let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
            let offset = global.local_offset(&mesh);
            let ldims = mesh.dims();
            let sp = 0.004;
            let v_solid = 0.60 * sp * sp * sp;
            let mut pts = Vec::new();
            let mut id = 1u64;
            for iz in 0..6 {
                let z = -0.022 + (iz as f64) * sp;
                for iy in 0..8 {
                    let y = 0.002 + (iy as f64) * sp;
                    for ix in 0..8 {
                        let x = 0.002 + (ix as f64) * sp;
                        if ix >= offset[0]
                            && ix < offset[0] + ldims[0]
                            && iy >= offset[1]
                            && iy < offset[1] + ldims[1]
                            && iz >= offset[2]
                            && iz < offset[2] + ldims[2]
                        {
                            pts.push(PeriPoint {
                                id,
                                pos: [x, y, z],
                                vel: [0.0; 3],
                                volume: v_solid,
                            });
                        }
                        id += 1;
                    }
                }
            }
            pts
        };

        let global_n = comm.all_reduce_sum(local_points.len() as f64).round() as usize;
        assert_eq!(global_n, 384, "{label}: global parcel count must be 384");

        let local_progress: Vec<f64> = if mixed_layers {
            local_points
                .iter()
                .map(|p| {
                    if p.pos[2] > -0.004 {
                        1.0
                    } else if p.pos[2] > -0.008 {
                        init_xi
                    } else {
                        0.0
                    }
                })
                .collect()
        } else {
            vec![init_xi; local_points.len()]
        };

        // Pre-deposit porosity via MPI (using intact volume when mixed_layers is true)
        // and scale U_eps = eps * U_intr identically across ranks.
        let deposit_pts: Vec<PeriPoint> = if mixed_layers {
            local_points
                .iter()
                .zip(local_progress.iter())
                .map(|(p, &xi)| PeriPoint {
                    volume: p.volume * (1.0 - xi).clamp(0.0, 1.0),
                    ..*p
                })
                .collect()
        } else {
            local_points.clone()
        };
        {
            let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
            let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
            let mut por = reg.expect_mut::<PorosityField>("PorosityField");
            if let Some(backend) = comm.try_backend() {
                let mut init_bufs = MpiCouplingBuffers::default();
                let _ = deposit_solid_fraction_mpi(
                    &mesh,
                    &global,
                    &deposit_pts,
                    &mut por,
                    pcfg,
                    backend,
                    &mut init_bufs,
                );
            } else {
                let _ = sph_cfd::volfrac::deposit_solid_fraction(&mesh, &deposit_pts, &mut por, pcfg);
            }
            let mut state = reg.expect_mut::<CfdState>("CfdState");
            for c in 0..mesh.n_cells_total() {
                state.u[c] = state.u[c] * por.eps[c];
            }
        }
        {
            let pts_cell = app.get_mut_resource(TypeId::of::<PeriPointSet>()).unwrap();
            pts_cell
                .borrow_mut()
                .downcast_mut::<PeriPointSet>()
                .unwrap()
                .points = local_points.clone();
        }
        {
            let bufs_cell = app
                .get_mut_resource(TypeId::of::<MpiCouplingBuffers>())
                .unwrap();
            bufs_cell
                .borrow_mut()
                .downcast_mut::<MpiCouplingBuffers>()
                .unwrap()
                .set_global_grid(global.clone());
        }
        {
            let sink_cell = app
                .get_mut_resource(TypeId::of::<SubgridShieldsSinkField>())
                .unwrap();
            sink_cell
                .borrow_mut()
                .downcast_mut::<SubgridShieldsSinkField>()
                .unwrap()
                .progress = local_progress.clone();
        }

        // Advance 5 full TVD-RK3 steps (15 RK stages).
        for _ in 0..5 {
            app.run();
        }

        let (local_p, diag, local_step_f) = {
            let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
            let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
            let state = reg.expect::<CfdState>("CfdState");
            let mut p = [0.0f64; 3];
            for (c, u) in state.u.iter().enumerate().take(mesh.n_cells_total()) {
                if mesh.is_local_cell(c) {
                    let v = mesh.cell_volume(c);
                    p[0] += v * u.rho_u;
                    p[1] += v * u.rho_v;
                    p[2] += v * u.rho_w;
                }
            }
            let sink = app.get_resource_ref::<SubgridShieldsSinkField>().unwrap();
            let mut sf = [0.0f64; 3];
            for f in &sink.step_forces {
                sf[0] += f[0];
                sf[1] += f[1];
                sf[2] += f[2];
            }
            (p, sink.last_diag, sf)
        };

        let global_p = comm.all_reduce_vec3(local_p);
        let global_step_f = comm.all_reduce_vec3(local_step_f);

        assert!(diag.n_eroding > 0, "{label}: surface parcels must erode");
        if partial_porosity_erosion && (init_xi < 1.0 || decouple_pinned_detach_sink) {
            assert_eq!(diag.n_detaching, 0, "{label}: no parcel detaches below xi=1 or when decoupled");
        } else {
            assert!(diag.n_detaching > 0, "{label}: surface parcels must detach");
        }
        if mixed_layers && decouple_pinned_detach_sink {
            let sink = app.get_resource_ref::<SubgridShieldsSinkField>().unwrap();
            for (k, p) in local_points.iter().enumerate() {
                if p.pos[2] > -0.004 {
                    assert_eq!(
                        sink.step_forces[k], [0.0; 3],
                        "{label}: pinned top-layer parcel must have zero MPI step_forces"
                    );
                }
            }
        }
        assert!(
            diag.total_sph_force[0] > 0.0 && diag.total_cfd_sink[0] < 0.0,
            "{label}: two-way Shields reaction must be active: sph={:?} sink={:?}",
            diag.total_sph_force,
            diag.total_cfd_sink
        );
        for d in 0..3 {
            let err = (diag.total_cfd_sink[d] + diag.total_sph_force[d]).abs();
            let scale = diag.total_sph_force[d].abs().max(1e-12);
            assert!(
                err / scale < 1e-13,
                "{label}: MPI Newton-3rd mismatch dim {d}: sink={:.6e} sph={:.6e} err={:.3e}",
                diag.total_cfd_sink[d],
                diag.total_sph_force[d],
                err
            );
        }

        if comm.is_root() {
            println!(
                "MPI_SHIELDS_SINK,case={},np={},ero={},det={},px={:.15e},py={:.15e},pz={:.15e},fx={:.15e},fy={:.15e},fz={:.15e},sfx={:.15e},sfy={:.15e},sfz={:.15e}",
                label,
                comm.size(),
                diag.n_eroding,
                diag.n_detaching,
                global_p[0],
                global_p[1],
                global_p[2],
                diag.total_sph_force[0],
                diag.total_sph_force[1],
                diag.total_sph_force[2],
                global_step_f[0],
                global_step_f[1],
                global_step_f[2],
            );
        }
    }
    comm.finalize();
}
