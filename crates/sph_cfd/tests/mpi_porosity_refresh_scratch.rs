#![cfg(feature = "mpi-routing")]
//! Multi-rank (1/2/4-rank) OpenMPI bit-exact parity test comparing the
//! reusable [`PorosityRefreshScratch`] overloads against the allocating
//! entrypoints (`refresh_porosity_preserve_intrinsic_partial_erosion[_in]` and
//! `refresh_porosity_preserve_intrinsic[_in]`).
//!
//! Run on 1, 2, and 4 ranks:
//!
//! ```bash
//! cargo test --release -p sph_cfd --features mpi-routing --test mpi_porosity_refresh_scratch --no-run
//! mpirun -np 1 <test-bin> --nocapture
//! mpirun -np 2 <test-bin> --nocapture
//! mpirun -np 4 <test-bin> --nocapture
//! ```

use std::any::TypeId;

use cfd_state::{CfdState, ConsVar, SolidMask};
use cfd_turbulence::SstState;
use field_core::{
    CommPlugin, FieldData, FieldRegistry, FieldRegistryPlugin, FvMesh, HaloPeriodicity,
    StructuredMesh, UniformMesh, UniformMeshConfig, UniformMeshPlugin,
};
use grass_app::prelude::*;
use grass_multi::{MultiAppExt, SubApps};
use sph_cfd::volfrac::{
    refresh_porosity_preserve_intrinsic_in, refresh_porosity_preserve_intrinsic_partial_erosion,
    refresh_porosity_preserve_intrinsic_partial_erosion_with_scratch,
    refresh_porosity_preserve_intrinsic_with_scratch_in, BoundaryWrap, CommHandle,
    DepositionKernel, GlobalUniformGrid, MpiCouplingBuffers, PeriPoint, PeriPointSet,
    PorosityConfig, PorosityField, PorosityPlugin, PorosityRefreshScratch, SubgridShieldsSinkField,
};

fn build_mpi_parent(
    cfd_name: &str,
    cfg_mesh: &UniformMeshConfig,
    global: &GlobalUniformGrid,
) -> App {
    let mut cfd_app = App::new();
    cfd_app
        .add_plugins(CommPlugin)
        .add_plugins(FieldRegistryPlugin)
        .add_plugins(
            UniformMeshPlugin::new(cfg_mesh.clone()).with_halo_periodicity(HaloPeriodicity {
                axes: [true, true, false],
            }),
        )
        .add_plugins(PorosityPlugin::pure_gas());
    cfd_app.add_resource(PeriPointSet::default());
    cfd_app.add_resource(SubgridShieldsSinkField::default());
    let mut mpi_bufs = MpiCouplingBuffers::default();
    mpi_bufs.set_global_grid(global.clone());
    cfd_app.add_resource(mpi_bufs);
    cfd_app.prepare();

    // Initialize deterministic global-index-keyed PorosityField, CfdState,
    // SstState, and SolidMask so every rank's cells have reproducible values
    // independent of rank count.
    let (u, sst, mask) = {
        let mesh = cfd_app.get_resource_ref::<UniformMesh>().unwrap();
        let reg = cfd_app.get_resource_ref::<FieldRegistry>().unwrap();
        let offset = global.local_offset(&mesh);
        let ldims = mesh.dims();
        let ng = mesh.n_ghost();
        let n_tot = mesh.n_cells_total();

        let mut por = reg.expect_mut::<PorosityField>("PorosityField");
        por.reset_pure_gas(n_tot);

        let mut u = vec![ConsVar::ZERO; n_tot];
        let mut sst = SstState::default();
        sst.resize(n_tot);
        let mut mask = SolidMask {
            solid: vec![false; n_tot],
        };

        for lk in 0..ldims[2] {
            let gk = offset[2] + lk;
            for lj in 0..ldims[1] {
                let gj = offset[1] + lj;
                for li in 0..ldims[0] {
                    let gi = offset[0] + li;
                    let c = mesh.idx_raw(li + ng, lj + ng, lk + ng);
                    let gidx = gi + global.dims[0] * (gj + global.dims[1] * gk);
                    let eps = 0.62 + 0.30 * ((gidx % 9) as f64 / 8.0);
                    por.eps[c] = eps;
                    por.phi[c] = 1.0 - eps;

                    let rho_i = 1.18 + 0.04 * (gidx % 5) as f64;
                    let ux = 3.5 + 0.3 * (gidx % 4) as f64;
                    let uy = -0.6 + 0.25 * (gidx % 3) as f64;
                    let uz = 0.9 - 0.2 * (gidx % 6) as f64;
                    let e_tot = 2.55e5 + 750.0 * (gidx % 7) as f64;
                    u[c] = ConsVar {
                        rho: rho_i,
                        rho_u: rho_i * ux,
                        rho_v: rho_i * uy,
                        rho_w: rho_i * uz,
                        rho_e: e_tot,
                    } * eps;

                    sst.q[c].rho_k = eps * (0.15 + 0.02 * (gidx % 5) as f64);
                    sst.q[c].rho_omega = eps * (1400.0 + 35.0 * (gidx % 8) as f64);

                    if gk >= 6 && (2..4).contains(&gi) && (2..4).contains(&gj) {
                        mask.solid[c] = true;
                    }
                }
            }
        }

        // Also seed ghost cells deterministically so 0..n_cells_total() stays finite.
        for c in 0..n_tot {
            if !mesh.is_local_cell(c) {
                por.eps[c] = 1.0;
                por.phi[c] = 0.0;
                u[c] = ConsVar {
                    rho: 1.2,
                    rho_u: 1.2,
                    rho_v: 0.0,
                    rho_w: 0.0,
                    rho_e: 2.5e5,
                };
                sst.q[c].rho_k = 0.1;
                sst.q[c].rho_omega = 1000.0;
            }
        }

        (u, sst, mask)
    };

    {
        let reg_cell = cfd_app
            .get_mut_resource(TypeId::of::<FieldRegistry>())
            .unwrap();
        let mut reg_b = reg_cell.borrow_mut();
        let reg = reg_b.downcast_mut::<FieldRegistry>().unwrap();
        let n_tot = u.len();
        reg.register(CfdState {
            u: u.clone(),
            u0: u,
            rhs: vec![ConsVar::ZERO; n_tot],
        });
        reg.register(sst);
        reg.register(mask);
    }

    let mut parent = App::new();
    parent.add_subapp(cfd_name, cfd_app);
    parent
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
            if r == 0 && base > 2 {
                base - 2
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

fn global_parcel_cloud(count: usize, shift_x: f64, shift_y: f64, shift_z: f64) -> Vec<PeriPoint> {
    let mut pts = Vec::with_capacity(count);
    for k in 0..count {
        let ix = k % 4;
        let iy = (k / 4) % 4;
        let iz = k / 16;
        pts.push(PeriPoint {
            id: (k + 1) as u64,
            pos: [
                (0.002 + 0.0079 * ix as f64 + 0.0011 * iy as f64 + shift_x).rem_euclid(0.032),
                (0.002 + 0.0077 * iy as f64 + 0.0009 * iz as f64 + shift_y).rem_euclid(0.032),
                (0.002 + 0.0045 * iz as f64 + 0.0007 * ix as f64 + shift_z).clamp(0.001, 0.022),
            ],
            vel: [
                0.25 * ix as f64 - 0.1,
                -0.15 * iy as f64 + 0.05,
                0.08 * iz as f64,
            ],
            volume: 2.0e-8 * (1.0 + 0.07 * (k % 5) as f64),
        });
    }
    pts
}

fn set_local_points_and_progress(
    parent: &App,
    cfd_name: &str,
    points: &[PeriPoint],
    progress: &[f64],
) {
    let subs = parent.get_resource_ref::<SubApps>().unwrap();
    let cfd = subs.find(cfd_name).unwrap();
    {
        let pts_c = cfd.resource_cell(TypeId::of::<PeriPointSet>()).unwrap();
        pts_c
            .borrow_mut()
            .downcast_mut::<PeriPointSet>()
            .unwrap()
            .points = points.to_vec();
    }
    {
        let sink_c = cfd
            .resource_cell(TypeId::of::<SubgridShieldsSinkField>())
            .unwrap();
        sink_c
            .borrow_mut()
            .downcast_mut::<SubgridShieldsSinkField>()
            .unwrap()
            .progress = progress.to_vec();
    }
}

fn assert_local_state_bit_exact(a: &App, b: &App, cfd_name: &str, label: &str) {
    let subs_a = a.get_resource_ref::<SubApps>().unwrap();
    let subs_b = b.get_resource_ref::<SubApps>().unwrap();
    let cfd_a = subs_a.find(cfd_name).unwrap();
    let cfd_b = subs_b.find(cfd_name).unwrap();
    let reg_a_c = cfd_a
        .resource_cell(TypeId::of::<FieldRegistry>())
        .unwrap()
        .borrow();
    let reg_b_c = cfd_b
        .resource_cell(TypeId::of::<FieldRegistry>())
        .unwrap()
        .borrow();
    let reg_a = reg_a_c.downcast_ref::<FieldRegistry>().unwrap();
    let reg_b = reg_b_c.downcast_ref::<FieldRegistry>().unwrap();

    let por_a = reg_a.expect::<PorosityField>("PorosityField");
    let por_b = reg_b.expect::<PorosityField>("PorosityField");
    assert_eq!(por_a.eps.len(), por_b.eps.len());
    for c in 0..por_a.eps.len() {
        assert_eq!(
            por_a.eps[c].to_bits(),
            por_b.eps[c].to_bits(),
            "{label}: eps mismatch at cell {c}"
        );
        assert_eq!(
            por_a.phi[c].to_bits(),
            por_b.phi[c].to_bits(),
            "{label}: phi mismatch at cell {c}"
        );
    }

    let st_a = reg_a.expect::<CfdState>("CfdState");
    let st_b = reg_b.expect::<CfdState>("CfdState");
    for c in 0..st_a.u.len() {
        assert_eq!(
            st_a.u[c].rho.to_bits(),
            st_b.u[c].rho.to_bits(),
            "{label}: rho@{c}"
        );
        assert_eq!(
            st_a.u[c].rho_u.to_bits(),
            st_b.u[c].rho_u.to_bits(),
            "{label}: rho_u@{c}"
        );
        assert_eq!(
            st_a.u[c].rho_v.to_bits(),
            st_b.u[c].rho_v.to_bits(),
            "{label}: rho_v@{c}"
        );
        assert_eq!(
            st_a.u[c].rho_w.to_bits(),
            st_b.u[c].rho_w.to_bits(),
            "{label}: rho_w@{c}"
        );
        assert_eq!(
            st_a.u[c].rho_e.to_bits(),
            st_b.u[c].rho_e.to_bits(),
            "{label}: rho_e@{c}"
        );
    }

    let sst_a = reg_a.expect::<SstState>("SstState");
    let sst_b = reg_b.expect::<SstState>("SstState");
    for c in 0..sst_a.q.len() {
        assert_eq!(
            sst_a.q[c].rho_k.to_bits(),
            sst_b.q[c].rho_k.to_bits(),
            "{label}: rho_k@{c}"
        );
        assert_eq!(
            sst_a.q[c].rho_omega.to_bits(),
            sst_b.q[c].rho_omega.to_bits(),
            "{label}: rho_omega@{c}"
        );
    }
}

#[test]
fn mpi_porosity_refresh_scratch_matches_allocating_bit_exact() {
    let comm = CommHandle::new();
    let rank = comm.rank() as usize;
    let size = comm.size() as usize;

    let cfg_mesh = UniformMeshConfig {
        nx: 8,
        ny: 8,
        nz: 8,
        ng: 2,
        bounds_lo: [0.0, 0.0, 0.0],
        bounds_hi: [0.032, 0.032, 0.032],
        ..Default::default()
    };
    let global = GlobalUniformGrid::from_mesh_config(&cfg_mesh);

    for (klabel, kernel) in [
        ("trilinear", DepositionKernel::Trilinear),
        ("quad_bspline", DepositionKernel::QuadraticBSpline),
    ] {
        let pcfg = PorosityConfig {
            kernel,
            wrap: BoundaryWrap {
                periodic: [true, true, false],
            },
            eps_min: 0.25,
        };

        let app_alloc = build_mpi_parent("cfd", &cfg_mesh, &global);
        let app_scratch = build_mpi_parent("cfd", &cfg_mesh, &global);

        // Pre-seed scratch with stale data to verify clean overwrite on every rank.
        let mut scratch = PorosityRefreshScratch {
            eps_old: vec![-7.0, 123.4, 0.01],
            scaled_pts: vec![PeriPoint {
                id: 77777,
                pos: [0.015, 0.015, 0.015],
                vel: [0.0; 3],
                volume: 1.0,
            }],
        };

        let mut cap_eps = 0usize;
        let mut ptr_eps = std::ptr::null::<f64>();
        let mut cap_pts = 0usize;
        let mut ptr_pts = std::ptr::null::<PeriPoint>();

        // 4 coupling steps with moving parcels, varying partial-erosion progress,
        // and shrinking/re-growing parcel counts across ranks.
        let step_specs: [(usize, f64, f64, f64, f64); 4] = [
            (64, 0.0, 0.0, 0.0, 0.0),
            (64, 0.0021, -0.0014, 0.0008, 0.2),
            (40, 0.0043, 0.0019, 0.0015, 0.5),
            (56, -0.0012, 0.0033, 0.0022, 0.85),
        ];

        for (step, &(n_global, sx, sy, sz, xi_bias)) in step_specs.iter().enumerate() {
            let all_pts = global_parcel_cloud(n_global, sx, sy, sz);
            let my_range = uneven_range(all_pts.len(), rank, size);
            let local_pts = &all_pts[my_range.clone()];
            // Intentionally truncate progress by 1 on step 0 to test default xi=0 fallback.
            let prog_len = if step == 0 && !local_pts.is_empty() {
                local_pts.len() - 1
            } else {
                local_pts.len()
            };
            let local_prog: Vec<f64> = (0..prog_len)
                .map(|j| {
                    let g = my_range.start + j;
                    let raw = xi_bias + 0.15 * ((g % 7) as f64 - 1.0) * 0.25;
                    // Include slight negative and >1 values on step 0/3 to exercise clamping.
                    raw
                })
                .collect();

            set_local_points_and_progress(&app_alloc, "cfd", local_pts, &local_prog);
            set_local_points_and_progress(&app_scratch, "cfd", local_pts, &local_prog);

            refresh_porosity_preserve_intrinsic_partial_erosion(&app_alloc, pcfg);
            refresh_porosity_preserve_intrinsic_partial_erosion_with_scratch(
                &app_scratch,
                pcfg,
                &mut scratch,
            );

            let label = format!("{klabel}_partial_step{step}_np{size}_r{rank}");
            assert_local_state_bit_exact(&app_alloc, &app_scratch, "cfd", &label);

            if step == 0 {
                cap_eps = scratch.eps_old.capacity();
                ptr_eps = scratch.eps_old.as_ptr();
                cap_pts = scratch.scaled_pts.capacity();
                ptr_pts = scratch.scaled_pts.as_ptr();
                assert!(cap_eps > 0);
            } else {
                // Step 0 has the maximum global/local point count (64), so subsequent
                // steps must not reallocate either scratch buffer.
                assert_eq!(scratch.eps_old.capacity(), cap_eps, "{label}: eps_old realloc");
                assert_eq!(scratch.eps_old.as_ptr(), ptr_eps, "{label}: eps_old ptr moved");
                assert_eq!(scratch.scaled_pts.capacity(), cap_pts, "{label}: scaled_pts realloc");
                assert_eq!(scratch.scaled_pts.as_ptr(), ptr_pts, "{label}: scaled_pts ptr moved");
            }
        }

        // Also verify the non-partial-erosion `_in` scratch overload under MPI.
        refresh_porosity_preserve_intrinsic_in(&app_alloc, "cfd", pcfg);
        refresh_porosity_preserve_intrinsic_with_scratch_in(&app_scratch, "cfd", pcfg, &mut scratch);
        let std_label = format!("{klabel}_standard_np{size}_r{rank}");
        assert_local_state_bit_exact(&app_alloc, &app_scratch, "cfd", &std_label);
        assert_eq!(scratch.eps_old.capacity(), cap_eps);
        assert_eq!(scratch.eps_old.as_ptr(), ptr_eps);

        // Compute global reduced solid volume and gas mass on app_scratch so multi-rank
        // runs can also be cross-checked across np = 1, 2, 4.
        let (local_solid_vol, local_gas_mass, local_sst_k) = {
            let subs = app_scratch.get_resource_ref::<SubApps>().unwrap();
            let cfd = subs.find("cfd").unwrap();
            let mesh_c = cfd.resource_cell(TypeId::of::<UniformMesh>()).unwrap().borrow();
            let reg_c = cfd.resource_cell(TypeId::of::<FieldRegistry>()).unwrap().borrow();
            let mesh = mesh_c.downcast_ref::<UniformMesh>().unwrap();
            let reg = reg_c.downcast_ref::<FieldRegistry>().unwrap();
            let por = reg.expect::<PorosityField>("PorosityField");
            let state = reg.expect::<CfdState>("CfdState");
            let sst = reg.expect::<SstState>("SstState");
            let mut sv = 0.0;
            let mut gm = 0.0;
            let mut sk = 0.0;
            for c in 0..mesh.n_cells_total() {
                if mesh.is_local_cell(c) {
                    let v = mesh.cell_volume(c);
                    sv += v * por.phi[c];
                    gm += v * state.u[c].rho;
                    sk += v * sst.q[c].rho_k;
                }
            }
            (sv, gm, sk)
        };

        let global_sv = comm.all_reduce_sum(local_solid_vol);
        let global_gm = comm.all_reduce_sum(local_gas_mass);
        let global_sk = comm.all_reduce_sum(local_sst_k);

        assert!(global_sv > 0.0, "{klabel}: expected positive deposited solid volume");
        assert!(global_gm > 0.0, "{klabel}: expected positive gas mass");
        if comm.is_root() {
            println!(
                "MPI_POROSITY_REFRESH_SCRATCH,kernel={klabel},np={size},solid_vol={global_sv:.15e},gas_mass={global_gm:.15e},sst_k={global_sk:.15e}"
            );
        }
    }

    comm.finalize();
}
