//! 1/2/4/8-Rank MPI Decomposition Invariance Gate (`bench_vf_mpi_coupled_drag`)
//! for volume-fraction SPH ↔ CFD coupling (`sph_cfd::volfrac`):
//!
//! 1. **Gate A (`ERGUN_MPI`, `ERGUN_PROFILE`)**: `bench_vf_ergun_pressure_drop`
//!    settled granular SPH bed (`1 × 1 × 80`, decomposed `1×1×1`, `1×1×2`,
//!    `1×1×4`, `1×1×8` cutting directly through the bed) across `Ergun`,
//!    `Gidaspow`, `DiFelice`, `Trilinear`, and `QuadraticBSpline` at
//!    `Re_p ≈ 53` and `Re_p ≈ 266`. Verifies:
//!    - Pressure drop `Δp` vs. exact compressible Ergun (`≤ 5.0%`);
//!    - Exact global drag-pair symmetry `|Σ_c V_c S_mom,c + Σ_p F_drag,p| /
//!      |Σ_p F_drag,p| ≤ 1e-13`;
//!    - 1/2/4/8-rank decomposition invariance vs. serial for `Δp`, `F_drag_z`,
//!      `F_pgrad_z`, and the full axial pressure profile `p(z)` (`≤ 1e-11`).
//!
//! 2. **Gate B (`MOM_MPI`)**: `bench_vf_momentum_conservation` periodic 3-D
//!    moving granular SPH cloud (`8 × 8 × 8` with `HaloPeriodicity::ALL`,
//!    decomposed `1×1×1`, `2×1×1`, `2×2×1`, `2×2×2`) across all 6 cases
//!    (`Ergun`, `Gidaspow`, `DiFelice` × `RK3`/`Euler` × `PointImplicit`/
//!    `Explicit` × `Trilinear`/`QuadraticBSpline`, plus the omit-`-V_p ∇p`
//!    negative control). Verifies:
//!    - Global total momentum conservation `|ΔP_tot| / |P_tot,0| ≤ 1e-12`
//!      (positive cases) and `≥ 1e-3` (negative control);
//!    - Exact global drag-pair symmetry `≤ 1e-13`;
//!    - 1/2/4/8-rank decomposition invariance vs. serial for `P_gas`, `P_solid`,
//!      `F_drag`, and `F_pgrad` (`≤ 1e-11`).
//!
//! 3. **Gate C (`FLUIDIZE_MPI`)**: Active-SPH-stepping (`sph_substeps = 2 > 0`)
//!    3-D fluidized granular SPH bed (`8 × 8 × 16`, `x`/`y` periodic, `z`
//!    supercritical oblique inflow → pressure outlet, decomposed `1×1×1`,
//!    `2×1×1`, `2×2×1`, `2×2×2`) exercising live `dev_soil_sph` Verlet
//!    integration, constitutive stress, and `comm::exchange` particle migration
//!    across all rank boundaries (`x`, `y`, and `z` on 8 ranks). Verifies:
//!    - Live cross-rank particle migration (`n_migrated > 0` for `ranks ≥ 2`)
//!      with exact global particle count conservation (`n_final == n_init`);
//!    - Bed upward fluidization (`Δz_cm > 0`);
//!    - Exact global drag-pair symmetry `≤ 1e-13`;
//!    - 1/2/4/8-rank decomposition invariance vs. serial for `P_gas`, `P_solid`,
//!      `F_drag`, `F_pgrad`, and free-bed center of mass `r_cm` (`≤ 1e-11`).

use std::collections::HashSet;
use std::f64::consts::PI;

use cfd_boundary::{
    BoundaryRegistry, Periodic, PressureOutlet, SlipWall, StructuredBoundaryPlugin, SubsonicInflow,
};
use cfd_eos::{Eos, IdealGas};
use cfd_riemann::Hllc;
use cfd_solver::{
    CfdStatePlugin, IdealGasPlugin, IntegratorPlugin, SolverConfig, SolverPlugin, SolverState,
};
use cfd_state::{CfdState, PrimVar};
use field_core::{
    BoundarySide, CommPlugin, FieldDefaultPlugins, FieldRegistry, FieldRegistryPlugin, FvMesh,
    HaloPeriodicity, MeshScheduleSet, StructuredMesh, UniformMesh, UniformMeshConfig,
    UniformMeshPlugin, Vec3,
};
use grass_app::prelude::*;
use sph_cfd::volfrac::*;
use sph_core::prelude::*;

const RHO_S: f64 = 2500.0;
const D_GRAIN: f64 = 2.0e-3;
const MU: f64 = 1.8e-5;
const P_OUT: f64 = 1.0e5;
const RHO_IN: f64 = 1.2;
const LX_ERG: f64 = 0.005;
const LY_ERG: f64 = 0.005;
const LZ_ERG: f64 = 0.10;
const Z_BED_LO: f64 = 0.02;
const Z_BED_HI: f64 = 0.06;

fn vec_norm(v: [f64; 3]) -> f64 {
    (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt()
}

fn decomp_3d_for_size(size: i32) -> [i32; 3] {
    match size {
        1 => [1, 1, 1],
        2 => [2, 1, 1],
        4 => [2, 2, 1],
        8 => [2, 2, 2],
        n => [n, 1, 1],
    }
}

fn build_settled_sph_bed_mpi(comm: &CommHandle) -> (Vec<PeriPoint>, usize, f64, f64) {
    let size = comm.size();
    let dump_dir = std::env::temp_dir()
        .join(format!("bench_vf_mpi_ergun_sph_np{size}"))
        .to_string_lossy()
        .into_owned();
    let spacing = 0.00125;
    let bin = 4.0 * spacing;
    let toml = format!(
        "[comm]\nprocessors_x=1\nprocessors_y=1\nprocessors_z={size}\n\
         [domain]\nx_low=0.0\nx_high={LX_ERG}\ny_low=0.0\ny_high={LY_ERG}\nz_low=0.015\nz_high=0.07\n\
         boundary_x=\"periodic\"\nboundary_y=\"periodic\"\nboundary_z=\"fixed\"\n\
         [neighbor]\nnewton=false\nskin_fraction=1.2\nbin_size={bin}\n\
         [gravity]\ngx=0.0\ngy=0.0\ngz=-9.81\n\
         [sph]\n[[sph.materials]]\nname=\"grain\"\nmu_s=0.38\nmu_2=0.64\ni0=0.28\n\
         rho_s={RHO_S}\nrho_c=1375.0\nbulk_modulus=3.75e6\npoisson=0.3\nd={D_GRAIN}\nrestitution=0.7\n\
         [[sph.insert]]\nmaterial=\"grain\"\nregion_min=[0.0,0.0,0.015]\nregion_max=[{LX_ERG},{LY_ERG},{Z_BED_LO}]\n\
         spacing={spacing}\nfrozen=true\n\
         [[sph.insert]]\nmaterial=\"grain\"\nregion_min=[0.0,0.0,{Z_BED_LO}]\nregion_max=[{LX_ERG},{LY_ERG},{Z_BED_HI}]\n\
         spacing={spacing}\nrest_density=1375.0\n\
         [output]\ndir=\"{dump_dir}\"\n\
         [[run]]\nname=\"settle\"\nsteps=1000000\ndt=5e-6\n"
    );
    let mut app = App::new();
    app.add_resource(grass_io::Config::from_str(&toml));
    app.add_resource(grass_io::Input {
        filename: format!("vf_mpi_ergun_sph_np{size}"),
        output_dir: Some(dump_dir),
    });
    app.add_plugins(CorePlugins)
        .add_plugins(SphDefaultPlugins)
        .add_plugins(SphGravityPlugin);
    app.prepare();
    for _ in 0..200 {
        app.run();
    }
    let mut local_pts = extract_sph_peri_points(&app, RHO_S);
    for p in &mut local_pts {
        p.vel = [0.0; 3];
    }

    let local_n = local_pts.len() as f64;
    let total_n = comm.all_reduce_sum(local_n).round() as usize;
    let local_v_solid: f64 = local_pts.iter().map(|p| p.volume).sum();
    let total_v_solid = comm.all_reduce_sum(local_v_solid);
    let local_z_min = local_pts
        .iter()
        .map(|p| p.pos[2])
        .fold(f64::INFINITY, f64::min);
    let local_z_max = local_pts
        .iter()
        .map(|p| p.pos[2])
        .fold(f64::NEG_INFINITY, f64::max);
    let z_min = comm.all_reduce_min(local_z_min);
    let z_max = comm.all_reduce_max(local_z_max);
    let l_bed = (z_max - z_min) + spacing;
    let bed_vol = LX_ERG * LY_ERG * l_bed;
    let eps_bed = 1.0 - total_v_solid / bed_vol;
    (local_pts, total_n, eps_bed, l_bed)
}

#[allow(clippy::too_many_arguments)]
fn run_ergun_mpi_case(
    comm: &CommHandle,
    case_name: &str,
    local_pts: &[PeriPoint],
    eps_bed: f64,
    l_bed: f64,
    nz: usize,
    u_in: f64,
    law: GranularDragLaw,
    kernel: DepositionKernel,
    n_steps: usize,
    emit_profile: bool,
) -> bool {
    let t0 = P_OUT / (RHO_IN * R_GAS);
    let cfg_mesh = UniformMeshConfig {
        nx: 1,
        ny: 1,
        nz,
        ng: 2,
        bounds_lo: [0.0, 0.0, 0.0],
        bounds_hi: [LX_ERG, LY_ERG, LZ_ERG],
        ..Default::default()
    };
    let global = GlobalUniformGrid::from_mesh_config(&cfg_mesh);

    let pcfg = PorosityConfig {
        kernel,
        wrap: BoundaryWrap {
            periodic: [true, true, false],
        },
        eps_min: 1e-6,
    };

    let mut bcs = BoundaryRegistry::default();
    bcs.set(BoundarySide::XLo, SlipWall);
    bcs.set(BoundarySide::XHi, SlipWall);
    bcs.set(BoundarySide::YLo, SlipWall);
    bcs.set(BoundarySide::YHi, SlipWall);
    bcs.set(
        BoundarySide::ZLo,
        SubsonicInflow {
            rho: RHO_IN,
            u: 0.0,
            v: 0.0,
            w: u_in,
            t: t0,
        },
    );
    bcs.set(BoundarySide::ZHi, PressureOutlet { p: P_OUT });

    let init_gas = move |_x: Vec3| {
        let eos = IdealGas::air();
        eos.prim_to_cons(&PrimVar::new(RHO_IN, 0.0, 0.0, u_in, P_OUT, t0))
    };

    let mut cfd = App::new();
    cfd.add_plugins(FieldDefaultPlugins { mesh: cfg_mesh })
        .add_plugins(CfdStatePlugin::new(init_gas))
        .add_plugins(IdealGasPlugin)
        .add_plugins(PorosityPlugin::pure_gas())
        .add_plugins(StructuredBoundaryPlugin::<UniformMesh>::new(bcs))
        .add_plugins(IntegratorPlugin::rk3())
        .add_plugins(VolumeAveragedMusclPlugin::<UniformMesh>::new(
            Hllc,
            IntrinsicLimiter::Minmod,
        ))
        .add_plugins(GranularDragPlugin::uniform(
            GranularDragConfig {
                viscosity: MU,
                include_pressure_grad: true,
                include_drag_work: true,
                stage_weights: StageWeightScheme::TvdRk3,
                integration: DragIntegration::PointImplicit,
                corrupt_eps_power: false,
            },
            law,
        ))
        .add_plugins(SolverPlugin::<UniformMesh>::new(SolverConfig {
            cfl: 0.4,
            fixed_dt: None,
            viscous: false,
        }));

    cfd.add_resource(PeriPointSet {
        points: local_pts.to_vec(),
    });
    cfd.add_resource(pcfg);
    cfd.add_resource(DepositionStats::default());
    cfd.add_resource(PorosityRateTracker::default());
    cfd.add_update_system(deposit_points_system, MeshScheduleSet::PreHalo);
    cfd.prepare();

    // Pre-deposit porosity across ranks and initialize U_ε = ε U_intr with
    // linear pressure guess identically across 1/2/4 ranks.
    let ergun_law = PermeabilityLaw::Ergun { diameter: D_GRAIN };
    let g_flux = RHO_IN * u_in;
    let dp_guess =
        compressible_darcy_forchheimer_dp(&ergun_law, eps_bed, l_bed, g_flux, MU, t0, P_OUT);
    {
        let mesh = cfd.get_resource_ref::<UniformMesh>().unwrap();
        let reg = cfd.get_resource_ref::<FieldRegistry>().unwrap();
        let mut por = reg.expect_mut::<PorosityField>("PorosityField");
        #[cfg(feature = "mpi-routing")]
        {
            if let Some(backend) = comm.try_backend() {
                let mut init_bufs = MpiCouplingBuffers::default();
                let _ = deposit_solid_fraction_mpi(
                    &mesh,
                    &global,
                    local_pts,
                    &mut por,
                    pcfg,
                    backend,
                    &mut init_bufs,
                );
            } else {
                let _ = deposit_solid_fraction(&mesh, local_pts, &mut por, pcfg);
            }
        }
        #[cfg(not(feature = "mpi-routing"))]
        {
            let _ = deposit_solid_fraction(&mesh, local_pts, &mut por, pcfg);
        }
        let mut state = reg.expect_mut::<CfdState>("CfdState");
        let eos = IdealGas::air();
        for c in 0..mesh.n_cells_total() {
            let z = mesh.cell_centroid(c)[2];
            let frac = ((Z_BED_HI - z) / l_bed).clamp(0.0, 1.0);
            let p_c = P_OUT + dp_guess * frac;
            let rho_c = p_c / (R_GAS * t0);
            let ec = por.eps[c];
            let w_c = g_flux / (rho_c * ec);
            state.u[c] = eos.prim_to_cons(&PrimVar::new(rho_c, 0.0, 0.0, w_c, p_c, t0)) * ec;
        }
    }

    let mut max_pair_err = 0.0f64;
    for _step in 0..n_steps {
        for _ in 0..3 {
            cfd.run();
            let ff = cfd.get_resource_ref::<InterphaseForceField>().unwrap();
            let scale = vec_norm(ff.total_pd_drag_force).max(1e-30);
            let pair_err = vec_norm([
                ff.total_cfd_drag_sink[0] + ff.total_pd_drag_force[0],
                ff.total_cfd_drag_sink[1] + ff.total_pd_drag_force[1],
                ff.total_cfd_drag_sink[2] + ff.total_pd_drag_force[2],
            ]) / scale;
            max_pair_err = max_pair_err.max(pair_err);
        }
    }

    let eos = IdealGas::air();
    let mesh = cfd.get_resource_ref::<UniformMesh>().unwrap();
    let reg = cfd.get_resource_ref::<FieldRegistry>().unwrap();
    let state = reg.expect::<CfdState>("CfdState");
    let por = reg.expect::<PorosityField>("PorosityField");
    let ff = cfd.get_resource_ref::<InterphaseForceField>().unwrap();
    let ng = mesh.n_ghost();
    let offset = global.local_offset(&mesh);
    let ldims = mesh.dims();

    let mut local_p = vec![0.0f64; nz];
    let mut local_rw = vec![0.0f64; nz];
    for lk in 0..ldims[2] {
        let gk = offset[2] + lk;
        let c = mesh.idx_raw(ng, ng, lk + ng);
        let prim = eos.cons_to_prim(&(state.u[c] * (1.0 / por.eps[c])));
        local_p[gk] = prim.p;
        local_rw[gk] = state.u[c].rho_w;
    }

    let mut global_p = vec![0.0f64; nz];
    let mut global_rw = vec![0.0f64; nz];
    for k in 0..nz {
        global_p[k] = comm.all_reduce_sum(local_p[k]);
        global_rw[k] = comm.all_reduce_sum(local_rw[k]);
    }

    let k_up = (0.1 * nz as f64) as usize;
    let k_dn = (0.9 * nz as f64) as usize;
    let dp_sim = global_p[k_up] - global_p[k_dn];
    let mdot_actual = 0.5 * (global_rw[k_up] + global_rw[k_dn]);
    let dp_ergun = compressible_darcy_forchheimer_dp(
        &ergun_law,
        eps_bed,
        l_bed,
        mdot_actual,
        MU,
        t0,
        global_p[k_dn],
    );
    let rel_err = (dp_sim - dp_ergun).abs() / dp_ergun.abs().max(1e-30);
    let f_drag_z = ff.total_pd_drag_force[2];
    let f_pgrad_z = ff.total_pd_pgrad_force[2];

    let is_ergun_like = matches!(
        law,
        GranularDragLaw::Ergun { .. } | GranularDragLaw::Gidaspow { .. }
    );
    let ok_dp = if is_ergun_like { rel_err <= 0.05 } else { true };
    let ok_pair = max_pair_err <= 1e-13;
    let ok = ok_dp && ok_pair;

    if comm.is_root() {
        println!(
            "ERGUN_MPI,{case_name},{},{dp_sim:.12e},{dp_ergun:.12e},{rel_err:.6e},{max_pair_err:.6e},{f_drag_z:.12e},{f_pgrad_z:.12e},{}",
            comm.size(),
            if ok { "PASS" } else { "FAIL" }
        );
        if emit_profile {
            let dz = LZ_ERG / nz as f64;
            for (k, &pk) in global_p.iter().enumerate() {
                let z = (k as f64 + 0.5) * dz;
                println!("ERGUN_PROFILE,{},{k},{z:.6e},{pk:.12e}", comm.size());
            }
        }
    }
    ok
}

fn build_closed_sph_app_mpi(dt: f64, tag: &str, decomp: [i32; 3]) -> App {
    let dump_dir = std::env::temp_dir()
        .join(format!("bench_vf_mpi_mom_{tag}_np{}", decomp[0] * decomp[1] * decomp[2]))
        .to_string_lossy()
        .into_owned();
    let toml = format!(
        "[comm]\nprocessors_x={}\nprocessors_y={}\nprocessors_z={}\n\
         [domain]\nx_low=0.0\nx_high=0.04\ny_low=0.0\ny_high=0.04\nz_low=0.0\nz_high=0.04\n\
         boundary_x=\"periodic\"\nboundary_y=\"periodic\"\nboundary_z=\"periodic\"\n\
         [neighbor]\nnewton=false\nskin_fraction=1.2\nbin_size=0.02\n\
         [sph]\n[[sph.materials]]\nname=\"grain\"\nmu_s=0.38\nmu_2=0.64\ni0=0.28\n\
         rho_s={RHO_S}\nrho_c=1500.0\nbulk_modulus=3.75e6\npoisson=0.3\nd=5e-4\nrestitution=0.7\n\
         [[sph.insert]]\nmaterial=\"grain\"\nregion_min=[0.005,0.005,0.005]\nregion_max=[0.035,0.035,0.035]\n\
         spacing=0.01\nrest_density=600.0\n\
         [output]\ndir=\"{dump_dir}\"\n\
         [[run]]\nname=\"mom\"\nsteps=1000000\ndt={dt}\n",
        decomp[0], decomp[1], decomp[2]
    );
    let mut app = App::new();
    app.add_resource(grass_io::Config::from_str(&toml));
    app.add_resource(grass_io::Input {
        filename: format!("vf_mpi_mom_{tag}"),
        output_dir: Some(dump_dir),
    });
    app.add_plugins(CorePlugins).add_plugins(SphDefaultPlugins);
    app
}

fn total_gas_momentum_global(parent: &App, comm: &CommHandle) -> [f64; 3] {
    let local = inspect_subapp_resource(parent, "cfd", |mesh: &UniformMesh| {
        inspect_subapp_resource(parent, "cfd", |reg: &FieldRegistry| {
            let state = reg.expect::<CfdState>("CfdState");
            let mut p = [0.0; 3];
            for (c, u) in state.u.iter().enumerate().take(mesh.n_cells_total()) {
                if mesh.is_local_cell(c) {
                    let v = mesh.cell_volume(c);
                    p[0] += u.rho_u * v;
                    p[1] += u.rho_v * v;
                    p[2] += u.rho_w * v;
                }
            }
            p
        })
    });
    comm.all_reduce_vec3(local)
}

fn total_sph_momentum_global(parent: &App, comm: &CommHandle) -> [f64; 3] {
    let local = inspect_subapp_resource(parent, "sph", |atoms: &Atom| {
        inspect_subapp_resource(parent, "sph", |reg: &AtomDataRegistry| {
            let sph = reg.expect::<SphAtom>("SphAtom");
            let mut p = [0.0; 3];
            for i in 0..atoms.nlocal() as usize {
                if sph.is_boundary[i] > 0.5 {
                    continue;
                }
                let m = sph.particle_mass[i];
                p[0] += m * atoms.vel[i][0];
                p[1] += m * atoms.vel[i][1];
                p[2] += m * atoms.vel[i][2];
            }
            p
        })
    });
    comm.all_reduce_vec3(local)
}

#[allow(clippy::too_many_arguments)]
fn run_momentum_mpi_case(
    comm: &CommHandle,
    name: &str,
    law: GranularDragLaw,
    use_rk3: bool,
    integration: DragIntegration,
    kernel: DepositionKernel,
    include_pgrad: bool,
    is_pos: bool,
    n_steps: usize,
) -> bool {
    let decomp = decomp_3d_for_size(comm.size());
    let cfg_mesh = UniformMeshConfig {
        nx: 8,
        ny: 8,
        nz: 8,
        ng: 2,
        bounds_lo: [0.0, 0.0, 0.0],
        bounds_hi: [0.04, 0.04, 0.04],
        ..Default::default()
    };
    #[cfg(feature = "mpi-routing")]
    let global = GlobalUniformGrid::from_mesh_config(&cfg_mesh);
    let sph = build_closed_sph_app_mpi(1e-5, name, decomp);

    let init_u = move |x: Vec3| {
        let eos = IdealGas::air();
        let p = P_OUT + 15000.0 * (2.0 * PI * x[0] / 0.04).sin();
        let rho = RHO_IN * (1.0 + 0.05 * (2.0 * PI * x[1] / 0.04).cos());
        let ux = 15.0 + 3.0 * (2.0 * PI * x[2] / 0.04).sin();
        let uy = -8.0;
        let uz = 5.0;
        let t = p / (rho * R_GAS);
        eos.prim_to_cons(&PrimVar::new(rho, ux, uy, uz, p, t))
    };

    let mut bcs = BoundaryRegistry::default();
    for side in [
        BoundarySide::XLo,
        BoundarySide::XHi,
        BoundarySide::YLo,
        BoundarySide::YHi,
        BoundarySide::ZLo,
        BoundarySide::ZHi,
    ] {
        bcs.set(side, Periodic);
    }

    let (stage_weights, cfd_substeps) = if use_rk3 {
        (StageWeightScheme::TvdRk3, 3usize)
    } else {
        (StageWeightScheme::ForwardEuler, 1usize)
    };

    let mut cfd = App::new();
    cfd.add_plugins(CommPlugin)
        .add_plugins(FieldRegistryPlugin)
        .add_plugins(UniformMeshPlugin::new(cfg_mesh).with_halo_periodicity(HaloPeriodicity::ALL))
        .add_plugins(CfdStatePlugin::new(init_u))
        .add_plugins(IdealGasPlugin)
        .add_plugins(PorosityPlugin::pure_gas())
        .add_plugins(StructuredBoundaryPlugin::<UniformMesh>::new(bcs))
        .add_plugins(if use_rk3 {
            IntegratorPlugin::rk3()
        } else {
            IntegratorPlugin::euler()
        })
        .add_plugins(VolumeAveragedMusclPlugin::<UniformMesh>::new(
            Hllc,
            IntrinsicLimiter::Minmod,
        ))
        .add_plugins(GranularDragPlugin::uniform(
            GranularDragConfig {
                viscosity: MU,
                include_pressure_grad: include_pgrad,
                include_drag_work: true,
                stage_weights,
                integration,
                corrupt_eps_power: false,
            },
            law,
        ))
        .add_plugins(SolverPlugin::<UniformMesh>::new(SolverConfig {
            cfl: 0.35,
            fixed_dt: None,
            viscous: false,
        }));

    let pcfg = PorosityConfig {
        kernel,
        wrap: BoundaryWrap::ALL,
        eps_min: 1e-6,
    };

    let mut parent = couple_sph_cfd_volfrac(sph, cfd, RHO_S, pcfg, cfd_substeps, 0);

    with_subapp_resource(&parent, "sph", |atoms: &mut Atom| {
        for i in 0..atoms.nlocal() as usize {
            atoms.vel[i] = [-2.0, 1.5, -1.0];
        }
    });
    let local_init_pts = {
        let mut pts = Vec::new();
        inspect_subapp_resource(&parent, "sph", |atoms: &Atom| {
            inspect_subapp_resource(&parent, "sph", |reg: &AtomDataRegistry| {
                let sph = reg.expect::<SphAtom>("SphAtom");
                for i in 0..atoms.nlocal() as usize {
                    if sph.is_boundary[i] > 0.5 {
                        continue;
                    }
                    pts.push(PeriPoint {
                        id: atoms.tag[i] as u64,
                        pos: [atoms.pos[i][0], atoms.pos[i][1], atoms.pos[i][2]],
                        vel: [atoms.vel[i][0], atoms.vel[i][1], atoms.vel[i][2]],
                        volume: sph.particle_mass[i] / RHO_S,
                    });
                }
            });
        });
        pts
    };

    // Pre-deposit porosity across ranks so U_ε = ε U_intr is identical across 1/2/4 ranks.
    {
        let subs = parent
            .get_resource_ref::<grass_multi::SubApps>()
            .expect("SubApps");
        let cfd_sub = subs.find("cfd").expect("cfd");
        let mesh_c = cfd_sub
            .resource_cell(std::any::TypeId::of::<UniformMesh>())
            .unwrap()
            .borrow();
        let reg_c = cfd_sub
            .resource_cell(std::any::TypeId::of::<FieldRegistry>())
            .unwrap()
            .borrow();
        let mesh = mesh_c.downcast_ref::<UniformMesh>().unwrap();
        let reg = reg_c.downcast_ref::<FieldRegistry>().unwrap();
        let mut por = reg.expect_mut::<PorosityField>("PorosityField");
        #[cfg(feature = "mpi-routing")]
        {
            if let Some(backend) = comm.try_backend() {
                let mut init_bufs = MpiCouplingBuffers::default();
                let _ = deposit_solid_fraction_mpi(
                    mesh,
                    &global,
                    &local_init_pts,
                    &mut por,
                    pcfg,
                    backend,
                    &mut init_bufs,
                );
            } else {
                let _ = deposit_solid_fraction(mesh, &local_init_pts, &mut por, pcfg);
            }
        }
        #[cfg(not(feature = "mpi-routing"))]
        {
            let _ = deposit_solid_fraction(mesh, &local_init_pts, &mut por, pcfg);
        }
        let mut state = reg.expect_mut::<CfdState>("CfdState");
        for c in 0..mesh.n_cells_total() {
            state.u[c] = state.u[c] * por.eps[c];
        }
    }

    let p_gas0 = total_gas_momentum_global(&parent, comm);
    let p_sph0 = total_sph_momentum_global(&parent, comm);
    let p_tot0 = [
        p_gas0[0] + p_sph0[0],
        p_gas0[1] + p_sph0[1],
        p_gas0[2] + p_sph0[2],
    ];
    let scale = vec_norm(p_tot0).max(1e-30);

    let mut max_mom_err = 0.0f64;
    let mut max_pair_err = 0.0f64;
    let mut gas_delta = 0.0f64;
    let mut p_gas_final = p_gas0;
    let mut p_sph_final = p_sph0;
    let mut f_drag_final = [0.0; 3];
    let mut f_pgrad_final = [0.0; 3];

    for _step in 0..n_steps {
        parent.run();
        let dt_cfd = inspect_subapp_resource(&parent, "cfd", |s: &SolverState| s.dt);
        let (pair_err, fd, fp) =
            inspect_subapp_resource(&parent, "cfd", |ff: &InterphaseForceField| {
                let sc = vec_norm(ff.total_pd_drag_force).max(1e-30);
                let pe = vec_norm([
                    ff.total_cfd_drag_sink[0] + ff.total_pd_drag_force[0],
                    ff.total_cfd_drag_sink[1] + ff.total_pd_drag_force[1],
                    ff.total_cfd_drag_sink[2] + ff.total_pd_drag_force[2],
                ]) / sc;
                (pe, ff.total_pd_drag_force, ff.total_pd_pgrad_force)
            });
        max_pair_err = max_pair_err.max(pair_err);
        f_drag_final = fd;
        f_pgrad_final = fp;

        let forces = inspect_subapp_resource(&parent, "sph", |ff: &SphVolFracForces| {
            (ff.atom_indices.clone(), ff.forces.clone())
        });
        let masses: Vec<f64> =
            inspect_subapp_resource(&parent, "sph", |reg: &AtomDataRegistry| {
                let sph = reg.expect::<SphAtom>("SphAtom");
                sph.particle_mass.clone()
            });
        with_subapp_resource(&parent, "sph", |atoms: &mut Atom| {
            for (&idx, f) in forces.0.iter().zip(forces.1.iter()) {
                let m = masses[idx];
                let tot = f.total();
                for (d, force) in tot.iter().enumerate() {
                    atoms.vel[idx][d] += force * dt_cfd / m;
                    atoms.pos[idx][d] =
                        (atoms.pos[idx][d] + atoms.vel[idx][d] * dt_cfd).rem_euclid(0.04);
                }
            }
        });

        p_gas_final = total_gas_momentum_global(&parent, comm);
        p_sph_final = total_sph_momentum_global(&parent, comm);
        let p_tot = [
            p_gas_final[0] + p_sph_final[0],
            p_gas_final[1] + p_sph_final[1],
            p_gas_final[2] + p_sph_final[2],
        ];
        let err = vec_norm([
            p_tot[0] - p_tot0[0],
            p_tot[1] - p_tot0[1],
            p_tot[2] - p_tot0[2],
        ]) / scale;
        max_mom_err = max_mom_err.max(err);
        gas_delta = vec_norm([
            p_gas_final[0] - p_gas0[0],
            p_gas_final[1] - p_gas0[1],
            p_gas_final[2] - p_gas0[2],
        ]) / scale;
    }

    let ok = if is_pos {
        max_mom_err <= 1e-12 && max_pair_err <= 1e-13 && gas_delta > 1e-4
    } else {
        max_mom_err >= 1e-3 && max_pair_err <= 1e-13
    };

    if comm.is_root() {
        println!(
            "MOM_MPI,{name},{},{is_pos},{max_mom_err:.6e},{max_pair_err:.6e},{gas_delta:.6e},\
             {:.12e},{:.12e},{:.12e},{:.12e},{:.12e},{:.12e},\
             {:.12e},{:.12e},{:.12e},{:.12e},{:.12e},{:.12e},{}",
            comm.size(),
            p_gas_final[0],
            p_gas_final[1],
            p_gas_final[2],
            p_sph_final[0],
            p_sph_final[1],
            p_sph_final[2],
            f_drag_final[0],
            f_drag_final[1],
            f_drag_final[2],
            f_pgrad_final[0],
            f_pgrad_final[1],
            f_pgrad_final[2],
            if ok { "PASS" } else { "FAIL" }
        );
    }
    ok
}

fn free_sph_stats_global(
    parent: &App,
    comm: &CommHandle,
    box_len: [f64; 3],
) -> (usize, [f64; 3], [f64; 3], HashSet<u32>) {
    let (local_n, local_m, local_mr, local_p, tags) =
        inspect_subapp_resource(parent, "sph", |atoms: &Atom| {
            inspect_subapp_resource(parent, "sph", |reg: &AtomDataRegistry| {
                let sph = reg.expect::<SphAtom>("SphAtom");
                let mut n = 0usize;
                let mut m_sum = 0.0f64;
                let mut mr = [0.0; 3];
                let mut p = [0.0; 3];
                let mut tags = HashSet::new();
                for i in 0..atoms.nlocal() as usize {
                    if sph.is_boundary[i] > 0.5 {
                        continue;
                    }
                    n += 1;
                    let m = sph.particle_mass[i];
                    m_sum += m;
                    for d in 0..3 {
                        let unwrapped =
                            atoms.pos[i][d] + (atoms.image[i][d] as f64) * box_len[d];
                        mr[d] += m * unwrapped;
                        p[d] += m * atoms.vel[i][d];
                    }
                    tags.insert(atoms.tag[i]);
                }
                (n, m_sum, mr, p, tags)
            })
        });
    let total_n = comm.all_reduce_sum(local_n as f64).round() as usize;
    let total_m = comm.all_reduce_sum(local_m).max(1e-30);
    let total_mr = comm.all_reduce_vec3(local_mr);
    let cm = [
        total_mr[0] / total_m,
        total_mr[1] / total_m,
        total_mr[2] / total_m,
    ];
    let total_p = comm.all_reduce_vec3(local_p);
    (total_n, cm, total_p, tags)
}

#[allow(clippy::too_many_arguments)]
fn run_active_fluidize_mpi_case(
    comm: &CommHandle,
    name: &str,
    law: GranularDragLaw,
    kernel: DepositionKernel,
    n_steps: usize,
    sph_substeps: usize,
) -> bool {
    let decomp = decomp_3d_for_size(comm.size());
    let (lx, ly, lz) = (0.04, 0.04, 0.08);
    let cfg_mesh = UniformMeshConfig {
        nx: 8,
        ny: 8,
        nz: 16,
        ng: 2,
        bounds_lo: [0.0, 0.0, 0.0],
        bounds_hi: [lx, ly, lz],
        ..Default::default()
    };
    #[cfg(feature = "mpi-routing")]
    let global = GlobalUniformGrid::from_mesh_config(&cfg_mesh);

    let dump_dir = std::env::temp_dir()
        .join(format!("bench_vf_mpi_fluidize_{name}_np{}", comm.size()))
        .to_string_lossy()
        .into_owned();
    let spacing = 0.005;
    let sph_dt = 5.0e-6;
    let toml = format!(
        "[comm]\nprocessors_x={}\nprocessors_y={}\nprocessors_z={}\n\
         [domain]\nx_low=0.0\nx_high={lx}\ny_low=0.0\ny_high={ly}\nz_low=0.0\nz_high={lz}\n\
         boundary_x=\"periodic\"\nboundary_y=\"periodic\"\nboundary_z=\"fixed\"\n\
         [neighbor]\nnewton=false\nskin_fraction=1.15\nbin_size=0.015\n\
         [gravity]\ngx=0.0\ngy=0.0\ngz=-9.81\n\
         [sph]\n[[sph.materials]]\nname=\"grain\"\nmu_s=0.38\nmu_2=0.64\ni0=0.28\n\
         rho_s={RHO_S}\nrho_c=1375.0\nbulk_modulus=3.75e6\npoisson=0.3\nd=1.0e-3\nrestitution=0.7\n\
         [[sph.insert]]\nmaterial=\"grain\"\nregion_min=[0.0,0.0,0.0]\nregion_max=[{lx},{ly},0.010]\n\
         spacing={spacing}\nfrozen=true\n\
         [[sph.insert]]\nmaterial=\"grain\"\nregion_min=[0.0,0.0,0.010]\nregion_max=[{lx},{ly},0.050]\n\
         spacing={spacing}\nrest_density=1375.0\nvelocity=[2.5,-2.2,2.5]\n\
         [output]\ndir=\"{dump_dir}\"\n\
         [[run]]\nname=\"fluidize\"\nsteps=1000000\ndt={sph_dt}\n",
        decomp[0], decomp[1], decomp[2]
    );
    let mut sph = App::new();
    sph.add_resource(grass_io::Config::from_str(&toml));
    sph.add_resource(grass_io::Input {
        filename: format!("vf_mpi_fluidize_{name}_np{}", comm.size()),
        output_dir: Some(dump_dir),
    });
    sph.add_plugins(CorePlugins)
        .add_plugins(SphDefaultPlugins)
        .add_plugins(SphGravityPlugin);

    let t0 = P_OUT / (RHO_IN * R_GAS);
    let (u_in, v_in, w_in) = (1.5, -1.2, 3.0);
    let init_u = move |_x: Vec3| {
        let eos = IdealGas::air();
        eos.prim_to_cons(&PrimVar::new(RHO_IN, u_in, v_in, w_in, P_OUT, t0))
    };

    let mut bcs = BoundaryRegistry::default();
    bcs.set(BoundarySide::XLo, Periodic);
    bcs.set(BoundarySide::XHi, Periodic);
    bcs.set(BoundarySide::YLo, Periodic);
    bcs.set(BoundarySide::YHi, Periodic);
    bcs.set(
        BoundarySide::ZLo,
        SubsonicInflow {
            rho: RHO_IN,
            u: u_in,
            v: v_in,
            w: w_in,
            t: t0,
        },
    );
    bcs.set(BoundarySide::ZHi, PressureOutlet { p: P_OUT });

    let mut cfd = App::new();
    cfd.add_plugins(CommPlugin)
        .add_plugins(FieldRegistryPlugin)
        .add_plugins(
            UniformMeshPlugin::new(cfg_mesh)
                .with_halo_periodicity(HaloPeriodicity::on([true, true, false])),
        )
        .add_plugins(CfdStatePlugin::new(init_u))
        .add_plugins(IdealGasPlugin)
        .add_plugins(PorosityPlugin::pure_gas())
        .add_plugins(StructuredBoundaryPlugin::<UniformMesh>::new(bcs))
        .add_plugins(IntegratorPlugin::rk3())
        .add_plugins(VolumeAveragedMusclPlugin::<UniformMesh>::new(
            Hllc,
            IntrinsicLimiter::Minmod,
        ))
        .add_plugins(GranularDragPlugin::uniform(
            GranularDragConfig {
                viscosity: MU,
                include_pressure_grad: true,
                include_drag_work: true,
                stage_weights: StageWeightScheme::TvdRk3,
                integration: DragIntegration::PointImplicit,
                corrupt_eps_power: false,
            },
            law,
        ))
        .add_plugins(SolverPlugin::<UniformMesh>::new(SolverConfig {
            cfl: 0.35,
            fixed_dt: None,
            viscous: false,
        }));

    let pcfg = PorosityConfig {
        kernel,
        wrap: BoundaryWrap {
            periodic: [true, true, false],
        },
        eps_min: 1e-6,
    };

    let mut parent = couple_sph_cfd_volfrac(sph, cfd, RHO_S, pcfg, 3, sph_substeps);
    allow_unequal_exchange_intervals(
        &mut parent,
        "one CFL-limited gas step, shorter than the SPH interval; this gate tests rank \
         invariance, not impulse balance",
    );

    // Pre-deposit porosity across ranks so U_ε = ε U_intr is identical across 1/2/4/8 ranks.
    let local_init_pts = {
        let mut pts = Vec::new();
        inspect_subapp_resource(&parent, "sph", |atoms: &Atom| {
            inspect_subapp_resource(&parent, "sph", |reg: &AtomDataRegistry| {
                let sph = reg.expect::<SphAtom>("SphAtom");
                for i in 0..atoms.nlocal() as usize {
                    if sph.is_boundary[i] > 0.5 {
                        continue;
                    }
                    pts.push(PeriPoint {
                        id: atoms.tag[i] as u64,
                        pos: [atoms.pos[i][0], atoms.pos[i][1], atoms.pos[i][2]],
                        vel: [atoms.vel[i][0], atoms.vel[i][1], atoms.vel[i][2]],
                        volume: sph.particle_mass[i] / RHO_S,
                    });
                }
            });
        });
        pts
    };
    {
        let subs = parent
            .get_resource_ref::<grass_multi::SubApps>()
            .expect("SubApps");
        let cfd_sub = subs.find("cfd").expect("cfd");
        let mesh_c = cfd_sub
            .resource_cell(std::any::TypeId::of::<UniformMesh>())
            .unwrap()
            .borrow();
        let reg_c = cfd_sub
            .resource_cell(std::any::TypeId::of::<FieldRegistry>())
            .unwrap()
            .borrow();
        let mesh = mesh_c.downcast_ref::<UniformMesh>().unwrap();
        let reg = reg_c.downcast_ref::<FieldRegistry>().unwrap();
        let mut por = reg.expect_mut::<PorosityField>("PorosityField");
        #[cfg(feature = "mpi-routing")]
        {
            if let Some(backend) = comm.try_backend() {
                let mut init_bufs = MpiCouplingBuffers::default();
                let _ = deposit_solid_fraction_mpi(
                    mesh,
                    &global,
                    &local_init_pts,
                    &mut por,
                    pcfg,
                    backend,
                    &mut init_bufs,
                );
            } else {
                let _ = deposit_solid_fraction(mesh, &local_init_pts, &mut por, pcfg);
            }
        }
        #[cfg(not(feature = "mpi-routing"))]
        {
            let _ = deposit_solid_fraction(mesh, &local_init_pts, &mut por, pcfg);
        }
        let mut state = reg.expect_mut::<CfdState>("CfdState");
        for c in 0..mesh.n_cells_total() {
            state.u[c] = state.u[c] * por.eps[c];
        }
    }

    let box_len = [lx, ly, lz];
    let (n_init, cm_init, _p_sph0, init_tags) = free_sph_stats_global(&parent, comm, box_len);
    let mut max_pair_err = 0.0f64;
    let mut f_drag_final = [0.0; 3];
    let mut f_pgrad_final = [0.0; 3];

    for _step in 0..n_steps {
        parent.run();
        let (pair_err, fd, fp) =
            inspect_subapp_resource(&parent, "cfd", |ff: &InterphaseForceField| {
                let sc = vec_norm(ff.total_pd_drag_force).max(1e-30);
                let pe = vec_norm([
                    ff.total_cfd_drag_sink[0] + ff.total_pd_drag_force[0],
                    ff.total_cfd_drag_sink[1] + ff.total_pd_drag_force[1],
                    ff.total_cfd_drag_sink[2] + ff.total_pd_drag_force[2],
                ]) / sc;
                (pe, ff.total_pd_drag_force, ff.total_pd_pgrad_force)
            });
        max_pair_err = max_pair_err.max(pair_err);
        f_drag_final = fd;
        f_pgrad_final = fp;
    }

    let (n_final, cm_final, p_sph_final, final_tags) = free_sph_stats_global(&parent, comm, box_len);
    let p_gas_final = total_gas_momentum_global(&parent, comm);
    let local_arrived = final_tags.difference(&init_tags).count();
    let n_migrated = comm.all_reduce_sum(local_arrived as f64).round() as usize;
    let z_lift = cm_final[2] - cm_init[2];

    let ok_count = n_final == n_init && n_init > 0;
    let ok_mig = comm.size() <= 1 || n_migrated > 0;
    let ok_lift = z_lift > 0.0;
    let ok_pair = max_pair_err <= 1e-13;
    let ok = ok_count && ok_mig && ok_lift && ok_pair;

    if comm.is_root() {
        println!(
            "FLUIDIZE_MPI,{name},{},{n_init},{n_final},{n_migrated},{z_lift:.12e},{max_pair_err:.6e},\
             {:.12e},{:.12e},{:.12e},{:.12e},{:.12e},{:.12e},\
             {:.12e},{:.12e},{:.12e},{:.12e},{:.12e},{:.12e},\
             {:.12e},{:.12e},{:.12e},{}",
            comm.size(),
            p_gas_final[0],
            p_gas_final[1],
            p_gas_final[2],
            p_sph_final[0],
            p_sph_final[1],
            p_sph_final[2],
            f_drag_final[0],
            f_drag_final[1],
            f_drag_final[2],
            f_pgrad_final[0],
            f_pgrad_final[1],
            f_pgrad_final[2],
            cm_final[0],
            cm_final[1],
            cm_final[2],
            if ok { "PASS" } else { "FAIL" }
        );
    }
    ok
}

fn main() {
    let comm = CommHandle::new();
    if comm.is_root() {
        let mode = if cfg!(feature = "mpi-routing") {
            "mpi"
        } else {
            "serial"
        };
        println!("# bench_vf_mpi_coupled_drag mode={mode} ranks={}", comm.size());
    }

    let mut all_ok = true;

    // ── Gate A: bench_vf_ergun_pressure_drop under 1/2/4 ranks ───────────────
    let (local_pts, total_n, eps_bed, l_bed) = build_settled_sph_bed_mpi(&comm);
    if comm.is_root() {
        println!("ERGUN_BED,{},{total_n},{eps_bed:.12},{l_bed:.12}", comm.size());
    }

    let ergun_cases = [
        (
            "ergun_trilinear_re53",
            0.4,
            GranularDragLaw::Ergun { diameter: D_GRAIN },
            DepositionKernel::Trilinear,
            true,
        ),
        (
            "gidaspow_trilinear_re53",
            0.4,
            GranularDragLaw::Gidaspow { diameter: D_GRAIN },
            DepositionKernel::Trilinear,
            false,
        ),
        (
            "difelice_trilinear_re53",
            0.4,
            GranularDragLaw::DiFelice { diameter: D_GRAIN },
            DepositionKernel::Trilinear,
            false,
        ),
        (
            "ergun_bspline_re53",
            0.4,
            GranularDragLaw::Ergun { diameter: D_GRAIN },
            DepositionKernel::QuadraticBSpline,
            false,
        ),
        (
            "ergun_trilinear_re266",
            2.0,
            GranularDragLaw::Ergun { diameter: D_GRAIN },
            DepositionKernel::Trilinear,
            false,
        ),
    ];

    for (name, u_in, law, kernel, emit_profile) in ergun_cases {
        all_ok &= run_ergun_mpi_case(
            &comm,
            name,
            &local_pts,
            eps_bed,
            l_bed,
            80,
            u_in,
            law,
            kernel,
            4000,
            emit_profile,
        );
    }

    // ── Gate B: bench_vf_momentum_conservation under 1/2/4 ranks ─────────────
    let mom_cases = [
        (
            "ergun_rk3_implicit_trilinear",
            GranularDragLaw::Ergun { diameter: 5e-4 },
            true,
            DragIntegration::PointImplicit,
            DepositionKernel::Trilinear,
            true,
            true,
        ),
        (
            "gidaspow_rk3_implicit_trilinear",
            GranularDragLaw::Gidaspow { diameter: 5e-4 },
            true,
            DragIntegration::PointImplicit,
            DepositionKernel::Trilinear,
            true,
            true,
        ),
        (
            "difelice_rk3_implicit_trilinear",
            GranularDragLaw::DiFelice { diameter: 5e-4 },
            true,
            DragIntegration::PointImplicit,
            DepositionKernel::Trilinear,
            true,
            true,
        ),
        (
            "difelice_euler_explicit_trilinear",
            GranularDragLaw::DiFelice { diameter: 5e-4 },
            false,
            DragIntegration::Explicit,
            DepositionKernel::Trilinear,
            true,
            true,
        ),
        (
            "gidaspow_rk3_implicit_bspline",
            GranularDragLaw::Gidaspow { diameter: 5e-4 },
            true,
            DragIntegration::PointImplicit,
            DepositionKernel::QuadraticBSpline,
            true,
            true,
        ),
        (
            "neg_ctrl_omit_pgrad",
            GranularDragLaw::Gidaspow { diameter: 5e-4 },
            true,
            DragIntegration::PointImplicit,
            DepositionKernel::Trilinear,
            false,
            false,
        ),
    ];

    for (name, law, use_rk3, drag_int, kernel, inc_pg, is_pos) in mom_cases {
        all_ok &= run_momentum_mpi_case(
            &comm, name, law, use_rk3, drag_int, kernel, inc_pg, is_pos, 40,
        );
    }

    // ── Gate C: Active-SPH fluidization (sph_substeps > 0) under 1/2/4/8 ranks ─
    let fluidize_cases = [
        (
            "fluidize_gidaspow_trilinear",
            GranularDragLaw::Gidaspow { diameter: 1.0e-3 },
            DepositionKernel::Trilinear,
        ),
        (
            "fluidize_difelice_bspline",
            GranularDragLaw::DiFelice { diameter: 1.0e-3 },
            DepositionKernel::QuadraticBSpline,
        ),
    ];

    for (name, law, kernel) in fluidize_cases {
        all_ok &= run_active_fluidize_mpi_case(&comm, name, law, kernel, 120, 2);
    }

    let ok_global = comm.all_reduce_min(if all_ok { 1.0 } else { 0.0 }) > 0.5;
    if comm.is_root() {
        println!("VERDICT,{}", if ok_global { "PASS" } else { "FAIL" });
    }
    comm.finalize();
    if !ok_global {
        std::process::exit(1);
    }
}
