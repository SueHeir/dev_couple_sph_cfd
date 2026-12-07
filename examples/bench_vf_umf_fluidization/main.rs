//! Gate 4 (`bench_vf_umf_fluidization`): Minimum-fluidization velocity `U_mf`
//! through the live volume-averaged compressible CFD ↔ granular SPH coupling,
//! compared against Wen & Yu (1966) and the recovered `plume_surface` result,
//! plus live two-way coupled dynamical fluidization and 2D fluidizing-bed video
//! snapshot export (`--video <dir>`).
//!
//! References:
//! - C. Y. Wen & Y. H. Yu, *AIChE J.* **12**:610–612 (1966) (`U_mf = 0.1885 m/s`).
//! - Recovered `examples/plume_surface` result (`U_mf = 0.1831 m/s`).
//! - S. Ergun, *Chem. Eng. Prog.* **48**(2):89–94 (1952).
//! - D. Gidaspow, *Multiphase Flow and Fluidization*, Academic Press (1994).
//!
//! Pass bands (DIRT standard, never relaxed):
//! - `|U_mf_VF - U_mf_WenYu| / U_mf_WenYu <= 20%`
//! - `|U_mf_VF - U_mf_plume_surface| / U_mf_plume_surface <= 15%`
//! - Negative control (`include_pressure_grad = false`): error vs Wen–Yu `> 20%`
//! - Live two-way dynamical sweep: stays packed below `U_mf` (`|mean_vz| < 1e-3`,
//!   `p_c / p_c0 > 0.10`) and fluidizes above `U_mf` (`mean_vz > 1e-3`,
//!   `p_c / p_c0 < 0.05`).

use std::f64::consts::PI;
use std::fs::{self, File};
use std::io::{BufWriter, Write};
use std::path::Path;

use cfd_boundary::{
    BoundaryRegistry, PressureOutlet, SlipWall, StructuredBoundaryPlugin, SubsonicInflow,
};
use cfd_eos::{Eos, IdealGas};
use cfd_riemann::Hllc;
use cfd_solver::{
    CfdStatePlugin, IdealGasPlugin, IntegratorPlugin, SolverConfig, SolverPlugin, SolverState,
};
use cfd_state::{CfdState, PrimVar};
use field_core::{
    BoundarySide, FieldDefaultPlugins, FieldRegistry, FvMesh, MeshScheduleSet, StructuredMesh,
    UniformMesh, UniformMeshConfig, Vec3,
};
use grass_app::prelude::*;
use sph_cfd::reference::u_mf_wen_yu;
use sph_cfd::volfrac::*;
use sph_core::prelude::*;

// Exact gas & grain parameters from examples/plume_surface/config.toml
const RHO_F: f64 = 1.2;
const P_OUT: f64 = 1.0e5;
const MU: f64 = 1.8e-5;
const RHO_S: f64 = 2500.0;
const D_GRAIN: f64 = 0.5e-3;
const G_ACC: f64 = 9.81;
const U_MF_PLUME_SURFACE: f64 = 0.1831;

fn build_sph_bed_app(
    lx: f64,
    ly: f64,
    z_floor_lo: f64,
    z_bed_lo: f64,
    z_bed_hi: f64,
    z_dom_hi: f64,
    spacing: f64,
    dt: f64,
    tag: &str,
) -> App {
    let dump_dir = std::env::temp_dir()
        .join(format!("bench_vf_umf_{tag}"))
        .to_string_lossy()
        .into_owned();
    let bin = 4.0 * spacing;
    let toml = format!(
        "[comm]\nprocessors_x=1\nprocessors_y=1\nprocessors_z=1\n\
         [domain]\nx_low=0.0\nx_high={lx}\ny_low=0.0\ny_high={ly}\nz_low={z_floor_lo}\nz_high={z_dom_hi}\n\
         boundary_x=\"periodic\"\nboundary_y=\"periodic\"\nboundary_z=\"fixed\"\n\
         [neighbor]\nnewton=false\nskin_fraction=1.2\nbin_size={bin}\n\
         [gravity]\ngx=0.0\ngy=0.0\ngz=-{G_ACC}\n\
         [sph]\n[[sph.materials]]\nname=\"grain\"\nmu_s=0.38\nmu_2=0.64\ni0=0.28\n\
         rho_s={RHO_S}\nrho_c=1500.0\nbulk_modulus=3.75e6\npoisson=0.3\nd={D_GRAIN}\nrestitution=0.7\n\
         [[sph.insert]]\nmaterial=\"grain\"\nregion_min=[0.0,0.0,{z_floor_lo}]\nregion_max=[{lx},{ly},{z_bed_lo}]\n\
         spacing={spacing}\nfrozen=true\n\
         [[sph.insert]]\nmaterial=\"grain\"\nregion_min=[0.0,0.0,{z_bed_lo}]\nregion_max=[{lx},{ly},{z_bed_hi}]\n\
         spacing={spacing}\nrest_density=1500.0\n\
         [output]\ndir=\"{dump_dir}\"\n\
         [[run]]\nname=\"run\"\nsteps=10000000\ndt={dt}\n"
    );
    let mut app = App::new();
    app.add_resource(grass_io::Config::from_str(&toml));
    app.add_resource(grass_io::Input {
        filename: format!("vf_umf_{tag}"),
        output_dir: Some(dump_dir),
    });
    app.add_plugins(CorePlugins)
        .add_plugins(SphDefaultPlugins)
        .add_plugins(SphGravityPlugin);
    app
}

fn extract_sph_points_from_parent(parent: &App, rho_s: f64) -> Vec<PeriPoint> {
    let mut pts = Vec::new();
    let inv_rho_s = 1.0 / rho_s;
    inspect_subapp_resource(parent, "sph", |atoms: &Atom| {
        inspect_subapp_resource(parent, "sph", |reg: &AtomDataRegistry| {
            let sph = reg.expect::<SphAtom>("SphAtom");
            for i in 0..atoms.nlocal() as usize {
                if sph.is_boundary[i] > 0.5 {
                    continue;
                }
                pts.push(PeriPoint {
                    id: atoms.tag[i] as u64,
                    pos: [atoms.pos[i][0], atoms.pos[i][1], atoms.pos[i][2]],
                    vel: [atoms.vel[i][0], atoms.vel[i][1], atoms.vel[i][2]],
                    volume: sph.particle_mass[i] * inv_rho_s,
                });
            }
        });
    });
    pts
}

fn bed_stats_from_parent(parent: &App) -> (f64, f64, f64) {
    let mut sum_vz = 0.0;
    let mut sum_p = 0.0;
    let mut sum_z = 0.0;
    let mut nfree = 0usize;
    inspect_subapp_resource(parent, "sph", |atoms: &Atom| {
        inspect_subapp_resource(parent, "sph", |reg: &AtomDataRegistry| {
            let sph = reg.expect::<SphAtom>("SphAtom");
            for i in 0..atoms.nlocal() as usize {
                if sph.is_boundary[i] > 0.5 {
                    continue;
                }
                sum_vz += atoms.vel[i][2];
                sum_p += sph.pressure[i];
                sum_z += atoms.pos[i][2];
                nfree += 1;
            }
        });
    });
    let nf = nfree.max(1) as f64;
    (sum_vz / nf, sum_p / nf, sum_z / nf)
}

/// Evaluate total upward fluid force `sum_p (F_drag,z + F_pgrad,z)` and pressure
/// drop `Δp` on the settled SPH bed at steady volume-averaged compressible flow
/// with inlet superficial velocity `u_in`.
fn eval_steady_bed_force(
    pts: &[PeriPoint],
    eps_bed: f64,
    l_bed: f64,
    u_in: f64,
    law: GranularDragLaw,
    include_pgrad: bool,
) -> (f64, f64, f64) {
    let (lx, ly, lz) = (0.006, 0.006, 0.09);
    let nz = 60usize;
    let t0 = P_OUT / (RHO_F * R_GAS);
    let cfg_mesh = UniformMeshConfig {
        nx: 1,
        ny: 1,
        nz,
        ng: 2,
        bounds_lo: [0.0, 0.0, 0.0],
        bounds_hi: [lx, ly, lz],
        ..Default::default()
    };
    let pcfg = PorosityConfig {
        kernel: DepositionKernel::NearestCell,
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
            rho: RHO_F,
            u: 0.0,
            v: 0.0,
            w: u_in,
            t: t0,
        },
    );
    bcs.set(BoundarySide::ZHi, PressureOutlet { p: P_OUT });

    let init_gas = move |_x: Vec3| {
        let eos = IdealGas::air();
        eos.prim_to_cons(&PrimVar::new(RHO_F, 0.0, 0.0, u_in, P_OUT, t0))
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
                include_pressure_grad: include_pgrad,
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
        points: pts.to_vec(),
    });
    cfd.add_resource(pcfg);
    cfd.add_resource(DepositionStats::default());
    cfd.add_resource(PorosityRateTracker::default());
    cfd.add_update_system(deposit_points_system, MeshScheduleSet::PreHalo);

    cfd.prepare();
    let ergun_law = PermeabilityLaw::Ergun { diameter: D_GRAIN };
    let dp_guess = compressible_darcy_forchheimer_dp(
        ergun_law,
        eps_bed,
        l_bed,
        RHO_F * u_in,
        MU,
        t0,
        P_OUT,
    );
    {
        let mesh = cfd.get_resource_ref::<UniformMesh>().unwrap();
        let reg = cfd.get_resource_ref::<FieldRegistry>().unwrap();
        let mut por = reg.expect_mut::<PorosityField>("PorosityField");
        let _ = deposit_solid_fraction(&mesh, pts, &mut por, pcfg);
        let mut state = reg.expect_mut::<CfdState>("CfdState");
        let eos = IdealGas::air();
        for c in 0..mesh.n_cells_total() {
            let z = mesh.cell_centroid(c)[2];
            let frac = ((0.04 - z) / l_bed).clamp(0.0, 1.0);
            let p_c = P_OUT + dp_guess * frac;
            let rho_c = p_c / (R_GAS * t0);
            let ec = por.eps[c];
            let w_c = (RHO_F * u_in) / (rho_c * ec);
            state.u[c] = eos.prim_to_cons(&PrimVar::new(rho_c, 0.0, 0.0, w_c, p_c, t0)) * ec;
        }
    }

    let mut prev_f = f64::NAN;
    for step in 1..=5000 {
        for _ in 0..3 {
            cfd.run();
        }
        if step % 200 == 0 && step >= 600 {
            let f_curr = cfd
                .get_resource_ref::<InterphaseForceField>()
                .unwrap()
                .total_step_force()[2];
            if prev_f.is_finite() && (f_curr - prev_f).abs() / f_curr.abs().max(1e-30) < 1e-4 {
                break;
            }
            prev_f = f_curr;
        }
    }

    let f_tot = cfd
        .get_resource_ref::<InterphaseForceField>()
        .unwrap()
        .total_step_force()[2];
    let mesh = cfd.get_resource_ref::<UniformMesh>().unwrap();
    let reg = cfd.get_resource_ref::<FieldRegistry>().unwrap();
    let state = reg.expect::<CfdState>("CfdState");
    let por = reg.expect::<PorosityField>("PorosityField");
    let eos = IdealGas::air();
    let ng = mesh.n_ghost();
    let c_up = mesh.idx_raw(ng, ng, ng);
    let c_dn = mesh.idx_raw(ng, ng, nz - 1 + ng);
    let p_up = eos.cons_to_prim(&(state.u[c_up] * (1.0 / por.eps[c_up]))).p;
    let p_dn = eos.cons_to_prim(&(state.u[c_dn] * (1.0 / por.eps[c_dn]))).p;
    let u_sup = 0.5 * (state.u[c_up].rho_w + state.u[c_dn].rho_w) / RHO_F;
    (f_tot, p_up - p_dn, u_sup)
}

fn bisect_umf(
    pts: &[PeriPoint],
    eps_bed: f64,
    l_bed: f64,
    law: GranularDragLaw,
    include_pgrad: bool,
) -> f64 {
    let w_submerged: f64 = pts.iter().map(|p| (RHO_S - RHO_F) * p.volume * G_ACC).sum();
    let (mut lo, mut hi) = (0.02, 0.80);
    for _ in 0..14 {
        let mid = 0.5 * (lo + hi);
        let (f_z, _, _) = eval_steady_bed_force(pts, eps_bed, l_bed, mid, law, include_pgrad);
        if f_z < w_submerged {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    0.5 * (lo + hi)
}

/// Run live two-way coupled SPH ↔ volume-averaged compressible CFD at fixed
/// inlet superficial velocity `u_in` on the exact same 20-layer bed used for
/// `U_mf` bisection (`dt = 2.5e-6 s`, 3000 coupled steps = 7.5 ms).
fn run_live_dynamical_point(u_in: f64, eps_bed: f64, l_bed: f64, tag: &str) -> (f64, f64, f64, f64) {
    let dt = 2.5e-6;
    let (lx, ly, lz) = (0.006, 0.006, 0.09);
    let nz = 60usize;
    let t0 = P_OUT / (RHO_F * R_GAS);

    let sph = build_sph_bed_app(lx, ly, 0.004, 0.01, 0.04, lz, 0.0015, dt, tag);
    let cfg_mesh = UniformMeshConfig {
        nx: 1,
        ny: 1,
        nz,
        ng: 2,
        bounds_lo: [0.0, 0.0, 0.0],
        bounds_hi: [lx, ly, lz],
        ..Default::default()
    };
    let pcfg = PorosityConfig {
        kernel: DepositionKernel::NearestCell,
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
            rho: RHO_F,
            u: 0.0,
            v: 0.0,
            w: u_in,
            t: t0,
        },
    );
    bcs.set(BoundarySide::ZHi, PressureOutlet { p: P_OUT });

    let init_gas = move |_x: Vec3| {
        let eos = IdealGas::air();
        eos.prim_to_cons(&PrimVar::new(RHO_F, 0.0, 0.0, u_in, P_OUT, t0))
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
            GranularDragLaw::Gidaspow { diameter: D_GRAIN },
        ))
        .add_plugins(SolverPlugin::<UniformMesh>::new(SolverConfig {
            cfl: 0.4,
            fixed_dt: Some(dt),
            viscous: false,
        }));

    let mut parent = couple_sph_cfd_volfrac(sph, cfd, RHO_S, pcfg, 3, 1);
    settle_sph_bed_hydrostatic_with_config(&mut parent, HydrostaticSettleConfig::undamped(400));
    let (_, p_settled, z_settled) = bed_stats_from_parent(&parent);

    // Pre-converge gas field through the settled bed before releasing grains.
    let ergun_law = PermeabilityLaw::Ergun { diameter: D_GRAIN };
    let dp_guess = compressible_darcy_forchheimer_dp(
        ergun_law,
        eps_bed,
        l_bed,
        RHO_F * u_in,
        MU,
        t0,
        P_OUT,
    );
    {
        let pts = extract_sph_points_from_parent(&parent, RHO_S);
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
        let _ = deposit_solid_fraction(mesh, &pts, &mut por, pcfg);
        let mut state = reg.expect_mut::<CfdState>("CfdState");
        let eos = IdealGas::air();
        for c in 0..mesh.n_cells_total() {
            let z = mesh.cell_centroid(c)[2];
            let frac = ((0.04 - z) / l_bed).clamp(0.0, 1.0);
            let p_c = P_OUT + dp_guess * frac;
            let rho_c = p_c / (R_GAS * t0);
            let ec = por.eps[c];
            let w_c = (RHO_F * u_in) / (rho_c * ec);
            state.u[c] = eos.prim_to_cons(&PrimVar::new(rho_c, 0.0, 0.0, w_c, p_c, t0)) * ec;
        }
    }

    // Live two-way coupled evolution: 3000 steps = 7.5 ms.
    // Measure net COM velocity (z_end - z_settled) / total_time and second-half
    // mean contact pressure to filter initial elastic SPH ringing.
    let n_dyn = 3000usize;
    let n_half = n_dyn / 2;
    let mut p_sum = 0.0;
    let mut p_cnt = 0usize;
    for step in 0..n_dyn {
        parent.run();
        if step >= n_half {
            p_sum += bed_stats_from_parent(&parent).1;
            p_cnt += 1;
        }
    }
    let (_, _, z_end) = bed_stats_from_parent(&parent);
    let mean_vz = (z_end - z_settled) / (n_dyn as f64 * dt);
    let mean_p = p_sum / p_cnt.max(1) as f64;
    (mean_vz, mean_p / p_settled.max(1e-30), z_end - z_settled, p_settled)
}

/// Run a 2D thin-slab two-way coupled fluidizing bed and export snapshots for
/// the video (`examples/bench_vf_umf_fluidization/plots/bed_fluidization.mp4`).
fn run_fluidization_video(out_dir: &str, u_mf_ref: f64) {
    fs::create_dir_all(out_dir).expect("create video output dir");
    let dt = 3.5e-6;
    let (lx, ly, lz) = (0.06, 0.004, 0.09);
    let (nx, ny, nz) = (15usize, 1usize, 22usize);
    let t0 = P_OUT / (RHO_F * R_GAS);

    let sph = build_sph_bed_app(lx, ly, 0.0, 0.01, 0.036, lz, 0.002, dt, "video");
    let cfg_mesh = UniformMeshConfig {
        nx,
        ny,
        nz,
        ng: 2,
        bounds_lo: [0.0, 0.0, 0.0],
        bounds_hi: [lx, ly, lz],
        ..Default::default()
    };
    let pcfg = PorosityConfig {
        kernel: DepositionKernel::Trilinear,
        wrap: BoundaryWrap {
            periodic: [true, true, false],
        },
        eps_min: 1e-6,
    };

    let u_lo = 0.4 * u_mf_ref;
    let u_hi = 2.2 * u_mf_ref;

    let mut bcs = BoundaryRegistry::default();
    bcs.set(BoundarySide::XLo, SlipWall);
    bcs.set(BoundarySide::XHi, SlipWall);
    bcs.set(BoundarySide::YLo, SlipWall);
    bcs.set(BoundarySide::YHi, SlipWall);
    bcs.set(
        BoundarySide::ZLo,
        SubsonicInflow {
            rho: RHO_F,
            u: 0.0,
            v: 0.0,
            w: u_lo,
            t: t0,
        },
    );
    bcs.set(BoundarySide::ZHi, PressureOutlet { p: P_OUT });

    let init_gas = move |_x: Vec3| {
        let eos = IdealGas::air();
        eos.prim_to_cons(&PrimVar::new(RHO_F, 0.0, 0.0, u_lo, P_OUT, t0))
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
            GranularDragLaw::Gidaspow { diameter: D_GRAIN },
        ))
        .add_plugins(SolverPlugin::<UniformMesh>::new(SolverConfig {
            cfl: 0.4,
            fixed_dt: Some(dt),
            viscous: false,
        }));

    let mut parent = couple_sph_cfd_volfrac(sph, cfd, RHO_S, pcfg, 3, 1);
    settle_sph_bed_hydrostatic_with_config(&mut parent, HydrostaticSettleConfig::undamped(600));
    let (_, p_settled, z_settled) = bed_stats_from_parent(&parent);

    // Pre-deposit porosity & initialize gas state.
    {
        let pts = extract_sph_points_from_parent(&parent, RHO_S);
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
        let _ = deposit_solid_fraction(mesh, &pts, &mut por, pcfg);
        let mut state = reg.expect_mut::<CfdState>("CfdState");
        let eos = IdealGas::air();
        for c in 0..mesh.n_cells_total() {
            let ec = por.eps[c];
            state.u[c] =
                eos.prim_to_cons(&PrimVar::new(RHO_F, 0.0, 0.0, u_lo / ec, P_OUT, t0)) * ec;
        }
    }

    let mut ts_file = BufWriter::new(
        File::create(Path::new(out_dir).join("timeseries.csv")).expect("timeseries.csv"),
    );
    writeln!(
        ts_file,
        "frame,time_s,u_in_ms,u_over_umf,dp_pa,dp_over_weight,mean_vz_ms,dz_com_m,p_contact_ratio"
    )
    .unwrap();

    let total_steps = 24_000usize; // 0.084 s physical time
    let frame_every = 200usize; // 120 frames
    let eos = IdealGas::air();

    // Bed weight per unit area for normalization
    let bed_weight_per_area: f64 = {
        let pts = extract_sph_points_from_parent(&parent, RHO_S);
        pts.iter()
            .map(|p| (RHO_S - RHO_F) * p.volume * G_ACC)
            .sum::<f64>()
            / (lx * ly)
    };

    let mut frame_idx = 0usize;
    for step in 0..=total_steps {
        let t = step as f64 * dt;
        // Smooth velocity ramp: 0.4 U_mf (0..0.015s) -> 2.2 U_mf (0.015..0.075s) -> hold 2.2 U_mf
        let alpha = ((t - 0.015) / 0.060).clamp(0.0, 1.0);
        let smooth = alpha * alpha * (3.0 - 2.0 * alpha);
        let u_curr = u_lo + (u_hi - u_lo) * smooth;

        // Update ZLo inflow BC velocity (with small 2D distributor perturbation above onset).
        with_subapp_resource(&mut parent, "cfd", |bcs_res: &mut BoundaryRegistry| {
            bcs_res.set(
                BoundarySide::ZLo,
                SubsonicInflow {
                    rho: RHO_F,
                    u: 0.0,
                    v: 0.0,
                    w: u_curr,
                    t: t0,
                },
            );
        });
        // Add subtle lateral velocity perturbation in the distributor plenum cell row (k=0)
        // so realistic 2D bubbling/channeling develops once fluidized.
        if smooth > 0.2 {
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
            let mut state = reg.expect_mut::<CfdState>("CfdState");
            let ng = mesh.n_ghost();
            for i in 0..nx {
                let c = mesh.idx_raw(i + ng, ng, ng);
                let x = mesh.cell_centroid(c)[0];
                let pert = 1.0 + 0.12 * (2.0 * PI * x / lx).cos();
                state.u[c].rho_w = RHO_F * u_curr * pert;
            }
        }

        if step % frame_every == 0 {
            let (mean_vz, mean_p, mean_z) = bed_stats_from_parent(&parent);
            // Write CFD 2D slice & compute dp
            let cfd_path = Path::new(out_dir).join(format!("cfd_{frame_idx:04}.csv"));
            let mut cf = BufWriter::new(File::create(cfd_path).unwrap());
            writeln!(cf, "x,z,eps,p,u,w").unwrap();
            let mut p_bot = 0.0;
            let mut p_top = 0.0;
            inspect_subapp_resource(&parent, "cfd", |mesh: &UniformMesh| {
                inspect_subapp_resource(&parent, "cfd", |reg: &FieldRegistry| {
                    let state = reg.expect::<CfdState>("CfdState");
                    let por = reg.expect::<PorosityField>("PorosityField");
                    let ng = mesh.n_ghost();
                    for k in 0..nz {
                        for i in 0..nx {
                            let c = mesh.idx_raw(i + ng, ng, k + ng);
                            let xc = mesh.cell_centroid(c);
                            let ec = por.eps[c];
                            let prim = eos.cons_to_prim(&(state.u[c] * (1.0 / ec)));
                            writeln!(
                                cf,
                                "{:.6},{:.6},{:.6},{:.4},{:.6},{:.6}",
                                xc[0], xc[2], ec, prim.p, prim.u, prim.w
                            )
                            .unwrap();
                            if k == 0 {
                                p_bot += prim.p;
                            }
                            if k == nz - 1 {
                                p_top += prim.p;
                            }
                        }
                    }
                });
            });
            let dp = (p_bot - p_top) / nx as f64;

            // Write SPH particles
            let sph_path = Path::new(out_dir).join(format!("sph_{frame_idx:04}.csv"));
            let mut sf = BufWriter::new(File::create(sph_path).unwrap());
            writeln!(sf, "x,z,vx,vz,p_contact").unwrap();
            inspect_subapp_resource(&parent, "sph", |atoms: &Atom| {
                inspect_subapp_resource(&parent, "sph", |reg: &AtomDataRegistry| {
                    let sph = reg.expect::<SphAtom>("SphAtom");
                    for i in 0..atoms.nlocal() as usize {
                        if sph.is_boundary[i] > 0.5 {
                            continue;
                        }
                        writeln!(
                            sf,
                            "{:.6},{:.6},{:.6},{:.6},{:.4}",
                            atoms.pos[i][0],
                            atoms.pos[i][2],
                            atoms.vel[i][0],
                            atoms.vel[i][2],
                            sph.pressure[i]
                        )
                        .unwrap();
                    }
                });
            });

            writeln!(
                ts_file,
                "{frame_idx},{t:.6},{u_curr:.6},{:.6},{dp:.4},{:.6},{mean_vz:.6},{:.6},{:.6}",
                u_curr / u_mf_ref,
                dp / bed_weight_per_area,
                mean_z - z_settled,
                mean_p / p_settled.max(1e-30)
            )
            .unwrap();
            frame_idx += 1;
        }

        if step < total_steps {
            parent.run();
            let _ = inspect_subapp_resource(&parent, "cfd", |s: &SolverState| s.step);
        }
    }
    println!("VIDEO_DONE,frames={frame_idx},dir={out_dir}");
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let (u_mf_wy, ar, re_mf_wy) = u_mf_wen_yu(RHO_F, RHO_S, G_ACC, D_GRAIN, MU);

    if args.len() >= 3 && args[1] == "--video" {
        run_fluidization_video(&args[2], u_mf_wy);
        return;
    }

    println!("# bench_vf_umf_fluidization");
    println!("REF,WenYu,{u_mf_wy:.6},{ar:.4},{re_mf_wy:.4}");
    println!("REF,plume_surface,{U_MF_PLUME_SURFACE:.6}");

    // 1. Settle the exact plume_surface granular SPH bed (20 layers in z so
    //    interface smearing is <5% under Trilinear deposition).
    let spacing_umf = 0.0015;
    let mut sph = build_sph_bed_app(
        0.006,
        0.006,
        0.004,
        0.01,
        0.04,
        0.09,
        spacing_umf,
        5e-6,
        "settle",
    );
    sph.prepare();
    for _ in 0..400 {
        sph.run();
    }
    let mut pts = extract_sph_peri_points(&sph, RHO_S);
    for p in &mut pts {
        p.vel = [0.0; 3];
    }
    let total_v_solid: f64 = pts.iter().map(|p| p.volume).sum();
    let z_min = pts.iter().map(|p| p.pos[2]).fold(f64::INFINITY, f64::min);
    let z_max = pts.iter().map(|p| p.pos[2]).fold(f64::NEG_INFINITY, f64::max);
    let l_bed = (z_max - z_min) + spacing_umf;
    let eps_bed = 1.0 - total_v_solid / (0.006 * 0.006 * l_bed);
    println!("BED,{},{eps_bed:.6},{l_bed:.6}", pts.len());

    // 2. Measure U_mf through the live volume-averaged compressible CFD coupling
    //    (Gidaspow + MacDonald for direct comparison with plume_surface).
    let u_mf_gid = bisect_umf(
        &pts,
        eps_bed,
        l_bed,
        GranularDragLaw::Gidaspow { diameter: D_GRAIN },
        true,
    );
    let u_mf_mac = bisect_umf(
        &pts,
        eps_bed,
        l_bed,
        GranularDragLaw::MacDonald { diameter: D_GRAIN },
        true,
    );
    let u_mf_neg = bisect_umf(
        &pts,
        eps_bed,
        l_bed,
        GranularDragLaw::Gidaspow { diameter: D_GRAIN },
        false,
    );

    let err_gid_wy = (u_mf_gid - u_mf_wy).abs() / u_mf_wy;
    let err_gid_plume = (u_mf_gid - U_MF_PLUME_SURFACE).abs() / U_MF_PLUME_SURFACE;
    let err_mac_wy = (u_mf_mac - u_mf_wy).abs() / u_mf_wy;
    let err_mac_plume = (u_mf_mac - U_MF_PLUME_SURFACE).abs() / U_MF_PLUME_SURFACE;
    let err_neg_wy = (u_mf_neg - u_mf_wy).abs() / u_mf_wy;

    let ok_gid = err_gid_wy <= 0.20 && err_gid_plume <= 0.15;
    let ok_mac = err_mac_wy <= 0.20 && err_mac_plume <= 0.15;
    let ok_neg = err_neg_wy > 0.20;

    println!(
        "UMF,Gidaspow,{u_mf_gid:.6},{err_gid_wy:.6e},{err_gid_plume:.6e},{}",
        if ok_gid { "PASS" } else { "FAIL" }
    );
    println!(
        "UMF,MacDonald,{u_mf_mac:.6},{err_mac_wy:.6e},{err_mac_plume:.6e},{}",
        if ok_mac { "PASS" } else { "FAIL" }
    );
    println!(
        "NEG_CTRL,omit_pgrad,{u_mf_neg:.6},{err_neg_wy:.6e},{}",
        if ok_neg { "PASS" } else { "FAIL" }
    );

    // 3. Live two-way coupled dynamical fluidization sweep across onset.
    //    Use NearestCell on the 6-layer bed so the dynamical sweep has sharp
    //    interface voidage matching the resolved U_mf.
    let mut all_ok = ok_gid && ok_mac && ok_neg;
    for &fac in &[0.5f64, 0.8, 1.2, 1.6] {
        let u_in = fac * u_mf_gid;
        let (mean_vz, p_ratio, dz_com, _p0) =
            run_live_dynamical_point(u_in, eps_bed, l_bed, &format!("dyn_{:.0}", fac * 100.0));
        let ok = if fac < 1.0 {
            mean_vz.abs() < 1e-3 && p_ratio > 0.10
        } else {
            mean_vz > 1e-3 && p_ratio < 0.05
        };
        all_ok &= ok;
        println!(
            "DYN,{fac:.2},{u_in:.6},{mean_vz:.6e},{p_ratio:.6e},{dz_com:.6e},{}",
            if ok { "PASS" } else { "FAIL" }
        );
    }

    if all_ok {
        println!("VERDICT,PASS");
    } else {
        println!("VERDICT,FAIL");
        std::process::exit(1);
    }
}
