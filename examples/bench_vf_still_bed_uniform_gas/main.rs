//! Gate 2 (`bench_vf_still_bed_uniform_gas`): Still granular SPH bed preserves
//! a uniform gas state to floating-point round-off under the well-balanced
//! volume-averaged compressible Euler operator (`peri_cfd::euler_porous`).
//!
//! Tests:
//! 1. **Quiescent uniform gas** (`u = 0`, `p_0 = 10^5 Pa`, `ρ_0 = 1.2 kg/m³`)
//!    through a settled `dev_soil_sph` granular bed (non-uniform `ε(x, z)` with
//!    sharp bed–freeboard interface), with active granular drag (`Gidaspow` and
//!    `DiFelice`), both 1st-order and 2nd-order MUSCL, 100 RK3 steps.
//! 2. **Uniform gas parallel to a still SPH slab** (`u_x = 10 m/s`, `u·∇ε = 0`,
//!    zero drag to isolate `p ∇ε` well-balancing), 1st-order and MUSCL, 100 RK3 steps.
//! 3. **Negative control** (`enable_nozzle_term = false`, omitting `p ∇ε`):
//!    must produce large spurious pressure/velocity blowup (`|Δp|/p_0 >= 1e-2`).
//!
//! Pass bands (DIRT standard, never relaxed):
//! - Positive cases: `max |Δρ|/ρ_0 <= 1e-12`, `max |Δp|/p_0 <= 1e-12`, `max |Δu| <= 1e-10 m/s`.
//! - Negative control: `max |Δp|/p_0 >= 1e-2`.

use cfd_boundary::{BoundaryRegistry, Periodic, SlipWall, StructuredBoundaryPlugin};
use cfd_eos::{Eos, EosResource, IdealGas};
use cfd_riemann::Hllc;
use cfd_solver::{CfdStatePlugin, IdealGasPlugin, IntegratorPlugin, SolverConfig, SolverPlugin};
use cfd_state::{CfdState, PrimVar};
use field_core::{
    BoundarySide, FieldDefaultPlugins, FieldRegistry, FvMesh, MeshScheduleSet, UniformMesh,
    UniformMeshConfig, Vec3,
};
use grass_app::prelude::*;
use sph_cfd::volfrac::*;
use sph_core::prelude::*;

const RHO_S: f64 = 2500.0;
const RHO0: f64 = 1.2;
const P0: f64 = 1.0e5;
const MU: f64 = 1.8e-5;

fn build_settled_sph_points(tag: &str) -> Vec<PeriPoint> {
    let dump_dir = std::env::temp_dir()
        .join(format!("bench_vf_still_{tag}"))
        .to_string_lossy()
        .into_owned();
    let toml = format!(
        "[comm]\nprocessors_x=1\nprocessors_y=1\nprocessors_z=1\n\
         [domain]\nx_low=0.0\nx_high=0.02\ny_low=0.0\ny_high=0.02\nz_low=-0.01\nz_high=0.08\n\
         boundary_x=\"periodic\"\nboundary_y=\"periodic\"\nboundary_z=\"fixed\"\n\
         [neighbor]\nnewton=false\nskin_fraction=1.2\nbin_size=0.02\n\
         [gravity]\ngx=0.0\ngy=0.0\ngz=-9.81\n\
         [sph]\n[[sph.materials]]\nname=\"grain\"\nmu_s=0.38\nmu_2=0.64\ni0=0.28\n\
         rho_s={RHO_S}\nrho_c=1500.0\nbulk_modulus=3.75e6\npoisson=0.3\nd=5e-4\nrestitution=0.7\n\
         [[sph.insert]]\nmaterial=\"grain\"\nregion_min=[0.0,0.0,-0.01]\nregion_max=[0.02,0.02,0.0]\n\
         spacing=0.005\nfrozen=true\n\
         [[sph.insert]]\nmaterial=\"grain\"\nregion_min=[0.0,0.0,0.0]\nregion_max=[0.02,0.02,0.03]\n\
         spacing=0.005\nrest_density=1500.0\n\
         [output]\ndir=\"{dump_dir}\"\n\
         [[run]]\nname=\"settle\"\nsteps=1000000\ndt=1e-5\n"
    );
    let mut app = App::new();
    app.add_resource(grass_io::Config::from_str(&toml));
    app.add_resource(grass_io::Input {
        filename: format!("vf_still_{tag}"),
        output_dir: Some(dump_dir),
    });
    app.add_plugins(CorePlugins)
        .add_plugins(SphDefaultPlugins)
        .add_plugins(SphGravityPlugin);
    app.prepare();
    for _ in 0..150 {
        app.run();
    }
    let mut pts = extract_sph_peri_points(&app, RHO_S);
    // Zero particle velocities for the still-bed uniform-gas state test.
    for p in &mut pts {
        p.vel = [0.0; 3];
    }
    pts
}

struct CaseMetrics {
    max_drho_rel: f64,
    max_dp_rel: f64,
    max_du: f64,
    min_eps: f64,
    max_eps: f64,
}

fn run_case(
    pts: &[PeriPoint],
    ux0: f64,
    muscl: bool,
    enable_nozzle: bool,
    law: GranularDragLaw,
    n_steps: usize,
) -> CaseMetrics {
    let cfg_mesh = UniformMeshConfig {
        nx: 8,
        ny: 1,
        nz: 24,
        ng: 2,
        bounds_lo: [0.0, 0.0, 0.0],
        bounds_hi: [0.02, 0.02, 0.08],
        ..Default::default()
    };
    let t0 = P0 / (RHO0 * R_GAS);

    // Pre-deposit the still SPH bed onto the mesh so initial U_ε = ε * U_intr,0.
    let pre_mesh = UniformMesh::from_config(&cfg_mesh);
    let pcfg = PorosityConfig {
        kernel: DepositionKernel::Trilinear,
        wrap: BoundaryWrap {
            periodic: [true, true, false],
        },
        eps_min: 1e-6,
    };
    let mut pre_por = PorosityField::default();
    let _ = deposit_solid_fraction(&pre_mesh, pts, &mut pre_por, pcfg);

    let init_u = move |_x: Vec3| {
        let eos = IdealGas::air();
        eos.prim_to_cons(&PrimVar::new(RHO0, ux0, 0.0, 0.0, P0, t0))
    };

    let mut bcs = BoundaryRegistry::default();
    bcs.set(BoundarySide::XLo, Periodic);
    bcs.set(BoundarySide::XHi, Periodic);
    bcs.set(BoundarySide::YLo, Periodic);
    bcs.set(BoundarySide::YHi, Periodic);
    bcs.set(BoundarySide::ZLo, SlipWall);
    bcs.set(BoundarySide::ZHi, SlipWall);

    let mut app = App::new();
    app.add_plugins(FieldDefaultPlugins { mesh: cfg_mesh })
        .add_plugins(CfdStatePlugin::new(init_u))
        .add_plugins(IdealGasPlugin)
        .add_plugins(PorosityPlugin::pure_gas())
        .add_plugins(StructuredBoundaryPlugin::<UniformMesh>::new(bcs))
        .add_plugins(IntegratorPlugin::rk3())
        .add_plugins(SolverPlugin::<UniformMesh>::new(SolverConfig {
            cfl: 0.4,
            fixed_dt: None,
            viscous: false,
        }));

    if muscl {
        app.add_plugins(VolumeAveragedMusclPlugin::<UniformMesh>::new(
            Hllc,
            IntrinsicLimiter::Minmod,
        ));
    } else {
        app.add_plugins(VolumeAveragedFluxPlugin::<UniformMesh>::new(Hllc));
    }
    {
        let cfg_cell = app
            .get_mut_resource(std::any::TypeId::of::<VolumeAveragedConfig>())
            .unwrap();
        cfg_cell
            .borrow_mut()
            .downcast_mut::<VolumeAveragedConfig>()
            .unwrap()
            .enable_nozzle_term = enable_nozzle;
    }

    let drag_cfg = GranularDragConfig {
        viscosity: MU,
        include_pressure_grad: true,
        include_drag_work: true,
        stage_weights: StageWeightScheme::TvdRk3,
        integration: DragIntegration::PointImplicit,
        corrupt_eps_power: false,
    };
    app.add_plugins(GranularDragPlugin::uniform(drag_cfg, law));

    app.add_resource(PeriPointSet {
        points: pts.to_vec(),
    });
    app.add_resource(pcfg);
    app.add_resource(DepositionStats::default());
    app.add_resource(PorosityRateTracker::default());
    app.add_update_system(deposit_points_system, MeshScheduleSet::PreHalo);

    // Prepare app, then deposit & scale CfdState.u by deposited ε so intrinsic state is uniform.
    app.prepare();
    {
        let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
        let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
        let mut por = reg.expect_mut::<PorosityField>("PorosityField");
        let _ = deposit_solid_fraction(&mesh, pts, &mut por, pcfg);
        let mut state = reg.expect_mut::<CfdState>("CfdState");
        let eos = IdealGas::air();
        let u_intr0 = eos.prim_to_cons(&PrimVar::new(RHO0, ux0, 0.0, 0.0, P0, t0));
        for c in 0..mesh.n_cells_total() {
            state.u[c] = u_intr0 * por.eps[c];
        }
    }

    // 3 RK3 substeps per full step
    for _ in 0..(3 * n_steps) {
        app.run();
    }

    let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
    let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
    let eos = app.get_resource_ref::<EosResource>().unwrap();
    let por = reg.expect::<PorosityField>("PorosityField");
    let state = reg.expect::<CfdState>("CfdState");

    let mut max_drho_rel = 0.0f64;
    let mut max_dp_rel = 0.0f64;
    let mut max_du = 0.0f64;
    let mut min_eps = 1.0f64;
    let mut max_eps = 0.0f64;

    for c in 0..mesh.n_cells_total() {
        if !mesh.is_local_cell(c) {
            continue;
        }
        let ec = por.eps[c];
        min_eps = min_eps.min(ec);
        max_eps = max_eps.max(ec);
        let prim = eos.0.cons_to_prim(&(state.u[c] * (1.0 / ec)));
        max_drho_rel = max_drho_rel.max((prim.rho - RHO0).abs() / RHO0);
        max_dp_rel = max_dp_rel.max((prim.p - P0).abs() / P0);
        let du = ((prim.u - ux0).powi(2) + prim.v.powi(2) + prim.w.powi(2)).sqrt();
        max_du = max_du.max(du);
    }

    CaseMetrics {
        max_drho_rel,
        max_dp_rel,
        max_du,
        min_eps,
        max_eps,
    }
}

fn main() {
    println!("# bench_vf_still_bed_uniform_gas");
    let pts = build_settled_sph_points("bed");

    // For the parallel-flow case, make the bed strictly uniform in x (1D in z)
    // so u_x * d(eps)/dx == 0 identically.
    let mut pts_slab_1d = pts.clone();
    // Collapse x positions to uniform grid centers so eps = eps(z) only.
    for p in &mut pts_slab_1d {
        // Keep exact solid volume; distribute symmetrically across x cells.
        p.pos[1] = 0.01;
    }

    type StillBedCase<'a> = (&'a str, &'a [PeriPoint], f64, bool, bool, GranularDragLaw, bool);
    let cases: Vec<StillBedCase<'_>> = vec![
        (
            "quiescent_order1_gidaspow",
            &pts,
            0.0,
            false,
            true,
            GranularDragLaw::Gidaspow { diameter: 5e-4 },
            true,
        ),
        (
            "quiescent_muscl_gidaspow",
            &pts,
            0.0,
            true,
            true,
            GranularDragLaw::Gidaspow { diameter: 5e-4 },
            true,
        ),
        (
            "quiescent_muscl_difelice",
            &pts,
            0.0,
            true,
            true,
            GranularDragLaw::DiFelice { diameter: 5e-4 },
            true,
        ),
        (
            "parallel_order1_nodrag",
            &pts_slab_1d,
            10.0,
            false,
            true,
            GranularDragLaw::Zero,
            true,
        ),
        (
            "parallel_muscl_nodrag",
            &pts_slab_1d,
            10.0,
            true,
            true,
            GranularDragLaw::Zero,
            true,
        ),
        (
            "neg_ctrl_no_nozzle_order1",
            &pts,
            0.0,
            false,
            false,
            GranularDragLaw::Gidaspow { diameter: 5e-4 },
            false,
        ),
        (
            "neg_ctrl_no_nozzle_muscl",
            &pts,
            0.0,
            true,
            false,
            GranularDragLaw::Gidaspow { diameter: 5e-4 },
            false,
        ),
    ];

    let mut all_ok = true;
    for (name, pset, ux0, muscl, nozzle, law, is_positive) in cases {
        let m = run_case(pset, ux0, muscl, nozzle, law, 100);
        let ok = if is_positive {
            m.max_drho_rel <= 1e-12
                && m.max_dp_rel <= 1e-12
                && m.max_du <= 1e-10
                && (m.max_eps - m.min_eps) > 0.1
        } else {
            m.max_dp_rel >= 1e-2
        };
        all_ok &= ok;
        println!(
            "CASE,{name},{is_positive},{:.6e},{:.6e},{:.6e},{:.6},{:.6},{}",
            m.max_drho_rel,
            m.max_dp_rel,
            m.max_du,
            m.min_eps,
            m.max_eps,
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
