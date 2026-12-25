//! Gate 5 (`bench_vf_momentum_conservation`): Exact two-way gas + solid
//! momentum conservation in a periodic 3D domain with moving granular SPH
//! particles (`dev_soil_sph`) coupled to volume-averaged compressible CFD.
//!
//! Tests:
//! - Drag closures: `Ergun`, `Gidaspow`, `DiFelice`
//! - Integrators: `ForwardEuler`, `TvdRk3`
//! - Drag integration: `Explicit`, `PointImplicit`
//! - Kernels: `Trilinear`, `QuadraticBSpline`
//! - Negative control: omitting `-V_p ∇p` (`include_pressure_grad = false`)
//!   breaks total momentum conservation when `∇p ≠ 0` (`|ΔP|/|P_0| >= 1e-3`).
//!
//! Pass bands (DIRT standard, never relaxed):
//! - All positive coupled cases: relative total-momentum error `<= 1e-12`.
//! - Negative control (omit `-V_p ∇p`): relative error `>= 1e-3`.

use std::f64::consts::PI;

use cfd_boundary::{BoundaryRegistry, Periodic, StructuredBoundaryPlugin};
use cfd_eos::{Eos, IdealGas};
use cfd_riemann::Hllc;
use cfd_solver::{
    CfdStatePlugin, IdealGasPlugin, IntegratorPlugin, SolverConfig, SolverPlugin, SolverState,
};
use cfd_state::{CfdState, PrimVar};
use field_core::{
    BoundarySide, FieldDefaultPlugins, FieldRegistry, FvMesh, UniformMesh, UniformMeshConfig, Vec3,
};
use grass_app::prelude::*;
use sph_cfd::volfrac::*;
use sph_core::prelude::*;

const RHO_S: f64 = 2500.0;
const RHO0: f64 = 1.2;
const P0: f64 = 1.0e5;
const MU: f64 = 1.8e-5;

/// Build a periodic 3D cloud of free SPH particles (gravity = 0 so the system
/// is strictly closed and total gas + solid momentum is an exact invariant).
fn build_closed_sph_app(dt: f64, tag: &str) -> App {
    let dump_dir = std::env::temp_dir()
        .join(format!("bench_vf_mom_{tag}"))
        .to_string_lossy()
        .into_owned();
    let toml = format!(
        "[comm]\nprocessors_x=1\nprocessors_y=1\nprocessors_z=1\n\
         [domain]\nx_low=0.0\nx_high=0.04\ny_low=0.0\ny_high=0.04\nz_low=0.0\nz_high=0.04\n\
         boundary_x=\"periodic\"\nboundary_y=\"periodic\"\nboundary_z=\"periodic\"\n\
         [neighbor]\nnewton=false\nskin_fraction=1.2\nbin_size=0.02\n\
         [sph]\n[[sph.materials]]\nname=\"grain\"\nmu_s=0.38\nmu_2=0.64\ni0=0.28\n\
         rho_s={RHO_S}\nrho_c=1500.0\nbulk_modulus=3.75e6\npoisson=0.3\nd=5e-4\nrestitution=0.7\n\
         [[sph.insert]]\nmaterial=\"grain\"\nregion_min=[0.005,0.005,0.005]\nregion_max=[0.035,0.035,0.035]\n\
         spacing=0.01\nrest_density=600.0\n\
         [output]\ndir=\"{dump_dir}\"\n\
         [[run]]\nname=\"mom\"\nsteps=1000000\ndt={dt}\n"
    );
    let mut app = App::new();
    app.add_resource(grass_io::Config::from_str(&toml));
    app.add_resource(grass_io::Input {
        filename: format!("vf_mom_{tag}"),
        output_dir: Some(dump_dir),
    });
    app.add_plugins(CorePlugins).add_plugins(SphDefaultPlugins);
    app
}

fn total_gas_momentum(parent: &App) -> [f64; 3] {
    let mut p = [0.0; 3];
    inspect_subapp_resource(parent, "cfd", |mesh: &UniformMesh| {
        inspect_subapp_resource(parent, "cfd", |reg: &FieldRegistry| {
            let state = reg.expect::<CfdState>("CfdState");
            for (c, u) in state.u.iter().enumerate().take(mesh.n_cells_total()) {
                if mesh.is_local_cell(c) {
                    let v = mesh.cell_volume(c);
                    p[0] += u.rho_u * v;
                    p[1] += u.rho_v * v;
                    p[2] += u.rho_w * v;
                }
            }
        });
    });
    p
}

fn total_sph_momentum(parent: &App) -> [f64; 3] {
    let mut p = [0.0; 3];
    inspect_subapp_resource(parent, "sph", |atoms: &Atom| {
        inspect_subapp_resource(parent, "sph", |reg: &AtomDataRegistry| {
            let sph = reg.expect::<SphAtom>("SphAtom");
            for i in 0..atoms.nlocal() as usize {
                if sph.is_boundary[i] > 0.5 {
                    continue;
                }
                let m = sph.particle_mass[i];
                p[0] += m * atoms.vel[i][0];
                p[1] += m * atoms.vel[i][1];
                p[2] += m * atoms.vel[i][2];
            }
        });
    });
    p
}

fn vec_norm(v: [f64; 3]) -> f64 {
    (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt()
}

/// Apply an exact momentum-conserving velocity kick `Δv_i = F_i * dt / m_i` on
/// SPH particles matching the exact CFD timestep `dt_cfd`, so the coupled
/// discrete momentum identity `ΔP_gas + ΔP_solid == 0` is verified without
/// any timestep mismatch between sub-Apps.
fn run_momentum_case(
    name: &str,
    law: GranularDragLaw,
    use_rk3: bool,
    integration: DragIntegration,
    kernel: DepositionKernel,
    include_pgrad: bool,
    n_steps: usize,
) -> (f64, f64, f64) {
    let cfg_mesh = UniformMeshConfig {
        nx: 8,
        ny: 8,
        nz: 8,
        ng: 2,
        bounds_lo: [0.0, 0.0, 0.0],
        bounds_hi: [0.04, 0.04, 0.04],
        ..Default::default()
    };

    // Build SPH sub-App (gravity-free, periodic). We update particle velocities
    // and positions explicitly with the exact CFD dt each step so the impulse
    // applied to SPH particles matches the exact stage-integrated CFD impulse.
    let sph = build_closed_sph_app(1e-5, name);

    let init_u = move |x: Vec3| {
        let eos = IdealGas::air();
        // Spatially varying pressure + velocity so both drag and p ∇ε / -V ∇p are active!
        let p = P0 + 15000.0 * (2.0 * PI * x[0] / 0.04).sin();
        let rho = RHO0 * (1.0 + 0.05 * (2.0 * PI * x[1] / 0.04).cos());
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
    cfd.add_plugins(FieldDefaultPlugins { mesh: cfg_mesh })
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

    // Wire with sph_substeps = 0; we advance SPH velocities/positions with exact dt_cfd below.
    let mut parent = couple_sph_cfd_volfrac(sph, cfd, RHO_S, pcfg, cfd_substeps, 0);

    // Give SPH particles initial non-zero velocity and pre-deposit porosity so
    // initial gas state U_ε = ε U_intr is consistent.
    with_subapp_resource(&parent, "sph", |atoms: &mut Atom| {
        for i in 0..atoms.nlocal() as usize {
            atoms.vel[i] = [-2.0, 1.5, -1.0];
        }
    });
    let init_pts = {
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
    with_subapp_resource(&parent, "cfd", |reg: &mut FieldRegistry| {
        // Need mesh; deposit via inspect/mutate.
        let _ = reg;
    });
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
        let _ = deposit_solid_fraction(mesh, &init_pts, &mut por, pcfg);
        let mut state = reg.expect_mut::<CfdState>("CfdState");
        for c in 0..mesh.n_cells_total() {
            state.u[c] = state.u[c] * por.eps[c];
        }
    }

    let p_gas0 = total_gas_momentum(&parent);
    let p_sph0 = total_sph_momentum(&parent);
    let p_tot0 = [
        p_gas0[0] + p_sph0[0],
        p_gas0[1] + p_sph0[1],
        p_gas0[2] + p_sph0[2],
    ];
    let scale = vec_norm(p_tot0).max(1e-30);

    let mut max_rel_err = 0.0f64;
    let mut total_gas_delta = 0.0f64;

    for _step in 0..n_steps {
        parent.run();
        let dt_cfd = inspect_subapp_resource(&parent, "cfd", |s: &SolverState| s.dt);

        // Apply exact impulse F_step * dt_cfd to SPH particles and advance positions
        // (wrapping periodically in [0, 0.04]^3 so particles cross cell boundaries!).
        let forces = inspect_subapp_resource(&parent, "sph", |ff: &SphVolFracForces| {
            (ff.atom_indices.clone(), ff.forces.clone())
        });
        let masses: Vec<f64> = inspect_subapp_resource(&parent, "sph", |reg: &AtomDataRegistry| {
            let sph = reg.expect::<SphAtom>("SphAtom");
            sph.particle_mass.clone()
        });
        with_subapp_resource(&parent, "sph", |atoms: &mut Atom| {
            for (&idx, f) in forces.0.iter().zip(forces.1.iter()) {
                let m = masses[idx];
                let tot = f.total();
                for (d, force) in tot.iter().enumerate() {
                    atoms.vel[idx][d] += force * dt_cfd / m;
                    atoms.pos[idx][d] = (atoms.pos[idx][d] + atoms.vel[idx][d] * dt_cfd)
                        .rem_euclid(0.04);
                }
            }
        });

        let p_gas = total_gas_momentum(&parent);
        let p_sph = total_sph_momentum(&parent);
        let p_tot = [
            p_gas[0] + p_sph[0],
            p_gas[1] + p_sph[1],
            p_gas[2] + p_sph[2],
        ];
        let err = vec_norm([
            p_tot[0] - p_tot0[0],
            p_tot[1] - p_tot0[1],
            p_tot[2] - p_tot0[2],
        ]) / scale;
        max_rel_err = max_rel_err.max(err);
        total_gas_delta = vec_norm([
            p_gas[0] - p_gas0[0],
            p_gas[1] - p_gas0[1],
            p_gas[2] - p_gas0[2],
        ]) / scale;
    }

    (max_rel_err, total_gas_delta, scale)
}

fn main() {
    println!("# bench_vf_momentum_conservation");

    let cases = [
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

    let mut all_ok = true;
    for (name, law, integ, drag_int, kernel, inc_pg, is_pos) in cases {
        let (max_err, gas_delta, scale) =
            run_momentum_case(name, law, integ, drag_int, kernel, inc_pg, 40);
        let ok = if is_pos {
            max_err <= 1e-12 && gas_delta > 1e-4
        } else {
            max_err >= 1e-3
        };
        all_ok &= ok;
        println!(
            "CASE,{name},{is_pos},{max_err:.6e},{gas_delta:.6e},{scale:.6e},{}",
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
