//! Gate 6 (`bench_vf_wall_jet_shields`): Incipient motion of surface grains in
//! a granular SPH bed (`dev_soil_sph`, μ(I) rheology) under a tangential
//! compressible wall jet (`dev_field_efvm` + `sph_cfd::volfrac`, Di Felice 1994
//! drag + `-V_p ∇p`), compared against the Shields (1936) / Soulsby &
//! Whitehouse (1997) threshold-of-motion criterion.
//!
//! No erosion threshold is hard-coded: grain mobilization emerges directly from
//! the coupled aerodynamic force overcoming gravitational weight and μ(I)
//! granular friction.
//!
//! References:
//! - A. Shields, *Mitt. Preuß. Versuchsanst. Wasserbau Schiffbau* **26**,
//!   Berlin (1936).
//! - R. L. Soulsby & R. J. S. Whitehouse, "Threshold of sediment motion in
//!   coastal environments," *Proc. Pacific Coasts and Ports '97*, pp. 149–154
//!   (1997): `θ_cr(D_*) = 0.30 / (1 + 1.2 D_*) + 0.055 * (1 - exp(-0.020 D_*))`.
//! - R. Di Felice, *Int. J. Multiphase Flow* **20**(1):153–159 (1994).
//!
//! Pass bands (DIRT standard, never relaxed):
//! - Gravity scaling of critical bed shear stress `τ_{b,cr} ∝ g^p` across
//!   Moon (`1.62`), Mars (`3.72`), Earth (`9.81 m/s²`): `p ∈ [0.80, 1.20]`
//!   (Shields theory: `p = 1.0`).
//! - Measured critical Shields parameter `θ_{cr,meas}` within `[0.5, 3.5] × θ_{cr,SW}`
//!   at every gravity level.
//! - Sub-threshold (`0.5 × U_cr`) stays static (`frac_mob <= 0.05`);
//!   super-threshold (`1.8 × U_cr`) erodes (`frac_mob >= 0.50`).
//! - Negative controls: severed drag (`GranularDragLaw::Zero`) at `1.8 × U_cr`
//!   yields `frac_mob == 0`; low-friction bed (`μ_s = 0.08`) lowers `τ_{b,cr}`
//!   by at least `40 %`.

use cfd_boundary::{BoundaryRegistry, Periodic, SlipWall, StructuredBoundaryPlugin};
use cfd_eos::{Eos, IdealGas};
use cfd_riemann::Hllc;
use cfd_solver::{CfdStatePlugin, IdealGasPlugin, IntegratorPlugin, SolverConfig, SolverPlugin};
use cfd_state::{CfdState, PrimVar};
use field_core::{
    BoundarySide, FieldDefaultPlugins, FieldRegistry, FvMesh, MeshScheduleSet, UniformMesh,
    UniformMeshConfig, Vec3,
};
use grass_app::prelude::*;
use grass_scheduler::Res;
use sph_cfd::reference::shields_threshold;
use sph_cfd::volfrac::*;
use sph_core::prelude::*;

const RHO_F: f64 = 1.2;
const P_OUT: f64 = 1.0e5;
const MU: f64 = 1.8e-5;
const RHO_S: f64 = 2500.0;
const D_GRAIN: f64 = 2.0e-3;
const LX: f64 = 0.04;
const LY: f64 = 0.004;
const H_BED: f64 = 0.012;
const LZ: f64 = 0.036;
const SPACING: f64 = 2.0e-3; // 1 grain diameter per SPH surface layer

/// Wall-jet driver resource maintaining tangential freeboard velocity `u_jet`
/// above `z_jet_lo` (`ε ≈ 1`) via a smooth relaxation source in `PostFlux`,
/// while leaving the bed and bed–freeboard interface (`z < z_jet_lo`) governed
/// solely by the volume-averaged compressible Euler + Di Felice drag equations.
#[derive(Clone, Copy)]
struct WallJetDrive {
    u_jet: f64,
    z_jet_lo: f64,
    tau_relax: f64,
}

fn wall_jet_drive_system(
    mesh: Res<UniformMesh>,
    reg: Res<FieldRegistry>,
    drive: Res<WallJetDrive>,
) {
    let mut state = reg.expect_mut::<CfdState>("CfdState");
    let inv_tau = 1.0 / drive.tau_relax;
    for c in 0..mesh.n_cells_total() {
        if !mesh.is_local_cell(c) {
            continue;
        }
        let z = mesh.cell_centroid(c)[2];
        if z >= drive.z_jet_lo {
            let rho = state.u[c].rho;
            let target_ru = rho * drive.u_jet;
            state.rhs[c].rho_u += (target_ru - state.u[c].rho_u) * inv_tau;
        }
    }
}

fn build_wall_jet_sph_app(g_acc: f64, mu_s: f64, dt: f64, tag: &str) -> App {
    let dump_dir = std::env::temp_dir()
        .join(format!("bench_vf_shields_{tag}"))
        .to_string_lossy()
        .into_owned();
    let bin = 4.0 * SPACING;
    let mu_2 = (mu_s + 0.26).max(mu_s * 1.5);
    let toml = format!(
        "[comm]\nprocessors_x=1\nprocessors_y=1\nprocessors_z=1\n\
         [domain]\nx_low=0.0\nx_high={LX}\ny_low=0.0\ny_high={LY}\nz_low=-0.004\nz_high={LZ}\n\
         boundary_x=\"periodic\"\nboundary_y=\"periodic\"\nboundary_z=\"fixed\"\n\
         [neighbor]\nnewton=false\nskin_fraction=1.2\nbin_size={bin}\n\
         [gravity]\ngx=0.0\ngy=0.0\ngz=-{g_acc}\n\
         [sph]\n[[sph.materials]]\nname=\"grain\"\nmu_s={mu_s}\nmu_2={mu_2}\ni0=0.28\n\
         rho_s={RHO_S}\nrho_c=1500.0\nbulk_modulus=3.75e6\npoisson=0.3\nd={D_GRAIN}\nrestitution=0.7\n\
         [[sph.insert]]\nmaterial=\"grain\"\nregion_min=[0.0,0.0,-0.004]\nregion_max=[{LX},{LY},0.0]\n\
         spacing={SPACING}\nfrozen=true\n\
         [[sph.insert]]\nmaterial=\"grain\"\nregion_min=[0.0,0.0,0.0]\nregion_max=[{LX},{LY},{H_BED}]\n\
         spacing={SPACING}\nrest_density=1500.0\n\
         [output]\ndir=\"{dump_dir}\"\n\
         [[run]]\nname=\"run\"\nsteps=10000000\ndt={dt}\n"
    );
    let mut app = App::new();
    app.add_resource(grass_io::Config::from_str(&toml));
    app.add_resource(grass_io::Input {
        filename: format!("vf_shields_{tag}"),
        output_dir: Some(dump_dir),
    });
    app.add_plugins(CorePlugins)
        .add_plugins(SphDefaultPlugins)
        .add_plugins(SphGravityPlugin);
    app
}

fn extract_sph_points_from_parent(parent: &App) -> Vec<PeriPoint> {
    let mut pts = Vec::new();
    let inv_rho_s = 1.0 / RHO_S;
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

struct WallJetResult {
    surf_vx: f64,
    frac_mobilized: f64,
    tau_b: f64,
    theta: f64,
}

fn run_wall_jet_point(
    g_acc: f64,
    mu_s: f64,
    u_jet: f64,
    law: GranularDragLaw,
    tag: &str,
) -> WallJetResult {
    let dt = 2.0e-6;
    let t0 = P_OUT / (RHO_F * R_GAS);
    let sph = build_wall_jet_sph_app(g_acc, mu_s, dt, tag);

    let cfg_mesh = UniformMeshConfig {
        nx: 10,
        ny: 1,
        nz: 12,
        ng: 2,
        bounds_lo: [0.0, 0.0, 0.0],
        bounds_hi: [LX, LY, LZ],
        ..Default::default()
    };
    let pcfg = PorosityConfig {
        kernel: DepositionKernel::Trilinear,
        wrap: BoundaryWrap {
            periodic: [true, true, false],
        },
        eps_min: 1e-6,
    };

    let mut bcs = BoundaryRegistry::default();
    bcs.set(BoundarySide::XLo, Periodic);
    bcs.set(BoundarySide::XHi, Periodic);
    bcs.set(BoundarySide::YLo, Periodic);
    bcs.set(BoundarySide::YHi, Periodic);
    bcs.set(BoundarySide::ZLo, SlipWall);
    bcs.set(BoundarySide::ZHi, SlipWall);

    // Wall jet flows above z = H_BED - SPACING (grazing the top surface layer of grains).
    let z_jet_lo = H_BED - SPACING;
    let init_gas = move |x: Vec3| {
        let eos = IdealGas::air();
        let ux = if x[2] >= z_jet_lo { u_jet } else { 0.0 };
        eos.prim_to_cons(&PrimVar::new(RHO_F, ux, 0.0, 0.0, P_OUT, t0))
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
            cfl: 0.35,
            fixed_dt: Some(dt),
            viscous: false,
        }));
    cfd.add_resource(WallJetDrive {
        u_jet,
        z_jet_lo,
        tau_relax: 2.0e-5,
    });
    cfd.add_update_system(wall_jet_drive_system, MeshScheduleSet::PostFlux);

    let mut parent = couple_sph_cfd_volfrac(sph, cfd, RHO_S, pcfg, 3, 1);
    settle_sph_bed_hydrostatic_with_config(&mut parent, HydrostaticSettleConfig::undamped(300));

    // Pre-deposit porosity & scale initial U_ε = ε U_intr.
    {
        let pts = extract_sph_points_from_parent(&parent);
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
        for c in 0..mesh.n_cells_total() {
            state.u[c] = state.u[c] * por.eps[c];
        }
    }

    // Live two-way coupled evolution: 1500 steps = 3.0 ms.
    let mut tau_sum = 0.0;
    let mut tau_cnt = 0usize;
    let area = LX * LY;
    let n_steps = 1500usize;
    for step in 0..n_steps {
        parent.run();
        if step >= n_steps / 2 {
            let fx_tot = inspect_subapp_resource(&parent, "cfd", |ff: &InterphaseForceField| {
                ff.total_step_force()[0]
            });
            tau_sum += fx_tot / area;
            tau_cnt += 1;
        }
    }

    let tau_b = tau_sum / tau_cnt.max(1) as f64;
    let theta = tau_b / ((RHO_S - RHO_F) * g_acc * D_GRAIN);

    // Measure surface-layer grain horizontal velocity (top 1.5 grain diameters).
    // Dimensionally consistent incipient-motion velocity threshold:
    //   v_onset = 0.015 * g * T  (excess acceleration a_x >= 0.015 g, i.e. Δθ ~ 0.01 above yield).
    let t_total = n_steps as f64 * dt;
    let v_mob_thresh = 0.015 * g_acc * t_total;
    let mut sum_vx = 0.0;
    let mut n_surf = 0usize;
    let mut n_mob = 0usize;
    let z_surf_cut = H_BED - 1.5 * SPACING;
    inspect_subapp_resource(&parent, "sph", |atoms: &Atom| {
        inspect_subapp_resource(&parent, "sph", |reg: &AtomDataRegistry| {
            let sph = reg.expect::<SphAtom>("SphAtom");
            for i in 0..atoms.nlocal() as usize {
                if sph.is_boundary[i] > 0.5 {
                    continue;
                }
                if atoms.pos[i][2] >= z_surf_cut {
                    let vx = atoms.vel[i][0];
                    sum_vx += vx;
                    n_surf += 1;
                    if vx > v_mob_thresh {
                        n_mob += 1;
                    }
                }
            }
        });
    });

    WallJetResult {
        surf_vx: sum_vx / n_surf.max(1) as f64,
        frac_mobilized: n_mob as f64 / n_surf.max(1) as f64,
        tau_b,
        theta,
    }
}

fn find_critical_wall_jet(g_acc: f64, mu_s: f64, label: &str) -> (f64, WallJetResult) {
    let law = GranularDragLaw::DiFelice { diameter: D_GRAIN };
    // Dimensionally consistent incipient-motion threshold: a_x = v_surf / T >= 0.015 g.
    let t_total = 1500.0 * 2.0e-6;
    let v_onset = 0.015 * g_acc * t_total;
    let (mut lo, mut hi) = (0.05f64, 15.0f64);
    let mut last_res = run_wall_jet_point(g_acc, mu_s, hi, law, &format!("{label}_init"));
    for iter in 0..8 {
        let mid = 0.5 * (lo + hi);
        let r = run_wall_jet_point(g_acc, mu_s, mid, law, &format!("{label}_{iter}"));
        if r.surf_vx < v_onset {
            lo = mid;
        } else {
            hi = mid;
            last_res = r;
        }
    }
    let u_cr = 0.5 * (lo + hi);
    let r_cr = run_wall_jet_point(g_acc, mu_s, u_cr, law, &format!("{label}_final"));
    (u_cr, if r_cr.tau_b > 0.0 { r_cr } else { last_res })
}

fn main() {
    println!("# bench_vf_wall_jet_shields");
    let mut all_ok = true;
    let mu_s_nom = 0.38;

    let gravities = [("Moon", 1.62f64), ("Mars", 3.72f64), ("Earth", 9.81f64)];
    let mut log_g = Vec::new();
    let mut log_tau = Vec::new();
    let mut u_cr_earth = 0.0f64;
    let mut tau_cr_earth = 0.0f64;

    for &(body, g) in &gravities {
        let (theta_sw, tau_sw, u_star_sw, d_star) =
            shields_threshold(RHO_F, RHO_S, g, D_GRAIN, MU);
        let (u_cr, r_cr) = find_critical_wall_jet(g, mu_s_nom, body);
        let ratio = r_cr.theta / theta_sw;
        let ok = ratio >= 0.5 && ratio <= 3.5;
        all_ok &= ok;
        log_g.push(g.ln());
        log_tau.push(r_cr.tau_b.max(1e-30).ln());
        if body == "Earth" {
            u_cr_earth = u_cr;
            tau_cr_earth = r_cr.tau_b;
        }
        println!(
            "SHIELDS,{body},{g:.2},{d_star:.2},{u_cr:.4},{:.6},{:.6},{:.6},{:.6},{u_star_sw:.4},{ratio:.4},{}",
            r_cr.tau_b,
            tau_sw,
            r_cr.theta,
            theta_sw,
            if ok { "PASS" } else { "FAIL" }
        );
    }

    // Power-law fit tau_{b,cr} ~ g^p (Shields theory: p = 1.0).
    let n = log_g.len() as f64;
    let mx = log_g.iter().sum::<f64>() / n;
    let my = log_tau.iter().sum::<f64>() / n;
    let num: f64 = log_g
        .iter()
        .zip(log_tau.iter())
        .map(|(x, y)| (x - mx) * (y - my))
        .sum();
    let den: f64 = log_g.iter().map(|x| (x - mx).powi(2)).sum();
    let p_exp = num / den;
    let ok_exp = (0.80..=1.20).contains(&p_exp);
    all_ok &= ok_exp;
    println!(
        "SCALING,tau_vs_g,{p_exp:.4},1.0000,{}",
        if ok_exp { "PASS" } else { "FAIL" }
    );

    // Sub-threshold vs super-threshold mobilization at Earth gravity.
    let law_df = GranularDragLaw::DiFelice { diameter: D_GRAIN };
    let r_sub = run_wall_jet_point(9.81, mu_s_nom, 0.5 * u_cr_earth, law_df, "earth_sub");
    let r_sup = run_wall_jet_point(9.81, mu_s_nom, 1.8 * u_cr_earth, law_df, "earth_sup");
    let ok_sub = r_sub.frac_mobilized <= 0.05;
    let ok_sup = r_sup.frac_mobilized >= 0.50;
    all_ok &= ok_sub && ok_sup;
    println!(
        "ONSET,sub_0.5x,{:.4},{:.6e},{:.4},{}",
        0.5 * u_cr_earth,
        r_sub.surf_vx,
        r_sub.frac_mobilized,
        if ok_sub { "PASS" } else { "FAIL" }
    );
    println!(
        "ONSET,sup_1.8x,{:.4},{:.6e},{:.4},{}",
        1.8 * u_cr_earth,
        r_sup.surf_vx,
        r_sup.frac_mobilized,
        if ok_sup { "PASS" } else { "FAIL" }
    );

    // Negative control 1: severed drag at 1.8 * u_cr_earth.
    let r_zero = run_wall_jet_point(
        9.81,
        mu_s_nom,
        1.8 * u_cr_earth,
        GranularDragLaw::Zero,
        "neg_zero_drag",
    );
    let ok_zero = r_zero.frac_mobilized == 0.0;
    all_ok &= ok_zero;
    println!(
        "NEG_CTRL,severed_drag,{:.6e},{:.4},{}",
        r_zero.surf_vx,
        r_zero.frac_mobilized,
        if ok_zero { "PASS" } else { "FAIL" }
    );

    // Negative control 2: low-friction bed (mu_s = 0.08 vs 0.38).
    let (u_cr_low, r_low) = find_critical_wall_jet(9.81, 0.08, "neg_low_mu");
    let drop_frac = (tau_cr_earth - r_low.tau_b) / tau_cr_earth.max(1e-30);
    let ok_low = drop_frac >= 0.40;
    all_ok &= ok_low;
    println!(
        "NEG_CTRL,low_friction,{u_cr_low:.4},{:.6},{drop_frac:.4},{}",
        r_low.tau_b,
        if ok_low { "PASS" } else { "FAIL" }
    );

    if all_ok {
        println!("VERDICT,PASS");
    } else {
        println!("VERDICT,FAIL");
        std::process::exit(1);
    }
}
