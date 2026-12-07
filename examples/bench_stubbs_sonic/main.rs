//! Stubbs (2024) / Stubbs & Mehta (2025) sonic-nozzle cratering benchmark (`bench_stubbs_sonic`).
//!
//! First compressible-jet plume-surface interaction (PSI) crater validation gate
//! in `dev_couple_sph_cfd` (`sph_cfd::volfrac`), coupling a 3-D volume-averaged
//! compressible Euler solver (`dev_field_efvm` + `peri_cfd`, HLLC + Minmod +
//! TVD-RK3, no low-Mach preconditioning) to a continuum μ(I) granular SPH bed
//! (`dev_soil_sph`, never discrete DEM) via Di Felice (1994) interphase drag
//! and `-V_p ∇p` pressure-gradient forcing.
//!
//! ## Primary References
//! - D. C. Stubbs, "An Experimental Investigation of Crater Formation Physics
//!   During Plume-Surface Interactions Using Non-Intrusive Measurement
//!   Techniques," Ph.D. Dissertation, Auburn University, Aug. 2024,
//!   `https://etd.auburn.edu/handle/10415/9325` (Ch. 2 Table 2.4, Sec. 2.1.1;
//!   Ch. 5 Figs. 5.1, 5.13, 5.16, 5.17).
//! - D. C. Stubbs & M. Mehta, "A Data-Derived Scaling Approach for Plume-Surface
//!   Interaction Crater Formation," NASA NTRS 20250011216 (2025), Sec. IV.A Fig. 7.
//! - D. C. Stubbs et al., "The Effect of Reduced Ambient Pressure on
//!   Plume-Surface Interaction Cratering Dynamics," *AIAA Journal* **63**(3):
//!   1062–1077 (2025), doi:10.2514/1.J064431.
//! - S. Crist, P. M. Sherman & D. R. Glass, *AIAA J.* **4**(1):68–71 (1966) and
//!   H. Ashkenas & F. S. Sherman, NASA-CR-60423 (1966) (Mach-disk standoff).
//!
//! No erosion threshold or empirical scour-rate law is hard-coded: crater
//! excavation emerges directly from interphase drag and pressure-gradient forces.

use std::any::TypeId;
use std::f64::consts::PI;
use std::fs::{self, File};
use std::io::{BufWriter, Write};
use std::path::PathBuf;
use std::time::Instant;

use cfd_boundary::{BoundaryRegistry, SlipWall, SupersonicOutflow};
use cfd_eos::{Eos, EosResource, IdealGas};
use cfd_riemann::Hllc;
use cfd_solver::{CfdStatePlugin, IdealGasPlugin, IntegratorPlugin, SolverConfig, SolverPlugin};
use cfd_state::{CfdState, ConsVar, PrimVar};
use field_core::{
    BoundarySide, FieldDefaultPlugins, FieldRegistry, FvMesh, MeshScheduleSet, StructuredMesh,
    UniformMesh, UniformMeshConfig, Vec3,
};
use grass_app::prelude::*;
use grass_multi::SubApps;
use grass_scheduler::Res;
use sph_cfd::volfrac::*;
use sph_core::prelude::*;

// ─── Experimental constants (Stubbs 2024 Table 2.4 & Sec. 2.1.1) ──────────────

/// Constant-area sonic nozzle inner diameter D = 4.93 mm (CITED: Stubbs 2024 Table 2.4).
const D_NOZZLE: f64 = 4.93e-3;
const R_NOZZLE: f64 = 0.5 * D_NOZZLE;
#[cfg(test)]
const A_NOZZLE: f64 = PI * R_NOZZLE * R_NOZZLE;

/// Air thermodynamic constants (CITED: Stubbs 2024 Table 2.4).
const GAMMA_AIR: f64 = 1.4;
const R_AIR: f64 = 287.058;
/// Ambient atmospheric pressure p_amb = 101.325 kPa (CITED: 101 kPa / 1 atm).
const P_AMB: f64 = 101_325.0;
/// Nozzle stagnation temperature T_0 = 294.0 K (CITED: Stubbs 2024 Table 2.4).
const T_STAG: f64 = 294.0;
/// Air dynamic viscosity μ = 1.81e-5 Pa·s (standard dry air at 294 K).
const MU_GAS: f64 = 1.81e-5;
/// Earth gravity g = 9.81 m/s² (CITED).
const G_EARTH: f64 = 9.81;

/// Sand grain diameter d_p = 725 µm (midpoint of CITED 600–850 µm ASTM C 778 quartz sand).
const D_GRAIN: f64 = 7.25e-4;
/// Quartz grain mineral density ρ_s = 2650 kg/m³ (CITED: Stubbs 2024 Sec. 2.1.1).
const RHO_S: f64 = 2650.0;
/// Initial sand bulk density ρ_b = 1650 kg/m³ (CITED: Stubbs 2024 Sec. 2.1.1, ε_0 ≈ 0.377).
const RHO_B: f64 = 1650.0;

/// Cohesionless dry quartz sand μ(I) rheology (ASSUMED: standard quartz sand, matching bench_metzger_scour).
const MU_S: f64 = 0.65;
const MU_2: f64 = 0.91;
const I0_RHEO: f64 = 0.28;
/// Weakly compressible SPH bulk modulus K = 5.0e4 Pa (c_sph ≈ 5.5 m/s, ASSUMED).
const BULK_MODULUS: f64 = 5.0e4;

/// Horizontal domain half-width [m] (20 cm × 20 cm box, contains Stubbs craters r ≈ 4–6 cm).
const HALF_XY: f64 = 0.10;
/// Initial granular bed depth [m] (7.2 cm; avoids rigid-floor contact for d ≤ 5 cm).
const H_BED: f64 = 0.072;

// ─── Compressible nozzle exit thermodynamics ──────────────────────────────────

#[allow(dead_code)]
#[derive(Clone, Copy, Debug)]
struct CompressibleNozzleState {
    mdot_kg_s: f64,
    mach_e: f64,
    u_e: f64,
    t_e: f64,
    p_e: f64,
    rho_e: f64,
    p0_e: f64,
    thrust_n: f64,
    choked: bool,
}

impl CompressibleNozzleState {
    /// Compute choked sonic exit state (`M_e = 1.0`, `u_e = const ≈ 313.8 m/s`) for
    /// target mass flow `mdot_kg_s` through Stubbs's constant-area sonic nozzle
    /// (`D = 4.93 mm`, `T_0 = 294 K`, `p_amb = 101.325 kPa`).
    ///
    /// Per Stubbs (2024, Tables 2.1 & 2.4) and Stubbs & Mehta (NASA NTRS 20250011216,
    /// Sec. IV.A Eq. 21), all three atmospheric operating points (`30/40/50 psia`,
    /// `ṁ = 5.2/7.0/8.5 g/s`) operate with a choked sonic exit (`M_e = 1`, `T_e = 245 K`,
    /// `u_e ≈ 314 m/s = const`), so exit momentum thrust scales linearly with mass flow
    /// (`J = ṁ u_e ∝ ṁ`). For `ṁ <= ṁ*(p_amb)`, the exit static pressure is `p_amb` with
    /// effective sonic discharge area `A_eff = ṁ / (ρ* u*) <= A_nozzle`; for
    /// `ṁ > ṁ*(p_amb)`, the exit is underexpanded (`p_e > p_amb`).
    fn from_mdot(mdot_kg_s: f64, d_noz: f64, p_amb: f64, t0: f64) -> Self {
        let area = 0.25 * PI * d_noz * d_noz;
        let g = GAMMA_AIR;
        let mach_e = 1.0;
        let factor = 1.0 + 0.5 * (g - 1.0) * mach_e * mach_e;
        let t_e = t0 / factor;
        let a_e = (g * R_AIR * t_e).sqrt();
        let u_e = mach_e * a_e;
        let rho_sonic_amb = p_amb / (R_AIR * t_e);
        let mdot_ideal_amb = rho_sonic_amb * u_e * area;
        let (p_e, rho_e, thrust_n) = if mdot_kg_s <= mdot_ideal_amb {
            (p_amb, rho_sonic_amb, mdot_kg_s * u_e)
        } else {
            let p_e = p_amb * (mdot_kg_s / mdot_ideal_amb);
            let rho_e = p_e / (R_AIR * t_e);
            let thrust_n = mdot_kg_s * u_e + (p_e - p_amb) * area;
            (p_e, rho_e, thrust_n)
        };
        let p0_e = p_e * factor.powf(g / (g - 1.0));
        Self {
            mdot_kg_s,
            mach_e,
            u_e,
            t_e,
            p_e,
            rho_e,
            p0_e,
            thrust_n,
            choked: true,
        }
    }

    /// Compute choked sonic exit state for a given nozzle pressure ratio `npr = p0 / p_amb`.
    fn from_npr(npr: f64, d_noz: f64, p_amb: f64, t0: f64) -> Self {
        let area = 0.25 * PI * d_noz * d_noz;
        let g = GAMMA_AIR;
        let crit = (0.5 * (g + 1.0)).powf(g / (g - 1.0));
        let p0_e = npr * p_amb;
        let (mach_e, p_e, choked) = if npr >= crit {
            (1.0, p0_e / crit, true)
        } else {
            let m2 = (2.0 / (g - 1.0)) * (npr.powf((g - 1.0) / g) - 1.0).max(0.0);
            (m2.sqrt(), p_amb, false)
        };
        let factor = 1.0 + 0.5 * (g - 1.0) * mach_e * mach_e;
        let t_e = t0 / factor;
        let a_e = (g * R_AIR * t_e).sqrt();
        let u_e = mach_e * a_e;
        let rho_e = p_e / (R_AIR * t_e);
        let mdot_kg_s = rho_e * u_e * area;
        let thrust_n = mdot_kg_s * u_e + (p_e - p_amb) * area;
        Self {
            mdot_kg_s,
            mach_e,
            u_e,
            t_e,
            p_e,
            rho_e,
            p0_e,
            thrust_n,
            choked,
        }
    }
}

// ─── CLI configuration ───────────────────────────────────────────────────────

#[derive(Clone, Debug)]
struct RunArgs {
    mdot_gs: f64,
    h_over_d: f64,
    nx: usize,
    nz: usize,
    spacing: f64,
    t_end: f64,
    dt_sph: f64,
    couple_dt: f64,
    cfd_substeps: usize,
    cfd_init_substeps: usize,
    severed_drag: bool,
    underexpanded_check: bool,
    npr: f64,
    out_csv: Option<PathBuf>,
    profile_csv: Option<PathBuf>,
    out_json: Option<PathBuf>,
    max_secs: f64,
    tag: String,
}

impl Default for RunArgs {
    fn default() -> Self {
        Self {
            mdot_gs: 8.5,
            h_over_d: 55.0,
            nx: 24,
            nz: 32,
            spacing: 0.008,
            t_end: 1.0,
            dt_sph: 6.0e-5,
            couple_dt: 0.005,
            cfd_substeps: 24,
            cfd_init_substeps: 160,
            severed_drag: false,
            underexpanded_check: false,
            npr: 3.5,
            out_csv: None,
            profile_csv: None,
            out_json: None,
            max_secs: 600.0,
            tag: "mdot8p5_h55D".to_string(),
        }
    }
}

fn parse_args() -> RunArgs {
    let mut cfg = RunArgs::default();
    let args: Vec<String> = std::env::args().collect();
    let mut i = 1;
    while i < args.len() {
        match args[i].as_str() {
            "--mdot-gs" => {
                i += 1;
                cfg.mdot_gs = args[i].parse().expect("--mdot-gs");
            }
            "--h-over-d" => {
                i += 1;
                cfg.h_over_d = args[i].parse().expect("--h-over-d");
            }
            "--nx" => {
                i += 1;
                cfg.nx = args[i].parse().expect("--nx");
            }
            "--nz" => {
                i += 1;
                cfg.nz = args[i].parse().expect("--nz");
            }
            "--spacing" => {
                i += 1;
                cfg.spacing = args[i].parse().expect("--spacing");
            }
            "--t-end" => {
                i += 1;
                cfg.t_end = args[i].parse().expect("--t-end");
            }
            "--dt-sph" => {
                i += 1;
                cfg.dt_sph = args[i].parse().expect("--dt-sph");
            }
            "--couple-dt" => {
                i += 1;
                cfg.couple_dt = args[i].parse().expect("--couple-dt");
            }
            "--cfd-substeps" => {
                i += 1;
                cfg.cfd_substeps = args[i].parse().expect("--cfd-substeps");
            }
            "--cfd-init-substeps" => {
                i += 1;
                cfg.cfd_init_substeps = args[i].parse().expect("--cfd-init-substeps");
            }
            "--severed-drag" => {
                cfg.severed_drag = true;
            }
            "--underexpanded-check" => {
                cfg.underexpanded_check = true;
            }
            "--npr" => {
                i += 1;
                cfg.npr = args[i].parse().expect("--npr");
            }
            "--out-csv" => {
                i += 1;
                cfg.out_csv = Some(PathBuf::from(&args[i]));
            }
            "--profile-csv" => {
                i += 1;
                cfg.profile_csv = Some(PathBuf::from(&args[i]));
            }
            "--out-json" => {
                i += 1;
                cfg.out_json = Some(PathBuf::from(&args[i]));
            }
            "--max-secs" => {
                i += 1;
                cfg.max_secs = args[i].parse().expect("--max-secs");
            }
            "--tag" => {
                i += 1;
                cfg.tag = args[i].clone();
            }
            other => panic!("Unknown argument: {other}"),
        }
        i += 1;
    }
    cfg
}

// ─── Momentum-conserving compressible sonic-jet BC on ZHi ─────────────────────

#[derive(Clone, Debug)]
struct SonicNozzleBc {
    noz: CompressibleNozzleState,
    /// Per-(ix, iy) velocity scale factor normalized so the discrete Cartesian
    /// patch delivers exact compressible thrust `J = mdot * u_e + (p_e - p_amb) * A_e`.
    vel_scale: Vec<f64>,
    nx: usize,
    ny: usize,
}

impl SonicNozzleBc {
    fn new(mesh: &UniformMesh, dx: f64, dy: f64, noz: CompressibleNozzleState) -> Self {
        let [nx, ny, _nz] = mesh.dims();
        let ng = mesh.n_ghost();
        let mut frac = vec![0.0; nx * ny];
        let nsub = 16usize;
        let sub_w = 1.0 / ((nsub * nsub) as f64);
        let mut mom_sum = 0.0;
        for iy in 0..ny {
            for ix in 0..nx {
                let c = mesh.idx_raw(ix + ng, iy + ng, ng);
                let ctr = mesh.cell_centroid(c);
                let x0 = ctr[0] - 0.5 * dx;
                let y0 = ctr[1] - 0.5 * dy;
                let mut f = 0.0;
                for sy in 0..nsub {
                    let yy = y0 + (sy as f64 + 0.5) * dy / (nsub as f64);
                    for sx in 0..nsub {
                        let xx = x0 + (sx as f64 + 0.5) * dx / (nsub as f64);
                        if xx * xx + yy * yy <= R_NOZZLE * R_NOZZLE {
                            f += sub_w;
                        }
                    }
                }
                frac[iy * nx + ix] = f;
                mom_sum += f * f * dx * dy;
            }
        }
        // Solve for `norm` so the discrete ZHi ghost patch delivers exact target
        // compressible thrust `J = sum((rho_static * w_jet^2 + (p_static - P_AMB)) * dx * dy)`
        // using the exact thermodynamic state applied in `sonic_nozzle_bc_system`.
        let cp = GAMMA_AIR * R_AIR / (GAMMA_AIR - 1.0);
        let eval_thrust = |norm: f64| -> f64 {
            let mut j = 0.0;
            for &f in &frac {
                if f <= 0.0 {
                    continue;
                }
                let s = (f * norm).min(1.0);
                let w = noz.u_e * s;
                let t_s = (T_STAG - 0.5 * w * w / cp).max(0.5 * noz.t_e);
                let p_s = if noz.choked {
                    P_AMB + (noz.p_e - P_AMB) * s
                } else {
                    P_AMB
                };
                let rho_s = p_s / (R_AIR * t_s);
                j += (rho_s * w * w + (p_s - P_AMB)) * dx * dy;
            }
            j
        };
        let norm = if mom_sum > 0.0 {
            let mut lo = 0.0_f64;
            let mut hi = (noz.thrust_n / ((P_AMB / (R_AIR * T_STAG)) * noz.u_e * noz.u_e * mom_sum))
                .sqrt()
                .max(1.0)
                * 2.0;
            while eval_thrust(hi) < noz.thrust_n && hi < 1e6 {
                hi *= 2.0;
            }
            for _ in 0..64 {
                let mid = 0.5 * (lo + hi);
                if eval_thrust(mid) < noz.thrust_n {
                    lo = mid;
                } else {
                    hi = mid;
                }
            }
            0.5 * (lo + hi)
        } else {
            1.0
        };
        let vel_scale: Vec<f64> = frac.into_iter().map(|f| (f * norm).min(1.0)).collect();
        Self {
            noz,
            vel_scale,
            nx,
            ny,
        }
    }
}

/// Apply compressible sonic/transonic nozzle inflow on `ZHi` ghost cells.
fn sonic_nozzle_bc_system(
    mesh: Res<UniformMesh>,
    reg: Res<FieldRegistry>,
    eos_res: Res<EosResource>,
    nozzle: Res<SonicNozzleBc>,
) {
    let mut state = reg.expect_mut::<CfdState>("CfdState");
    let por = reg.expect::<PorosityField>("PorosityField");
    let eos = eos_res.0.as_ref();
    let [_, _, nz] = mesh.dims();
    let ng = mesh.n_ghost();
    let noz = nozzle.noz;
    for iy in 0..nozzle.ny {
        for ix in 0..nozzle.nx {
            let scale = nozzle.vel_scale[iy * nozzle.nx + ix];
            if scale <= 1e-6 {
                continue;
            }
            let c_int = mesh.idx_raw(ix + ng, iy + ng, ng + nz - 1);
            let eps = por.eps[c_int].clamp(1e-6, 1.0);
            let w_jet = -noz.u_e * scale;
            // Isentropic static temperature & density consistent with T_0 and w_jet
            let cp = GAMMA_AIR * R_AIR / (GAMMA_AIR - 1.0);
            let t_static = (T_STAG - 0.5 * w_jet * w_jet / cp).max(0.5 * noz.t_e);
            let p_static = if noz.choked {
                P_AMB + (noz.p_e - P_AMB) * scale
            } else {
                P_AMB
            };
            let rho_static = p_static / (R_AIR * t_static);
            let ghost_intr = eos.prim_to_cons(&PrimVar::new(
                rho_static,
                0.0,
                0.0,
                w_jet,
                p_static,
                t_static,
            ));
            let ghost_eps = ghost_intr * eps;
            for g in 0..ng {
                let c_ghost = mesh.idx_raw(ix + ng, iy + ng, ng + nz + g);
                state.u[c_ghost] = ghost_eps;
            }
        }
    }
}

// ─── Underexpanded sonic free-jet Mach-disk verification (Gate 1) ─────────────

#[derive(Clone, Copy)]
struct UnderexpandedPlenum {
    throat: ConsVar,
    ambient: ConsVar,
    z_exit: f64,
    r_noz: f64,
}

fn underexpanded_plenum_system(
    mesh: Res<UniformMesh>,
    reg: Res<FieldRegistry>,
    plenum: Res<UnderexpandedPlenum>,
) {
    let mut state = reg.expect_mut::<CfdState>("CfdState");
    for c in 0..mesh.n_cells_total() {
        if !mesh.is_local_cell(c) {
            continue;
        }
        let p = mesh.cell_centroid(c);
        if p[2] > plenum.z_exit {
            let r = (p[0] * p[0] + p[1] * p[1]).sqrt();
            state.u[c] = if r < plenum.r_noz {
                plenum.throat
            } else {
                plenum.ambient
            };
        }
    }
}

fn run_underexpanded_check(cfg: &RunArgs) {
    let t0 = Instant::now();
    let npr = cfg.npr;
    let noz = CompressibleNozzleState::from_npr(npr, D_NOZZLE, P_AMB, T_STAG);
    assert!(
        noz.choked,
        "underexpanded check requires choked NPR >= 1.893, got {npr}"
    );

    // Quarter-domain around nozzle axis (x >= 0, y >= 0), jet firing downward along -z.
    // Resolution: 4 cells per D_NOZZLE (h = 1.2325 mm), domain 3.5D × 3.5D × 7.5D.
    let cells_per_d = 4usize;
    let h = D_NOZZLE / (cells_per_d as f64);
    let nx = 14usize; // 3.5 D
    let ny = 14usize;
    let nz_flow = 24usize; // 6.0 D downstream
    let nz_plen = 6usize; // 1.5 D clamped plenum block at top
    let nz = nz_flow + nz_plen;
    let z_exit = (nz_flow as f64) * h;

    let cfg_mesh = UniformMeshConfig {
        nx,
        ny,
        nz,
        ng: 2,
        bounds_lo: [0.0, 0.0, 0.0],
        bounds_hi: [(nx as f64) * h, (ny as f64) * h, (nz as f64) * h],
        ..Default::default()
    };

    let eos = IdealGas::air();
    let rho_amb = P_AMB / (R_AIR * T_STAG);
    let ambient_cons = eos.prim_to_cons(&PrimVar::new(rho_amb, 0.0, 0.0, 0.0, P_AMB, T_STAG));
    let throat_cons = eos.prim_to_cons(&PrimVar::new(
        noz.rho_e, 0.0, 0.0, -noz.u_e, noz.p_e, noz.t_e,
    ));

    let mut bcs = BoundaryRegistry::default();
    let outlet = BackPressureOutlet {
        p_out: P_AMB,
        r_gas: R_AIR,
    };
    bcs.set(BoundarySide::XLo, SlipWall);
    bcs.set(BoundarySide::YLo, SlipWall);
    bcs.set(BoundarySide::XHi, outlet);
    bcs.set(BoundarySide::YHi, outlet);
    bcs.set(BoundarySide::ZLo, SupersonicOutflow);
    bcs.set(BoundarySide::ZHi, outlet);

    let init_gas = move |_x: Vec3| ambient_cons;
    let mut app = App::new();
    app.add_plugins(FieldDefaultPlugins { mesh: cfg_mesh })
        .add_plugins(CfdStatePlugin::new(init_gas))
        .add_plugins(IdealGasPlugin)
        .add_plugins(PorosityPlugin::pure_gas())
        .add_plugins(VolumeAveragedBoundaryPlugin::<UniformMesh>::new(bcs))
        .add_plugins(IntegratorPlugin::rk3())
        .add_plugins(VolumeAveragedMusclPlugin::<UniformMesh>::new(
            Hllc,
            IntrinsicLimiter::Minmod,
        ))
        .add_plugins(SolverPlugin::<UniformMesh>::new(SolverConfig {
            cfl: 0.40,
            fixed_dt: None,
            viscous: false,
        }));
    app.add_resource(UnderexpandedPlenum {
        throat: throat_cons,
        ambient: ambient_cons,
        z_exit,
        r_noz: R_NOZZLE,
    });
    app.add_update_system(underexpanded_plenum_system, MeshScheduleSet::PostUpdate);
    app.prepare();

    // Measure effective staircased orifice diameter D_eff (quarter-circle -> multiply by 4)
    let d_eff = {
        let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
        let mut n_orifice = 0usize;
        let ng = mesh.n_ghost();
        let iz_p = ng + nz_flow;
        for iy in 0..ny {
            for ix in 0..nx {
                let c = mesh.idx_raw(ix + ng, iy + ng, iz_p);
                let p = mesh.cell_centroid(c);
                if (p[0] * p[0] + p[1] * p[1]).sqrt() < R_NOZZLE {
                    n_orifice += 1;
                }
            }
        }
        let area_full = 4.0 * (n_orifice as f64) * h * h;
        (4.0 * area_full / PI).sqrt()
    };

    let n_steps = 450usize;
    let mut min_p_all = f64::INFINITY;
    let mut min_rho_all = f64::INFINITY;
    let mut n_nonphys = 0usize;

    for _step in 0..n_steps {
        app.run();
        let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
        let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
        let eos_res = app.get_resource_ref::<EosResource>().unwrap();
        let state = reg.expect::<CfdState>("CfdState");
        let eos_ref = eos_res.0.as_ref();
        for c in 0..mesh.n_cells_total() {
            if !mesh.is_local_cell(c) {
                continue;
            }
            let p = eos_ref.pressure(&state.u[c]);
            let rho = state.u[c].rho;
            if !p.is_finite() || !rho.is_finite() || p <= 0.0 || rho <= 0.0 {
                n_nonphys += 1;
            } else {
                min_p_all = min_p_all.min(p);
                min_rho_all = min_rho_all.min(rho);
            }
        }
    }

    // Extract centerline Mach profile downstream of z_exit (s = z_exit - z > 0)
    let mut profile: Vec<(f64, f64, f64)> = Vec::new();
    {
        let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
        let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
        let eos_res = app.get_resource_ref::<EosResource>().unwrap();
        let state = reg.expect::<CfdState>("CfdState");
        let eos_ref = eos_res.0.as_ref();
        let ng = mesh.n_ghost();
        for iz in (0..nz_flow).rev() {
            let c = mesh.idx_raw(ng, ng, iz + ng);
            let ctr = mesh.cell_centroid(c);
            let s = z_exit - ctr[2];
            let prim = eos_ref.cons_to_prim(&state.u[c]);
            let a = eos_ref.sound_speed(&state.u[c]).max(1e-12);
            let spd = (prim.u * prim.u + prim.v * prim.v + prim.w * prim.w).sqrt();
            let mach = spd / a;
            profile.push((s / d_eff, mach, prim.p));
        }
    }

    // Locate Mach peak and steepest negative dM/ds (shock center) downstream of peak
    let mut i_peak = 0usize;
    let mut m_max = 0.0f64;
    for (idx, &(_, m, _)) in profile.iter().enumerate() {
        if m > m_max {
            m_max = m;
            i_peak = idx;
        }
    }
    let mut i_shock = i_peak + 1;
    let mut min_dm = 0.0f64;
    for idx in (i_peak + 1)..profile.len().saturating_sub(1) {
        let dm = profile[idx + 1].1 - profile[idx - 1].1;
        if dm < min_dm {
            min_dm = dm;
            i_shock = idx;
        }
    }
    let xm_over_deff = profile[i_shock.min(profile.len() - 1)].0;
    let c_mid = 0.5 * (1.0 / 2.4_f64.sqrt() + 0.67);
    let xm_ref = c_mid * npr.sqrt();
    let rel_err = (xm_over_deff - xm_ref).abs() / xm_ref;

    if let Some(p) = cfg.out_csv.as_ref() {
        if let Some(par) = p.parent() {
            let _ = fs::create_dir_all(par);
        }
        let mut w = BufWriter::new(File::create(p).expect("create underexpanded csv"));
        writeln!(w, "s_over_deff,mach,p_pa").unwrap();
        for &(sd, m, pr) in &profile {
            writeln!(w, "{sd:.6},{m:.6},{pr:.3}").unwrap();
        }
    }
    if let Some(p) = cfg.out_json.as_ref() {
        if let Some(par) = p.parent() {
            let _ = fs::create_dir_all(par);
        }
        let host = std::env::var("MAC_RUN_HOST")
            .or_else(|_| std::env::var("HOSTNAME"))
            .unwrap_or_else(|_| "unknown".to_string());
        let json = format!(
            "{{\n  \"host\": \"{host}\",\n  \"npr\": {npr:.4},\n  \"d_nozzle_m\": {D_NOZZLE:.6},\n  \"d_eff_m\": {d_eff:.6},\n  \"m_max\": {m_max:.5},\n  \"xm_over_deff\": {xm_over_deff:.5},\n  \"xm_ref_crist_ashkenas\": {xm_ref:.5},\n  \"rel_err\": {rel_err:.5},\n  \"min_p_pa\": {min_p_all:.3},\n  \"min_rho\": {min_rho_all:.6},\n  \"n_nonphys\": {n_nonphys},\n  \"wall_s\": {:.2}\n}}\n",
            t0.elapsed().as_secs_f64()
        );
        fs::write(p, json).expect("write underexpanded json");
    }

    println!(
        "UNDEREXPANDED_CHECK npr={npr:.2} d_eff/D={:.3} M_max={m_max:.3} x_M/D_eff={xm_over_deff:.3} ref={xm_ref:.3} rel_err={:.1}% min_p={min_p_all:.1}Pa n_nonphys={n_nonphys} wall={:.1}s",
        d_eff / D_NOZZLE,
        rel_err * 100.0,
        t0.elapsed().as_secs_f64()
    );
}

// ─── SPH granular bed builder ────────────────────────────────────────────────

fn build_sph_bed_app(cfg: &RunArgs, h_jet: f64) -> App {
    let dump_dir = std::env::temp_dir()
        .join(format!("bench_stubbs_sonic_{}", cfg.tag))
        .to_string_lossy()
        .into_owned();
    let sp = cfg.spacing;
    let bin = 3.5 * sp;
    let floor_lo = -H_BED - 2.0 * sp;
    // Generous ceiling above nozzle exit so ejected grains never escape the SPH domain.
    let z_dom_hi = h_jet + 0.30;

    let toml = format!(
        "[comm]\nprocessors_x=1\nprocessors_y=1\nprocessors_z=1\n\
         [domain]\nx_low=-{HALF_XY}\nx_high={HALF_XY}\ny_low=-{HALF_XY}\ny_high={HALF_XY}\n\
         z_low={floor_lo}\nz_high={z_dom_hi}\n\
         boundary_x=\"periodic\"\nboundary_y=\"periodic\"\nboundary_z=\"fixed\"\n\
         [neighbor]\nnewton=false\nskin_fraction=1.2\nbin_size={bin}\n\
         [gravity]\ngx=0.0\ngy=0.0\ngz=-{G_EARTH}\n\
         [sph]\n[[sph.materials]]\nname=\"sand\"\nmu_s={MU_S}\nmu_2={MU_2}\ni0={I0_RHEO}\n\
         rho_s={RHO_S}\nrho_c={RHO_B}\nbulk_modulus={BULK_MODULUS}\npoisson=0.3\nd={D_GRAIN}\nrestitution=0.7\n\
         [[sph.insert]]\nmaterial=\"sand\"\nregion_min=[-{HALF_XY},-{HALF_XY},{floor_lo}]\n\
         region_max=[{HALF_XY},{HALF_XY},-{H_BED}]\nspacing={sp}\nfrozen=true\n\
         [[sph.insert]]\nmaterial=\"sand\"\nregion_min=[-{HALF_XY},-{HALF_XY},-{H_BED}]\n\
         region_max=[{HALF_XY},{HALF_XY},0.0]\nspacing={sp}\nrest_density={RHO_B}\n\
         [output]\ndir=\"{dump_dir}\"\n\
         [[run]]\nname=\"run\"\nsteps=10000000\ndt={dt}\n",
        dt = cfg.dt_sph,
    );

    let mut app = App::new();
    app.add_resource(grass_io::Config::from_str(&toml));
    app.add_resource(grass_io::Input {
        filename: format!("stubbs_sonic_{}", cfg.tag),
        output_dir: Some(dump_dir),
    });
    app.add_plugins(CorePlugins)
        .add_plugins(SphDefaultPlugins)
        .add_plugins(SphGravityPlugin);
    app
}

// ─── Crater diagnostics (depth, width, volume, mass conservation) ────────────

struct CraterMetrics {
    depth_m: f64,
    width_m: f64,
    volume_m3: f64,
    mass_free_kg: f64,
    n_free: usize,
    n_eroded: usize,
    z_profile_x: Vec<(f64, f64)>,
}

fn measure_crater(parent: &App, spacing: f64, z0_bed: f64) -> CraterMetrics {
    let col_w = (1.25 * spacing).max(0.008);
    let nx_b = ((2.0 * HALF_XY) / col_w).round() as usize;
    let ny_b = nx_b;
    let dz_b = spacing;
    let nz_b = ((H_BED + 0.020) / dz_b).ceil() as usize;

    let mut counts = vec![0usize; nx_b * ny_b * nz_b];
    let mut mass_free_kg = 0.0;
    let mut n_free = 0usize;
    let mut n_eroded = 0usize;
    let cell_vol = col_w * col_w * dz_b;
    let mut v_p_sum = 0.0;

    inspect_subapp_resource(parent, "sph", |atoms: &Atom| {
        inspect_subapp_resource(parent, "sph", |reg: &AtomDataRegistry| {
            let sph = reg.expect::<SphAtom>("SphAtom");
            for i in 0..atoms.nlocal() as usize {
                if sph.is_boundary[i] > 0.5 {
                    continue;
                }
                let p = atoms.pos[i];
                let v = atoms.vel[i];
                let m = sph.particle_mass[i];
                mass_free_kg += m;
                v_p_sum += m / RHO_S;
                n_free += 1;
                let speed = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
                if p[2] > z0_bed + spacing || speed > 0.05 {
                    n_eroded += 1;
                }
                let ix = ((p[0] + HALF_XY) / col_w).floor() as isize;
                let iy = ((p[1] + HALF_XY) / col_w).floor() as isize;
                let iz = ((p[2] + H_BED) / dz_b).floor() as isize;
                if ix >= 0
                    && (ix as usize) < nx_b
                    && iy >= 0
                    && (iy as usize) < ny_b
                    && iz >= 0
                    && (iz as usize) < nz_b
                {
                    counts[(iy as usize * nx_b + ix as usize) * nz_b + iz as usize] += 1;
                }
            }
        });
    });

    let mean_vp = if n_free > 0 {
        v_p_sum / (n_free as f64)
    } else {
        spacing.powi(3) * 0.62
    };
    let phi_thresh = 0.18;

    let mut z_bed = vec![-H_BED; nx_b * ny_b];
    for iy in 0..ny_b {
        for ix in 0..nx_b {
            let base = (iy * nx_b + ix) * nz_b;
            let mut top_z = -H_BED;
            let mut prev_phi = 0.0;
            for iz in 0..nz_b {
                let phi = (counts[base + iz] as f64) * mean_vp / cell_vol;
                if phi >= phi_thresh {
                    top_z = -H_BED + (iz as f64 + 0.5) * dz_b;
                    prev_phi = phi;
                } else if iz > 0 {
                    let denom = (prev_phi - phi).max(1e-12);
                    let frac = ((prev_phi - phi_thresh) / denom).clamp(0.0, 1.0);
                    top_z = -H_BED + ((iz as f64 - 0.5) + frac) * dz_b;
                    break;
                }
            }
            z_bed[iy * nx_b + ix] = top_z;
        }
    }

    // Centerline depth (deepest column within r <= 1.5 * col_w)
    let r_center = (1.5 * col_w).max(0.012);
    let mut min_z_center = z0_bed;
    for iy in 0..ny_b {
        let cy = -HALF_XY + (iy as f64 + 0.5) * col_w;
        for ix in 0..nx_b {
            let cx = -HALF_XY + (ix as f64 + 0.5) * col_w;
            if (cx * cx + cy * cy).sqrt() <= r_center {
                min_z_center = min_z_center.min(z_bed[iy * nx_b + ix]);
            }
        }
    }
    let depth_m = (z0_bed - min_z_center).max(0.0);

    // Crater volume and outer diameter where depression > max(0.15 * depth, 0.3 * spacing)
    let dep_cut = (0.15 * depth_m).max(0.3 * spacing);
    let mut volume_m3 = 0.0;
    let mut r_outer = 0.0f64;
    for iy in 0..ny_b {
        let cy = -HALF_XY + (iy as f64 + 0.5) * col_w;
        for ix in 0..nx_b {
            let cx = -HALF_XY + (ix as f64 + 0.5) * col_w;
            let dep = z0_bed - z_bed[iy * nx_b + ix];
            if dep > dep_cut {
                volume_m3 += dep * col_w * col_w;
                let r = (cx * cx + cy * cy).sqrt();
                if r > r_outer {
                    r_outer = r;
                }
            }
        }
    }
    let width_m = 2.0 * r_outer;

    let iy0 = ny_b / 2;
    let mut z_profile_x = Vec::with_capacity(nx_b);
    for ix in 0..nx_b {
        let cx = -HALF_XY + (ix as f64 + 0.5) * col_w;
        z_profile_x.push((cx, z_bed[iy0 * nx_b + ix]));
    }

    CraterMetrics {
        depth_m,
        width_m,
        volume_m3,
        mass_free_kg,
        n_free,
        n_eroded,
        z_profile_x,
    }
}

fn settle_sph_bed_hydrostatic(
    parent: &mut App,
    damped_steps: usize,
    verify_steps: usize,
    damp: f64,
) {
    let cell = parent.get_mut_resource(TypeId::of::<SubApps>()).unwrap();
    let mut gd = cell.borrow_mut();
    let subs = gd.downcast_mut::<SubApps>().unwrap();
    for _ in 0..damped_steps {
        subs.tick("sph");
        let sph_sub = subs.find("sph").expect("sph");
        let mut atom_c = sph_sub
            .resource_cell(TypeId::of::<Atom>())
            .unwrap()
            .borrow_mut();
        let atoms = atom_c.downcast_mut::<Atom>().unwrap();
        let n = atoms.nlocal() as usize;
        for i in 0..n {
            atoms.vel[i][0] *= damp;
            atoms.vel[i][1] *= damp;
            atoms.vel[i][2] *= damp;
        }
    }
    for _ in 0..verify_steps {
        subs.tick("sph");
    }
}

fn measure_initial_bed_top(parent: &App) -> f64 {
    let mut zs = Vec::new();
    inspect_subapp_resource(parent, "sph", |atoms: &Atom| {
        inspect_subapp_resource(parent, "sph", |reg: &AtomDataRegistry| {
            let sph = reg.expect::<SphAtom>("SphAtom");
            for i in 0..atoms.nlocal() as usize {
                if sph.is_boundary[i] <= 0.5 {
                    zs.push(atoms.pos[i][2]);
                }
            }
        });
    });
    if zs.is_empty() {
        return 0.0;
    }
    zs.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let idx = ((zs.len() as f64) * 0.98) as usize;
    zs[idx.min(zs.len() - 1)]
}

fn gas_diagnostics(parent: &App) -> (f64, f64, f64, usize) {
    let mut umax = 0.0f64;
    let mut mmax = 0.0f64;
    let mut min_p = f64::INFINITY;
    let mut n_nan = 0usize;
    inspect_subapp_resource(parent, "cfd", |mesh: &UniformMesh| {
        inspect_subapp_resource(parent, "cfd", |reg: &FieldRegistry| {
            inspect_subapp_resource(parent, "cfd", |eos_res: &EosResource| {
                let state = reg.expect::<CfdState>("CfdState");
                let por = reg.expect::<PorosityField>("PorosityField");
                let eos = eos_res.0.as_ref();
                for c in 0..mesh.n_cells_total() {
                    if !mesh.is_local_cell(c) {
                        continue;
                    }
                    let eps = por.eps[c].clamp(1e-6, 1.0);
                    let u_intr = state.u[c] * (1.0 / eps);
                    let prim = eos.cons_to_prim(&u_intr);
                    let spd = (prim.u * prim.u + prim.v * prim.v + prim.w * prim.w).sqrt();
                    let a = eos.sound_speed(&u_intr).max(1e-12);
                    if !spd.is_finite() || !prim.p.is_finite() || prim.p <= 0.0 {
                        n_nan += 1;
                    } else {
                        umax = umax.max(spd);
                        mmax = mmax.max(spd / a);
                        min_p = min_p.min(prim.p);
                    }
                }
            });
        });
    });
    (umax, mmax, min_p, n_nan)
}

fn max_sph_speed_and_nan(parent: &App) -> (f64, usize) {
    let mut vmax = 0.0f64;
    let mut n_nan = 0usize;
    inspect_subapp_resource(parent, "sph", |atoms: &Atom| {
        inspect_subapp_resource(parent, "sph", |reg: &AtomDataRegistry| {
            let sph = reg.expect::<SphAtom>("SphAtom");
            for i in 0..atoms.nlocal() as usize {
                if sph.is_boundary[i] > 0.5 {
                    continue;
                }
                let p = atoms.pos[i];
                let v = atoms.vel[i];
                if !(p[0].is_finite()
                    && p[1].is_finite()
                    && p[2].is_finite()
                    && v[0].is_finite()
                    && v[1].is_finite()
                    && v[2].is_finite())
                {
                    n_nan += 1;
                    continue;
                }
                let spd = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
                vmax = vmax.max(spd);
            }
        });
    });
    (vmax, n_nan)
}

// ─── Main driver ─────────────────────────────────────────────────────────────

fn main() {
    let cfg = parse_args();
    if cfg.underexpanded_check {
        run_underexpanded_check(&cfg);
        return;
    }

    let t_wall0 = Instant::now();
    let h_jet = cfg.h_over_d * D_NOZZLE;
    let noz = CompressibleNozzleState::from_mdot(cfg.mdot_gs * 1e-3, D_NOZZLE, P_AMB, T_STAG);
    let rho_amb = P_AMB / (R_AIR * T_STAG);

    let cfg_mesh = UniformMeshConfig {
        nx: cfg.nx,
        ny: cfg.nx,
        nz: cfg.nz,
        ng: 2,
        bounds_lo: [-HALF_XY, -HALF_XY, -H_BED],
        bounds_hi: [HALF_XY, HALF_XY, h_jet],
        ..Default::default()
    };
    let pcfg = PorosityConfig {
        kernel: DepositionKernel::Trilinear,
        wrap: BoundaryWrap {
            periodic: [false, false, false],
        },
        eps_min: 0.25,
    };

    let mut bcs = BoundaryRegistry::default();
    let outlet = BackPressureOutlet {
        p_out: P_AMB,
        r_gas: R_AIR,
    };
    bcs.set(BoundarySide::XLo, outlet);
    bcs.set(BoundarySide::XHi, outlet);
    bcs.set(BoundarySide::YLo, outlet);
    bcs.set(BoundarySide::YHi, outlet);
    bcs.set(BoundarySide::ZLo, SlipWall);
    bcs.set(BoundarySide::ZHi, outlet);

    let init_gas = move |_x: Vec3| {
        let eos = IdealGas::air();
        eos.prim_to_cons(&PrimVar::new(rho_amb, 0.0, 0.0, 0.0, P_AMB, T_STAG))
    };

    let drag_law = if cfg.severed_drag {
        GranularDragLaw::Zero
    } else {
        GranularDragLaw::DiFelice { diameter: D_GRAIN }
    };

    let nozzle_bc = {
        let m = UniformMesh::from_config(&cfg_mesh);
        let dx = (2.0 * HALF_XY) / (cfg.nx as f64);
        SonicNozzleBc::new(&m, dx, dx, noz)
    };

    let mut cfd = App::new();
    cfd.add_plugins(FieldDefaultPlugins { mesh: cfg_mesh })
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
            GranularDragConfig {
                viscosity: MU_GAS,
                include_pressure_grad: true,
                include_drag_work: true,
                stage_weights: StageWeightScheme::TvdRk3,
                integration: DragIntegration::PointImplicit,
                corrupt_eps_power: false,
            },
            drag_law,
        ))
        .add_plugins(QuasiSteadyAdvancePlugin::<UniformMesh>::new())
        .add_plugins(SolverPlugin::<UniformMesh>::new(SolverConfig {
            cfl: 0.40,
            fixed_dt: None,
            viscous: false,
        }));

    cfd.add_resource(nozzle_bc);
    cfd.add_update_system(sonic_nozzle_bc_system, MeshScheduleSet::Boundary);

    let sph = build_sph_bed_app(&cfg, h_jet);
    let sph_per_couple = ((cfg.couple_dt / cfg.dt_sph).round() as usize).max(1);
    let mut parent = couple_sph_cfd_volfrac(sph, cfd, RHO_S, pcfg, 0, 0);

    // 1. Hydrostatic bed settling before jet activation
    settle_sph_bed_hydrostatic(&mut parent, 500, 150, 0.985);
    let z0_bed = measure_initial_bed_top(&parent);
    let m0 = measure_crater(&parent, cfg.spacing, z0_bed);
    let m_init = m0.mass_free_kg;

    // 2. Pre-deposit initial settled bed porosity and scale U_eps = eps * U_intr
    {
        let pts = inspect_subapp_resource(&parent, "sph", |atoms: &Atom| {
            inspect_subapp_resource(&parent, "sph", |reg: &AtomDataRegistry| {
                let sph = reg.expect::<SphAtom>("SphAtom");
                let inv_rho_s = 1.0 / RHO_S;
                let mut v = Vec::new();
                for i in 0..atoms.nlocal() as usize {
                    if sph.is_boundary[i] <= 0.5 {
                        v.push(PeriPoint {
                            id: atoms.tag[i] as u64,
                            pos: [atoms.pos[i][0], atoms.pos[i][1], atoms.pos[i][2]],
                            vel: [atoms.vel[i][0], atoms.vel[i][1], atoms.vel[i][2]],
                            volume: sph.particle_mass[i] * inv_rho_s,
                        });
                    }
                }
                v
            })
        });
        let subs = parent.get_resource_ref::<SubApps>().expect("SubApps");
        let cfd_sub = subs.find("cfd").expect("cfd");
        let mesh_c = cfd_sub
            .resource_cell(TypeId::of::<UniformMesh>())
            .unwrap()
            .borrow();
        let reg_c = cfd_sub
            .resource_cell(TypeId::of::<FieldRegistry>())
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

    let mut csv_writer = cfg.out_csv.as_ref().map(|p| {
        if let Some(par) = p.parent() {
            let _ = fs::create_dir_all(par);
        }
        let mut w = BufWriter::new(File::create(p).expect("create csv"));
        writeln!(
            w,
            "t_s,depth_m,width_m,volume_m3,mass_free_kg,rel_mass_err,n_eroded,u_max_gas,mach_max_gas,min_p_gas,wall_s"
        )
        .unwrap();
        w
    });

    // True compressible quasi-steady refresh (LowMachPrecond::None)
    let qs_init_cfg = QuasiSteadyConfig {
        mode: PorousFlowAdvanceMode::QuasiSteady,
        preconditioning: LowMachPrecond::None,
        max_substeps: cfg.cfd_init_substeps,
        min_substeps: 24,
        check_interval: 10,
        consecutive_checks: 2,
        rel_residual_tol: 1e-3,
        abs_residual_tol: 1e-5,
        state_change_tol: 1e-5,
        sync_physical_clock: true,
        zero_porosity_rate: true,
    };
    let qs_step_cfg = QuasiSteadyConfig {
        max_substeps: cfg.cfd_substeps,
        min_substeps: 8,
        ..qs_init_cfg
    };

    let n_couples = (cfg.t_end / cfg.couple_dt).ceil() as usize;
    let host = std::env::var("MAC_RUN_HOST")
        .or_else(|_| std::env::var("HOSTNAME"))
        .unwrap_or_else(|_| "unknown".to_string());
    println!(
        "bench_stubbs_sonic host={} tag={} mdot={:.2}g/s h/D={:.1} h={:.3}m M_e={:.3} u_e={:.1}m/s J={:.3}N grid={}x{}x{} sp={:.4}m n_free={} z0={:.5}m couples={} sph/couple={}",
        host, cfg.tag, cfg.mdot_gs, cfg.h_over_d, h_jet, noz.mach_e, noz.u_e, noz.thrust_n,
        cfg.nx, cfg.nx, cfg.nz, cfg.spacing, m0.n_free, z0_bed, n_couples, sph_per_couple
    );

    let mut t_sim = 0.0;
    for k in 0..=n_couples {
        if t_wall0.elapsed().as_secs_f64() > cfg.max_secs {
            println!("WALL_CAP reached at t={t_sim:.4}s (cap={:.1}s)", cfg.max_secs);
            break;
        }

        // Export SPH -> CFD
        parent.run();

        // Preserve intrinsic gas state U_intr = U_eps / eps across porosity updates
        if k > 0 {
            let subs = parent.get_resource_ref::<SubApps>().expect("SubApps");
            let cfd_sub = subs.find("cfd").expect("cfd");
            let mesh_c = cfd_sub
                .resource_cell(TypeId::of::<UniformMesh>())
                .unwrap()
                .borrow();
            let reg_c = cfd_sub
                .resource_cell(TypeId::of::<FieldRegistry>())
                .unwrap()
                .borrow();
            let pts_c = cfd_sub
                .resource_cell(TypeId::of::<PeriPointSet>())
                .unwrap()
                .borrow();
            let mesh = mesh_c.downcast_ref::<UniformMesh>().unwrap();
            let reg = reg_c.downcast_ref::<FieldRegistry>().unwrap();
            let pts = pts_c.downcast_ref::<PeriPointSet>().unwrap();
            let mut por = reg.expect_mut::<PorosityField>("PorosityField");
            let eps_old = por.eps.clone();
            let _ = deposit_solid_fraction(mesh, &pts.points, &mut por, pcfg);
            let mut state = reg.expect_mut::<CfdState>("CfdState");
            for c in 0..mesh.n_cells_total() {
                let eo = eps_old[c].clamp(pcfg.eps_min, 1.0);
                let en = por.eps[c].clamp(pcfg.eps_min, 1.0);
                state.u[c] = state.u[c] * (en / eo);
            }
        }

        // Advance compressible CFD to quasi-steady state for current crater geometry
        let qcfg = if k == 0 { &qs_init_cfg } else { &qs_step_cfg };
        let report = {
            let cell = parent.get_mut_resource(TypeId::of::<SubApps>()).unwrap();
            let mut gd = cell.borrow_mut();
            let subs = gd.downcast_mut::<SubApps>().unwrap();
            advance_subapp_quasi_steady(subs, "cfd", cfg.couple_dt, qcfg)
        };

        // Import CFD forces -> SPH
        parent.run();

        let m = measure_crater(&parent, cfg.spacing, z0_bed);
        let rel_mass_err = (m.mass_free_kg - m_init).abs() / m_init.max(1e-30);
        let (umax, mmax, min_p, cfd_nan) = gas_diagnostics(&parent);
        let (vmax_sph, sph_nan) = max_sph_speed_and_nan(&parent);
        let wall_s = t_wall0.elapsed().as_secs_f64();

        if cfd_nan > 0 || sph_nan > 0 {
            eprintln!(
                "ERROR: non-finite/non-positive state at k={k} t={t_sim:.5}s cfd_nan={cfd_nan} sph_nan={sph_nan} umax={umax:.2} min_p={min_p:.1} vmax_sph={vmax_sph:.3}"
            );
            std::process::exit(2);
        }

        if let Some(w) = csv_writer.as_mut() {
            writeln!(
                w,
                "{t_sim:.6},{:.6},{:.6},{:.9},{:.8},{:.3e},{},{:.4},{:.4},{:.2},{:.2}",
                m.depth_m,
                m.width_m,
                m.volume_m3,
                m.mass_free_kg,
                rel_mass_err,
                m.n_eroded,
                umax,
                mmax,
                min_p,
                wall_s
            )
            .unwrap();
            let _ = w.flush();
        }
        if k <= 4 || k % 25 == 0 || k == n_couples {
            println!(
                "  k={k:4}/{n_couples} t={t_sim:6.3}s d={:5.2}cm W={:5.2}cm V={:6.1}cm3 eroded={:4}/{} umax={:5.1}m/s Mmax={:.2} qs={} mass_err={:.2e} wall={:.1}s",
                m.depth_m * 100.0,
                m.width_m * 100.0,
                m.volume_m3 * 1e6,
                m.n_eroded,
                m.n_free,
                umax,
                mmax,
                report.substeps,
                rel_mass_err,
                wall_s
            );
        }

        if k == n_couples {
            break;
        }

        {
            let cell = parent.get_mut_resource(TypeId::of::<SubApps>()).unwrap();
            let mut gd = cell.borrow_mut();
            let subs = gd.downcast_mut::<SubApps>().unwrap();
            for _ in 0..sph_per_couple {
                subs.tick("sph");
            }
        }
        t_sim += cfg.couple_dt;
    }

    let m_end = measure_crater(&parent, cfg.spacing, z0_bed);
    if let Some(p) = cfg.profile_csv.as_ref() {
        if let Some(par) = p.parent() {
            let _ = fs::create_dir_all(par);
        }
        let mut pw = BufWriter::new(File::create(p).expect("create profile csv"));
        writeln!(pw, "x_m,z_bed_m,depth_m").unwrap();
        for &(x, z) in &m_end.z_profile_x {
            writeln!(pw, "{x:.6},{z:.6},{:.6}", (z0_bed - z).max(0.0)).unwrap();
        }
    }
    let rel_mass_err = (m_end.mass_free_kg - m_init).abs() / m_init.max(1e-30);
    println!(
        "DONE tag={} t_end={:.3}s d_final={:.3}cm W_final={:.3}cm V_final={:.2}cm3 mass_err={:.3e} wall={:.1}s",
        cfg.tag,
        t_sim,
        m_end.depth_m * 100.0,
        m_end.width_m * 100.0,
        m_end.volume_m3 * 1e6,
        rel_mass_err,
        t_wall0.elapsed().as_secs_f64()
    );
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn sonic_nozzle_matches_stubbs_table_2_4() {
        // Stubbs (2024) Table 2.4: D=4.93 mm, T0=294 K, mdot=8.62 g/s -> M=1, T2=245 K, u2=313.8 m/s
        let noz = CompressibleNozzleState::from_mdot(8.62e-3, D_NOZZLE, P_AMB, T_STAG);
        assert!(noz.choked);
        assert!((noz.mach_e - 1.0).abs() < 1e-12, "M_e={}", noz.mach_e);
        assert!((noz.t_e - 245.0).abs() < 1.0, "T_e={}", noz.t_e);
        assert!((noz.u_e - 313.8).abs() < 1.5, "u_e={}", noz.u_e);
        assert!((noz.thrust_n / noz.u_e - 8.62e-3).abs() / 8.62e-3 < 1e-12);
        let ideal_mdot = noz.rho_e * noz.u_e * A_NOZZLE;
        assert!((ideal_mdot - 8.62e-3).abs() / 8.62e-3 < 2e-3);
    }

    #[test]
    fn underexpanded_npr_3p5_is_choked_with_pe_above_pamb() {
        let noz = CompressibleNozzleState::from_npr(3.5, D_NOZZLE, P_AMB, T_STAG);
        assert!(noz.choked);
        assert!((noz.mach_e - 1.0).abs() < 1e-12);
        assert!(noz.p_e > 1.8 * P_AMB);
        assert!((noz.t_e - 245.0).abs() < 1e-9);
    }

    #[test]
    fn mdot_sweep_is_choked_sonic_with_linear_thrust() {
        let s1 = CompressibleNozzleState::from_mdot(5.2e-3, D_NOZZLE, P_AMB, T_STAG);
        let s2 = CompressibleNozzleState::from_mdot(7.0e-3, D_NOZZLE, P_AMB, T_STAG);
        let s3 = CompressibleNozzleState::from_mdot(8.5e-3, D_NOZZLE, P_AMB, T_STAG);
        for s in [s1, s2, s3] {
            assert!(s.choked);
            assert!((s.mach_e - 1.0).abs() < 1e-12, "M_e={}", s.mach_e);
            assert!((s.t_e - 245.0).abs() < 1e-9, "T_e={}", s.t_e);
            assert!((s.u_e - 313.8).abs() < 0.2, "u_e={}", s.u_e);
            assert!((s.thrust_n / s.mdot_kg_s - s.u_e).abs() < 1e-9);
        }
        // Exact J proportional to mdot (Stubbs & Mehta NTRS 20250011216 Sec. IV.A Eq. 21)
        assert!((s3.thrust_n / s1.thrust_n - 8.5 / 5.2).abs() < 1e-12);
        assert!((s2.thrust_n / s1.thrust_n - 7.0 / 5.2).abs() < 1e-12);

        // Verify SonicNozzleBc delivers exact discrete thrust on baseline 24x24 mesh
        let cfg_mesh = UniformMeshConfig {
            nx: 24,
            ny: 24,
            nz: 32,
            ng: 2,
            bounds_lo: [-HALF_XY, -HALF_XY, -H_BED],
            bounds_hi: [HALF_XY, HALF_XY, 55.0 * D_NOZZLE],
            ..Default::default()
        };
        let mesh = UniformMesh::from_config(&cfg_mesh);
        let dx = 2.0 * HALF_XY / 24.0;
        let cp = GAMMA_AIR * R_AIR / (GAMMA_AIR - 1.0);
        for s in [s1, s2, s3] {
            let bc = SonicNozzleBc::new(&mesh, dx, dx, s);
            let mut j_disc = 0.0;
            for &sc in &bc.vel_scale {
                if sc <= 1e-6 {
                    continue;
                }
                let w = s.u_e * sc;
                let t_s = (T_STAG - 0.5 * w * w / cp).max(0.5 * s.t_e);
                let p_s = P_AMB + (s.p_e - P_AMB) * sc;
                let rho_s = p_s / (R_AIR * t_s);
                j_disc += (rho_s * w * w + (p_s - P_AMB)) * dx * dx;
            }
            assert!(
                (j_disc - s.thrust_n).abs() / s.thrust_n < 1e-9,
                "j_disc={j_disc} vs target={}",
                s.thrust_n
            );
        }
    }
}
