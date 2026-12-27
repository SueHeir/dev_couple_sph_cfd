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
/// The sandbox of Stubbs (2024, Sec. 2.2) is 584 x 584 x 203 mm.
const H_BED: f64 = 0.072;

// ─── CLI configuration ───────────────────────────────────────────────────────

#[derive(Clone, Debug)]
struct StubbsArgs {
    common: RunArgs,
    mdot_gs: f64,
    h_over_d: f64,
    underexpanded_check: bool,
    npr: f64,
    profile_csv: Option<PathBuf>,
    out_json: Option<PathBuf>,
    /// Erosion pilot of `PILOT.md`: imposed jet, still-air top, established jet at release,
    /// mean force over each exchange, centre-cylinder depth.
    pilot: bool,
    /// Half-width of the imposed jet per distance from its virtual origin.
    jet_spread: f64,
    /// Sub-grid Shields erosion of partly eroded parcels, with the continuous drag blend.
    erosion: bool,
    /// Exchange with the wider quadratic kernel instead of the trilinear one.
    quadratic_kernel: bool,
    /// Half-width of the box \[m\].
    half_xy: f64,
    /// Depth of the bed \[m\].
    h_bed: f64,
}

impl Default for StubbsArgs {
    fn default() -> Self {
        Self {
            common: RunArgs {
                nx: 24,
                nz: 32,
                spacing: 0.008,
                t_end: 1.0,
                dt_sph: 6.0e-5,
                couple_dt: 0.005,
                cfd_substeps: 24,
                cfd_init_substeps: 160,
                severed_drag: false,
                out_csv: None,
                max_secs: 600.0,
                tag: "mdot8p5_h55D".to_string(),
            },
            mdot_gs: 8.5,
            h_over_d: 55.0,
            underexpanded_check: false,
            npr: 3.5,
            profile_csv: None,
            out_json: None,
            pilot: false,
            jet_spread: 0.094,
            erosion: false,
            quadratic_kernel: false,
            half_xy: HALF_XY,
            h_bed: H_BED,
        }
    }
}

impl StubbsArgs {
    /// Settings of `--pilot`; flags given beside it still win.
    fn pilot() -> Self {
        let mut cfg = Self { pilot: true, ..Self::default() };
        cfg.common.couple_dt = 1.0e-3;
        cfg.common.cfd_substeps = 150;
        cfg.common.cfd_init_substeps = 8000;
        cfg.common.t_end = 0.2;
        cfg.common.max_secs = 43_200.0;
        cfg.common.tag = "pilot".to_string();
        cfg
    }
}

fn parse_stubbs_args() -> StubbsArgs {
    let mut cfg = if std::env::args().any(|a| a == "--pilot") {
        StubbsArgs::pilot()
    } else {
        StubbsArgs::default()
    };
    let defaults = cfg.common.clone();
    cfg.common = parse_args_with(defaults, |flag, args, i| match flag {
        "--mdot-gs" => {
            *i += 1;
            cfg.mdot_gs = args[*i].parse().expect("--mdot-gs");
            true
        }
        "--h-over-d" => {
            *i += 1;
            cfg.h_over_d = args[*i].parse().expect("--h-over-d");
            true
        }
        "--underexpanded-check" => {
            cfg.underexpanded_check = true;
            true
        }
        "--pilot" => true,
        "--erosion" => {
            cfg.erosion = true;
            true
        }
        "--quadratic-kernel" => {
            cfg.quadratic_kernel = true;
            true
        }
        "--half-xy" => {
            *i += 1;
            cfg.half_xy = args[*i].parse().expect("--half-xy");
            true
        }
        "--h-bed" => {
            *i += 1;
            cfg.h_bed = args[*i].parse().expect("--h-bed");
            true
        }
        "--jet-spread" => {
            *i += 1;
            cfg.jet_spread = args[*i].parse().expect("--jet-spread");
            true
        }
        "--npr" => {
            *i += 1;
            cfg.npr = args[*i].parse().expect("--npr");
            true
        }
        "--profile-csv" => {
            *i += 1;
            cfg.profile_csv = Some(PathBuf::from(&args[*i]));
            true
        }
        "--out-json" => {
            *i += 1;
            cfg.out_json = Some(PathBuf::from(&args[*i]));
            true
        }
        _ => false,
    });
    let own = StubbsArgs::default();
    assert!(
        cfg.pilot
            || (!cfg.erosion
                && !cfg.quadratic_kernel
                && cfg.jet_spread == own.jet_spread
                && cfg.half_xy == own.half_xy
                && cfg.h_bed == own.h_bed),
        "--erosion, --quadratic-kernel, --jet-spread, --half-xy and --h-bed need --pilot"
    );
    cfg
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
    for (c, u) in state.u.iter_mut().enumerate().take(mesh.n_cells_total()) {
        if !mesh.is_local_cell(c) {
            continue;
        }
        let p = mesh.cell_centroid(c);
        if p[2] > plenum.z_exit {
            let r = (p[0] * p[0] + p[1] * p[1]).sqrt();
            *u = if r < plenum.r_noz {
                plenum.throat
            } else {
                plenum.ambient
            };
        }
    }
}

fn run_underexpanded_check(cfg: &StubbsArgs) {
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
        for (c, u) in state.u.iter().enumerate().take(mesh.n_cells_total()) {
            if !mesh.is_local_cell(c) {
                continue;
            }
            let p = eos_ref.pressure(u);
            let rho = u.rho;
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

    if let Some(p) = cfg.common.out_csv.as_ref() {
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

fn build_stubbs_sph_bed_app(cfg: &StubbsArgs, h_jet: f64) -> App {
    let dump_dir = std::env::temp_dir()
        .join(format!("bench_stubbs_sonic_{}", cfg.common.tag))
        .to_string_lossy()
        .into_owned();
    let sp = cfg.common.spacing;
    let floor_lo = -cfg.h_bed - 2.0 * sp;
    // Generous ceiling above nozzle exit so ejected grains never escape the SPH domain.
    let z_dom_hi = h_jet + 0.30;

    build_sph_bed_app(&SphBedConfig {
        domain_min: [-cfg.half_xy, -cfg.half_xy, floor_lo],
        domain_max: [cfg.half_xy, cfg.half_xy, z_dom_hi],
        boundary: ["periodic", "periodic", "fixed"],
        bin_size: 3.5 * sp,
        gravity_z: -G_EARTH,
        material: SphBedMaterial {
            name: "sand".to_string(),
            mu_s: MU_S,
            mu_2: MU_2,
            i0: I0_RHEO,
            rho_s: RHO_S,
            rho_c: RHO_B,
            bulk_modulus: BULK_MODULUS,
            poisson: 0.3,
            d_grain: D_GRAIN,
            restitution: 0.7,
        },
        inserts: vec![
            SphInsertBox {
                min: [-cfg.half_xy, -cfg.half_xy, floor_lo],
                max: [cfg.half_xy, cfg.half_xy, -cfg.h_bed],
                spacing: sp,
                frozen: true,
                rest_density: None,
            },
            SphInsertBox {
                min: [-cfg.half_xy, -cfg.half_xy, -cfg.h_bed],
                max: [cfg.half_xy, cfg.half_xy, 0.0],
                spacing: sp,
                frozen: false,
                rest_density: Some(RHO_B),
            },
        ],
        dt: cfg.common.dt_sph,
        run_steps: 10_000_000,
        filename: format!("stubbs_sonic_{}", cfg.common.tag),
        dump_dir,
    })
}

fn stubbs_crater_config(cfg: &StubbsArgs) -> CraterConfig {
    let spacing = cfg.common.spacing;
    let col_w = (1.25 * spacing).max(0.008);
    let mut c = CraterConfig::symmetric(
        cfg.half_xy,
        cfg.h_bed,
        0.020,
        spacing,
        0.008,
        RHO_S,
        (1.5 * col_w).max(0.012),
    );
    c.default_phi_fallback = 0.62;
    c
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

/// Momentum flux \[N\], half-width \[m\] and centreline speed \[m/s\] of the downward flow
/// midway between the nozzle and the bed, for a Gaussian of the same moments.
fn measure_jet(parent: &App, cfg: &StubbsArgs) -> [f64; 3] {
    let h_jet = cfg.h_over_d * D_NOZZLE;
    let (mut flux, mut spread, mut rho_flux) = (0.0, 0.0, 0.0);
    inspect_subapp_resource(parent, "cfd", |mesh: &UniformMesh| {
        inspect_subapp_resource(parent, "cfd", |reg: &FieldRegistry| {
            let state = reg.expect::<CfdState>("CfdState");
            let [nx, ny, nz] = mesh.dims();
            let ng = mesh.n_ghost();
            let layer = |z: f64| ((z + cfg.h_bed) / (h_jet + cfg.h_bed) * nz as f64) as usize;
            let k = layer(0.5 * h_jet);
            let area = 4.0 * cfg.half_xy * cfg.half_xy / (nx * ny) as f64;
            for j in 0..ny {
                for i in 0..nx {
                    let c = mesh.idx_raw(i + ng, j + ng, k + ng);
                    let u = &state.u[c];
                    if u.rho_w >= 0.0 {
                        continue;
                    }
                    let p = mesh.cell_centroid(c);
                    let f = u.rho_w * u.rho_w / u.rho * area;
                    flux += f;
                    spread += f * (p[0] * p[0] + p[1] * p[1]);
                    rho_flux += f * u.rho;
                }
            }
        });
    });
    let two_ln2 = 2.0 * std::f64::consts::LN_2;
    let half_width = (two_ln2 * spread / flux).sqrt();
    let speed = (flux * flux / rho_flux * two_ln2 / PI).sqrt() / half_width;
    [flux, half_width, speed]
}

/// Net vertical gas force the bed receives at the next import \[N\].
fn net_vertical_force(parent: &App) -> f64 {
    let mut fz = 0.0;
    inspect_subapp_resource(parent, "cfd", |f: &InterphaseForceField| {
        fz = f.step_forces.iter().map(|p| p.total()[2]).sum();
    });
    fz
}

// ─── Main driver ─────────────────────────────────────────────────────────────

fn main() {
    let cfg = parse_stubbs_args();
    if cfg.underexpanded_check {
        run_underexpanded_check(&cfg);
        return;
    }

    let t_wall0 = Instant::now();
    let h_jet = cfg.h_over_d * D_NOZZLE;
    let noz = CompressibleNozzleState::from_mdot(cfg.mdot_gs * 1e-3, D_NOZZLE, P_AMB, T_STAG);
    let rho_amb = P_AMB / (R_AIR * T_STAG);

    let cfg_mesh = UniformMeshConfig {
        nx: cfg.common.nx,
        ny: cfg.common.nx,
        nz: cfg.common.nz,
        ng: 2,
        bounds_lo: [-cfg.half_xy, -cfg.half_xy, -cfg.h_bed],
        bounds_hi: [cfg.half_xy, cfg.half_xy, h_jet],
        ..Default::default()
    };
    let pcfg = PorosityConfig {
        kernel: if cfg.quadratic_kernel {
            DepositionKernel::QuadraticBSpline
        } else {
            DepositionKernel::Trilinear
        },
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
    if cfg.pilot {
        bcs.set(
            BoundarySide::ZHi,
            StillAirOutlet { p_amb: P_AMB, t_amb: T_STAG, r_gas: R_AIR },
        );
    } else {
        bcs.set(BoundarySide::ZHi, outlet);
    }

    // The profile the free jet has at the bed: this inviscid gas cannot widen it on the way.
    let imposed_jet = cfg.pilot.then(|| RoundJet {
        spread: cfg.jet_spread,
        ..RoundJet::new(noz.thrust_n, D_NOZZLE, h_jet)
    });
    let init_gas = move |x: Vec3| {
        // Start with the jet in place down to one half-width above the bed: a jet started
        // in still air pushes a vortex ring ahead of it, which hits the bed first.
        let w = match imposed_jet {
            Some(jet) if x[2] > jet.half_width() => {
                -jet.centre_speed(rho_amb) * jet.shape(x[0].hypot(x[1]))
            }
            _ => 0.0,
        };
        let eos = IdealGas::air();
        eos.prim_to_cons(&PrimVar::new(rho_amb, 0.0, 0.0, w, P_AMB, T_STAG))
    };

    let drag_law = if cfg.common.severed_drag {
        GranularDragLaw::Zero
    } else {
        GranularDragLaw::DiFelice { diameter: D_GRAIN }
    };

    let nozzle_bc = {
        let m = UniformMesh::from_config(&cfg_mesh);
        let dx = (2.0 * cfg.half_xy) / (cfg.common.nx as f64);
        if let Some(jet) = imposed_jet {
            println!(
                "IMPOSED JET thrust={:.3}N half_width={:.2}mm centre={:.2}m/s",
                jet.thrust_n,
                jet.half_width() * 1e3,
                jet.centre_speed(rho_amb)
            );
            SonicNozzleBc::round_jet(&m, dx, dx, jet, P_AMB, T_STAG)
        } else {
            SonicNozzleBc::new(&m, dx, dx, SonicNozzleConfig::new(noz, R_NOZZLE))
        }
    };
    let shields = SubgridShieldsConfig {
        enabled: cfg.erosion,
        grain_diameter: D_GRAIN,
        grain_density: RHO_S,
        bulk_density: RHO_B,
        parcel_spacing: cfg.common.spacing,
        gas_viscosity: MU_GAS,
        gravity: [0.0, 0.0, -G_EARTH],
        static_friction: MU_S,
        partial_porosity_erosion: true,
        blend_eroded_drag: true,
        ..SubgridShieldsConfig::default()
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
        ));
    if cfg.erosion {
        cfd.add_plugins(SubgridShieldsSinkPlugin::new(shields));
    }
    if cfg.pilot {
        cfd.add_plugins(ExchangeMeanPlugin);
    }
    cfd.add_plugins(QuasiSteadyAdvancePlugin::<UniformMesh>::new())
        .add_plugins(SolverPlugin::<UniformMesh>::new(SolverConfig {
            cfl: 0.40,
            fixed_dt: None,
            viscous: false,
        }));

    cfd.add_plugins(SonicNozzlePlugin::new(nozzle_bc));

    if cfg.pilot {
        for size in [cfg.h_bed, 2.0 * cfg.half_xy] {
            let layers = size / cfg.common.spacing;
            assert!(
                (layers - layers.round()).abs() < 1e-6,
                "--pilot needs a bed and a box of whole parcels, not {layers:.2}"
            );
        }
    }
    let mut sph = build_stubbs_sph_bed_app(&cfg, h_jet);
    if cfg.erosion {
        register_sph_partial_erosion(&mut sph);
    }
    let (sph_per_couple, couple_dt) = exchange_steps(cfg.common.couple_dt, cfg.common.dt_sph);
    let mut parent = couple_sph_cfd_volfrac(sph, cfd, RHO_S, pcfg, 0, 0);
    let mut crater_cfg = stubbs_crater_config(&cfg);
    crater_cfg.account_partial_erosion = cfg.erosion;

    // 1. Hydrostatic bed settling before jet activation using dt-invariant physical
    //    exponential damping sized from the bed's acoustic period T_ac.
    let settle_cfg =
        HydrostaticSettleConfig::for_bed(cfg.h_bed, BULK_MODULUS, RHO_B, cfg.common.dt_sph);
    let settle_stats = settle_sph_bed_hydrostatic_with_config(&mut parent, settle_cfg);
    let z0_bed = measure_initial_bed_top(&parent);
    let m0 = measure_crater(&parent, z0_bed, &crater_cfg);
    let m_init = m0.mass_free_kg;
    let centre_height_0 = centre_bed_height(&parent, z0_bed, RHO_B, &crater_cfg);

    // 2. Pre-deposit initial settled bed porosity and scale U_eps = eps * U_intr
    let bed = predeposit_initial_porosity(&parent, RHO_S, pcfg);
    assert!(
        !cfg.pilot || bed.is_some_and(|b| !b.is_uneven()),
        "--pilot refuses gas cells that do not fit the parcel spacing"
    );

    let mut csv_writer = cfg.common.out_csv.as_ref().map(|p| {
        if let Some(par) = p.parent() {
            let _ = fs::create_dir_all(par);
        }
        let mut w = BufWriter::new(File::create(p).expect("create csv"));
        writeln!(
            w,
            "t_s,depth_m,width_m,volume_m3,mass_free_kg,rel_mass_err,n_eroded,u_max_gas,mach_max_gas,min_p_gas,wall_s{}",
            if cfg.pilot { ",depth_centre_m,gas_force_z_n,bed_speed_max_m_s" } else { "" }
        )
        .unwrap();
        w
    });

    // True compressible quasi-steady refresh (LowMachPrecond::None)
    let qs_init_cfg = QuasiSteadyConfig {
        mode: PorousFlowAdvanceMode::QuasiSteady,
        preconditioning: LowMachPrecond::None,
        max_substeps: cfg.common.cfd_init_substeps,
        min_substeps: if cfg.pilot { cfg.common.cfd_init_substeps } else { 24 },
        check_interval: 10,
        consecutive_checks: 2,
        rel_residual_tol: 1e-3,
        abs_residual_tol: 1e-5,
        state_change_tol: 1e-5,
        sync_physical_clock: true,
        zero_porosity_rate: true,
    };
    let qs_step_cfg = QuasiSteadyConfig {
        max_substeps: cfg.common.cfd_substeps,
        min_substeps: if cfg.pilot { cfg.common.cfd_substeps } else { 8 },
        ..qs_init_cfg
    };

    let n_couples = (cfg.common.t_end / couple_dt).ceil() as usize;
    let host = std::env::var("MAC_RUN_HOST")
        .or_else(|_| std::env::var("HOSTNAME"))
        .unwrap_or_else(|_| "unknown".to_string());
    println!(
        "bench_stubbs_sonic host={} tag={} mdot={:.2}g/s h/D={:.1} h={:.3}m M_e={:.3} u_e={:.1}m/s J={:.3}N grid={}x{}x{} sp={:.4}m n_free={} z0={:.5}m settle[damped={} verify={} damp={:.5} vmax={:.4} vrms={:.4} p_mean={:.1}] couples={} sph/couple={}",
        host, cfg.common.tag, cfg.mdot_gs, cfg.h_over_d, h_jet, noz.mach_e, noz.u_e, noz.thrust_n,
        cfg.common.nx, cfg.common.nx, cfg.common.nz, cfg.common.spacing, m0.n_free, z0_bed,
        settle_stats.damped_steps, settle_stats.verify_steps, settle_cfg.effective_damp(),
        settle_stats.max_speed, settle_stats.rms_speed, settle_stats.mean_pressure,
        n_couples, sph_per_couple
    );

    let mut porosity_scratch = PorosityRefreshScratch::default();
    let mut shields_scratch = SubgridShieldsScratch::default();
    let sph_interval = couple_dt;
    allow_unequal_exchange_intervals(
        &mut parent,
        &format!(
            "up to {} CFL-limited gas steps per {:.1e} s of SPH; a short start-up delays the crater",
            cfg.common.cfd_substeps, sph_interval
        ),
    );
    let mut clock = ExchangeClock::default();
    let mut t_sim = 0.0;
    for k in 0..=n_couples {
        if t_wall0.elapsed().as_secs_f64() > cfg.common.max_secs {
            println!("WALL_CAP reached at t={t_sim:.4}s (cap={:.1}s)", cfg.common.max_secs);
            break;
        }

        // Export SPH -> CFD
        parent.run();
        if cfg.erosion {
            sync_subgrid_shields_progress_to_cfd(&parent);
        }

        // Preserve intrinsic gas state U_intr = U_eps / eps across porosity updates
        if k > 0 {
            refresh_porosity_preserve_intrinsic_with_scratch(
                &parent,
                pcfg,
                &mut porosity_scratch,
            );
        }

        // Advance compressible CFD to quasi-steady state for current crater geometry
        let advance = |parent: &mut App, qcfg: &QuasiSteadyConfig| {
            let cell = parent.get_mut_resource(TypeId::of::<SubApps>()).unwrap();
            let mut gd = cell.borrow_mut();
            let subs = gd.downcast_mut::<SubApps>().unwrap();
            advance_subapp_quasi_steady(subs, "cfd", couple_dt, qcfg)
        };
        let report = if cfg.pilot && k == 0 {
            // Establish the jet on the bed at rest, then take the first exchange's mean.
            let part = cfg.common.cfd_init_substeps.div_ceil(8);
            let part_cfg = QuasiSteadyConfig { max_substeps: part, min_substeps: part, ..qs_init_cfg };
            let mut gas_time = 0.0;
            for _ in 0..8 {
                gas_time += advance(&mut parent, &part_cfg).pseudo_time_elapsed;
                take_exchange_mean(&parent);
                let [flux, half_width, speed] = measure_jet(&parent, &cfg);
                println!(
                    "START {:.2} ms: at half height momentum flux={flux:.3}N half_width={:.2}mm centre={speed:.2}m/s; mean force on the bed={:.3}N",
                    gas_time * 1e3,
                    half_width * 1e3,
                    net_vertical_force(&parent)
                );
            }
            advance(&mut parent, &qs_step_cfg)
        } else {
            advance(&mut parent, if k == 0 { &qs_init_cfg } else { &qs_step_cfg })
        };
        if k > 0 {
            clock.record(report.pseudo_time_elapsed, sph_interval);
        }

        if cfg.pilot {
            take_exchange_mean(&parent);
        }
        let gas_force_z = if cfg.pilot { net_vertical_force(&parent) } else { 0.0 };

        // Import CFD forces -> SPH
        parent.run();
        if cfg.erosion {
            apply_subgrid_shields_step(&mut parent, &shields, couple_dt, &mut shields_scratch);
        }

        let m = measure_crater(&parent, z0_bed, &crater_cfg);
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

        let depth_centre =
            centre_height_0 - centre_bed_height(&parent, z0_bed, RHO_B, &crater_cfg);
        if let Some(w) = csv_writer.as_mut() {
            write!(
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
            if cfg.pilot {
                write!(w, ",{depth_centre:.6},{gas_force_z:.5},{vmax_sph:.3e}").unwrap();
            }
            writeln!(w).unwrap();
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
        t_sim += couple_dt;
    }

    println!("EXCHANGE mean: {clock}");
    let m_end = measure_crater(&parent, z0_bed, &crater_cfg);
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
        cfg.common.tag,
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
    fn beds_of_the_pilot_hold_every_layer() {
        for (spacing, half_xy, h_bed, across, deep) in [
            (0.008, 0.1, 0.072, 25, 9),
            (0.00625, 0.1, 0.075, 32, 12),
            (0.008, 0.152, 0.072, 38, 9),
            (0.008, 0.1, 0.144, 25, 18),
        ] {
            let mut cfg = StubbsArgs { half_xy, h_bed, ..StubbsArgs::pilot() };
            cfg.common.spacing = spacing;
            let mut app = build_stubbs_sph_bed_app(&cfg, 0.27);
            app.prepare();
            let atoms = app.get_resource_ref::<Atom>().unwrap();
            let reg = app.get_resource_ref::<AtomDataRegistry>().unwrap();
            let sph = reg.expect::<SphAtom>("SphAtom");
            let n = atoms.nlocal() as usize;
            let frozen = (0..n).filter(|&i| sph.is_boundary[i] > 0.5).count();
            let layer = across * across;
            assert_eq!((frozen, n - frozen), (2 * layer, deep * layer), "{spacing} m parcels");
        }
    }

    #[test]
    fn nozzle_is_just_choked_at_the_flow_of_stubbs_table_2_4() {
        // Stubbs (2024) Table 2.4: D=4.93 mm, T0=294 K, mdot=8.62 g/s -> M=1, T2=245 K, u2=313.8 m/s
        let noz = CompressibleNozzleState::from_mdot(8.62e-3, D_NOZZLE, P_AMB, T_STAG);
        assert!((noz.mach_e - 1.0).abs() < 2e-3, "M_e={}", noz.mach_e);
        assert!((noz.t_e - 245.0).abs() < 1.0, "T_e={}", noz.t_e);
        assert!((noz.u_e - 313.8).abs() < 1.5, "u_e={}", noz.u_e);
        let mdot = noz.rho_e * noz.u_e * A_NOZZLE;
        assert!((mdot / 8.62e-3 - 1.0).abs() < 1e-12);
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
    fn mdot_sweep_is_subsonic_at_ambient_pressure() {
        let [s1, s2, s3] = [5.2e-3, 7.0e-3, 8.5e-3]
            .map(|mdot| CompressibleNozzleState::from_mdot(mdot, D_NOZZLE, P_AMB, T_STAG));
        // Thrust grows faster than the flow, because the exit speed grows too.
        assert!(s1.u_e < s2.u_e && s2.u_e < s3.u_e);
        for (s, thrust) in [(s1, 1.092), (s2, 1.878), (s3, 2.638)] {
            assert!(!s.choked && s.p_e == P_AMB);
            assert!((s.rho_e * s.u_e * A_NOZZLE / s.mdot_kg_s - 1.0).abs() < 1e-12);
            assert!((s.thrust_n - thrust).abs() < 1e-3, "J={}", s.thrust_n);
        }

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
            let bc = SonicNozzleBc::new(&mesh, dx, dx, SonicNozzleConfig::new(s, R_NOZZLE));
            let mut j_disc = 0.0;
            for &sc in bc.vel_scale_grid() {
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
