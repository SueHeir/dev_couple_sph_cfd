//! Coupled Rocket Plume–Surface Interaction & Footpad Landing Demo (`bench_rocket_landing`).
//!
//! Headline PSI demonstration for `dev_couple_sph_cfd`: a generic 3-D rocket lander with an
//! active hot underexpanded supersonic exhaust plume (`cfd_ibm::MovingBodyIbmPlugin` +
//! `MovingNozzle`) descending onto a continuum μ(I) granular SPH regolith-simulant bed
//! (`dev_soil_sph`) coupled through volume fraction (`sph_cfd::volfrac`), forming a growing
//! crater with airborne ejecta curtains, followed by engine cut-off and rigid footpad touchdown
//! into the cratered bed (reusing `dev_soil_sph/examples/footpad` driven boundary mechanics).
//!
//! ## Modes (`--mode`)
//! - `stage_a` (default): Prescribed constant-deceleration terminal descent ending at touchdown
//!   with engine cut-off and footpad penetration into the cratered bed. Supports resolution,
//!   gravity, and 1080p video frame export.
//! - `stage_b`: 3-D 4-legged lander with lateral offset (`x_offset`) and **two-way vehicle
//!   dynamics** where SPH footpad reaction forces (`SphPlateForce`) decelerate and settle the
//!   vehicle after touchdown.
//! - `budget`: Strictly time-accurate coupled moving-lander + supersonic-nozzle + active-SPH
//!   budget and positivity gate (Gate 1 & Gate 4).
//! - `severed`: Negative control (`GranularDragLaw::Zero`) verifying zero plume-driven
//!   cratering prior to footpad contact.
//! - `mpi`: 1/2/4-rank MPI decomposition invariance gate (Gate 5, requires `--features mpi-routing`).
//!
//! ## Regime & Provenance
//! - Strictly continuum regime (`Kn_nozzle ≈ 2.5e-5`, `Kn_grain ≈ 3e-3 << 0.01`).
//! - Inviscid volume-averaged compressible Euler (`viscous = false`; RANS SST in `dev_field_efvm`
//!   is pure-gas and not yet volume-fraction/moving-IBM-aware) with laminar viscous interphase
//!   drag (`μ = 1.60e-5 Pa·s`, Di Felice 1994) + `-V_p ∇p` pressure-gradient coupling.
//! - All vehicle, engine, and regolith-simulant parameters are **generic and ASSUMED** (no
//!   proprietary or ITAR content).

use std::any::TypeId;
use std::f64::consts::PI;
use std::fs::{self, File};
use std::io::{BufWriter, Write};
use std::path::PathBuf;
use std::sync::{Arc, Mutex};
use std::time::Instant;

use cfd_boundary::{BoundaryRegistry, SlipWall};
use cfd_eos::{Eos, EosResource, IdealGas};
use cfd_ibm::{
    FreshCellPolicy, IbmBudget, MovingBodyIbmPlugin, MovingNozzle, MovingRigidBody,
    NozzleStateSpec, PrescribedMotion, RigidBodyShape, RigidPose, SolidWallThermal,
};
use cfd_riemann::Hllc;
use cfd_solver::{
    CfdStatePlugin, IdealGasPlugin, IntegratorPlugin, SolverConfig, SolverPlugin, SolverState,
};
use cfd_state::{CfdState, ConsVar, PrimVar, SolidMask};
use field_core::{
    BoundarySide, FieldDefaultPlugins, FieldRegistry, FvMesh, MeshScheduleSet, StructuredMesh,
    UniformMesh, UniformMeshConfig, Vec3,
};
use grass_app::prelude::*;
use grass_multi::SubApps;
use sph_cfd::volfrac::*;
use sph_core::prelude::*;

// ─── Generic ASSUMED Vehicle, Engine, Ambient, and Regolith Parameters ───────

/// Ambient continuum atmosphere pressure [Pa] (ASSUMED: Mars-like continuum regime, Kn_nozzle ~ 5e-5).
const P_AMB: f64 = 1_000.0;
/// Ambient gas temperature [K] (ASSUMED).
const T_AMB: f64 = 250.0;
/// Gas dynamic viscosity [Pa·s] used in Di Felice (1994) interphase drag (ASSUMED).
const MU_GAS: f64 = 1.60e-5;
/// Chamber stagnation pressure [Pa] (ASSUMED: gives p_e = 1.21 kPa, p_e/p_amb = 1.21 at M_e = 2.0).
const P0_CHAMBER: f64 = 9_500.0;
/// Chamber stagnation temperature [K] (ASSUMED: hot generic rocket exhaust).
const T0_CHAMBER: f64 = 1_800.0;
/// Design nozzle exit Mach number (ASSUMED: supersonic underexpanded jet).
const MACH_EXIT: f64 = 2.0;

/// Generic blunt lander hull radius [m] (ASSUMED: 0.44 m diameter small robotic lander).
const R_HULL: f64 = 0.22;
/// Nozzle exit aperture radius [m] (ASSUMED: D_e = 0.16 m; resolved by multiple cells even at coarse nx=16).
const R_NOZZLE: f64 = 0.08;
/// Vertical clearance from nozzle exit plane down to footpad bottom [m] (ASSUMED: H/D_e = 1.75 at TD).
const H_LEG_CLEARANCE: f64 = 0.28;
/// Horizontal footpad center coordinates (±X_PAD, ±Y_PAD) relative to lander axis [m] (ASSUMED: r_pad = 0.453 m).
const PAD_OFFSET: f64 = 0.32;
/// Footpad half-width [m] (ASSUMED: 0.12 m square rigid footpad).
const PAD_HALF_W: f64 = 0.06;
/// Footpad thickness (vertical extent of rigid SPH boundary plate) [m] (ASSUMED).
const PAD_THICK: f64 = 0.05;
/// Generic lander dry mass [kg] for Stage B two-way vehicle dynamics (ASSUMED: 35 kg, T/W ≈ 1.2 on Mars).
const M_LANDER_DEFAULT: f64 = 35.0;
/// Generic landing-leg oleo-strut / crushable-honeycomb viscous damping [N·s/m] active during
/// bed contact (`F_pad > 1 N`) in Stage B two-way vehicle dynamics (ASSUMED: ζ ≈ 0.23).
const C_STRUT_DAMP: f64 = 400.0;

/// Regolith simulant grain diameter [m] (ASSUMED: 2.5 mm coarse basaltic/quartz simulant, Kn_grain ~ 2.4e-3).
const D_GRAIN: f64 = 2.5e-3;
/// Grain solid density [kg/m³] (ASSUMED: basaltic/quartz simulant).
const RHO_S: f64 = 2_650.0;
/// Initial bed bulk density [kg/m³] (ASSUMED: ε_0 = 0.40).
const RHO_B: f64 = 1_590.0;
/// μ(I) granular rheology parameters (ASSUMED: dry cohesionless regolith simulant, φ ≈ 33°).
const MU_S: f64 = 0.65;
const MU_2: f64 = 0.91;
const I0_RHEO: f64 = 0.28;
/// Weakly compressible SPH bulk modulus [Pa] (ASSUMED: c_sph ≈ 7.1 m/s).
const BULK_MODULUS: f64 = 8.0e4;

/// Domain geometry [m]: full 3-D box [-HALF_XY, HALF_XY]^2 × [-H_BED, Z_CFD_HI].
const HALF_XY: f64 = 0.60;
const H_BED: f64 = 0.36;
const Z_CFD_HI: f64 = 1.32;
/// High SPH domain ceiling [m] so all airborne Mars ejecta stay inside the domain (exact mass conservation).
const Z_SPH_HI: f64 = 15.0;

/// Prescribed Stage A constant-deceleration terminal descent profile:
///   z_pad(0) = 0.56 m, v_z(0) = -1.40 m/s, a_z = +1.5556 m/s²
///   -> touchdown at t_td = 0.60 s with z_pad(t_td) = 0.00 m, v_z(t_td) = -0.4667 m/s
///   -> engine cut-off at t_td = 0.60 s
///   -> Stage A: footpads decelerate linearly to rest over 0.15 s (penetrating ~3.5 cm),
///      then hold to t_end = 0.90 s.
const Z_PAD_INIT: f64 = 0.56;
const VZ_INIT: f64 = -1.40;
const AZ_BRAKE: f64 = 1.5555555555555556; // (-2*(Z_PAD_INIT + VZ_INIT*T_TD)) / T_TD^2? Check: 0.56 - 0.84 + 0.5*1.5556*0.36 = 0.00!
const T_TOUCHDOWN: f64 = 0.60;
const T_SETTLE_RAMP: f64 = 0.15;

// ─── CLI Arguments ───────────────────────────────────────────────────────────

#[derive(Clone, Debug)]
struct RunArgs {
    mode: String,
    g_acc: f64,
    nx: usize,
    nz: usize,
    spacing: f64,
    t_end: f64,
    dt_sph: f64,
    couple_dt: f64,
    cfd_substeps: usize,
    cfd_init_substeps: usize,
    x_offset: f64,
    m_lander: f64,
    out_csv: Option<PathBuf>,
    video_dir: Option<PathBuf>,
    max_secs: f64,
    tag: String,
}

impl Default for RunArgs {
    fn default() -> Self {
        Self {
            mode: "stage_a".to_string(),
            g_acc: 3.73,
            nx: 24,
            nz: 36,
            spacing: 0.036,
            t_end: 0.85,
            dt_sph: 3.0e-4,
            couple_dt: 0.005,
            cfd_substeps: 25,
            cfd_init_substeps: 100,
            x_offset: 0.0,
            m_lander: M_LANDER_DEFAULT,
            out_csv: None,
            video_dir: None,
            max_secs: 1800.0,
            tag: "stage_a_med".to_string(),
        }
    }
}

fn parse_args() -> RunArgs {
    let mut cfg = RunArgs::default();
    let args: Vec<String> = std::env::args().collect();
    let mut i = 1;
    while i < args.len() {
        match args[i].as_str() {
            "--mode" => {
                i += 1;
                cfg.mode = args[i].clone();
            }
            "--g" => {
                i += 1;
                cfg.g_acc = args[i].parse().expect("--g");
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
            "--x-offset" => {
                i += 1;
                cfg.x_offset = args[i].parse().expect("--x-offset");
            }
            "--m-lander" => {
                i += 1;
                cfg.m_lander = args[i].parse().expect("--m-lander");
            }
            "--out-csv" => {
                i += 1;
                cfg.out_csv = Some(PathBuf::from(&args[i]));
            }
            "--video-dir" => {
                i += 1;
                cfg.video_dir = Some(PathBuf::from(&args[i]));
            }
            "--max-secs" => {
                i += 1;
                cfg.max_secs = args[i].parse().expect("--max-secs");
            }
            "--tag" => {
                i += 1;
                cfg.tag = args[i].clone();
            }
            other => {
                eprintln!("Unknown argument: {other}");
                std::process::exit(64);
            }
        }
        i += 1;
    }
    cfg
}

// ─── Prescribed Kinematics Helper ────────────────────────────────────────────

/// Prescribed Stage A footpad bottom height `z_pad(t)` and vertical velocity `v_z(t)`.
fn prescribed_pad_kinematics(t: f64) -> (f64, f64) {
    let v_td = VZ_INIT + AZ_BRAKE * T_TOUCHDOWN; // -0.4667 m/s
    if t <= T_TOUCHDOWN {
        let z = Z_PAD_INIT + VZ_INIT * t + 0.5 * AZ_BRAKE * t * t;
        let v = VZ_INIT + AZ_BRAKE * t;
        (z, v)
    } else if t <= T_TOUCHDOWN + T_SETTLE_RAMP {
        let dt = t - T_TOUCHDOWN;
        let a_settle = -v_td / T_SETTLE_RAMP;
        let z = v_td * dt + 0.5 * a_settle * dt * dt;
        let v = v_td + a_settle * dt;
        (z, v)
    } else {
        let z_final = 0.5 * v_td * T_SETTLE_RAMP;
        (z_final, 0.0)
    }
}

/// Convert footpad bottom height `z_pad` to hull center height `z_hull`.
#[inline]
fn z_hull_from_pad(z_pad: f64) -> f64 {
    z_pad + H_LEG_CLEARANCE + R_HULL
}

/// Convert hull center height `z_hull` to nozzle exit plane height `z_nozzle`.
#[inline]
fn z_nozzle_from_hull(z_hull: f64) -> f64 {
    z_hull - R_HULL
}

// ─── Shared Lander State for Synchronized CFD IBM + SPH Footpads ─────────────

#[derive(Clone, Debug)]
struct SharedLanderState {
    x_center: f64,
    y_center: f64,
    z_pad: f64,
    vz: f64,
    nozzle_active: bool,
}

impl SharedLanderState {
    fn hull_pose(&self) -> RigidPose {
        RigidPose::translating(
            [self.x_center, self.y_center, z_hull_from_pad(self.z_pad)],
            [0.0, 0.0, self.vz],
        )
    }
}

// ─── SPH Bed + 4 Rigid Footpads Builder ──────────────────────────────────────

/// Return a workspace-local or `$TMPDIR`-backed scratch directory for SPH output (never `/tmp`).
fn sph_scratch_dir(tag: &str) -> PathBuf {
    let base = std::env::var_os("TMPDIR")
        .map(PathBuf::from)
        .unwrap_or_else(|| PathBuf::from("examples/bench_rocket_landing/out/_sph_scratch"));
    let dir = base.join(format!("bench_rocket_landing_{tag}"));
    let _ = fs::create_dir_all(&dir);
    dir
}

fn build_sph_lander_app(cfg: &RunArgs, x_off: f64, decomp: [i32; 3], z_pad0: f64) -> App {
    let dump_dir = sph_scratch_dir(&cfg.tag).to_string_lossy().into_owned();
    let sp = cfg.spacing;
    let bin = 3.5 * sp;
    let floor_lo = -H_BED - 2.0 * sp;

    // 4 rigid footpads at (x_off ± PAD_OFFSET, ±PAD_OFFSET), bottom at z_pad0.
    // Give them a tiny initial sentinel velocity so `sph_freeze_boundary` identifies them
    // as driven footpad particles, then our coupling loop updates `boundary_vel` every tick.
    let pad_z_hi = z_pad0 + PAD_THICK.max(1.8 * sp);
    let pad_centers = [
        (x_off - PAD_OFFSET, -PAD_OFFSET),
        (x_off + PAD_OFFSET, -PAD_OFFSET),
        (x_off - PAD_OFFSET, PAD_OFFSET),
        (x_off + PAD_OFFSET, PAD_OFFSET),
    ];
    let mut pad_blocks = String::new();
    for (px, py) in pad_centers {
        let x0 = (px - PAD_HALF_W).max(-HALF_XY + sp);
        let x1 = (px + PAD_HALF_W).min(HALF_XY - sp);
        let y0 = (py - PAD_HALF_W).max(-HALF_XY + sp);
        let y1 = (py + PAD_HALF_W).min(HALF_XY - sp);
        pad_blocks.push_str(&format!(
            "[[sph.insert]]\nmaterial=\"regolith\"\n\
             region_min=[{x0:.6},{y0:.6},{z_pad0:.6}]\n\
             region_max=[{x1:.6},{y1:.6},{pad_z_hi:.6}]\n\
             spacing={sp:.6}\nfrozen=true\nboundary_velocity=[0.0,0.0,-1e-9]\n"
        ));
    }

    let toml = format!(
        "[comm]\nprocessors_x={}\nprocessors_y={}\nprocessors_z={}\n\
         [domain]\nx_low=-{HALF_XY}\nx_high={HALF_XY}\ny_low=-{HALF_XY}\ny_high={HALF_XY}\n\
         z_low={floor_lo}\nz_high={Z_SPH_HI}\n\
         boundary_x=\"periodic\"\nboundary_y=\"periodic\"\nboundary_z=\"fixed\"\n\
         [neighbor]\nnewton=false\nskin_fraction=1.2\nbin_size={bin}\n\
         [gravity]\ngx=0.0\ngy=0.0\ngz=-{g}\n\
         [sph]\n[[sph.materials]]\nname=\"regolith\"\nmu_s={MU_S}\nmu_2={MU_2}\ni0={I0_RHEO}\n\
         rho_s={RHO_S}\nrho_c={RHO_B}\nbulk_modulus={BULK_MODULUS}\npoisson=0.3\nd={D_GRAIN}\nrestitution=0.7\n\
         [[sph.insert]]\nmaterial=\"regolith\"\nregion_min=[-{HALF_XY},-{HALF_XY},{floor_lo}]\n\
         region_max=[{HALF_XY},{HALF_XY},-{H_BED}]\nspacing={sp}\nfrozen=true\n\
         [[sph.insert]]\nmaterial=\"regolith\"\nregion_min=[-{HALF_XY},-{HALF_XY},-{H_BED}]\n\
         region_max=[{HALF_XY},{HALF_XY},0.0]\nspacing={sp}\nrest_density={RHO_B}\n\
         {pad_blocks}\
         [output]\ndir=\"{dump_dir}\"\n\
         [[run]]\nname=\"landing\"\nsteps=10000000\ndt={dt}\n",
        decomp[0],
        decomp[1],
        decomp[2],
        g = cfg.g_acc,
        dt = cfg.dt_sph,
    );

    let mut app = App::new();
    app.add_resource(grass_io::Config::from_str(&toml));
    app.add_resource(grass_io::Input {
        filename: format!("rocket_landing_{}", cfg.tag),
        output_dir: Some(dump_dir),
    });
    app.add_plugins(CorePlugins)
        .add_plugins(SphDefaultPlugins)
        .add_plugins(SphGravityPlugin);
    app
}

/// Set vertical velocity of all driven footpad boundary particles (those above the floor).
fn set_footpad_velocity(parent: &mut App, vz: f64) {
    // Keep a tiny non-zero sentinel when resting so `sph_freeze_boundary` continues
    // reporting `SphPlateForce` even when the vehicle is stationary on the bed.
    let v_pin = if vz.abs() < 1e-12 { -1e-12 } else { vz };
    let cell = parent.get_mut_resource(TypeId::of::<SubApps>()).unwrap();
    let mut gd = cell.borrow_mut();
    let subs = gd.downcast_mut::<SubApps>().unwrap();
    let sph_sub = subs.find("sph").expect("sph");
    let atom_c = sph_sub.resource_cell(TypeId::of::<Atom>()).unwrap().borrow();
    let reg_c = sph_sub
        .resource_cell(TypeId::of::<AtomDataRegistry>())
        .unwrap()
        .borrow();
    let atoms = atom_c.downcast_ref::<Atom>().unwrap();
    let reg = reg_c.downcast_ref::<AtomDataRegistry>().unwrap();
    let mut sph = reg.expect_mut::<SphAtom>("SphAtom");
    let n = atoms.nlocal() as usize;
    for i in 0..n {
        if sph.is_boundary[i] > 0.5 && atoms.pos[i][2] > -H_BED + 0.02 {
            sph.boundary_vel[i] = [0.0, 0.0, v_pin];
        }
    }
}

/// Read current `SphPlateForce` (bed upward reaction force on driven footpads).
fn read_footpad_force(parent: &App) -> SphPlateForce {
    inspect_subapp_resource(parent, "sph", |plate: &SphPlateForce| *plate)
}

/// Settle only the free granular bed particles hydrostatically while holding footpads fixed.
/// Uses strong velocity damping (`damp`) until `v_max_sph < 5e-3 m/s` for 20 consecutive steps
/// (minimum 250 steps, maximum `damped_steps`), zeroes residual velocities, and then runs
/// `verify_steps` undamped steps to confirm hydrostatic equilibrium (`n_eroded == 0` at `t = 0`).
fn settle_sph_bed_hydrostatic(
    parent: &mut App,
    damped_steps: usize,
    verify_steps: usize,
    damp: f64,
) {
    set_footpad_velocity(parent, 0.0);
    let cell = parent.get_mut_resource(TypeId::of::<SubApps>()).unwrap();
    let mut gd = cell.borrow_mut();
    let subs = gd.downcast_mut::<SubApps>().unwrap();
    let mut quiet_streak = 0usize;
    for step in 0..damped_steps {
        subs.tick("sph");
        let sph_sub = subs.find("sph").expect("sph");
        let mut atom_c = sph_sub
            .resource_cell(TypeId::of::<Atom>())
            .unwrap()
            .borrow_mut();
        let reg_c = sph_sub
            .resource_cell(TypeId::of::<AtomDataRegistry>())
            .unwrap()
            .borrow();
        let atoms = atom_c.downcast_mut::<Atom>().unwrap();
        let reg = reg_c.downcast_ref::<AtomDataRegistry>().unwrap();
        let sph = reg.expect::<SphAtom>("SphAtom");
        let n = atoms.nlocal() as usize;
        let mut vmax2 = 0.0f64;
        for i in 0..n {
            if sph.is_boundary[i] <= 0.5 {
                atoms.vel[i][0] *= damp;
                atoms.vel[i][1] *= damp;
                atoms.vel[i][2] *= damp;
                let v2 = atoms.vel[i][0] * atoms.vel[i][0]
                    + atoms.vel[i][1] * atoms.vel[i][1]
                    + atoms.vel[i][2] * atoms.vel[i][2];
                if v2 > vmax2 {
                    vmax2 = v2;
                }
            }
        }
        if step >= 250 && vmax2.sqrt() < 5.0e-3 {
            quiet_streak += 1;
            if quiet_streak >= 25 {
                break;
            }
        } else {
            quiet_streak = 0;
        }
    }
    // Zero residual velocities before undamped verification
    {
        let sph_sub = subs.find("sph").expect("sph");
        let mut atom_c = sph_sub
            .resource_cell(TypeId::of::<Atom>())
            .unwrap()
            .borrow_mut();
        let reg_c = sph_sub
            .resource_cell(TypeId::of::<AtomDataRegistry>())
            .unwrap()
            .borrow();
        let atoms = atom_c.downcast_mut::<Atom>().unwrap();
        let reg = reg_c.downcast_ref::<AtomDataRegistry>().unwrap();
        let sph = reg.expect::<SphAtom>("SphAtom");
        let n = atoms.nlocal() as usize;
        for i in 0..n {
            if sph.is_boundary[i] <= 0.5 {
                atoms.vel[i] = [0.0, 0.0, 0.0];
            }
        }
    }
    for _ in 0..verify_steps {
        subs.tick("sph");
    }
}

// ─── Crater, Positivity & Inventory Diagnostics ──────────────────────────────

struct CraterMetrics {
    depth_m: f64,
    radius_m: f64,
    volume_m3: f64,
    mass_free_kg: f64,
    n_free: usize,
    n_eroded: usize,
    v_max_sph: f64,
    n_nan_sph: usize,
    z_profile_x: Vec<(f64, f64)>,
}

fn detect_host() -> String {
    std::env::var("MAC_RUN_HOST")
        .or_else(|_| std::env::var("HOSTNAME"))
        .ok()
        .filter(|s| !s.trim().is_empty())
        .or_else(|| {
            fs::read_to_string("/etc/hostname")
                .ok()
                .map(|s| s.trim().to_string())
        })
        .unwrap_or_else(|| "unknown".to_string())
}

/// Build the smooth 2-D bed surface elevation `z_bed(x, y)` using linear vertical tent-kernel
/// deposition on sub-cell vertical bins (`dz_b = 0.5 * spacing`), eliminating integer-count
/// stair-stepping in crater depth while preserving exact solid volume.
fn extract_bed_surface(
    parent: &App,
    spacing: f64,
) -> (usize, usize, f64, Vec<f64>, f64, usize, f64, usize) {
    let col_w = (1.25 * spacing).max(0.032);
    let nx_b = ((2.0 * HALF_XY) / col_w).round() as usize;
    let ny_b = nx_b;
    let dz_b = 0.5 * spacing;
    let nz_b = ((H_BED + 0.12) / dz_b).ceil() as usize;

    let mut vol_bins = vec![0.0f64; nx_b * ny_b * nz_b];
    let mut mass_free_kg = 0.0;
    let mut n_free = 0usize;
    let mut v_max_sph = 0.0f64;
    let mut n_nan_sph = 0usize;
    let cell_vol = col_w * col_w * dz_b;
    let inv_rho_s = 1.0 / RHO_S;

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
                    n_nan_sph += 1;
                    continue;
                }
                let m = sph.particle_mass[i];
                let vp = m * inv_rho_s;
                mass_free_kg += m;
                let spd = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
                if spd > v_max_sph {
                    v_max_sph = spd;
                }
                n_free += 1;

                let ix = ((p[0] + HALF_XY) / col_w).floor() as isize;
                let iy = ((p[1] + HALF_XY) / col_w).floor() as isize;
                if ix >= 0 && (ix as usize) < nx_b && iy >= 0 && (iy as usize) < ny_b {
                    let base = (iy as usize * nx_b + ix as usize) * nz_b;
                    // Partition-of-unity linear tent kernel of half-width `spacing` on `dz_b = 0.5 * spacing`
                    // bins: a uniform vertical lattice of spacing `spacing` yields a ripple-free `phi`
                    // field with zero inter-layer gaps while conserving exact solid volume.
                    let inv_sp = 1.0 / spacing;
                    let iz_lo = (((p[2] - spacing + H_BED) / dz_b) - 0.5).ceil() as isize;
                    let iz_hi = (((p[2] + spacing + H_BED) / dz_b) - 0.5).floor() as isize;
                    for iz in iz_lo..=iz_hi {
                        if iz >= 0 && (iz as usize) < nz_b {
                            let z_bin = -H_BED + (iz as f64 + 0.5) * dz_b;
                            let w = (1.0 - (p[2] - z_bin).abs() * inv_sp).max(0.0) * 0.5;
                            vol_bins[base + iz as usize] += vp * w;
                        }
                    }
                }
            }
        });
    });

    let phi_thresh = 0.18;
    let mut z_bed = vec![-H_BED; nx_b * ny_b];
    for iy in 0..ny_b {
        for ix in 0..nx_b {
            let base = (iy * nx_b + ix) * nz_b;
            let mut top_z = -H_BED;
            let mut prev_phi = 0.0;
            let mut entered_bed = false;
            for iz in 0..nz_b {
                let phi = vol_bins[base + iz] / cell_vol;
                if phi >= phi_thresh {
                    top_z = -H_BED + (iz as f64 + 0.5) * dz_b;
                    prev_phi = phi;
                    entered_bed = true;
                } else if entered_bed {
                    let denom = (prev_phi - phi).max(1e-12);
                    let frac = ((prev_phi - phi_thresh) / denom).clamp(0.0, 1.0);
                    top_z = -H_BED + ((iz as f64 - 0.5) + frac) * dz_b;
                    break;
                }
            }
            z_bed[iy * nx_b + ix] = top_z;
        }
    }

    (nx_b, ny_b, col_w, z_bed, mass_free_kg, n_free, v_max_sph, n_nan_sph)
}

fn measure_initial_bed_top(parent: &App, spacing: f64) -> f64 {
    let (_, _, _, mut z_bed, _, _, _, _) = extract_bed_surface(parent, spacing);
    if z_bed.is_empty() {
        return 0.0;
    }
    z_bed.sort_by(|a, b| a.partial_cmp(b).unwrap());
    z_bed[z_bed.len() / 2]
}

fn measure_crater(
    parent: &App,
    spacing: f64,
    z0_bed: f64,
    x_center: f64,
) -> CraterMetrics {
    let (nx_b, ny_b, col_w, z_bed, mass_free_kg, n_free, v_max_sph, n_nan_sph) =
        extract_bed_surface(parent, spacing);

    let mut n_eroded = 0usize;
    inspect_subapp_resource(parent, "sph", |atoms: &Atom| {
        inspect_subapp_resource(parent, "sph", |reg: &AtomDataRegistry| {
            let sph = reg.expect::<SphAtom>("SphAtom");
            for i in 0..atoms.nlocal() as usize {
                if sph.is_boundary[i] > 0.5 {
                    continue;
                }
                let p = atoms.pos[i];
                let v = atoms.vel[i];
                let spd = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
                if p[2] > z0_bed + spacing || spd > 0.10 {
                    n_eroded += 1;
                }
            }
        });
    });

    // Centerline crater depth within r <= max(1.5*R_NOZZLE, col_w) of nozzle axis
    let r_center = (1.5 * R_NOZZLE).max(col_w);
    let mut min_z_center = z0_bed;
    for iy in 0..ny_b {
        let cy = -HALF_XY + (iy as f64 + 0.5) * col_w;
        for ix in 0..nx_b {
            let cx = -HALF_XY + (ix as f64 + 0.5) * col_w;
            let r = ((cx - x_center).powi(2) + cy * cy).sqrt();
            if r <= r_center {
                min_z_center = min_z_center.min(z_bed[iy * nx_b + ix]);
            }
        }
    }
    let depth_m = (z0_bed - min_z_center).max(0.0);

    // Crater volume and effective outer radius where depression > max(0.15*depth, 0.35*spacing)
    let dep_cut = (0.15 * depth_m).max(0.35 * spacing);
    let mut volume_m3 = 0.0;
    let mut area_crater = 0.0;
    for iy in 0..ny_b {
        for ix in 0..nx_b {
            let dep = z0_bed - z_bed[iy * nx_b + ix];
            if dep > dep_cut {
                volume_m3 += dep * col_w * col_w;
                area_crater += col_w * col_w;
            }
        }
    }
    let radius_m = (area_crater / PI).sqrt();

    let iy0 = ny_b / 2;
    let mut z_profile_x = Vec::with_capacity(nx_b);
    for ix in 0..nx_b {
        let cx = -HALF_XY + (ix as f64 + 0.5) * col_w;
        z_profile_x.push((cx, z_bed[iy0 * nx_b + ix]));
    }

    CraterMetrics {
        depth_m,
        radius_m,
        volume_m3,
        mass_free_kg,
        n_free,
        n_eroded,
        v_max_sph,
        n_nan_sph,
        z_profile_x,
    }
}

struct CfdHealth {
    min_rho: f64,
    min_p: f64,
    min_t: f64,
    max_mach: f64,
    max_t: f64,
    n_nan: usize,
    fluid_cons: ConsVar,
}

fn measure_cfd_health(parent: &App) -> CfdHealth {
    let mut h = CfdHealth {
        min_rho: f64::INFINITY,
        min_p: f64::INFINITY,
        min_t: f64::INFINITY,
        max_mach: 0.0,
        max_t: 0.0,
        n_nan: 0,
        fluid_cons: ConsVar::ZERO,
    };
    inspect_subapp_resource(parent, "cfd", |mesh: &UniformMesh| {
        inspect_subapp_resource(parent, "cfd", |reg: &FieldRegistry| {
            inspect_subapp_resource(parent, "cfd", |eos_res: &EosResource| {
                let state = reg.expect::<CfdState>("CfdState");
                let por = reg.expect::<PorosityField>("PorosityField");
                let mask = reg.expect::<SolidMask>("SolidMask");
                let eos = eos_res.0.as_ref();
                for c in 0..mesh.n_cells_total() {
                    if !mesh.is_local_cell(c) || mask.solid[c] {
                        continue;
                    }
                    let vol = mesh.cell_volume(c);
                    h.fluid_cons = h.fluid_cons + state.u[c] * vol;
                    let eps = por.eps[c].clamp(1e-6, 1.0);
                    let u_intr = state.u[c] * (1.0 / eps);
                    let prim = eos.cons_to_prim(&u_intr);
                    if !(prim.rho.is_finite()
                        && prim.p.is_finite()
                        && prim.t.is_finite()
                        && prim.u.is_finite()
                        && prim.v.is_finite()
                        && prim.w.is_finite())
                    {
                        h.n_nan += 1;
                        continue;
                    }
                    h.min_rho = h.min_rho.min(prim.rho);
                    h.min_p = h.min_p.min(prim.p);
                    h.min_t = h.min_t.min(prim.t);
                    h.max_t = h.max_t.max(prim.t);
                    let spd = (prim.u * prim.u + prim.v * prim.v + prim.w * prim.w).sqrt();
                    let a = eos.sound_speed(&u_intr).max(1e-6);
                    let mach = spd / a;
                    if mach > h.max_mach {
                        h.max_mach = mach;
                    }
                }
            });
        });
    });
    h
}

// ─── Frame Exporter for 1080p MP4 Videos ─────────────────────────────────────

#[allow(clippy::too_many_arguments)]
fn save_video_frame(
    dir: &std::path::Path,
    frame_idx: usize,
    t: f64,
    parent: &App,
    spacing: f64,
    lander: &SharedLanderState,
    z0_bed: f64,
    profile_x: &[(f64, f64)],
) {
    // 1. SPH centerline slice (|y| <= 1.5*spacing for free grains; include all footpad particles projected on x-z)
    let p_path = dir.join(format!("sph_{frame_idx:04}.csv"));
    let mut pf = BufWriter::new(File::create(p_path).expect("create sph frame"));
    writeln!(pf, "# t={t:.6}").unwrap();
    writeln!(pf, "x,y,z,vx,vz,speed,pressure,is_boundary").unwrap();
    let y_slice = 1.6 * spacing;
    inspect_subapp_resource(parent, "sph", |atoms: &Atom| {
        inspect_subapp_resource(parent, "sph", |reg: &AtomDataRegistry| {
            let sph = reg.expect::<SphAtom>("SphAtom");
            for i in 0..atoms.nlocal() as usize {
                let p = atoms.pos[i];
                let is_b = sph.is_boundary[i];
                let is_footpad = is_b > 0.5 && p[2] > -H_BED + 0.02;
                if p[1].abs() <= y_slice || is_footpad {
                    let v = atoms.vel[i];
                    let spd = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
                    let btag = if is_footpad { 2 } else if is_b > 0.5 { 1 } else { 0 };
                    writeln!(
                        pf,
                        "{:.5},{:.5},{:.5},{:.4},{:.4},{:.4},{:.2},{btag}",
                        p[0], p[1], p[2], v[0], v[2], spd, sph.pressure[i]
                    )
                    .unwrap();
                }
            }
        });
    });

    // 2. CFD centerline slice (y = 0 plane)
    let c_path = dir.join(format!("cfd_{frame_idx:04}.csv"));
    let mut cf = BufWriter::new(File::create(c_path).expect("create cfd frame"));
    writeln!(cf, "# t={t:.6}").unwrap();
    writeln!(cf, "x,z,u,w,p,T,mach,eps,solid").unwrap();
    inspect_subapp_resource(parent, "cfd", |mesh: &UniformMesh| {
        inspect_subapp_resource(parent, "cfd", |reg: &FieldRegistry| {
            inspect_subapp_resource(parent, "cfd", |eos_res: &EosResource| {
                let state = reg.expect::<CfdState>("CfdState");
                let por = reg.expect::<PorosityField>("PorosityField");
                let mask = reg.expect::<SolidMask>("SolidMask");
                let eos = eos_res.0.as_ref();
                let [nx, ny, nz] = mesh.dims();
                let ng = mesh.n_ghost();
                let iy_slice = ng + ny / 2;
                for iz in 0..nz {
                    for ix in 0..nx {
                        let c = mesh.idx_raw(ix + ng, iy_slice, iz + ng);
                        let ctr = mesh.cell_centroid(c);
                        let eps = por.eps[c].clamp(1e-6, 1.0);
                        let u_intr = state.u[c] * (1.0 / eps);
                        let prim = eos.cons_to_prim(&u_intr);
                        let spd = (prim.u * prim.u + prim.v * prim.v + prim.w * prim.w).sqrt();
                        let a = eos.sound_speed(&u_intr).max(1e-6);
                        let mach = spd / a;
                        let s = if mask.solid[c] { 1 } else { 0 };
                        writeln!(
                            cf,
                            "{:.5},{:.5},{:.3},{:.3},{:.2},{:.2},{:.4},{:.4},{s}",
                            ctr[0], ctr[2], prim.u, prim.w, prim.p, prim.t, mach, eps
                        )
                        .unwrap();
                    }
                }
            });
        });
    });

    // 3. Crater profile
    let pr_path = dir.join(format!("prof_{frame_idx:04}.csv"));
    let mut prf = BufWriter::new(File::create(pr_path).expect("create prof frame"));
    writeln!(prf, "x,z_bed").unwrap();
    for &(x, z) in profile_x {
        writeln!(prf, "{x:.5},{z:.5}").unwrap();
    }

    // 4. Lander telemetry snapshot
    let l_path = dir.join(format!("lander_{frame_idx:04}.json"));
    let z_hull = z_hull_from_pad(lander.z_pad);
    let z_noz = z_nozzle_from_hull(z_hull);
    let json = format!(
        "{{\"t\":{t:.6},\"x\":{:.5},\"y\":{:.5},\"z_hull\":{z_hull:.5},\"z_nozzle\":{z_noz:.5},\
         \"z_pad\":{:.5},\"vz\":{:.5},\"r_hull\":{R_HULL:.5},\"r_nozzle\":{R_NOZZLE:.5},\
         \"pad_offset\":{PAD_OFFSET:.5},\"pad_half_w\":{PAD_HALF_W:.5},\
         \"nozzle_active\":{},\"z0_bed\":{z0_bed:.5}}}\n",
        lander.x_center,
        lander.y_center,
        lander.z_pad,
        lander.vz,
        lander.nozzle_active
    );
    fs::write(l_path, json).expect("write lander json");
}

// ─── CFD App Builder ─────────────────────────────────────────────────────────

#[allow(clippy::too_many_arguments)]
fn build_cfd_app(
    cfg_mesh: UniformMeshConfig,
    shared_lander: Arc<Mutex<SharedLanderState>>,
    drag_law: GranularDragLaw,
    include_pressure_grad: bool,
    nozzle_t_end: f64,
    cfl: f64,
    fixed_dt: Option<f64>,
) -> App {
    let gas = IdealGas::air();
    let rho_amb = P_AMB / (R_GAS * T_AMB);
    let init_gas = move |_x: Vec3| {
        let eos = IdealGas::air();
        eos.prim_to_cons(&PrimVar::new(rho_amb, 0.0, 0.0, 0.0, P_AMB, T_AMB))
    };
    let amb_cons = gas.prim_to_cons(&PrimVar::new(rho_amb, 0.0, 0.0, 0.0, P_AMB, T_AMB));

    let mut bcs = BoundaryRegistry::default();
    let outlet = BackPressureOutlet {
        p_out: P_AMB,
        r_gas: R_GAS,
    };
    bcs.set(BoundarySide::XLo, outlet);
    bcs.set(BoundarySide::XHi, outlet);
    bcs.set(BoundarySide::YLo, outlet);
    bcs.set(BoundarySide::YHi, outlet);
    bcs.set(BoundarySide::ZLo, SlipWall);
    bcs.set(BoundarySide::ZHi, outlet);

    let shared_for_motion = Arc::clone(&shared_lander);
    let body = MovingRigidBody::new(
        0,
        RigidBodyShape::Sphere { radius: R_HULL },
        PrescribedMotion::Custom(Arc::new(move |_t: f64| {
            shared_for_motion.lock().unwrap().hull_pose()
        })),
    );
    let nozzle = MovingNozzle::new(
        0,
        [0.0, 0.0, -R_HULL],
        [0.0, 0.0, -1.0],
        R_NOZZLE,
        NozzleStateSpec::TotalConditions {
            p0: P0_CHAMBER,
            t0: T0_CHAMBER,
            mach_exit: MACH_EXIT,
        },
    )
    .into_3d()
    .with_active_window(0.0, nozzle_t_end);

    let ibm = MovingBodyIbmPlugin::new(vec![body], amb_cons)
        .with_nozzles(vec![nozzle])
        .with_fresh_cell_policy(FreshCellPolicy::NormalInterpolated)
        .with_wall_thermal(SolidWallThermal::MovingAdiabatic);

    let mut cfd = App::new();
    cfd.add_plugins(FieldDefaultPlugins { mesh: cfg_mesh })
        .add_plugins(CfdStatePlugin::new(init_gas))
        .add_plugins(IdealGasPlugin)
        .add_plugins(PorosityPlugin::pure_gas())
        .add_plugins(VolumeAveragedBoundaryPlugin::<UniformMesh>::new(bcs))
        .add_plugins(IntegratorPlugin::rk3())
        .add_plugins(VolumeAveragedFluxPlugin::<UniformMesh>::new(Hllc))
        .add_plugins(ibm)
        .add_plugins(GranularDragPlugin::uniform(
            GranularDragConfig {
                viscosity: MU_GAS,
                include_pressure_grad,
                include_drag_work: include_pressure_grad,
                stage_weights: StageWeightScheme::TvdRk3,
                integration: DragIntegration::PointImplicit,
                corrupt_eps_power: false,
            },
            drag_law,
        ))
        .add_plugins(SolverPlugin::<UniformMesh>::new(SolverConfig {
            cfl,
            fixed_dt,
            viscous: false,
        }));
    cfd
}

/// Deposit initial SPH bed porosity into CFD and scale `U_eps = eps * U_intr`.
fn predeposit_initial_porosity(parent: &mut App, pcfg: PorosityConfig) {
    let pts = inspect_subapp_resource(parent, "sph", |atoms: &Atom| {
        inspect_subapp_resource(parent, "sph", |reg: &AtomDataRegistry| {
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

/// Update porosity from exported `PeriPointSet` while preserving intrinsic gas state `U_intr`.
fn refresh_porosity_preserve_intrinsic(parent: &App, pcfg: PorosityConfig) {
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
    let mask = reg.expect::<SolidMask>("SolidMask");
    for c in 0..mesh.n_cells_total() {
        if mask.solid[c] {
            por.eps[c] = 1.0;
            por.phi[c] = 0.0;
            continue;
        }
        let eo = eps_old[c].clamp(pcfg.eps_min, 1.0);
        let en = por.eps[c].clamp(pcfg.eps_min, 1.0);
        state.u[c] = state.u[c] * (en / eo);
    }
}

/// Set CFD `SolverState.time` to `t_sim` (for active_window nozzle cut-off timing) and
/// tick CFD `n_steps` full RK3 steps (3 sub-ticks per RK3 step).
fn advance_cfd_steps(parent: &mut App, t_sim: f64, n_steps: usize) {
    let cell = parent.get_mut_resource(TypeId::of::<SubApps>()).unwrap();
    let mut gd = cell.borrow_mut();
    let subs = gd.downcast_mut::<SubApps>().unwrap();
    {
        let cfd_sub = subs.find("cfd").expect("cfd");
        let mut s_c = cfd_sub
            .resource_cell(TypeId::of::<SolverState>())
            .unwrap()
            .borrow_mut();
        let sstate = s_c.downcast_mut::<SolverState>().unwrap();
        sstate.time = t_sim;
    }
    for _ in 0..(n_steps * 3) {
        subs.tick("cfd");
    }
}

// ─── Stage A / Stage B / Severed Main Driver ─────────────────────────────────

fn run_landing_simulation(cfg: &RunArgs, two_way: bool, severed: bool) {
    let t_wall0 = Instant::now();
    let host = detect_host();

    let cfg_mesh = UniformMeshConfig {
        nx: cfg.nx,
        ny: cfg.nx,
        nz: cfg.nz,
        ng: 2,
        bounds_lo: [-HALF_XY, -HALF_XY, -H_BED],
        bounds_hi: [HALF_XY, HALF_XY, Z_CFD_HI],
        ..Default::default()
    };
    let pcfg = PorosityConfig {
        kernel: DepositionKernel::Trilinear,
        wrap: BoundaryWrap {
            periodic: [false, false, false],
        },
        eps_min: 0.25,
    };

    let shared_lander = Arc::new(Mutex::new(SharedLanderState {
        x_center: cfg.x_offset,
        y_center: 0.0,
        z_pad: Z_PAD_INIT,
        vz: VZ_INIT,
        nozzle_active: true,
    }));

    let drag_law = if severed {
        GranularDragLaw::Zero
    } else {
        GranularDragLaw::DiFelice { diameter: D_GRAIN }
    };

    let cfd = build_cfd_app(
        cfg_mesh,
        Arc::clone(&shared_lander),
        drag_law,
        !severed,
        T_TOUCHDOWN,
        0.32,
        None,
    );
    let sph = build_sph_lander_app(cfg, cfg.x_offset, [1, 1, 1], Z_PAD_INIT);
    let mut parent = couple_sph_cfd_volfrac(sph, cfd, RHO_S, pcfg, 0, 0);

    // 1. Settle granular SPH bed hydrostatically before engine ignition
    settle_sph_bed_hydrostatic(&mut parent, 600, 40, 0.94);
    let z0_bed = measure_initial_bed_top(&parent, cfg.spacing);
    let m0 = measure_crater(&parent, cfg.spacing, z0_bed, cfg.x_offset);
    let m_init = m0.mass_free_kg;
    println!(
        "  SETTLED tag={} n_free={} z0={:.4}m v_max_sph={:.4}m/s n_eroded_0={}",
        cfg.tag, m0.n_free, z0_bed, m0.v_max_sph, m0.n_eroded
    );

    // 2. Pre-deposit settled bed porosity into CFD
    predeposit_initial_porosity(&mut parent, pcfg);

    let mut csv_writer = cfg.out_csv.as_ref().map(|p| {
        if let Some(par) = p.parent() {
            let _ = fs::create_dir_all(par);
        }
        let mut w = BufWriter::new(File::create(p).expect("create csv"));
        writeln!(
            w,
            "t_s,z_hull_m,z_nozzle_m,z_pad_m,v_lander_ms,nozzle_active,\
             depth_m,radius_m,volume_m3,f_pad_z_n,mass_free_kg,rel_mass_err,\
             n_eroded,min_rho,min_p,min_t,max_mach,max_t_gas,v_max_sph,wall_s"
        )
        .unwrap();
        w
    });
    if let Some(vdir) = cfg.video_dir.as_ref() {
        fs::create_dir_all(vdir).expect("create video dir");
    }

    let sph_per_couple = ((cfg.couple_dt / cfg.dt_sph).round() as usize).max(1);
    let n_couples = (cfg.t_end / cfg.couple_dt).ceil() as usize;
    let video_every = (n_couples / 150).max(1);
    let mut frame_idx = 0usize;

    let mut z_pad_cur = Z_PAD_INIT;
    let mut vz_cur = VZ_INIT;
    let mut two_way_engaged = false;

    println!(
        "bench_rocket_landing host={} mode={} tag={} g={:.2} grid={}x{}x{} sp={:.4} x_off={:.3} two_way={} severed={} n_free={} z0={:.4}",
        host, cfg.mode, cfg.tag, cfg.g_acc, cfg.nx, cfg.nx, cfg.nz, cfg.spacing,
        cfg.x_offset, two_way, severed, m0.n_free, z0_bed
    );

    let mut min_rho_all = f64::INFINITY;
    let mut min_p_all = f64::INFINITY;
    let mut min_t_all = f64::INFINITY;
    let mut max_mass_err = 0.0f64;
    let mut max_f_pad = 0.0f64;
    let mut d_pre_td = 0.0f64;
    let mut t_sim = 0.0;

    for k in 0..=n_couples {
        if t_wall0.elapsed().as_secs_f64() > cfg.max_secs {
            println!("WALL_CAP reached at t={t_sim:.4}s");
            break;
        }

        // Update lander kinematics
        let nozzle_active = t_sim <= T_TOUCHDOWN;
        if !two_way || !two_way_engaged {
            let (zp, vp) = prescribed_pad_kinematics(t_sim);
            z_pad_cur = zp;
            vz_cur = vp;
            if two_way && t_sim >= T_TOUCHDOWN {
                two_way_engaged = true;
            }
        }
        {
            let mut st = shared_lander.lock().unwrap();
            st.z_pad = z_pad_cur;
            st.vz = vz_cur;
            st.nozzle_active = nozzle_active;
        }

        // Export SPH -> CFD
        parent.run();
        if k > 0 {
            refresh_porosity_preserve_intrinsic(&parent, pcfg);
        }

        // Advance CFD (initial plume establishment at k=0, then refresh per coupling step)
        let n_cfd = if k == 0 {
            cfg.cfd_init_substeps
        } else {
            cfg.cfd_substeps
        };
        advance_cfd_steps(&mut parent, t_sim, n_cfd);

        // Import CFD interphase forces -> SPH
        parent.run();

        // Measure diagnostics
        let m = measure_crater(&parent, cfg.spacing, z0_bed, cfg.x_offset);
        let ch = measure_cfd_health(&parent);
        let plate = read_footpad_force(&parent);
        let rel_mass_err = (m.mass_free_kg - m_init).abs() / m_init.max(1e-30);
        let wall_s = t_wall0.elapsed().as_secs_f64();

        min_rho_all = min_rho_all.min(ch.min_rho);
        min_p_all = min_p_all.min(ch.min_p);
        min_t_all = min_t_all.min(ch.min_t);
        max_mass_err = max_mass_err.max(rel_mass_err);
        max_f_pad = max_f_pad.max(plate.force[2]);
        if t_sim <= T_TOUCHDOWN {
            d_pre_td = d_pre_td.max(m.depth_m);
        }

        if ch.n_nan > 0 || m.n_nan_sph > 0 || ch.min_rho <= 0.0 || ch.min_p <= 0.0 || ch.min_t <= 0.0
        {
            eprintln!(
                "ERROR: positivity/NaN failure at k={k} t={t_sim:.4}s min_rho={:.3e} min_p={:.3e} min_t={:.2} cfd_nan={} sph_nan={}",
                ch.min_rho, ch.min_p, ch.min_t, ch.n_nan, m.n_nan_sph
            );
            std::process::exit(2);
        }

        let z_hull = z_hull_from_pad(z_pad_cur);
        let z_noz = z_nozzle_from_hull(z_hull);
        if let Some(w) = csv_writer.as_mut() {
            writeln!(
                w,
                "{t_sim:.6},{z_hull:.5},{z_noz:.5},{z_pad_cur:.5},{vz_cur:.5},{},\
                 {:.6},{:.6},{:.9},{:.4},{:.6},{:.3e},{},{:.5e},{:.3},{:.2},{:.4},{:.2},{:.4},{:.2}",
                if nozzle_active { 1 } else { 0 },
                m.depth_m,
                m.radius_m,
                m.volume_m3,
                plate.force[2],
                m.mass_free_kg,
                rel_mass_err,
                m.n_eroded,
                ch.min_rho,
                ch.min_p,
                ch.min_t,
                ch.max_mach,
                ch.max_t,
                m.v_max_sph,
                wall_s
            )
            .unwrap();
            let _ = w.flush();
        }
        if let Some(vdir) = cfg.video_dir.as_ref() {
            if k % video_every == 0 || k == n_couples {
                let st_snap = shared_lander.lock().unwrap().clone();
                save_video_frame(
                    vdir,
                    frame_idx,
                    t_sim,
                    &parent,
                    cfg.spacing,
                    &st_snap,
                    z0_bed,
                    &m.z_profile_x,
                );
                frame_idx += 1;
            }
        }
        if k <= 3 || k % 20 == 0 || k == n_couples {
            println!(
                "  k={k:3}/{n_couples} t={t_sim:5.3}s z_pad={z_pad_cur:6.3}m vz={vz_cur:6.3}m/s noz={} d={:5.2}cm R={:5.2}cm Fpad={:7.1}N Mmax={:4.2} Tmax={:6.0}K eroded={:4}/{} merr={:.1e} wall={:.1}s",
                if nozzle_active { "ON " } else { "OFF" },
                m.depth_m * 100.0,
                m.radius_m * 100.0,
                plate.force[2],
                ch.max_mach,
                ch.max_t,
                m.n_eroded,
                m.n_free,
                rel_mass_err,
                wall_s
            );
        }

        if k == n_couples {
            break;
        }

        // Advance SPH sub-App for `sph_per_couple` steps
        if two_way && two_way_engaged {
            // Two-way vehicle dynamics: footpad SPH bed reaction decelerates & settles the lander!
            let dt = cfg.dt_sph;
            for _ in 0..sph_per_couple {
                set_footpad_velocity(&mut parent, vz_cur);
                {
                    let cell = parent.get_mut_resource(TypeId::of::<SubApps>()).unwrap();
                    let mut gd = cell.borrow_mut();
                    let subs = gd.downcast_mut::<SubApps>().unwrap();
                    subs.tick("sph");
                }
                let pf = read_footpad_force(&parent);
                // Vertical equation of motion: m * dv_z/dt = F_pad_z - m * g - F_strut_damp
                // Generic oleo-strut / crushable-honeycomb damping (`C_STRUT_DAMP`) is active
                // only while footpads are in contact with the regolith bed (`F_pad_z > 1 N`),
                // dissipating touchdown rebound energy so the lander settles onto the bed.
                let f_damp = if pf.force[2] > 1.0 {
                    C_STRUT_DAMP * vz_cur
                } else {
                    0.0
                };
                let az = ((pf.force[2] - f_damp) / cfg.m_lander) - cfg.g_acc;
                vz_cur += az * dt;
                // Do not let footpads penetrate below the frozen floor
                if z_pad_cur <= -H_BED + 2.0 * cfg.spacing && vz_cur < 0.0 {
                    vz_cur = 0.0;
                }
                z_pad_cur += vz_cur * dt;
            }
        } else {
            set_footpad_velocity(&mut parent, vz_cur);
            let cell = parent.get_mut_resource(TypeId::of::<SubApps>()).unwrap();
            let mut gd = cell.borrow_mut();
            let subs = gd.downcast_mut::<SubApps>().unwrap();
            for _ in 0..sph_per_couple {
                subs.tick("sph");
            }
        }
        t_sim += cfg.couple_dt;
    }

    let m_end = measure_crater(&parent, cfg.spacing, z0_bed, cfg.x_offset);
    println!(
        "DONE mode={} tag={} t_end={:.3}s d_final={:.3}cm R_final={:.3}cm V_final={:.1}cm3 d_pre_td={:.3}cm Fpad_max={:.1}N min_rho={:.3e} min_p={:.2} min_T={:.2} max_merr={:.3e} wall={:.1}s",
        cfg.mode,
        cfg.tag,
        t_sim,
        m_end.depth_m * 100.0,
        m_end.radius_m * 100.0,
        m_end.volume_m3 * 1e6,
        d_pre_td * 100.0,
        max_f_pad,
        min_rho_all,
        min_p_all,
        min_t_all,
        max_mass_err,
        t_wall0.elapsed().as_secs_f64()
    );
}

// ─── Gate 1 & Gate 4: Exact Coupled Mass/Momentum/Energy Budget + Positivity ─

/// Accumulator for exact RK3 stage-weighted volumetric interphase & porous sources
/// on fluid cells during `--mode budget`, enabling machine-precision global closure
/// checks for mass, momentum, AND total energy alongside `IbmBudget`.
#[derive(Clone, Debug, Default)]
struct BudgetSourceTracker {
    p_gradeps_mom: [f64; 3],
    drag_mom_sink: [f64; 3],
    drag_work_sink: f64,
    compaction_work: f64,
}

impl BudgetSourceTracker {
    fn total_cons_source(&self) -> ConsVar {
        ConsVar {
            rho: 0.0,
            rho_u: self.p_gradeps_mom[0] + self.drag_mom_sink[0],
            rho_v: self.p_gradeps_mom[1] + self.drag_mom_sink[1],
            rho_w: self.p_gradeps_mom[2] + self.drag_mom_sink[2],
            rho_e: self.drag_work_sink + self.compaction_work,
        }
    }
}

/// `PostFlux` observer system for `--mode budget`: accumulates exact TVD-RK3
/// stage-weighted volumetric sources (`p ∇ε`, interphase drag momentum sink,
/// interphase drag work, and `-p ∂ε/∂t` compaction work) over all fluid cells.
#[allow(clippy::too_many_arguments)]
fn accumulate_volfrac_budget_sources(
    mesh: Res<UniformMesh>,
    reg: Res<FieldRegistry>,
    eos: Res<EosResource>,
    solver: Res<SolverState>,
    points: Res<PeriPointSet>,
    iff: Res<InterphaseForceField>,
    mut tracker: ResMut<BudgetSourceTracker>,
) {
    let w_stage = match solver.rk_stage {
        cfd_solver::RkStage::First => 1.0 / 6.0,
        cfd_solver::RkStage::Second => 1.0 / 6.0,
        cfd_solver::RkStage::Third => 2.0 / 3.0,
    };
    let w_dt = w_stage * solver.dt;
    let state = reg.expect::<CfdState>("CfdState");
    let por = reg.expect::<PorosityField>("PorosityField");
    let mask = reg.expect::<SolidMask>("SolidMask");
    let n_total = mesh.n_cells_total();

    // Compute exact discrete `grad_eps` identically to `VolumeAveragedFluxPlugin`
    let mut grad_eps = vec![[0.0f64; 3]; n_total];
    mesh.for_each_face(&mut |f| {
        let an = f.area_normal;
        let area = (an[0] * an[0] + an[1] * an[1] + an[2] * an[2]).sqrt();
        if area == 0.0 {
            return;
        }
        let nhat = [an[0] / area, an[1] / area, an[2] / area];
        let eps_f = 0.5 * (por.eps[f.owner] + por.eps[f.other]);
        let inv_vo = area / mesh.cell_volume(f.owner);
        grad_eps[f.owner][0] += eps_f * inv_vo * nhat[0];
        grad_eps[f.owner][1] += eps_f * inv_vo * nhat[1];
        grad_eps[f.owner][2] += eps_f * inv_vo * nhat[2];
        if f.patch.is_none() && mesh.is_local_cell(f.other) {
            let inv_vr = area / mesh.cell_volume(f.other);
            grad_eps[f.other][0] -= eps_f * inv_vr * nhat[0];
            grad_eps[f.other][1] -= eps_f * inv_vr * nhat[1];
            grad_eps[f.other][2] -= eps_f * inv_vr * nhat[2];
        }
    });

    let has_deps_dt = por.deps_dt.len() >= n_total;
    let mut pg_mom = [0.0; 3];
    let mut comp_w = 0.0;
    for c in 0..n_total {
        if !mesh.is_local_cell(c) || mask.solid[c] {
            continue;
        }
        let vol = mesh.cell_volume(c);
        let u_intr = state.u[c] * (1.0 / por.eps[c]);
        let p = eos.0.pressure(&u_intr);
        pg_mom[0] += vol * p * grad_eps[c][0];
        pg_mom[1] += vol * p * grad_eps[c][1];
        pg_mom[2] += vol * p * grad_eps[c][2];
        if has_deps_dt {
            comp_w -= vol * p * por.deps_dt[c];
        }
    }

    let mut drag_w = 0.0;
    for (f, pt) in iff.forces.iter().zip(points.points.iter()) {
        drag_w -= f.drag[0] * pt.vel[0] + f.drag[1] * pt.vel[1] + f.drag[2] * pt.vel[2];
    }

    for d in 0..3 {
        tracker.p_gradeps_mom[d] += w_dt * pg_mom[d];
        tracker.drag_mom_sink[d] += w_dt * iff.total_cfd_drag_sink[d];
    }
    tracker.drag_work_sink += w_dt * drag_w;
    tracker.compaction_work += w_dt * comp_w;
}

/// Build an interior granular SPH bed strictly away from all outer domain faces
/// (`[-0.30, 0.30]^2 × [-0.15, 0.0]` inside `[-HALF_XY, HALF_XY]^2 × [-H_BED, Z_CFD_HI]`)
/// so `eps = 1.0` on all domain and IBM faces for exact global budget closure.
fn build_interior_sph_budget_app(dt: f64, g_acc: f64, spacing: f64) -> App {
    let dump_dir = sph_scratch_dir("budget_gate").to_string_lossy().into_owned();
    let bin = 3.5 * spacing;
    let floor_lo = -H_BED - 2.0 * spacing;
    let toml = format!(
        "[comm]\nprocessors_x=1\nprocessors_y=1\nprocessors_z=1\n\
         [domain]\nx_low=-{HALF_XY}\nx_high={HALF_XY}\ny_low=-{HALF_XY}\ny_high={HALF_XY}\n\
         z_low={floor_lo}\nz_high={Z_SPH_HI}\n\
         boundary_x=\"periodic\"\nboundary_y=\"periodic\"\nboundary_z=\"fixed\"\n\
         [neighbor]\nnewton=false\nskin_fraction=1.2\nbin_size={bin}\n\
         [gravity]\ngx=0.0\ngy=0.0\ngz=-{g_acc}\n\
         [sph]\n[[sph.materials]]\nname=\"regolith\"\nmu_s={MU_S}\nmu_2={MU_2}\ni0={I0_RHEO}\n\
         rho_s={RHO_S}\nrho_c={RHO_B}\nbulk_modulus={BULK_MODULUS}\npoisson=0.3\nd={D_GRAIN}\nrestitution=0.7\n\
         [[sph.insert]]\nmaterial=\"regolith\"\nregion_min=[-0.30,-0.30,-0.25]\n\
         region_max=[0.30,0.30,-0.15]\nspacing={spacing}\nfrozen=true\n\
         [[sph.insert]]\nmaterial=\"regolith\"\nregion_min=[-0.30,-0.30,-0.15]\n\
         region_max=[0.30,0.30,0.0]\nspacing={spacing}\nrest_density={RHO_B}\n\
         [output]\ndir=\"{dump_dir}\"\n\
         [[run]]\nname=\"budget\"\nsteps=10000000\ndt={dt}\n"
    );
    let mut app = App::new();
    app.add_resource(grass_io::Config::from_str(&toml));
    app.add_resource(grass_io::Input {
        filename: "rocket_landing_budget_gate".to_string(),
        output_dir: Some(dump_dir),
    });
    app.add_plugins(CorePlugins)
        .add_plugins(SphDefaultPlugins)
        .add_plugins(SphGravityPlugin);
    app
}

fn run_budget_gate(cfg: &RunArgs) {
    let t_wall0 = Instant::now();
    let host = detect_host();

    // 3-D box with the interior granular SPH bed strictly away from all domain faces
    // and IBM faces (`eps = 1.0` on all boundaries), with the descending lander moving
    // across multiple cell layers (`n_covered > 0, n_fresh > 0`) while firing its hot
    // underexpanded M=2.0 nozzle into the eroding bed.
    let cfg_mesh = UniformMeshConfig {
        nx: 16,
        ny: 16,
        nz: 24,
        ng: 2,
        bounds_lo: [-HALF_XY, -HALF_XY, -H_BED],
        bounds_hi: [HALF_XY, HALF_XY, Z_CFD_HI],
        ..Default::default()
    };
    let pcfg = PorosityConfig {
        kernel: DepositionKernel::Trilinear,
        wrap: BoundaryWrap {
            periodic: [false, false, false],
        },
        eps_min: 0.25,
    };

    // Rapid descent (`vz = -180 m/s`, still subsonic M ≈ 0.45) over 100 steps × 5 µs
    // displaces the hull by 0.090 m (> 1.25 cell heights dz = 0.070 m), genuinely
    // exercising MovingBodyIbmPlugin cell covering & uncovering (`n_covered > 0, n_fresh > 0`).
    let vz_budget = -180.0;
    let z_pad_init_b = 0.44;
    let shared_lander = Arc::new(Mutex::new(SharedLanderState {
        x_center: 0.0,
        y_center: 0.0,
        z_pad: z_pad_init_b,
        vz: vz_budget,
        nozzle_active: true,
    }));

    let dt_phys = 5.0e-6;
    let mut cfd = build_cfd_app(
        cfg_mesh,
        Arc::clone(&shared_lander),
        GranularDragLaw::DiFelice { diameter: D_GRAIN },
        true,
        10.0,
        0.30,
        Some(dt_phys),
    );
    cfd.add_resource(BudgetSourceTracker::default());
    cfd.add_update_system(accumulate_volfrac_budget_sources, MeshScheduleSet::PostFlux);

    let sp_budget = 0.05;
    let sph = build_interior_sph_budget_app(dt_phys, cfg.g_acc, sp_budget);

    // Prepare CFD + SPH through standard volfrac coupler (3 CFD RK3 sub-ticks = 1 full RK3 step + 1 SPH step per tick)
    let mut parent = couple_sph_cfd_volfrac(sph, cfd, RHO_S, pcfg, 3, 1);
    predeposit_initial_porosity(&mut parent, pcfg);

    // Sync IbmBudget initial_fluid to the post-porosity-scaled fluid inventory
    {
        let subs = parent.get_resource_ref::<SubApps>().expect("SubApps");
        let cfd_sub = subs.find("cfd").expect("cfd");
        let mesh_c = cfd_sub.resource_cell(TypeId::of::<UniformMesh>()).unwrap().borrow();
        let reg_c = cfd_sub.resource_cell(TypeId::of::<FieldRegistry>()).unwrap().borrow();
        let mut bud_c = cfd_sub.resource_cell(TypeId::of::<IbmBudget>()).unwrap().borrow_mut();
        let mesh = mesh_c.downcast_ref::<UniformMesh>().unwrap();
        let reg = reg_c.downcast_ref::<FieldRegistry>().unwrap();
        let state = reg.expect::<CfdState>("CfdState");
        let mask = reg.expect::<SolidMask>("SolidMask");
        let bud = bud_c.downcast_mut::<IbmBudget>().unwrap();
        let mut q0 = ConsVar::ZERO;
        for c in 0..mesh.n_cells_total() {
            if mesh.is_local_cell(c) && !mask.solid[c] {
                q0 = q0 + state.u[c] * mesh.cell_volume(c);
            }
        }
        bud.initial_fluid = q0;
        bud.current_fluid = q0;
    }

    let z0_bed = measure_initial_bed_top(&parent, sp_budget);
    let m0 = measure_crater(&parent, sp_budget, z0_bed, 0.0);

    let n_steps = 90usize;
    let mut min_rho = f64::INFINITY;
    let mut min_p = f64::INFINITY;
    let mut min_t = f64::INFINITY;
    let mut max_mach = 0.0f64;
    let mut max_drag_sym_err = 0.0f64;
    let mut total_nan = 0usize;

    for step in 0..n_steps {
        let t_now = (step as f64) * dt_phys;
        {
            let mut st = shared_lander.lock().unwrap();
            st.z_pad = z_pad_init_b + vz_budget * t_now;
            st.vz = vz_budget;
        }
        parent.run();

        let ch = measure_cfd_health(&parent);
        min_rho = min_rho.min(ch.min_rho);
        min_p = min_p.min(ch.min_p);
        min_t = min_t.min(ch.min_t);
        max_mach = max_mach.max(ch.max_mach);
        total_nan += ch.n_nan;

        // Check exact interphase drag-pair symmetry on every step
        inspect_subapp_resource(&parent, "cfd", |iff: &InterphaseForceField| {
            let mut diff2 = 0.0;
            let mut norm2 = 0.0;
            for d in 0..3 {
                let s = iff.total_cfd_drag_sink[d] + iff.total_pd_drag_force[d];
                diff2 += s * s;
                norm2 += iff.total_pd_drag_force[d] * iff.total_pd_drag_force[d];
            }
            if norm2 > 1e-24 {
                let rel = diff2.sqrt() / norm2.sqrt();
                if rel > max_drag_sym_err {
                    max_drag_sym_err = rel;
                }
            }
        });
    }

    let m_end = measure_crater(&parent, sp_budget, z0_bed, 0.0);
    total_nan += m_end.n_nan_sph;

    let sph_mass_err = (m_end.mass_free_kg - m0.mass_free_kg).abs() / m0.mass_free_kg.max(1e-30);
    let vol_src = inspect_subapp_resource(&parent, "cfd", |tr: &BudgetSourceTracker| {
        tr.total_cons_source()
    });
    let (
        gas_mass_closure,
        gas_mom_closure,
        gas_energy_closure,
        nozzle_mass_in,
        nozzle_thrust_z,
        nozzle_energy_in,
        n_cov,
        n_fresh,
    ) = inspect_subapp_resource(&parent, "cfd", |bud: &IbmBudget| {
        let err = bud.closure_error() - vol_src;
        let scale_m = bud
            .initial_fluid
            .rho
            .abs()
            .max(bud.nozzle_flux.rho.abs())
            .max(1e-30);
        let scale_mom = bud
            .nozzle_flux
            .rho_w
            .abs()
            .max(bud.ibm_wall_flux.rho_w.abs())
            .max(bud.current_fluid.rho_w.abs())
            .max(1e-30);
        let err_mom = (err.rho_u * err.rho_u + err.rho_v * err.rho_v + err.rho_w * err.rho_w).sqrt();
        let scale_e = bud
            .initial_fluid
            .rho_e
            .abs()
            .max(bud.nozzle_flux.rho_e.abs())
            .max(1e-30);
        (
            err.rho.abs() / scale_m,
            err_mom / scale_mom,
            err.rho_e.abs() / scale_e,
            bud.nozzle_flux.rho,
            bud.nozzle_flux.rho_w,
            bud.nozzle_flux.rho_e,
            bud.n_covered_total,
            bud.n_fresh_total,
        )
    });

    let gas = IdealGas::air();
    let area_noz = PI * R_NOZZLE * R_NOZZLE;
    let spec = NozzleStateSpec::TotalConditions {
        p0: P0_CHAMBER,
        t0: T0_CHAMBER,
        mach_exit: MACH_EXIT,
    };
    let t_tot = (n_steps as f64) * dt_phys;
    let mdot_analytic = spec.analytic_mass_flow(&gas, area_noz);
    let mdot_sim = nozzle_mass_in / t_tot;
    let thrust_analytic = spec.analytic_gross_thrust(&gas, area_noz);
    let thrust_sim = -nozzle_thrust_z / t_tot;
    let energy_analytic = spec.analytic_energy_flux_rel(&gas, area_noz);
    let energy_sim = nozzle_energy_in / t_tot;

    let pass_sph_mass = sph_mass_err <= 1e-12;
    let pass_drag_sym = max_drag_sym_err <= 1e-12;
    let pass_pos = total_nan == 0 && min_rho > 0.0 && min_p > 0.0 && min_t > 0.0;
    let pass_gas_mass = gas_mass_closure <= 1e-12;
    let pass_gas_mom = gas_mom_closure <= 1e-12;
    let pass_gas_energy = gas_energy_closure <= 1e-12;
    let pass_ibm_motion = n_cov > 0 && n_fresh > 0;

    println!(
        "BUDGET_GATE host={} steps={} dt={:.1e} sph_mass_err={:.3e} drag_sym_err={:.3e} \
         gas_mass_closure={:.3e} gas_mom_closure={:.3e} gas_energy_closure={:.3e} \
         mdot_sim={:.4} mdot_ref={:.4} thrust_sim={:.1} thrust_ref={:.1} \
         energy_sim={:.1} energy_ref={:.1} n_cov={} n_fresh={} min_rho={:.3e} min_p={:.2} \
         min_T={:.2} max_mach={:.3} nan={} wall={:.1}s",
        host,
        n_steps,
        dt_phys,
        sph_mass_err,
        max_drag_sym_err,
        gas_mass_closure,
        gas_mom_closure,
        gas_energy_closure,
        mdot_sim,
        mdot_analytic,
        thrust_sim,
        thrust_analytic,
        energy_sim,
        energy_analytic,
        n_cov,
        n_fresh,
        min_rho,
        min_p,
        min_t,
        max_mach,
        total_nan,
        t_wall0.elapsed().as_secs_f64()
    );

    if let Some(out_p) = cfg.out_csv.as_ref() {
        if let Some(par) = out_p.parent() {
            let _ = fs::create_dir_all(par);
        }
        let json = format!(
            "{{\"host\":\"{host}\",\"steps\":{n_steps},\"dt\":{dt_phys:.6e},\
             \"sph_mass_err\":{sph_mass_err:.6e},\"drag_sym_err\":{max_drag_sym_err:.6e},\
             \"gas_mass_closure\":{gas_mass_closure:.6e},\
             \"gas_mom_closure\":{gas_mom_closure:.6e},\
             \"gas_energy_closure\":{gas_energy_closure:.6e},\
             \"mdot_sim\":{mdot_sim:.6},\"mdot_ref\":{mdot_analytic:.6},\
             \"thrust_sim\":{thrust_sim:.4},\"thrust_ref\":{thrust_analytic:.4},\
             \"energy_sim\":{energy_sim:.4},\"energy_ref\":{energy_analytic:.4},\
             \"n_covered\":{n_cov},\"n_fresh\":{n_fresh},\
             \"min_rho\":{min_rho:.6e},\"min_p\":{min_p:.4},\"min_t\":{min_t:.4},\
             \"max_mach\":{max_mach:.4},\"n_nan\":{total_nan},\
             \"pass_sph_mass\":{pass_sph_mass},\"pass_drag_sym\":{pass_drag_sym},\
             \"pass_gas_mass\":{pass_gas_mass},\"pass_gas_mom\":{pass_gas_mom},\
             \"pass_gas_energy\":{pass_gas_energy},\"pass_ibm_motion\":{pass_ibm_motion},\
             \"pass_positivity\":{pass_pos}}}\n"
        );
        fs::write(out_p, json).expect("write budget json");
    }

    if !(pass_sph_mass
        && pass_drag_sym
        && pass_gas_mass
        && pass_gas_mom
        && pass_gas_energy
        && pass_ibm_motion
        && pass_pos)
    {
        eprintln!("BUDGET_GATE FAILED");
        std::process::exit(1);
    }
}

// ─── Gate 5: MPI Decomposition Invariance (1/2/4 ranks) ──────────────────────

#[cfg(feature = "mpi-routing")]
fn run_mpi_gate(cfg: &RunArgs) {
    use field_core::{CommPlugin, FieldRegistryPlugin, HaloPeriodicity, UniformMeshPlugin};

    let comm = CommHandle::new();
    let rank = comm.rank();
    let size = comm.size();
    let decomp = match size {
        1 => [1, 1, 1],
        2 => [2, 1, 1],
        4 => [2, 2, 1],
        n => [n, 1, 1],
    };

    let cfg_mesh = UniformMeshConfig {
        nx: 16,
        ny: 16,
        nz: 20,
        ng: 2,
        bounds_lo: [-HALF_XY, -HALF_XY, -H_BED],
        bounds_hi: [HALF_XY, HALF_XY, Z_CFD_HI],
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

    let dt_phys = 5.0e-6;
    let sph_cfg = RunArgs {
        spacing: 0.06,
        dt_sph: dt_phys,
        tag: format!("mpi_np{size}"),
        ..cfg.clone()
    };
    let mut sph = build_sph_lander_app(&sph_cfg, 0.0, decomp, 0.45);
    sph.prepare();

    let gas = IdealGas::air();
    let rho_amb = P_AMB / (R_GAS * T_AMB);
    let init_gas = move |_x: Vec3| {
        let eos = IdealGas::air();
        eos.prim_to_cons(&PrimVar::new(rho_amb, 0.0, 0.0, 0.0, P_AMB, T_AMB))
    };
    let amb_cons = gas.prim_to_cons(&PrimVar::new(rho_amb, 0.0, 0.0, 0.0, P_AMB, T_AMB));

    let mut bcs = BoundaryRegistry::default();
    bcs.set(BoundarySide::XLo, cfd_boundary::Periodic);
    bcs.set(BoundarySide::XHi, cfd_boundary::Periodic);
    bcs.set(BoundarySide::YLo, cfd_boundary::Periodic);
    bcs.set(BoundarySide::YHi, cfd_boundary::Periodic);
    bcs.set(BoundarySide::ZLo, SlipWall);
    bcs.set(
        BoundarySide::ZHi,
        BackPressureOutlet {
            p_out: P_AMB,
            r_gas: R_GAS,
        },
    );

    let body = MovingRigidBody::new(
        0,
        RigidBodyShape::Sphere { radius: R_HULL },
        PrescribedMotion::ConstantVelocity {
            x0: [0.0, 0.0, z_hull_from_pad(0.20)],
            velocity: [0.0, 0.0, -2.0],
            angle_z: 0.0,
            omega_z: 0.0,
        },
    );
    let nozzle = MovingNozzle::new(
        0,
        [0.0, 0.0, -R_HULL],
        [0.0, 0.0, -1.0],
        R_NOZZLE,
        NozzleStateSpec::TotalConditions {
            p0: P0_CHAMBER,
            t0: T0_CHAMBER,
            mach_exit: MACH_EXIT,
        },
    )
    .into_3d();

    let ibm = MovingBodyIbmPlugin::new(vec![body], amb_cons)
        .with_nozzles(vec![nozzle])
        .with_fresh_cell_policy(FreshCellPolicy::NormalInterpolated)
        .with_wall_thermal(SolidWallThermal::MovingAdiabatic);

    let mut cfd = App::new();
    cfd.add_plugins(CommPlugin)
        .add_plugins(FieldRegistryPlugin)
        .add_plugins(
            UniformMeshPlugin::new(cfg_mesh)
                .with_halo_periodicity(HaloPeriodicity::on([true, true, false])),
        )
        .add_plugins(CfdStatePlugin::new(init_gas))
        .add_plugins(IdealGasPlugin)
        .add_plugins(PorosityPlugin::pure_gas())
        .add_plugins(VolumeAveragedBoundaryPlugin::<UniformMesh>::new(bcs))
        .add_plugins(IntegratorPlugin::rk3())
        .add_plugins(VolumeAveragedFluxPlugin::<UniformMesh>::new(Hllc))
        .add_plugins(ibm)
        .add_plugins(GranularDragPlugin::uniform(
            GranularDragConfig {
                viscosity: MU_GAS,
                include_pressure_grad: true,
                include_drag_work: true,
                stage_weights: StageWeightScheme::TvdRk3,
                integration: DragIntegration::PointImplicit,
                corrupt_eps_power: false,
            },
            GranularDragLaw::DiFelice { diameter: D_GRAIN },
        ))
        .add_plugins(SolverPlugin::<UniformMesh>::new(SolverConfig {
            cfl: 0.30,
            fixed_dt: Some(dt_phys),
            viscous: false,
        }));

    let local_pts = extract_sph_peri_points(&sph, RHO_S);
    cfd.add_resource(PeriPointSet { points: local_pts });
    cfd.add_resource(pcfg);
    cfd.add_resource(DepositionStats::default());
    cfd.add_resource(PorosityRateTracker::default());
    cfd.add_update_system(deposit_points_system, MeshScheduleSet::PreHalo);
    cfd.prepare();

    // Pre-deposit porosity across ranks
    {
        let mesh = cfd.get_resource_ref::<UniformMesh>().unwrap();
        let reg = cfd.get_resource_ref::<FieldRegistry>().unwrap();
        let pts = cfd.get_resource_ref::<PeriPointSet>().unwrap();
        let mut por = reg.expect_mut::<PorosityField>("PorosityField");
        if let Some(backend) = comm.try_backend() {
            let mut init_bufs = MpiCouplingBuffers::default();
            let _ = deposit_solid_fraction_mpi(
                &mesh,
                &global,
                &pts.points,
                &mut por,
                pcfg,
                backend,
                &mut init_bufs,
            );
        } else {
            let _ = deposit_solid_fraction(&mesh, &pts.points, &mut por, pcfg);
        }
        let mut state = reg.expect_mut::<CfdState>("CfdState");
        let mask = reg.expect::<SolidMask>("SolidMask");
        for c in 0..mesh.n_cells_total() {
            if !mask.solid[c] {
                state.u[c] = state.u[c] * por.eps[c];
            }
        }
    }

    let n_steps = 40usize;
    for _ in 0..n_steps {
        for _ in 0..3 {
            cfd.run();
        }
    }

    // Reduce global fluid conserved totals and nozzle flux across all ranks.
    // Note: `InterphaseForceField.total_pd_*` is already globally reduced by
    // `granular_drag_source_mpi_system`, so read directly without double-reducing.
    let (m_gas, pz_gas, e_gas, noz_m, noz_pz) = {
        let mesh = cfd.get_resource_ref::<UniformMesh>().unwrap();
        let reg = cfd.get_resource_ref::<FieldRegistry>().unwrap();
        let state = reg.expect::<CfdState>("CfdState");
        let mask = reg.expect::<SolidMask>("SolidMask");
        let bud = cfd.get_resource_ref::<IbmBudget>().unwrap();
        let mut q = ConsVar::ZERO;
        for c in 0..mesh.n_cells_total() {
            if mesh.is_local_cell(c) && !mask.solid[c] {
                q = q + state.u[c] * mesh.cell_volume(c);
            }
        }
        (
            comm.all_reduce_sum(q.rho),
            comm.all_reduce_sum(q.rho_w),
            comm.all_reduce_sum(q.rho_e),
            comm.all_reduce_sum(bud.nozzle_flux.rho),
            comm.all_reduce_sum(bud.nozzle_flux.rho_w),
        )
    };
    let (f_drag_z, f_pgrad_z) = {
        let iff = cfd.get_resource_ref::<InterphaseForceField>().unwrap();
        (iff.total_pd_drag_force[2], iff.total_pd_pgrad_force[2])
    };

    if rank == 0 {
        println!(
            "MPI_GATE np={size} steps={n_steps} m_gas={m_gas:.15e} pz_gas={pz_gas:.15e} \
             e_gas={e_gas:.15e} noz_m={noz_m:.15e} noz_pz={noz_pz:.15e} \
             f_drag_z={f_drag_z:.15e} f_pgrad_z={f_pgrad_z:.15e}"
        );
        if let Some(out_p) = cfg.out_csv.as_ref() {
            if let Some(par) = out_p.parent() {
                let _ = fs::create_dir_all(par);
            }
            let json = format!(
                "{{\"np\":{size},\"steps\":{n_steps},\"m_gas\":{m_gas:.16e},\
                 \"pz_gas\":{pz_gas:.16e},\"e_gas\":{e_gas:.16e},\
                 \"noz_m\":{noz_m:.16e},\"noz_pz\":{noz_pz:.16e},\
                 \"f_drag_z\":{f_drag_z:.16e},\"f_pgrad_z\":{f_pgrad_z:.16e}}}\n"
            );
            fs::write(out_p, json).expect("write mpi json");
        }
    }
    comm.finalize();
}

#[cfg(not(feature = "mpi-routing"))]
fn run_mpi_gate(_cfg: &RunArgs) {
    eprintln!("--mode mpi requires --features mpi-routing");
    std::process::exit(64);
}

// ─── Entry Point ─────────────────────────────────────────────────────────────

fn main() {
    let cfg = parse_args();
    match cfg.mode.as_str() {
        "stage_a" => run_landing_simulation(&cfg, false, false),
        "stage_b" => run_landing_simulation(&cfg, true, false),
        "severed" => run_landing_simulation(&cfg, false, true),
        "budget" => run_budget_gate(&cfg),
        "mpi" => run_mpi_gate(&cfg),
        other => {
            eprintln!("Unknown --mode '{other}' (expected stage_a | stage_b | budget | severed | mpi)");
            std::process::exit(64);
        }
    }
}
