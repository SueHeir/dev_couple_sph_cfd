//! Coupled Plume–Surface Interaction (PSI) Fluidized-Regolith Landing & Bearing Capacity
//! (`bench_psi_fluidized_landing`).
//!
//! Built on top of the cleaned `sph_cfd` crate (`sph_cfd::volfrac` + `sph_cfd::lander`) and
//! directly extending `dev_soil_sph/examples/footpad` (driven rigid footpad + `SphPlateForce`
//! bearing-sinkage) and `dev_soil_sph/examples/defluidization` (two-branch granular stress
//! handoff: dilated `ρ < ρ_c` collisional `p_KT(T)` vs consolidated `ρ ≥ ρ_c` enduring-contact
//! `μ(I)`).
//!
//! ## Key Physical & Visual Design
//! 1. **Exact `y = 0` physical & visual slice alignment (`'+'` footpad layout):**
//!    The 4 rigid landing footpads are placed at `(x_c ± R_PAD, 0)` and `(x_c, ±R_PAD)` so
//!    two footpads sit directly in the `y = 0` centerline plane. Video frames and under-pad
//!    probes slice strictly through `|y| <= 1.5 * sp` (never projecting off-plane footpads
//!    onto an unrelated slice), showing real footpad–SPH particle contact, bulldozing, and
//!    sinkage.
//! 2. **Plume-fluidized footpad sizing & post-touchdown thrust tail:**
//!    `R_PAD = 0.22 m` places the pads inside/on the edge of the supersonic plume-affected
//!    zone (`R_nozzle = 0.08 m`, `R_plume ≈ 0.25–0.32 m`), with active exhaust thrust kept on
//!    slightly past touchdown (`t_td = 0.40 s`, `t_meco = 0.48 s`) so plume drag and
//!    pore-pressure gradients actively dilate (`ρ < ρ_c`) and fluidize the bed beneath the
//!    pads before de-fluidization bearing recovery sets in after MECO.
//! 3. **Four apples-to-apples 2-DOF (vertical + pitch-tilt) rigid-body landing cases:**
//!    - `--mode dry` (**Case A**): Plume-off dry-bed baseline landing (dry bearing capacity,
//!      peak `F_pad`, baseline sinkage `z_dry`, Bekker/Terzaghi comparison).
//!    - `--mode plume` (**Case B**): Live CFD supersonic plume-fluidized symmetric landing
//!      (`z_fluid > z_dry`, under-pad `ρ/ρ_c` dilation & `T` rise, post-MECO bearing recovery).
//!    - `--mode asym` (**Case C**): Lateral-offset / asymmetric fluidized-rim landing (plume
//!      impinges at `x = 0`, lander diverts `+0.12 m` onto the fluidized crater rim so the
//!      `-x` pad hits the fluidized crater while the `+x` pad hits firmer outer regolith ->
//!      differential sinkage, pitch tilt `θ(t)`, and tip-over margin).
//!    - `--mode prefluid` (**Case D**): Artificially pre-fluidized bed control matching
//!      `dev_soil_sph/examples/defluidization` (`ρ_0 = 0.9167 ρ_c`, `T_0 = 0.05 m²/s²`,
//!      no CFD plume), directly bridging Liz's artificial-fluidization bearing test to live
//!      two-way CFD-plume fluidization.
//! 4. **Conservation, resolution & MPI verification modes:**
//!    - `--mode budget`: Exact coupled gas mass/momentum/energy closure, SPH mass conservation,
//!      drag-pair symmetry, strict positivity, and active moving-IBM cover/uncover.
//!    - `--mode mpi`: 1/2/4-rank MPI decomposition invariance (`--features mpi-routing`).

use std::any::TypeId;
use std::collections::HashMap;
use std::fs::{self, File};
use std::io::{BufWriter, Write};
use std::path::PathBuf;
use std::sync::{Arc, Mutex};
use std::time::Instant;

use cfd_boundary::{BoundaryRegistry, SlipWall};
use cfd_eos::{Eos, EosResource, IdealGas};
use cfd_ibm::{
    FreshCellPolicy, IbmBudget, MovingBodyIbmPlugin, MovingNozzle, MovingRigidBody,
    NozzleStateSpec, RigidBodyShape, SolidWallThermal,
};
use cfd_riemann::Hllc;
use cfd_solver::{
    CfdStatePlugin, IdealGasPlugin, IntegratorPlugin, SolverConfig, SolverPlugin, SolverState,
};
use cfd_state::{CfdState, ConsVar, PrimVar, SolidMask};
use field_core::{
    BoundarySide, FieldDefaultPlugins, FieldRegistry, FvMesh, StructuredMesh, UniformMesh,
    UniformMeshConfig, Vec3,
};
use grass_app::prelude::*;
use grass_multi::SubApps;
use sph_cfd::lander::*;
use sph_cfd::volfrac::*;
use sph_core::prelude::*;

// ─── Generic ASSUMED Vehicle, Engine, Ambient, and Regolith Parameters ───────

/// Ambient continuum atmosphere pressure [Pa] (ASSUMED: Mars-like continuum regime).
const P_AMB: f64 = 1_000.0;
/// Ambient gas temperature [K] (ASSUMED).
const T_AMB: f64 = 250.0;
/// Gas dynamic viscosity [Pa·s] for Di Felice (1994) interphase drag (ASSUMED).
const MU_GAS: f64 = 1.60e-5;
/// Chamber stagnation pressure [Pa] (ASSUMED: underexpanded supersonic plume, M_e = 2.0).
const P0_CHAMBER: f64 = 9_500.0;
/// Chamber stagnation temperature [K] (ASSUMED).
const T0_CHAMBER: f64 = 1_800.0;
/// Design nozzle exit Mach number (ASSUMED).
const MACH_EXIT: f64 = 2.0;

/// Generic blunt lander hull radius [m] (ASSUMED).
const R_HULL: f64 = 0.20;
/// Nozzle exit aperture radius [m] (ASSUMED: D_e = 0.16 m).
const R_NOZZLE: f64 = 0.08;
/// Vertical clearance from footpad bottom plane to nozzle exit plane [m] (ASSUMED).
const H_LEG_CLEARANCE: f64 = 0.26;
/// Radial distance of each '+' footpad center from lander axis [m] (ASSUMED: inside/edge of
/// plume-fluidized zone, with (-R_PAD, 0) and (+R_PAD, 0) directly in the y = 0 slice).
const R_PAD: f64 = 0.22;
/// Footpad half-width [m] (ASSUMED: 0.12 m × 0.12 m rigid square footpad).
const PAD_HALF_W: f64 = 0.06;
/// Footpad vertical thickness [m] (ASSUMED: ~2 layers of SPH boundary particles).
const PAD_THICK: f64 = 0.055;
/// Lander dry mass [kg] (ASSUMED: mg = 130.55 N on Mars g = 3.73 m/s²).
const M_LANDER_DEFAULT: f64 = 35.0;
/// Lander pitch moment of inertia I_yy [kg·m²] about CM (ASSUMED: 35 kg, R_hull=0.20 m + legs ≈ 1.2 kg·m²).
const I_YY_LANDER: f64 = 1.2;
/// Center-of-mass height above footpad bottom plane [m] (= H_LEG_CLEARANCE + R_HULL).
const H_CM_ABOVE_PAD: f64 = H_LEG_CLEARANCE + R_HULL;
/// Contact-gated vertical landing-leg oleo-strut viscous damping [N·s/m] (ASSUMED).
const C_STRUT_Z: f64 = 300.0;
/// Contact-gated rotational pitch damping [N·m·s/rad] from opposing leg struts (ASSUMED).
const C_STRUT_THETA: f64 = 3.0;

/// Regolith simulant grain diameter [m] (ASSUMED: 2.5 mm coarse basaltic/quartz simulant).
const D_GRAIN: f64 = 2.5e-3;
/// Grain solid density [kg/m³] (ASSUMED).
const RHO_S: f64 = 2_650.0;
/// Critical (close-packed) bulk density ρ_c [kg/m³] (ASSUMED: Φ_c = 0.60, ε_0 = 0.40).
const RHO_C: f64 = 1_590.0;
/// Artificially pre-fluidized density for Case D (matching dev_soil_sph/examples/defluidization
/// Φ = 0.55 < Φ_c = 0.60 => 0.9167 * ρ_c).
const RHO_PREFLUID: f64 = 1_457.5;
/// Artificially pre-fluidized granular temperature T_0 [m²/s²] for Case D (matching
/// dev_soil_sph/examples/defluidization).
const T_PREFLUID: f64 = 0.05;
/// Tiny thermal noise seed [m²/s²] applied identically after settling in Cases A/B/C so
/// `kt_production_rate` activates naturally under plume shear without altering dry static pressure.
const T_NOISE_SEED: f64 = 1.0e-5;
/// μ(I) granular rheology parameters (ASSUMED: cohesionless regolith simulant, φ ≈ 33°).
const MU_S: f64 = 0.65;
const MU_2: f64 = 0.91;
const I0_RHEO: f64 = 0.28;
/// Weakly compressible SPH bulk modulus [Pa] (ASSUMED: c_sph ≈ 7.1 m/s).
const BULK_MODULUS: f64 = 8.0e4;

/// Domain geometry [m]: full 3-D box [-HALF_XY, HALF_XY]^2 × [-H_BED, Z_CFD_HI].
const HALF_XY: f64 = 0.60;
const H_BED: f64 = 0.40;
const Z_CFD_HI: f64 = 1.20;
/// High SPH ceiling [m] so all Mars ejecta remain inside the domain (bit-exact mass conservation).
const Z_SPH_HI: f64 = 15.0;

/// Prescribed approach descent profile arriving at (z_pad = 0.02 m, vz = -0.50 m/s) at t_td = 0.40 s:
///   z(t) = 0.40 - 1.40*t + 0.5*(2.25)*t^2  => z(0.40) = 0.02 m, v(0.40) = -0.50 m/s.
const Z_PAD_INIT: f64 = 0.40;
const VZ_INIT: f64 = -1.40;
const AZ_BRAKE: f64 = 2.25;
const T_TOUCHDOWN: f64 = 0.40;
/// Default engine cut-off time [s] for live-plume cases (80 ms past touchdown so plume-driven
/// drag & pore-pressure gradients actively fluidize the bed during initial pad contact, followed
/// by de-fluidization bearing recovery after MECO).
const T_MECO_DEFAULT: f64 = 0.48;
/// Lateral divert window for Case C (asymmetric fluidized-rim landing): plume excavates &
/// fluidizes around x = 0 for t ∈ [0, 0.22 s], then lander diverts laterally to x_divert over
/// t ∈ [0.22, 0.34 s] and descends vertically onto the rim (t ∈ [0.34, 0.40 s]) so the -x
/// footpad hits the fluidized crater while the +x footpad hits firmer outer regolith.
const T_DIVERT_START: f64 = 0.22;
const T_DIVERT_END: f64 = 0.34;
const X_DIVERT_DEFAULT: f64 = 0.12;

// ─── CLI Arguments ───────────────────────────────────────────────────────────

#[derive(Clone, Debug)]
struct FluidizedArgs {
    mode: String,
    g_acc: f64,
    nx: usize,
    nz: usize,
    spacing: f64,
    t_end: f64,
    t_meco: f64,
    dt_sph: f64,
    couple_dt: f64,
    cfd_substeps: usize,
    cfd_init_substeps: usize,
    x_divert: f64,
    m_lander: f64,
    out_csv: Option<PathBuf>,
    video_dir: Option<PathBuf>,
    max_secs: f64,
    tag: String,
}

impl Default for FluidizedArgs {
    fn default() -> Self {
        Self {
            mode: "plume".to_string(),
            g_acc: 3.73,
            nx: 24,
            nz: 32,
            spacing: 0.036,
            t_end: 0.90,
            t_meco: T_MECO_DEFAULT,
            dt_sph: 3.0e-4,
            couple_dt: 0.005,
            cfd_substeps: 25,
            cfd_init_substeps: 90,
            x_divert: X_DIVERT_DEFAULT,
            m_lander: M_LANDER_DEFAULT,
            out_csv: None,
            video_dir: None,
            max_secs: 2400.0,
            tag: "case_b_plume".to_string(),
        }
    }
}

fn parse_fluidized_args() -> FluidizedArgs {
    let mut cfg = FluidizedArgs::default();
    let defaults = RunArgs {
        nx: cfg.nx,
        nz: cfg.nz,
        spacing: cfg.spacing,
        t_end: cfg.t_end,
        dt_sph: cfg.dt_sph,
        couple_dt: cfg.couple_dt,
        cfd_substeps: cfg.cfd_substeps,
        cfd_init_substeps: cfg.cfd_init_substeps,
        severed_drag: false,
        out_csv: None,
        max_secs: cfg.max_secs,
        tag: cfg.tag.clone(),
    };
    let common = parse_args_with(defaults, |flag, args, i| match flag {
        "--mode" => {
            *i += 1;
            cfg.mode = args[*i].clone();
            true
        }
        "--g" => {
            *i += 1;
            cfg.g_acc = args[*i].parse().expect("--g");
            true
        }
        "--t-meco" => {
            *i += 1;
            cfg.t_meco = args[*i].parse().expect("--t-meco");
            true
        }
        "--x-divert" => {
            *i += 1;
            cfg.x_divert = args[*i].parse().expect("--x-divert");
            true
        }
        "--m-lander" => {
            *i += 1;
            cfg.m_lander = args[*i].parse().expect("--m-lander");
            true
        }
        "--video-dir" => {
            *i += 1;
            cfg.video_dir = Some(PathBuf::from(&args[*i]));
            true
        }
        other => {
            eprintln!("Unknown argument: {other}");
            std::process::exit(64);
        }
    });
    cfg.nx = common.nx;
    cfg.nz = common.nz;
    cfg.spacing = common.spacing;
    cfg.t_end = common.t_end;
    cfg.dt_sph = common.dt_sph;
    cfg.couple_dt = common.couple_dt;
    cfg.cfd_substeps = common.cfd_substeps;
    cfg.cfd_init_substeps = common.cfd_init_substeps;
    cfg.out_csv = common.out_csv;
    cfg.max_secs = common.max_secs;
    cfg.tag = common.tag;
    cfg
}

// ─── Per-Footpad Force & Pitch-Torque Resource (Sampled Before sph_freeze) ──

/// Per-footpad bed reaction forces and rigid-body pitch torque sampled in the SPH sub-App
/// right before `sph_freeze_boundary` zeroes boundary-particle forces.
///
/// Pad indices for the '+' layout:
/// - `0`: `-x` pad at `(x_c - R_PAD, 0)` (**in `y = 0` plane**)
/// - `1`: `+x` pad at `(x_c + R_PAD, 0)` (**in `y = 0` plane**)
/// - `2`: `-y` pad at `(x_c, -R_PAD)`
/// - `3`: `+y` pad at `(x_c, +R_PAD)`
#[derive(Clone, Copy, Debug)]
struct FootpadTelemetry {
    x_cm: f64,
    z_cm: f64,
    z_floor_cutoff: f64,
    pad_force: [[f64; 3]; 4],
    pad_z_mean: [f64; 4],
    pad_z_min: [f64; 4],
    pad_n: [usize; 4],
    total_force: [f64; 3],
    torque_y: f64,
}

impl Default for FootpadTelemetry {
    fn default() -> Self {
        Self {
            x_cm: 0.0,
            z_cm: Z_PAD_INIT + H_CM_ABOVE_PAD,
            z_floor_cutoff: -H_BED + 0.02,
            pad_force: [[0.0; 3]; 4],
            pad_z_mean: [0.0; 4],
            pad_z_min: [f64::INFINITY; 4],
            pad_n: [0; 4],
            total_force: [0.0; 3],
            torque_y: 0.0,
        }
    }
}

/// SPH `PostForce` system scheduled `.before("sph_freeze")` that samples per-footpad reaction
/// forces and pitch torque about `(x_cm, 0, z_cm)` before `sph_freeze_boundary` zeroes
/// `atoms.force[i]`. Allocation-free linear SoA pass.
fn sample_footpad_forces(
    atoms: Res<Atom>,
    registry: Res<AtomDataRegistry>,
    mut tel: ResMut<FootpadTelemetry>,
) {
    let sph = registry.expect::<SphAtom>("sample_footpad_forces");
    let x_cm = tel.x_cm;
    let z_cm = tel.z_cm;
    let z_cut = tel.z_floor_cutoff;

    let mut pad_f = [[0.0f64; 3]; 4];
    let mut pad_z_sum = [0.0f64; 4];
    let mut pad_z_min = [f64::INFINITY; 4];
    let mut pad_n = [0usize; 4];
    let mut tot_f = [0.0f64; 3];
    let mut tau_y = 0.0f64;

    for i in 0..atoms.nlocal() as usize {
        if sph.is_boundary[i] <= 0.5 {
            continue;
        }
        let p = atoms.pos[i];
        if p[2] <= z_cut {
            continue;
        }
        let f = atoms.force[i];
        let rx = p[0] - x_cm;
        let ry = p[1];
        let rz = p[2] - z_cm;

        let idx = if rx.abs() >= ry.abs() {
            if rx < 0.0 { 0 } else { 1 }
        } else if ry < 0.0 {
            2
        } else {
            3
        };
        for d in 0..3 {
            pad_f[idx][d] += f[d];
            tot_f[d] += f[d];
        }
        pad_z_sum[idx] += p[2];
        if p[2] < pad_z_min[idx] {
            pad_z_min[idx] = p[2];
        }
        pad_n[idx] += 1;
        // Right-hand pitch torque about +y axis: (r × F)_y = r_z F_x - r_x F_z
        tau_y += rz * f[0] - rx * f[2];
    }

    for k in 0..4 {
        tel.pad_force[k] = pad_f[k];
        tel.pad_n[k] = pad_n[k];
        tel.pad_z_mean[k] = if pad_n[k] > 0 {
            pad_z_sum[k] / pad_n[k] as f64
        } else {
            0.0
        };
        tel.pad_z_min[k] = if pad_n[k] > 0 { pad_z_min[k] } else { 0.0 };
    }
    tel.total_force = tot_f;
    tel.torque_y = tau_y;
}

// ─── 2-DOF Rigid-Body (Vertical + Pitch Tilt) Lander Integrator ──────────────

#[derive(Clone, Copy, Debug)]
struct RigidLander2Dof {
    x_cm: f64,
    z_cm: f64,
    vx: f64,
    vz: f64,
    /// Pitch angle θ [rad] about +y axis (positive θ pitches +x footpad DOWN, -x footpad UP).
    theta: f64,
    /// Pitch angular velocity ω_y [rad/s].
    omega_y: f64,
    mass: f64,
    i_yy: f64,
    gravity: f64,
    c_strut_z: f64,
    c_strut_theta: f64,
    z_pad_floor: f64,
    z_floor_cutoff: f64,
}

impl RigidLander2Dof {
    fn z_pad_center(&self) -> f64 {
        self.z_cm - H_CM_ABOVE_PAD * self.theta.cos()
    }

    fn z_pad_left(&self) -> f64 {
        self.z_pad_center() + R_PAD * self.theta.sin()
    }

    fn z_pad_right(&self) -> f64 {
        self.z_pad_center() - R_PAD * self.theta.sin()
    }

    /// Advance planar 3-DOF (x, z, pitch θ) rigid-body state by one symplectic-Euler step `dt`.
    fn integrate_step(&mut self, tel: &FootpadTelemetry, dt: f64) {
        let f_x = tel.total_force[0];
        let f_z = tel.total_force[2];
        let tau_y = tel.torque_y;

        let f_damp_z = if f_z > DEFAULT_CONTACT_FORCE_THRESHOLD {
            self.c_strut_z * self.vz
        } else {
            0.0
        };
        let ax = f_x / self.mass;
        let mut vx_next = self.vx + ax * dt;
        if (self.x_cm <= -0.25 && vx_next < 0.0) || (self.x_cm >= 0.25 && vx_next > 0.0) {
            vx_next = 0.0;
        }
        let az = (f_z - f_damp_z) / self.mass - self.gravity;
        let mut vz_next = self.vz + az * dt;

        let pad_in_contact = tel.pad_force[0][2] > DEFAULT_CONTACT_FORCE_THRESHOLD
            || tel.pad_force[1][2] > DEFAULT_CONTACT_FORCE_THRESHOLD
            || f_z > DEFAULT_CONTACT_FORCE_THRESHOLD;
        let tau_damp_y = if pad_in_contact {
            self.c_strut_theta * self.omega_y
        } else {
            0.0
        };
        let alpha_y = (tau_y - tau_damp_y) / self.i_yy;
        let mut omega_next = self.omega_y + alpha_y * dt;

        // Prevent footpads from penetrating below the frozen bed floor
        let min_pad_z = self.z_pad_left().min(self.z_pad_right());
        if min_pad_z <= self.z_pad_floor && vz_next < 0.0 {
            vz_next = 0.0;
        }
        // Clamp extreme unphysical tumbling beyond 45° for numerical safety
        if self.theta.abs() > 0.785 && self.theta.signum() == omega_next.signum() {
            omega_next = 0.0;
        }

        self.vx = vx_next;
        self.x_cm += vx_next * dt;
        self.vz = vz_next;
        self.z_cm += vz_next * dt;
        self.omega_y = omega_next;
        self.theta += omega_next * dt;
    }
}

/// Set exact rigid-body velocity `(vx, 0, vz) + (0, omega_y, 0) × (r - r_cm)` on all driven
/// footpad boundary particles in the `"sph"` sub-App, and sync `FootpadTelemetry` pivot.
fn set_footpad_rigid_velocity(parent: &mut App, lander: &RigidLander2Dof) {
    let cell = parent.get_mut_resource(TypeId::of::<SubApps>()).unwrap();
    let mut gd = cell.borrow_mut();
    let subs = gd.downcast_mut::<SubApps>().unwrap();
    let sph_sub = subs.find(DEFAULT_SPH_SUBAPP).expect("sph sub-app");

    {
        let mut tel_c = sph_sub
            .resource_cell(TypeId::of::<FootpadTelemetry>())
            .unwrap()
            .borrow_mut();
        let tel = tel_c.downcast_mut::<FootpadTelemetry>().unwrap();
        tel.x_cm = lander.x_cm;
        tel.z_cm = lander.z_cm;
        tel.z_floor_cutoff = lander.z_floor_cutoff;
    }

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
        if sph.is_boundary[i] > 0.5 && atoms.pos[i][2] > lander.z_floor_cutoff {
            let rx = atoms.pos[i][0] - lander.x_cm;
            let rz = atoms.pos[i][2] - lander.z_cm;
            let vx_i = lander.vx + lander.omega_y * rz;
            let vz_i = lander.vz - lander.omega_y * rx;
            let vz_pin = if vx_i.abs() < 1e-12 && vz_i.abs() < 1e-12 {
                FOOTPAD_REST_SENTINEL_VZ
            } else {
                vz_i
            };
            sph.boundary_vel[i] = [vx_i, 0.0, vz_pin];
        }
    }
}

fn read_footpad_telemetry(parent: &App) -> FootpadTelemetry {
    inspect_subapp_resource(parent, DEFAULT_SPH_SUBAPP, |tel: &FootpadTelemetry| *tel)
}

fn advance_sph_prescribed_rigid(
    parent: &mut App,
    lander: &mut RigidLander2Dof,
    dt: f64,
    n_steps: usize,
) -> FootpadTelemetry {
    let mut last = FootpadTelemetry::default();
    for _ in 0..n_steps {
        set_footpad_rigid_velocity(parent, lander);
        {
            let cell = parent.get_mut_resource(TypeId::of::<SubApps>()).unwrap();
            let mut gd = cell.borrow_mut();
            let subs = gd.downcast_mut::<SubApps>().unwrap();
            subs.tick(DEFAULT_SPH_SUBAPP);
        }
        lander.x_cm += lander.vx * dt;
        lander.z_cm += lander.vz * dt;
        last = read_footpad_telemetry(parent);
    }
    last
}

fn advance_sph_two_way_2dof(
    parent: &mut App,
    lander: &mut RigidLander2Dof,
    dt: f64,
    n_steps: usize,
) -> FootpadTelemetry {
    let mut last = FootpadTelemetry::default();
    for _ in 0..n_steps {
        set_footpad_rigid_velocity(parent, lander);
        {
            let cell = parent.get_mut_resource(TypeId::of::<SubApps>()).unwrap();
            let mut gd = cell.borrow_mut();
            let subs = gd.downcast_mut::<SubApps>().unwrap();
            subs.tick(DEFAULT_SPH_SUBAPP);
        }
        last = read_footpad_telemetry(parent);
        lander.integrate_step(&last, dt);
    }
    last
}

// ─── Under-Pad Two-Branch Fluidization & y = 0 Contact Displacement Probe ───

#[derive(Clone, Copy, Debug, Default)]
struct PadBedState {
    n_particles: usize,
    mean_rho_ratio: f64,
    min_rho_ratio: f64,
    mean_temp: f64,
    #[allow(dead_code)]
    max_temp: f64,
    mean_pressure: f64,
    contact_frac: f64,
    collisional_frac: f64,
    mean_disp_z: f64,
    max_disp_mag: f64,
}

/// Measure the two-branch granular state (`ρ/ρ_c`, granular temperature `T`, enduring-contact
/// vs collisional-KT branch fraction, granular pressure) and local `y = 0` particle displacement
/// directly underneath the `-x` (`left`) and `+x` (`right`) footpads in `|y| <= 1.5 * sp`.
fn measure_under_pad_states(
    parent: &App,
    lander: &RigidLander2Dof,
    spacing: f64,
    init_pos: &HashMap<u64, [f64; 3]>,
) -> (PadBedState, PadBedState) {
    let y_slice = 1.5 * spacing;
    let half_x = PAD_HALF_W + 1.0 * spacing;
    let depth_probe = 0.16;
    let x_left = lander.x_cm - R_PAD * lander.theta.cos();
    let x_right = lander.x_cm + R_PAD * lander.theta.cos();
    let z_left = lander.z_pad_left().min(0.0);
    let z_right = lander.z_pad_right().min(0.0);

    let mut acc = [(0usize, 0.0, f64::INFINITY, 0.0, 0.0, 0.0, 0usize, 0usize, 0.0, 0.0); 2];

    inspect_subapp_resource(parent, DEFAULT_SPH_SUBAPP, |atoms: &Atom| {
        inspect_subapp_resource(parent, DEFAULT_SPH_SUBAPP, |reg: &AtomDataRegistry| {
            let sph = reg.expect::<SphAtom>("SphAtom");
            for i in 0..atoms.nlocal() as usize {
                if sph.is_boundary[i] > 0.5 {
                    continue;
                }
                let p = atoms.pos[i];
                if p[1].abs() > y_slice {
                    continue;
                }
                let pads = [(0, x_left, z_left), (1, x_right, z_right)];
                for (k, xp, zp) in pads {
                    if (p[0] - xp).abs() <= half_x
                        && p[2] >= (zp - depth_probe).max(-H_BED)
                        && p[2] <= zp + 0.03
                    {
                        let rho_r = sph.density[i] / RHO_C;
                        let temp = sph.temperature[i];
                        let pres = sph.pressure[i];
                        let a = &mut acc[k];
                        a.0 += 1;
                        a.1 += rho_r;
                        if rho_r < a.2 {
                            a.2 = rho_r;
                        }
                        a.3 += temp;
                        if temp > a.4 {
                            a.4 = temp;
                        }
                        a.5 += pres;
                        if sph.density[i] >= RHO_C {
                            a.6 += 1;
                        } else if temp > 1.0e-8 {
                            a.7 += 1;
                        }
                        if let Some(p0) = init_pos.get(&(atoms.tag[i] as u64)) {
                            let dx = p[0] - p0[0];
                            let dy = p[1] - p0[1];
                            let dz = p[2] - p0[2];
                            let mag = (dx * dx + dy * dy + dz * dz).sqrt();
                            a.8 += dz;
                            if mag > a.9 {
                                a.9 = mag;
                            }
                        }
                    }
                }
            }
        });
    });

    let finalize = |a: (usize, f64, f64, f64, f64, f64, usize, usize, f64, f64)| -> PadBedState {
        if a.0 == 0 {
            return PadBedState::default();
        }
        let n = a.0 as f64;
        PadBedState {
            n_particles: a.0,
            mean_rho_ratio: a.1 / n,
            min_rho_ratio: a.2,
            mean_temp: a.3 / n,
            max_temp: a.4,
            mean_pressure: a.5 / n,
            contact_frac: a.6 as f64 / n,
            collisional_frac: a.7 as f64 / n,
            mean_disp_z: a.8 / n,
            max_disp_mag: a.9,
        }
    };
    (finalize(acc[0]), finalize(acc[1]))
}

/// Snapshot initial positions of all free SPH particles keyed by `atoms.tag[i]`.
fn snapshot_initial_positions(parent: &App) -> HashMap<u64, [f64; 3]> {
    let mut map = HashMap::new();
    inspect_subapp_resource(parent, DEFAULT_SPH_SUBAPP, |atoms: &Atom| {
        inspect_subapp_resource(parent, DEFAULT_SPH_SUBAPP, |reg: &AtomDataRegistry| {
            let sph = reg.expect::<SphAtom>("SphAtom");
            for i in 0..atoms.nlocal() as usize {
                if sph.is_boundary[i] <= 0.5 {
                    map.insert(atoms.tag[i] as u64, atoms.pos[i]);
                }
            }
        });
    });
    map
}

/// Seed a tiny uniform granular temperature on all free particles after settling so that
/// `kt_production_rate` activates naturally under plume-induced shear.
fn seed_granular_temperature(parent: &mut App, t_seed: f64) {
    let cell = parent.get_mut_resource(TypeId::of::<SubApps>()).unwrap();
    let mut gd = cell.borrow_mut();
    let subs = gd.downcast_mut::<SubApps>().unwrap();
    let sph_sub = subs.find(DEFAULT_SPH_SUBAPP).expect("sph sub-app");
    let atom_c = sph_sub.resource_cell(TypeId::of::<Atom>()).unwrap().borrow();
    let reg_c = sph_sub
        .resource_cell(TypeId::of::<AtomDataRegistry>())
        .unwrap()
        .borrow();
    let atoms = atom_c.downcast_ref::<Atom>().unwrap();
    let reg = reg_c.downcast_ref::<AtomDataRegistry>().unwrap();
    let mut sph = reg.expect_mut::<SphAtom>("SphAtom");
    for i in 0..atoms.nlocal() as usize {
        if sph.is_boundary[i] <= 0.5 {
            sph.temperature[i] = t_seed;
        }
    }
}

// ─── Prescribed Approach Kinematics ──────────────────────────────────────────

fn prescribed_approach(t: f64, x_divert: f64, do_divert: bool) -> (f64, f64, f64, f64) {
    let t_c = t.min(T_TOUCHDOWN);
    let z_pad = Z_PAD_INIT + VZ_INIT * t_c + 0.5 * AZ_BRAKE * t_c * t_c;
    let vz = VZ_INIT + AZ_BRAKE * t_c;
    if !do_divert || t_c <= T_DIVERT_START {
        (0.0, 0.0, z_pad, vz)
    } else if t_c < T_DIVERT_END {
        let dur = (T_DIVERT_END - T_DIVERT_START).max(1e-6);
        let frac = ((t_c - T_DIVERT_START) / dur).clamp(0.0, 1.0);
        (x_divert * frac, x_divert / dur, z_pad, vz)
    } else {
        (x_divert, 0.0, z_pad, vz)
    }
}

// ─── SPH Bed + '+' 4-Legged Footpads Builder ─────────────────────────────────

fn sph_scratch_dir(tag: &str) -> PathBuf {
    let base = std::env::var_os("TMPDIR")
        .map(PathBuf::from)
        .unwrap_or_else(|| PathBuf::from("examples/bench_psi_fluidized_landing/out/_sph_scratch"));
    let dir = base.join(format!("bench_psi_fluidized_landing_{tag}"));
    let _ = fs::create_dir_all(&dir);
    dir
}

fn build_sph_plus_lander_app(
    cfg: &FluidizedArgs,
    decomp: [i32; 3],
    z_pad0: f64,
    prefluidized: bool,
) -> App {
    let dump_dir = sph_scratch_dir(&cfg.tag).to_string_lossy().into_owned();
    let sp = cfg.spacing;
    let bin = 3.5 * sp;
    let floor_lo = -H_BED - 2.0 * sp;

    // '+' layout: two footpads directly in the y = 0 centerline plane ((±R_PAD, 0))
    // and two perpendicular footpads at (0, ±R_PAD).
    let pad_z_hi = z_pad0 + PAD_THICK.max(1.8 * sp);
    let pad_centers = [
        (-R_PAD, 0.0),
        (R_PAD, 0.0),
        (0.0, -R_PAD),
        (0.0, R_PAD),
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

    let (bed_rho, bed_t_line) = if prefluidized {
        (RHO_PREFLUID, format!("initial_temperature={T_PREFLUID}\n"))
    } else {
        (RHO_C, String::new())
    };

    let toml = format!(
        "[comm]\nprocessors_x={}\nprocessors_y={}\nprocessors_z={}\n\
         [domain]\nx_low=-{HALF_XY}\nx_high={HALF_XY}\ny_low=-{HALF_XY}\ny_high={HALF_XY}\n\
         z_low={floor_lo}\nz_high={Z_SPH_HI}\n\
         boundary_x=\"periodic\"\nboundary_y=\"periodic\"\nboundary_z=\"fixed\"\n\
         [neighbor]\nnewton=false\nskin_fraction=1.2\nbin_size={bin}\n\
         [gravity]\ngx=0.0\ngy=0.0\ngz=-{g}\n\
         [sph]\n[[sph.materials]]\nname=\"regolith\"\nmu_s={MU_S}\nmu_2={MU_2}\ni0={I0_RHEO}\n\
         rho_s={RHO_S}\nrho_c={RHO_C}\nbulk_modulus={BULK_MODULUS}\npoisson=0.3\nd={D_GRAIN}\nrestitution=0.7\n\
         [[sph.insert]]\nmaterial=\"regolith\"\nregion_min=[-{HALF_XY},-{HALF_XY},{floor_lo}]\n\
         region_max=[{HALF_XY},{HALF_XY},-{H_BED}]\nspacing={sp}\nfrozen=true\n\
         [[sph.insert]]\nmaterial=\"regolith\"\nregion_min=[-{HALF_XY},-{HALF_XY},-{H_BED}]\n\
         region_max=[{HALF_XY},{HALF_XY},0.0]\nspacing={sp}\nrest_density={bed_rho}\n{bed_t_line}\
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
        filename: format!("psi_fluidized_{}", cfg.tag),
        output_dir: Some(dump_dir),
    });
    app.add_plugins(CorePlugins)
        .add_plugins(SphDefaultPlugins)
        .add_plugins(SphGravityPlugin);
    app.add_resource(FootpadTelemetry::default());
    app.add_update_system(
        sample_footpad_forces.before("sph_freeze"),
        ParticleSimScheduleSet::PostForce,
    );
    app
}

fn psi_crater_config(spacing: f64, x_center: f64) -> CraterConfig {
    let col_w = (1.25 * spacing).max(0.032);
    let mut c = CraterConfig::symmetric(
        HALF_XY,
        H_BED,
        0.12,
        spacing,
        0.032,
        RHO_S,
        (1.5 * R_NOZZLE).max(col_w),
    );
    c.x_center = x_center;
    c.eroded_speed_thresh = 0.10;
    c.dep_cut_spacing_frac = 0.35;
    c.use_tent_kernel = true;
    c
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

// ─── CFD Health & Frame Exporter (Strict y = 0 Slice, Zero Off-Plane Projection) ─

struct CfdHealth {
    min_rho: f64,
    min_p: f64,
    min_t: f64,
    max_mach: f64,
    max_t: f64,
    n_nan: usize,
}

fn measure_cfd_health(parent: &App) -> CfdHealth {
    let mut h = CfdHealth {
        min_rho: f64::INFINITY,
        min_p: f64::INFINITY,
        min_t: f64::INFINITY,
        max_mach: 0.0,
        max_t: 0.0,
        n_nan: 0,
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
                    h.max_mach = h.max_mach.max(spd / a);
                }
            });
        });
    });
    h
}

/// Export a strict `y = 0` slice (`|y| <= 1.5 * sp`) for both free SPH particles AND footpad
/// boundary particles — NEVER projecting off-plane `±y` footpads onto the `y = 0` slice!
#[allow(clippy::too_many_arguments)]
fn save_video_frame(
    dir: &std::path::Path,
    frame_idx: usize,
    t: f64,
    parent: &App,
    spacing: f64,
    lander: &RigidLander2Dof,
    nozzle_active: bool,
    tel: &FootpadTelemetry,
    pad_l: &PadBedState,
    pad_r: &PadBedState,
    z0_bed: f64,
) {
    let p_path = dir.join(format!("sph_{frame_idx:04}.csv"));
    let mut pf = BufWriter::new(File::create(p_path).expect("create sph frame"));
    writeln!(pf, "# t={t:.6}").unwrap();
    writeln!(
        pf,
        "x,y,z,vx,vz,speed,pressure,rho_ratio,temperature,is_boundary"
    )
    .unwrap();
    let y_slice = 1.5 * spacing;
    inspect_subapp_resource(parent, DEFAULT_SPH_SUBAPP, |atoms: &Atom| {
        inspect_subapp_resource(parent, DEFAULT_SPH_SUBAPP, |reg: &AtomDataRegistry| {
            let sph = reg.expect::<SphAtom>("SphAtom");
            for i in 0..atoms.nlocal() as usize {
                let p = atoms.pos[i];
                // STRICT y = 0 slice: NEVER project off-plane ±y footpads onto the y = 0 slice!
                if p[1].abs() > y_slice {
                    continue;
                }
                let is_b = sph.is_boundary[i];
                let is_footpad = is_b > 0.5 && p[2] > lander.z_floor_cutoff;
                let v = atoms.vel[i];
                let spd = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
                let btag = if is_footpad {
                    2
                } else if is_b > 0.5 {
                    1
                } else {
                    0
                };
                writeln!(
                    pf,
                    "{:.5},{:.5},{:.5},{:.4},{:.4},{:.4},{:.2},{:.5},{:.5e},{btag}",
                    p[0],
                    p[1],
                    p[2],
                    v[0],
                    v[2],
                    spd,
                    sph.pressure[i],
                    sph.density[i] / RHO_C,
                    sph.temperature[i]
                )
                .unwrap();
            }
        });
    });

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

    let l_path = dir.join(format!("lander_{frame_idx:04}.json"));
    let z_hull = lander.z_cm;
    let z_noz = z_hull - R_HULL;
    let json = format!(
        "{{\"t\":{t:.6},\"x_cm\":{:.5},\"z_cm\":{z_hull:.5},\"z_nozzle\":{z_noz:.5},\
         \"z_pad_center\":{:.5},\"z_pad_left\":{:.5},\"z_pad_right\":{:.5},\
         \"vz\":{:.5},\"theta_deg\":{:.4},\"omega_y\":{:.5},\
         \"r_hull\":{R_HULL:.5},\"r_nozzle\":{R_NOZZLE:.5},\
         \"r_pad\":{R_PAD:.5},\"pad_half_w\":{PAD_HALF_W:.5},\"pad_thick\":{PAD_THICK:.5},\
         \"f_pad_left\":{:.3},\"f_pad_right\":{:.3},\"f_pad_total\":{:.3},\
         \"rho_ratio_left\":{:.5},\"rho_ratio_right\":{:.5},\
         \"contact_frac_left\":{:.4},\"contact_frac_right\":{:.4},\
         \"nozzle_active\":{nozzle_active},\"z0_bed\":{z0_bed:.5}}}\n",
        lander.x_cm,
        lander.z_pad_center(),
        lander.z_pad_left(),
        lander.z_pad_right(),
        lander.vz,
        lander.theta.to_degrees(),
        lander.omega_y,
        tel.pad_force[0][2],
        tel.pad_force[1][2],
        tel.total_force[2],
        pad_l.mean_rho_ratio,
        pad_r.mean_rho_ratio,
        pad_l.contact_frac,
        pad_r.contact_frac,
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

    let body = MovingRigidBody::new(
        0,
        RigidBodyShape::Sphere { radius: R_HULL },
        SharedLanderState::prescribed_motion(Arc::clone(&shared_lander)),
    );
    let nozzles = if nozzle_t_end > 0.0 {
        vec![MovingNozzle::new(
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
        .with_active_window(0.0, nozzle_t_end)]
    } else {
        Vec::new()
    };

    let ibm = MovingBodyIbmPlugin::new(vec![body], amb_cons)
        .with_nozzles(nozzles)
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

// ─── Main Landing Simulation Driver (Cases A, B, C, D) ──────────────────────

#[derive(Clone, Copy, PartialEq, Eq)]
enum LandingCase {
    Dry,
    Plume,
    Asym,
    PreFluid,
}

fn run_landing_case(cfg: &FluidizedArgs, case: LandingCase) {
    let t_wall0 = Instant::now();
    let host = detect_host();
    let plume_enabled = matches!(case, LandingCase::Plume | LandingCase::Asym);
    let do_divert = case == LandingCase::Asym;
    let prefluidized = case == LandingCase::PreFluid;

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

    // Case D starts right at touchdown (t = T_TOUCHDOWN) on a freshly initialized dilated/hot
    // defluidization bed (matching dev_soil_sph/examples/defluidization).
    let z_pad0 = if prefluidized { 0.02 } else { Z_PAD_INIT };
    let vz0 = if prefluidized { -0.50 } else { VZ_INIT };
    let t_start = if prefluidized { T_TOUCHDOWN } else { 0.0 };

    let shared_lander = Arc::new(Mutex::new(SharedLanderState::new(
        0.0,
        0.0,
        z_pad0,
        vz0,
        plume_enabled,
        H_LEG_CLEARANCE,
        R_HULL,
    )));

    let drag_law = if plume_enabled {
        GranularDragLaw::DiFelice { diameter: D_GRAIN }
    } else {
        GranularDragLaw::Zero
    };
    let nozzle_t_end = if plume_enabled { cfg.t_meco } else { 0.0 };

    let cfd = build_cfd_app(
        cfg_mesh,
        Arc::clone(&shared_lander),
        drag_law,
        plume_enabled,
        nozzle_t_end,
        0.32,
        None,
    );
    let sph = build_sph_plus_lander_app(cfg, [1, 1, 1], z_pad0, prefluidized);
    let mut parent = couple_sph_cfd_volfrac(sph, cfd, RHO_S, pcfg, 0, 0);

    let mut lander = RigidLander2Dof {
        x_cm: 0.0,
        z_cm: z_pad0 + H_CM_ABOVE_PAD,
        vx: 0.0,
        vz: vz0,
        theta: 0.0,
        omega_y: 0.0,
        mass: cfg.m_lander,
        i_yy: I_YY_LANDER,
        gravity: cfg.g_acc,
        c_strut_z: C_STRUT_Z,
        c_strut_theta: C_STRUT_THETA,
        z_pad_floor: -H_BED + 2.0 * cfg.spacing,
        z_floor_cutoff: -H_BED + 0.02,
    };

    let crater_cfg = psi_crater_config(cfg.spacing, 0.0);
    if !prefluidized {
        // Settle dry granular bed hydrostatically before engine ignition / descent
        set_footpad_velocity(&mut parent, 0.0, lander.z_floor_cutoff);
        settle_sph_bed_hydrostatic(&mut parent, 600, 40, 0.94);
        // Apply identical negligible thermal noise seed across Cases A/B/C
        seed_granular_temperature(&mut parent, T_NOISE_SEED);
    }

    let z0_bed = measure_initial_bed_top_surface(&parent, &crater_cfg);
    // Physical top surface of the discrete SPH bed lies half a particle spacing above the top layer's centers.
    let z_surf = z0_bed + 0.5 * cfg.spacing;
    let m0 = measure_crater(&parent, z0_bed, &crater_cfg);
    let m_init = m0.mass_free_kg;
    let init_pos = snapshot_initial_positions(&parent);

    println!(
        "  INIT mode={} tag={} n_free={} z0={:.4}m v_max_sph={:.4}m/s prefluid={}",
        cfg.mode, cfg.tag, m0.n_free, z0_bed, m0.v_max_sph, prefluidized
    );

    if plume_enabled {
        predeposit_initial_porosity(&parent, RHO_S, pcfg);
    }

    let mut csv_writer = cfg.out_csv.as_ref().map(|p| {
        if let Some(par) = p.parent() {
            let _ = fs::create_dir_all(par);
        }
        let mut w = BufWriter::new(File::create(p).expect("create csv"));
        writeln!(
            w,
            "t_s,x_cm_m,z_cm_m,z_pad_center_m,z_pad_left_m,z_pad_right_m,\
             sink_mean_m,sink_left_m,sink_right_m,diff_sink_m,\
             vz_ms,theta_deg,omega_y_rads,nozzle_active,\
             f_pad_total_n,f_pad_left_n,f_pad_right_n,f_pad_y0_sum_n,torque_y_nm,\
             rho_ratio_left,rho_ratio_right,min_rho_ratio_pad,\
             temp_left,temp_right,p_gran_left,p_gran_right,\
             contact_frac_left,contact_frac_right,coll_frac_left,coll_frac_right,\
             disp_z_left_m,disp_z_right_m,max_disp_y0_m,\
             depth_m,radius_m,volume_m3,mass_free_kg,rel_mass_err,\
             n_eroded,min_rho,min_p,min_t,max_mach,wall_s"
        )
        .unwrap();
        w
    });
    if let Some(vdir) = cfg.video_dir.as_ref() {
        fs::create_dir_all(vdir).expect("create video dir");
    }

    let sph_per_couple = ((cfg.couple_dt / cfg.dt_sph).round() as usize).max(1);
    let n_couples = ((cfg.t_end - t_start) / cfg.couple_dt).ceil() as usize;
    let video_every = (n_couples / 120).max(1);
    let mut frame_idx = 0usize;
    let mut t_sim = t_start;
    let mut two_way_engaged = prefluidized;

    let mut min_rho_all = f64::INFINITY;
    let mut min_p_all = f64::INFINITY;
    let mut min_t_all = f64::INFINITY;
    let mut max_mass_err = 0.0f64;
    let mut max_f_pad = 0.0f64;
    let mut max_sink = 0.0f64;
    let mut max_abs_theta_deg = 0.0f64;
    let mut max_diff_sink = 0.0f64;
    let mut max_disp_y0 = 0.0f64;
    let mut min_rho_ratio_under_pad = f64::INFINITY;
    let mut last_tel = FootpadTelemetry::default();

    println!(
        "bench_psi_fluidized_landing host={} mode={} tag={} g={:.2} grid={}x{}x{} sp={:.4} t_meco={:.3} x_div={:.3} n_free={} z0={:.4}",
        host, cfg.mode, cfg.tag, cfg.g_acc, cfg.nx, cfg.nx, cfg.nz, cfg.spacing,
        cfg.t_meco, if do_divert { cfg.x_divert } else { 0.0 }, m0.n_free, z0_bed
    );

    for k in 0..=n_couples {
        if t_wall0.elapsed().as_secs_f64() > cfg.max_secs {
            println!("WALL_CAP reached at t={t_sim:.4}s");
            break;
        }

        let nozzle_active = plume_enabled && t_sim <= cfg.t_meco;
        if !two_way_engaged {
            let (xc, vxc, zp, vzp) = prescribed_approach(t_sim, cfg.x_divert, do_divert);
            lander.x_cm = xc;
            lander.vx = vxc;
            lander.z_cm = zp + H_CM_ABOVE_PAD;
            lander.vz = vzp;
            lander.theta = 0.0;
            lander.omega_y = 0.0;
            if t_sim >= T_TOUCHDOWN {
                lander.vx = 0.0;
                two_way_engaged = true;
            }
        }
        {
            let mut st = shared_lander.lock().unwrap();
            st.x_center = lander.x_cm;
            st.y_center = 0.0;
            st.z_pad = lander.z_pad_center();
            st.vz = lander.vz;
            st.nozzle_active = nozzle_active;
        }

        if plume_enabled {
            parent.run();
            if k > 0 {
                refresh_porosity_preserve_intrinsic(&parent, pcfg);
            }
            let n_cfd = if k == 0 {
                cfg.cfd_init_substeps
            } else {
                cfg.cfd_substeps
            };
            advance_cfd_steps(&mut parent, t_sim, n_cfd);
            parent.run();
        }

        let m = measure_crater(&parent, z0_bed, &crater_cfg);
        let ch = if plume_enabled {
            measure_cfd_health(&parent)
        } else {
            CfdHealth {
                min_rho: P_AMB / (R_GAS * T_AMB),
                min_p: P_AMB,
                min_t: T_AMB,
                max_mach: 0.0,
                max_t: T_AMB,
                n_nan: 0,
            }
        };
        let (pad_l, pad_r) = measure_under_pad_states(&parent, &lander, cfg.spacing, &init_pos);
        let rel_mass_err = (m.mass_free_kg - m_init).abs() / m_init.max(1e-30);
        let wall_s = t_wall0.elapsed().as_secs_f64();

        let sink_l = (z_surf - lander.z_pad_left()).max(0.0);
        let sink_r = (z_surf - lander.z_pad_right()).max(0.0);
        let sink_mean = 0.5 * (sink_l + sink_r);
        let diff_sink = (sink_l - sink_r).abs();
        let theta_deg = lander.theta.to_degrees();
        let pad_min_rho_r = pad_l.min_rho_ratio.min(pad_r.min_rho_ratio);
        let pad_max_disp = pad_l.max_disp_mag.max(pad_r.max_disp_mag);

        min_rho_all = min_rho_all.min(ch.min_rho);
        min_p_all = min_p_all.min(ch.min_p);
        min_t_all = min_t_all.min(ch.min_t);
        max_mass_err = max_mass_err.max(rel_mass_err);
        max_f_pad = max_f_pad.max(last_tel.total_force[2]);
        max_sink = max_sink.max(sink_mean);
        max_abs_theta_deg = max_abs_theta_deg.max(theta_deg.abs());
        max_diff_sink = max_diff_sink.max(diff_sink);
        if two_way_engaged {
            max_disp_y0 = max_disp_y0.max(pad_max_disp);
            if pad_l.n_particles > 0 || pad_r.n_particles > 0 {
                min_rho_ratio_under_pad = min_rho_ratio_under_pad.min(
                    0.5 * (pad_l.mean_rho_ratio + pad_r.mean_rho_ratio),
                );
            }
        }

        if ch.n_nan > 0 || m.n_nan_sph > 0 || ch.min_rho <= 0.0 || ch.min_p <= 0.0 || ch.min_t <= 0.0
        {
            eprintln!(
                "ERROR: positivity/NaN failure at k={k} t={t_sim:.4}s min_rho={:.3e} min_p={:.3e} min_t={:.2}",
                ch.min_rho, ch.min_p, ch.min_t
            );
            std::process::exit(2);
        }

        if let Some(w) = csv_writer.as_mut() {
            writeln!(
                w,
                "{t_sim:.6},{:.5},{:.5},{:.5},{:.5},{:.5},\
                 {sink_mean:.6},{sink_l:.6},{sink_r:.6},{diff_sink:.6},\
                 {:.5},{theta_deg:.4},{:.5},{},\
                 {:.4},{:.4},{:.4},{:.4},{:.4},\
                 {:.5},{:.5},{:.5},{:.5e},{:.5e},{:.2},{:.2},\
                 {:.4},{:.4},{:.4},{:.4},\
                 {:.5},{:.5},{:.5},\
                 {:.6},{:.6},{:.9},{:.6},{:.3e},{},{:.5e},{:.3},{:.2},{:.4},{:.2}",
                lander.x_cm,
                lander.z_cm,
                lander.z_pad_center(),
                lander.z_pad_left(),
                lander.z_pad_right(),
                lander.vz,
                lander.omega_y,
                if nozzle_active { 1 } else { 0 },
                last_tel.total_force[2],
                last_tel.pad_force[0][2],
                last_tel.pad_force[1][2],
                last_tel.pad_force[0][2] + last_tel.pad_force[1][2],
                last_tel.torque_y,
                pad_l.mean_rho_ratio,
                pad_r.mean_rho_ratio,
                if pad_min_rho_r.is_finite() { pad_min_rho_r } else { 1.0 },
                pad_l.mean_temp,
                pad_r.mean_temp,
                pad_l.mean_pressure,
                pad_r.mean_pressure,
                pad_l.contact_frac,
                pad_r.contact_frac,
                pad_l.collisional_frac,
                pad_r.collisional_frac,
                pad_l.mean_disp_z,
                pad_r.mean_disp_z,
                pad_max_disp,
                m.depth_m,
                m.radius_m,
                m.volume_m3,
                m.mass_free_kg,
                rel_mass_err,
                m.n_eroded,
                ch.min_rho,
                ch.min_p,
                ch.min_t,
                ch.max_mach,
                wall_s
            )
            .unwrap();
            let _ = w.flush();
        }

        if let Some(vdir) = cfg.video_dir.as_ref() {
            if k % video_every == 0 || k == n_couples {
                save_video_frame(
                    vdir,
                    frame_idx,
                    t_sim,
                    &parent,
                    cfg.spacing,
                    &lander,
                    nozzle_active,
                    &last_tel,
                    &pad_l,
                    &pad_r,
                    z0_bed,
                );
                frame_idx += 1;
            }
        }

        if k <= 2 || k % 20 == 0 || k == n_couples {
            println!(
                "  k={k:3}/{n_couples} t={t_sim:5.3}s zpad={:6.3}m sink={:5.2}cm th={:6.2}deg Ftot={:6.1}N (L={:5.1},R={:5.1}) rho/rc=({:.3},{:.3}) cfr=({:.2},{:.2}) d={:5.2}cm wall={:.1}s",
                lander.z_pad_center(),
                sink_mean * 100.0,
                theta_deg,
                last_tel.total_force[2],
                last_tel.pad_force[0][2],
                last_tel.pad_force[1][2],
                pad_l.mean_rho_ratio,
                pad_r.mean_rho_ratio,
                pad_l.contact_frac,
                pad_r.contact_frac,
                m.depth_m * 100.0,
                wall_s
            );
        }

        if k == n_couples {
            break;
        }

        if two_way_engaged {
            last_tel = advance_sph_two_way_2dof(&mut parent, &mut lander, cfg.dt_sph, sph_per_couple);
        } else {
            last_tel = advance_sph_prescribed_rigid(&mut parent, &mut lander, cfg.dt_sph, sph_per_couple);
        }
        t_sim += cfg.couple_dt;
    }

    let theta_tip_deg = R_PAD.atan2(H_CM_ABOVE_PAD).to_degrees();
    let tip_margin = (1.0 - max_abs_theta_deg / theta_tip_deg).max(0.0);
    println!(
        "DONE mode={} tag={} t_end={:.3}s sink_max={:.2}cm sink_final={:.2}cm diff_sink_max={:.2}cm theta_max={:.2}deg tip_margin={:.3} Fpad_max={:.1}N min_rho_r_pad={:.3} max_disp_y0={:.2}cm max_merr={:.3e} wall={:.1}s",
        cfg.mode,
        cfg.tag,
        t_sim,
        max_sink * 100.0,
        (z_surf - lander.z_pad_center()).max(0.0) * 100.0,
        max_diff_sink * 100.0,
        max_abs_theta_deg,
        tip_margin,
        max_f_pad,
        if min_rho_ratio_under_pad.is_finite() { min_rho_ratio_under_pad } else { 1.0 },
        max_disp_y0 * 100.0,
        max_mass_err,
        t_wall0.elapsed().as_secs_f64()
    );
}

// ─── Gate 4a: Exact Coupled Mass/Momentum/Energy Budget + Positivity ─────────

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
         rho_s={RHO_S}\nrho_c={RHO_C}\nbulk_modulus={BULK_MODULUS}\npoisson=0.3\nd={D_GRAIN}\nrestitution=0.7\n\
         [[sph.insert]]\nmaterial=\"regolith\"\nregion_min=[-0.30,-0.30,-0.25]\n\
         region_max=[0.30,0.30,-0.15]\nspacing={spacing}\nfrozen=true\n\
         [[sph.insert]]\nmaterial=\"regolith\"\nregion_min=[-0.30,-0.30,-0.15]\n\
         region_max=[0.30,0.30,0.0]\nspacing={spacing}\nrest_density={RHO_C}\n\
         [output]\ndir=\"{dump_dir}\"\n\
         [[run]]\nname=\"budget\"\nsteps=10000000\ndt={dt}\n"
    );
    let mut app = App::new();
    app.add_resource(grass_io::Config::from_str(&toml));
    app.add_resource(grass_io::Input {
        filename: "psi_fluidized_budget_gate".to_string(),
        output_dir: Some(dump_dir),
    });
    app.add_plugins(CorePlugins)
        .add_plugins(SphDefaultPlugins)
        .add_plugins(SphGravityPlugin);
    app
}

fn run_budget_gate(cfg: &FluidizedArgs) {
    let t_wall0 = Instant::now();
    let host = detect_host();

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

    let vz_budget = -180.0;
    let z_pad_init_b = 0.44;
    let shared_lander = Arc::new(Mutex::new(SharedLanderState::new(
        0.0,
        0.0,
        z_pad_init_b,
        vz_budget,
        true,
        H_LEG_CLEARANCE,
        R_HULL,
    )));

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
    cfd.add_plugins(VolFracBudgetPlugin);

    let sp_budget = 0.05;
    let sph = build_interior_sph_budget_app(dt_phys, cfg.g_acc, sp_budget);
    let mut parent = couple_sph_cfd_volfrac(sph, cfd, RHO_S, pcfg, 3, 1);
    predeposit_initial_porosity(&parent, RHO_S, pcfg);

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
                q0 += state.u[c] * mesh.cell_volume(c);
            }
        }
        bud.initial_fluid = q0;
        bud.current_fluid = q0;
    }

    let budget_crater_cfg = psi_crater_config(sp_budget, 0.0);
    let z0_bed = measure_initial_bed_top_surface(&parent, &budget_crater_cfg);
    let m0 = measure_crater(&parent, z0_bed, &budget_crater_cfg);

    let n_steps = 80usize;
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

        inspect_subapp_resource(&parent, "cfd", |iff: &InterphaseForceField| {
            let mut diff2 = 0.0;
            let mut norm2 = 0.0;
            for d in 0..3 {
                let s = iff.total_cfd_drag_sink[d] + iff.total_pd_drag_force[d];
                diff2 += s * s;
                norm2 += iff.total_pd_drag_force[d] * iff.total_pd_drag_force[d];
            }
            if norm2 > 1e-24 {
                max_drag_sym_err = max_drag_sym_err.max(diff2.sqrt() / norm2.sqrt());
            }
        });
    }

    let m_end = measure_crater(&parent, z0_bed, &budget_crater_cfg);
    total_nan += m_end.n_nan_sph;

    let sph_mass_err = (m_end.mass_free_kg - m0.mass_free_kg).abs() / m0.mass_free_kg.max(1e-30);
    let vol_src = inspect_subapp_resource(&parent, "cfd", |tr: &BudgetSourceTracker| {
        tr.total_cons_source()
    });
    let (gas_mass_closure, gas_mom_closure, gas_energy_closure, n_cov, n_fresh) =
        inspect_subapp_resource(&parent, "cfd", |bud: &IbmBudget| {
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
            let err_mom =
                (err.rho_u * err.rho_u + err.rho_v * err.rho_v + err.rho_w * err.rho_w).sqrt();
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
                bud.n_covered_total,
                bud.n_fresh_total,
            )
        });

    let pass_all = sph_mass_err <= 1e-12
        && max_drag_sym_err <= 1e-12
        && gas_mass_closure <= 1e-12
        && gas_mom_closure <= 1e-12
        && gas_energy_closure <= 1e-12
        && n_cov > 0
        && n_fresh > 0
        && total_nan == 0
        && min_rho > 0.0
        && min_p > 0.0
        && min_t > 0.0;

    println!(
        "BUDGET_GATE host={host} steps={n_steps} sph_mass_err={sph_mass_err:.3e} drag_sym={max_drag_sym_err:.3e} gas_m={gas_mass_closure:.3e} gas_p={gas_mom_closure:.3e} gas_e={gas_energy_closure:.3e} n_cov={n_cov} n_fresh={n_fresh} pass={pass_all} wall={:.1}s",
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
             \"n_covered\":{n_cov},\"n_fresh\":{n_fresh},\
             \"min_rho\":{min_rho:.6e},\"min_p\":{min_p:.4},\"min_t\":{min_t:.4},\
             \"max_mach\":{max_mach:.4},\"n_nan\":{total_nan},\"pass\":{pass_all}}}\n"
        );
        fs::write(out_p, json).expect("write budget json");
    }

    if !pass_all {
        eprintln!("BUDGET_GATE FAILED");
        std::process::exit(1);
    }
}

// ─── Gate 4b: MPI Decomposition Invariance (1/2/4 ranks) ─────────────────────

#[cfg(feature = "mpi-routing")]
fn run_mpi_gate(cfg: &FluidizedArgs) {
    use cfd_ibm::PrescribedMotion;
    use field_core::{
        CommPlugin, FieldRegistryPlugin, HaloPeriodicity, MeshScheduleSet, UniformMeshPlugin,
    };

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
    let sph_cfg = FluidizedArgs {
        spacing: 0.06,
        dt_sph: dt_phys,
        tag: format!("mpi_np{size}"),
        ..cfg.clone()
    };
    let mut sph = build_sph_plus_lander_app(&sph_cfg, decomp, 0.40, false);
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
            x0: [0.0, 0.0, 0.20 + H_CM_ABOVE_PAD],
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

    let (m_gas, pz_gas, e_gas, noz_m, noz_pz) = {
        let mesh = cfd.get_resource_ref::<UniformMesh>().unwrap();
        let reg = cfd.get_resource_ref::<FieldRegistry>().unwrap();
        let state = reg.expect::<CfdState>("CfdState");
        let mask = reg.expect::<SolidMask>("SolidMask");
        let bud = cfd.get_resource_ref::<IbmBudget>().unwrap();
        let mut q = ConsVar::ZERO;
        for c in 0..mesh.n_cells_total() {
            if mesh.is_local_cell(c) && !mask.solid[c] {
                q += state.u[c] * mesh.cell_volume(c);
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
        let host = detect_host();
        println!(
            "MPI_GATE host={host} np={size} steps={n_steps} m_gas={m_gas:.15e} pz_gas={pz_gas:.15e} \
             e_gas={e_gas:.15e} noz_m={noz_m:.15e} noz_pz={noz_pz:.15e} \
             f_drag_z={f_drag_z:.15e} f_pgrad_z={f_pgrad_z:.15e}"
        );
        if let Some(out_p) = cfg.out_csv.as_ref() {
            if let Some(par) = out_p.parent() {
                let _ = fs::create_dir_all(par);
            }
            let json = format!(
                "{{\"host\":\"{host}\",\"np\":{size},\"steps\":{n_steps},\"m_gas\":{m_gas:.16e},\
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
fn run_mpi_gate(_cfg: &FluidizedArgs) {
    eprintln!("--mode mpi requires --features mpi-routing");
    std::process::exit(64);
}

// ─── Entry Point ─────────────────────────────────────────────────────────────

fn main() {
    let cfg = parse_fluidized_args();
    match cfg.mode.as_str() {
        "dry" => run_landing_case(&cfg, LandingCase::Dry),
        "plume" => run_landing_case(&cfg, LandingCase::Plume),
        "asym" => run_landing_case(&cfg, LandingCase::Asym),
        "prefluid" => run_landing_case(&cfg, LandingCase::PreFluid),
        "budget" => run_budget_gate(&cfg),
        "mpi" => run_mpi_gate(&cfg),
        other => {
            eprintln!(
                "Unknown --mode '{other}' (expected dry | plume | asym | prefluid | budget | mpi)"
            );
            std::process::exit(64);
        }
    }
}
