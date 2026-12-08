//! Reusable rigid-footpad coupling plugin for granular-SPH ↔ CFD
//! plume–surface interaction (`sph_cfd::lander`).
//!
//! Provides the parent-side coupling primitives shared by 3-D touchdown
//! benchmarks:
//! - [`SharedLanderState`] — synchronized vehicle position, vertical velocity,
//!   hull/nozzle geometry offsets, and engine-active flag shared between
//!   `cfd_ibm::MovingBodyIbmPlugin` (via [`SharedLanderState::prescribed_motion`])
//!   and SPH driven boundary footpads.
//! - [`set_footpad_velocity`] / [`set_footpad_velocity_in`] — updates the vertical
//!   boundary velocity of driven SPH footpad particles above a floor cutoff while
//!   preserving a tiny non-zero sentinel velocity at rest so `sph_freeze_boundary`
//!   continues reporting bed reaction forces (`SphPlateForce`).
//! - [`read_footpad_force`] / [`read_footpad_force_in`] — reads the current
//!   [`SphPlateForce`] bed reaction from the SPH sub-App.
//! - [`VerticalLanderConfig`] and [`advance_sph_two_way_footpads`] — explicit
//!   symplectic-Euler two-way vertical rigid-body footpad integrator with
//!   contact-gated landing-leg strut damping and floor-penetration clamping.
//! - [`FootpadTelemetry`] and [`sample_footpad_forces`] — per-footpad reaction
//!   force and pitch-torque sampler scheduled in SPH `PostForce` before
//!   `sph_freeze_boundary`.
//! - [`RigidLander2Dof`], [`set_footpad_rigid_velocity`],
//!   [`advance_sph_prescribed_rigid`], and [`advance_sph_two_way_2dof`] — planar
//!   rigid-body `(x, z, pitch θ)` two-way footpad integrator and velocity driver.
//! - [`InitialBedPositions`], [`PadBedProbeConfig`], [`PadBedState`], and
//!   [`measure_under_pad_states`] — under-pad two-branch granular state
//!   (`ρ/ρ_c`, granular temperature `T`, enduring-contact vs collisional-KT
//!   fractions, pressure) and local `y = 0` displacement probe.
//! - [`LanderFootpadPlugin`] — GRASS [`Plugin`] registering
//!   [`LanderFootpadHandle`] and [`VerticalLanderConfig`] on the parent `App`.
//!
//! ## GPU-Aware Design
//!
//! [`set_footpad_velocity_in`], [`set_footpad_rigid_velocity_in`],
//! [`sample_footpad_forces`], and [`measure_under_pad_states_in`] iterate linearly
//! over flat SoA `Atom` / `SphAtom` arrays with zero heap allocations, flat SoA
//! tag-indexed reference positions ([`InitialBedPositions`]), and no `f64` atomics.

use std::any::TypeId;
use std::sync::{Arc, Mutex};

use cfd_ibm::{PrescribedMotion, RigidPose};
use grass_app::prelude::*;
use grass_multi::SubApps;
use sph_core::prelude::*;

use crate::volfrac::inspect_subapp_resource;

/// Default name of the SPH sub-App in a coupled parent [`App`].
pub const DEFAULT_SPH_SUBAPP: &str = "sph";

/// Tiny non-zero sentinel vertical velocity \[m/s\] applied when the requested
/// footpad velocity is below `1e-12` m/s so `sph_freeze_boundary` continues
/// reporting [`SphPlateForce`] while the vehicle rests on the granular bed.
pub const FOOTPAD_REST_SENTINEL_VZ: f64 = -1e-12;

/// Default upward bed reaction threshold \[N\] above which landing-leg strut
/// damping engages in [`VerticalLanderConfig`].
pub const DEFAULT_CONTACT_FORCE_THRESHOLD: f64 = 1.0;

// ─── Shared Lander State ─────────────────────────────────────────────────────

/// Synchronized lander kinematic & engine state shared between CFD moving-IBM
/// (`MovingBodyIbmPlugin`) and SPH driven footpad boundary particles.
#[derive(Clone, Debug, PartialEq)]
pub struct SharedLanderState {
    /// Horizontal lander axis x-coordinate \[m\].
    pub x_center: f64,
    /// Horizontal lander axis y-coordinate \[m\].
    pub y_center: f64,
    /// Current elevation of the footpad bottom plane `z_pad` \[m\].
    pub z_pad: f64,
    /// Current vertical velocity `v_z` \[m/s\] (negative downward).
    pub vz: f64,
    /// Whether the main engine nozzle is currently firing.
    pub nozzle_active: bool,
    /// Vertical clearance from footpad bottom plane to nozzle exit plane \[m\].
    pub leg_clearance: f64,
    /// Vertical offset from nozzle exit plane to rigid-body hull center \[m\]
    /// (equals hull radius for a spherical hull with a bottom-mounted nozzle).
    pub hull_radius: f64,
}

impl SharedLanderState {
    /// Construct a new [`SharedLanderState`].
    #[allow(clippy::too_many_arguments)]
    pub fn new(
        x_center: f64,
        y_center: f64,
        z_pad: f64,
        vz: f64,
        nozzle_active: bool,
        leg_clearance: f64,
        hull_radius: f64,
    ) -> Self {
        Self {
            x_center,
            y_center,
            z_pad,
            vz,
            nozzle_active,
            leg_clearance,
            hull_radius,
        }
    }

    /// Hull center height `z_hull = z_pad + leg_clearance + hull_radius` \[m\].
    #[inline]
    pub fn z_hull(&self) -> f64 {
        self.z_pad + self.leg_clearance + self.hull_radius
    }

    /// Nozzle exit plane height `z_nozzle = z_hull - hull_radius` \[m\].
    #[inline]
    pub fn z_nozzle(&self) -> f64 {
        self.z_hull() - self.hull_radius
    }

    /// Current rigid-body hull pose for `cfd_ibm::MovingRigidBody`.
    #[inline]
    pub fn hull_pose(&self) -> RigidPose {
        RigidPose::translating([self.x_center, self.y_center, self.z_hull()], [0.0, 0.0, self.vz])
    }

    /// Build a [`PrescribedMotion::Custom`] callback backed by `shared` for use
    /// with `cfd_ibm::MovingRigidBody`.
    pub fn prescribed_motion(shared: Arc<Mutex<Self>>) -> PrescribedMotion {
        PrescribedMotion::Custom(Arc::new(move |_t: f64| {
            shared.lock().unwrap().hull_pose()
        }))
    }
}

/// Parent-App resource wrapper holding a shared handle to [`SharedLanderState`].
#[derive(Clone, Debug)]
pub struct LanderFootpadHandle(pub Arc<Mutex<SharedLanderState>>);

impl LanderFootpadHandle {
    /// Update `(z_pad, vz, nozzle_active)` in the shared lander state.
    pub fn set_kinematics(&self, z_pad: f64, vz: f64, nozzle_active: bool) {
        let mut st = self.0.lock().unwrap();
        st.z_pad = z_pad;
        st.vz = vz;
        st.nozzle_active = nozzle_active;
    }

    /// Return a cloned snapshot of the current [`SharedLanderState`].
    pub fn snapshot(&self) -> SharedLanderState {
        self.0.lock().unwrap().clone()
    }
}

// ─── Two-Way Vertical Rigid-Body Footpad Integrator ──────────────────────────

/// Parameters for the two-way vertical rigid-body footpad integrator.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct VerticalLanderConfig {
    /// Vehicle dry mass `m` \[kg\].
    pub mass: f64,
    /// Downward gravitational acceleration magnitude `g` \[m/s²\].
    pub gravity: f64,
    /// Viscous landing-leg oleo-strut / crushable-honeycomb damping `c_strut`
    /// \[N·s/m\], active only while footpads are in contact with the granular bed
    /// (`f_pad_z > contact_force_threshold`).
    pub strut_damping: f64,
    /// Upward bed reaction threshold \[N\] above which strut damping engages.
    pub contact_force_threshold: f64,
    /// Lower clamp height `z_pad_floor` \[m\] preventing footpad penetration
    /// below the frozen SPH bed floor.
    pub z_pad_floor: f64,
    /// Height cutoff `z_floor_cutoff` \[m\] separating driven footpad boundary
    /// particles (`z > z_floor_cutoff`) from static bed floor boundary particles.
    pub z_floor_cutoff: f64,
}

impl VerticalLanderConfig {
    /// Create a [`VerticalLanderConfig`] with the default contact-force threshold
    /// ([`DEFAULT_CONTACT_FORCE_THRESHOLD`]).
    pub fn new(
        mass: f64,
        gravity: f64,
        strut_damping: f64,
        z_pad_floor: f64,
        z_floor_cutoff: f64,
    ) -> Self {
        Self {
            mass,
            gravity,
            strut_damping,
            contact_force_threshold: DEFAULT_CONTACT_FORCE_THRESHOLD,
            z_pad_floor,
            z_floor_cutoff,
        }
    }

    /// Override the contact-force threshold \[N\] above which strut damping engages.
    pub fn with_contact_force_threshold(mut self, threshold: f64) -> Self {
        self.contact_force_threshold = threshold;
        self
    }

    /// Advance vertical rigid-body footpad kinematics `(z_pad, vz)` by one
    /// explicit symplectic-Euler step `dt` under upward bed reaction force
    /// `f_pad_z` \[N\]:
    ///
    /// ```text
    /// F_damp = if f_pad_z > contact_force_threshold { strut_damping * vz } else { 0.0 }
    /// a_z    = (f_pad_z - F_damp) / mass - gravity
    /// vz'    = vz + a_z * dt
    /// if z_pad <= z_pad_floor && vz' < 0.0 { vz' = 0.0 }
    /// z_pad' = z_pad + vz' * dt
    /// ```
    #[inline]
    pub fn integrate_step(&self, z_pad: f64, vz: f64, f_pad_z: f64, dt: f64) -> (f64, f64) {
        let f_damp = if f_pad_z > self.contact_force_threshold {
            self.strut_damping * vz
        } else {
            0.0
        };
        let az = ((f_pad_z - f_damp) / self.mass) - self.gravity;
        let mut vz_next = vz + az * dt;
        // Do not let footpads penetrate below the frozen floor
        if z_pad <= self.z_pad_floor && vz_next < 0.0 {
            vz_next = 0.0;
        }
        let z_next = z_pad + vz_next * dt;
        (z_next, vz_next)
    }
}

// ─── GRASS Plugin ────────────────────────────────────────────────────────────

/// GRASS [`Plugin`] that registers [`LanderFootpadHandle`] and
/// [`VerticalLanderConfig`] on a coupled parent [`App`].
#[derive(Clone, Debug)]
pub struct LanderFootpadPlugin {
    pub shared_state: Arc<Mutex<SharedLanderState>>,
    pub vertical_cfg: VerticalLanderConfig,
}

impl LanderFootpadPlugin {
    /// Construct a [`LanderFootpadPlugin`] from a shared lander state handle and
    /// vertical rigid-body integrator configuration.
    pub fn new(
        shared_state: Arc<Mutex<SharedLanderState>>,
        vertical_cfg: VerticalLanderConfig,
    ) -> Self {
        Self {
            shared_state,
            vertical_cfg,
        }
    }
}

impl Plugin for LanderFootpadPlugin {
    fn build(&self, app: &mut App) {
        app.add_resource(LanderFootpadHandle(Arc::clone(&self.shared_state)));
        app.add_resource(self.vertical_cfg);
    }
}

// ─── SPH Footpad Velocity & Force Coupling Helpers ───────────────────────────

/// Set the vertical velocity of all driven footpad boundary particles (those
/// with `is_boundary > 0.5` and `z > z_floor_cutoff`) in the default `"sph"`
/// sub-App.
///
/// Keeps a tiny non-zero sentinel ([`FOOTPAD_REST_SENTINEL_VZ`]) when
/// `|vz| < 1e-12` so `sph_freeze_boundary` continues reporting [`SphPlateForce`]
/// even when the vehicle is stationary on the bed.
pub fn set_footpad_velocity(parent: &mut App, vz: f64, z_floor_cutoff: f64) {
    set_footpad_velocity_in(parent, DEFAULT_SPH_SUBAPP, vz, z_floor_cutoff);
}

/// Variant of [`set_footpad_velocity`] targeting an explicitly named SPH sub-App.
pub fn set_footpad_velocity_in(
    parent: &mut App,
    sph_subapp: &str,
    vz: f64,
    z_floor_cutoff: f64,
) {
    let v_pin = if vz.abs() < 1e-12 {
        FOOTPAD_REST_SENTINEL_VZ
    } else {
        vz
    };
    let cell = parent.get_mut_resource(TypeId::of::<SubApps>()).unwrap();
    let mut gd = cell.borrow_mut();
    let subs = gd.downcast_mut::<SubApps>().unwrap();
    let sph_sub = subs.find(sph_subapp).expect("sph sub-app");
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
        if sph.is_boundary[i] > 0.5 && atoms.pos[i][2] > z_floor_cutoff {
            sph.boundary_vel[i] = [0.0, 0.0, v_pin];
        }
    }
}

/// Read the current [`SphPlateForce`] (bed upward reaction force on driven
/// footpads) from the default `"sph"` sub-App.
pub fn read_footpad_force(parent: &App) -> SphPlateForce {
    read_footpad_force_in(parent, DEFAULT_SPH_SUBAPP)
}

/// Variant of [`read_footpad_force`] targeting an explicitly named SPH sub-App.
pub fn read_footpad_force_in(parent: &App, sph_subapp: &str) -> SphPlateForce {
    inspect_subapp_resource(parent, sph_subapp, |plate: &SphPlateForce| *plate)
}

/// Set driven footpad velocity to `vz` and advance the default `"sph"` sub-App
/// for `n_steps` prescribed-kinematics ticks.
pub fn advance_sph_prescribed_footpads(
    parent: &mut App,
    z_floor_cutoff: f64,
    vz: f64,
    n_steps: usize,
) {
    advance_sph_prescribed_footpads_in(parent, DEFAULT_SPH_SUBAPP, z_floor_cutoff, vz, n_steps);
}

/// Variant of [`advance_sph_prescribed_footpads`] targeting an explicitly named
/// SPH sub-App.
pub fn advance_sph_prescribed_footpads_in(
    parent: &mut App,
    sph_subapp: &str,
    z_floor_cutoff: f64,
    vz: f64,
    n_steps: usize,
) {
    set_footpad_velocity_in(parent, sph_subapp, vz, z_floor_cutoff);
    let cell = parent.get_mut_resource(TypeId::of::<SubApps>()).unwrap();
    let mut gd = cell.borrow_mut();
    let subs = gd.downcast_mut::<SubApps>().unwrap();
    for _ in 0..n_steps {
        subs.tick(sph_subapp);
    }
}

/// Advance the default `"sph"` sub-App for `n_steps` of size `dt` with two-way
/// vertical rigid-body footpad coupling.
///
/// On each SPH step:
/// 1. Applies `*vz` to all driven footpad boundary particles via
///    [`set_footpad_velocity`].
/// 2. Advances the `"sph"` sub-App by one tick.
/// 3. Reads [`SphPlateForce`] via [`read_footpad_force`].
/// 4. Integrates `(*z_pad, *vz)` via [`VerticalLanderConfig::integrate_step`].
///
/// Returns the last observed [`SphPlateForce`] (or `SphPlateForce::default()`
/// when `n_steps == 0`).
pub fn advance_sph_two_way_footpads(
    parent: &mut App,
    cfg: &VerticalLanderConfig,
    z_pad: &mut f64,
    vz: &mut f64,
    dt: f64,
    n_steps: usize,
) -> SphPlateForce {
    advance_sph_two_way_footpads_in(parent, DEFAULT_SPH_SUBAPP, cfg, z_pad, vz, dt, n_steps)
}

/// Variant of [`advance_sph_two_way_footpads`] targeting an explicitly named
/// SPH sub-App.
pub fn advance_sph_two_way_footpads_in(
    parent: &mut App,
    sph_subapp: &str,
    cfg: &VerticalLanderConfig,
    z_pad: &mut f64,
    vz: &mut f64,
    dt: f64,
    n_steps: usize,
) -> SphPlateForce {
    let mut last_pf = SphPlateForce::default();
    for _ in 0..n_steps {
        set_footpad_velocity_in(parent, sph_subapp, *vz, cfg.z_floor_cutoff);
        {
            let cell = parent.get_mut_resource(TypeId::of::<SubApps>()).unwrap();
            let mut gd = cell.borrow_mut();
            let subs = gd.downcast_mut::<SubApps>().unwrap();
            subs.tick(sph_subapp);
        }
        last_pf = read_footpad_force_in(parent, sph_subapp);
        let (z_next, vz_next) = cfg.integrate_step(*z_pad, *vz, last_pf.force[2], dt);
        *z_pad = z_next;
        *vz = vz_next;
    }
    last_pf
}

// ─── Per-Footpad Force & Pitch-Torque Resource (Sampled Before sph_freeze) ──

/// Per-footpad bed reaction forces and rigid-body pitch torque sampled in the
/// SPH sub-App right before `sph_freeze_boundary` zeroes boundary-particle
/// forces.
///
/// Pad indices for a 4-pad `'+'` layout around `(x_cm, 0, z_cm)`:
/// - `0`: `-x` pad (`|rx| >= |ry|, rx < 0`, in `y = 0` plane)
/// - `1`: `+x` pad (`|rx| >= |ry|, rx >= 0`, in `y = 0` plane)
/// - `2`: `-y` pad (`|ry| > |rx|, ry < 0`)
/// - `3`: `+y` pad (`|ry| > |rx|, ry >= 0`)
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct FootpadTelemetry {
    /// Pitch pivot horizontal position `x_cm` \[m\].
    pub x_cm: f64,
    /// Pitch pivot vertical position `z_cm` \[m\].
    pub z_cm: f64,
    /// Height cutoff \[m\] separating driven footpad boundary particles
    /// (`z > z_floor_cutoff`) from static bed floor boundary particles.
    pub z_floor_cutoff: f64,
    /// Summed reaction force `[Fx, Fy, Fz]` \[N\] on each of the 4 footpads.
    pub pad_force: [[f64; 3]; 4],
    /// Mean vertical coordinate `z` \[m\] of boundary particles in each pad.
    pub pad_z_mean: [f64; 4],
    /// Minimum vertical coordinate `z` \[m\] of boundary particles in each pad
    /// (`0.0` when `pad_n[k] == 0` after sampling).
    pub pad_z_min: [f64; 4],
    /// Boundary particle count in each pad quadrant.
    pub pad_n: [usize; 4],
    /// Total reaction force `[Fx, Fy, Fz]` \[N\] summed across all 4 footpads.
    pub total_force: [f64; 3],
    /// Right-hand pitch torque `(r × F)_y = r_z F_x - r_x F_z` \[N·m\] about
    /// `(x_cm, 0, z_cm)`.
    pub torque_y: f64,
}

impl FootpadTelemetry {
    /// Construct a zeroed [`FootpadTelemetry`] with an initial pivot
    /// `(x_cm, z_cm)` and floor cutoff `z_floor_cutoff`.
    pub fn new(x_cm: f64, z_cm: f64, z_floor_cutoff: f64) -> Self {
        Self {
            x_cm,
            z_cm,
            z_floor_cutoff,
            pad_force: [[0.0; 3]; 4],
            pad_z_mean: [0.0; 4],
            pad_z_min: [f64::INFINITY; 4],
            pad_n: [0; 4],
            total_force: [0.0; 3],
            torque_y: 0.0,
        }
    }
}

impl Default for FootpadTelemetry {
    fn default() -> Self {
        Self::new(0.0, 0.0, f64::NEG_INFINITY)
    }
}

/// SPH `PostForce` system scheduled `.before("sph_freeze")` that samples
/// per-footpad reaction forces and pitch torque about `(x_cm, 0, z_cm)` before
/// `sph_freeze_boundary` zeroes `atoms.force[i]`.
///
/// Allocation-free linear SoA pass over `Atom` and `SphAtom`.
pub fn sample_footpad_forces(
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
            if rx < 0.0 {
                0
            } else {
                1
            }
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

/// Read the current [`FootpadTelemetry`] resource from the default `"sph"`
/// sub-App.
pub fn read_footpad_telemetry(parent: &App) -> FootpadTelemetry {
    read_footpad_telemetry_in(parent, DEFAULT_SPH_SUBAPP)
}

/// Variant of [`read_footpad_telemetry`] targeting an explicitly named SPH
/// sub-App.
pub fn read_footpad_telemetry_in(parent: &App, sph_subapp: &str) -> FootpadTelemetry {
    inspect_subapp_resource(parent, sph_subapp, |tel: &FootpadTelemetry| *tel)
}

// ─── Planar Rigid-Body (Vertical + Pitch Tilt) 2-DOF Integrator ──────────────

/// Planar rigid-body state `(x_cm, z_cm, θ)` and physical parameters for
/// coupled two-way footpad touchdown with vertical sinkage and pitch tilt.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct RigidLander2Dof {
    /// Center-of-mass horizontal position `x_cm` \[m\].
    pub x_cm: f64,
    /// Center-of-mass vertical position `z_cm` \[m\].
    pub z_cm: f64,
    /// Center-of-mass horizontal velocity `v_x` \[m/s\].
    pub vx: f64,
    /// Center-of-mass vertical velocity `v_z` \[m/s\].
    pub vz: f64,
    /// Pitch angle `θ` \[rad\] about `+y` axis (positive `θ` pitches `+x`
    /// footpad DOWN and `-x` footpad UP).
    pub theta: f64,
    /// Pitch angular velocity `ω_y` \[rad/s\].
    pub omega_y: f64,
    /// Rigid-body dry mass `m` \[kg\].
    pub mass: f64,
    /// Pitch moment of inertia `I_yy` \[kg·m²\] about CM.
    pub i_yy: f64,
    /// Downward gravitational acceleration magnitude `g` \[m/s²\].
    pub gravity: f64,
    /// Contact-gated vertical viscous strut damping `c_strut_z` \[N·s/m\].
    pub c_strut_z: f64,
    /// Contact-gated rotational pitch damping `c_strut_theta` \[N·m·s/rad\].
    pub c_strut_theta: f64,
    /// Upward bed reaction threshold \[N\] above which strut damping engages.
    pub contact_force_threshold: f64,
    /// Vertical distance from footpad bottom plane to CM `h_cm_above_pad` \[m\].
    pub h_cm_above_pad: f64,
    /// Radial distance from vehicle centerline to footpad center `r_pad` \[m\].
    pub r_pad: f64,
    /// Lower clamp height `z_pad_floor` \[m\] preventing footpad penetration
    /// below the frozen SPH bed floor.
    pub z_pad_floor: f64,
    /// Height cutoff `z_floor_cutoff` \[m\] separating driven footpad boundary
    /// particles (`z > z_floor_cutoff`) from static bed floor boundary particles.
    pub z_floor_cutoff: f64,
    /// Symmetric lateral travel clamp `|x_cm| <= x_cm_max` \[m\]
    /// (`f64::INFINITY` to disable).
    pub x_cm_max: f64,
    /// Maximum absolute pitch angle \[rad\] beyond which further outward
    /// angular velocity is clamped (`f64::INFINITY` to disable).
    pub theta_max: f64,
}

impl RigidLander2Dof {
    /// Elevation of the center of the footpad bottom plane \[m\].
    #[inline]
    pub fn z_pad_center(&self) -> f64 {
        self.z_cm - self.h_cm_above_pad * self.theta.cos()
    }

    /// Elevation of the `-x` (left) footpad bottom plane \[m\].
    #[inline]
    pub fn z_pad_left(&self) -> f64 {
        self.z_pad_center() + self.r_pad * self.theta.sin()
    }

    /// Elevation of the `+x` (right) footpad bottom plane \[m\].
    #[inline]
    pub fn z_pad_right(&self) -> f64 {
        self.z_pad_center() - self.r_pad * self.theta.sin()
    }

    /// Horizontal coordinate of the `-x` (left) footpad center \[m\].
    #[inline]
    pub fn x_pad_left(&self) -> f64 {
        self.x_cm - self.r_pad * self.theta.cos()
    }

    /// Horizontal coordinate of the `+x` (right) footpad center \[m\].
    #[inline]
    pub fn x_pad_right(&self) -> f64 {
        self.x_cm + self.r_pad * self.theta.cos()
    }

    /// Advance planar rigid-body state `(x_cm, z_cm, θ)` by one symplectic-Euler
    /// step `dt` under the sampled [`FootpadTelemetry`] forces and pitch torque.
    #[inline]
    pub fn integrate_step(&mut self, tel: &FootpadTelemetry, dt: f64) {
        let f_x = tel.total_force[0];
        let f_z = tel.total_force[2];
        let tau_y = tel.torque_y;
        let thresh = self.contact_force_threshold;

        let f_damp_z = if f_z > thresh {
            self.c_strut_z * self.vz
        } else {
            0.0
        };
        let ax = f_x / self.mass;
        let mut vx_next = self.vx + ax * dt;
        if (self.x_cm <= -self.x_cm_max && vx_next < 0.0)
            || (self.x_cm >= self.x_cm_max && vx_next > 0.0)
        {
            vx_next = 0.0;
        }
        let az = (f_z - f_damp_z) / self.mass - self.gravity;
        let mut vz_next = self.vz + az * dt;

        let pad_in_contact = tel.pad_force[0][2] > thresh
            || tel.pad_force[1][2] > thresh
            || f_z > thresh;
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
        // Clamp extreme unphysical tumbling beyond theta_max for numerical safety
        if self.theta.abs() > self.theta_max && self.theta.signum() == omega_next.signum() {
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

/// Set exact rigid-body velocity `(vx, 0, vz) + (0, omega_y, 0) × (r - r_cm)`
/// on all driven footpad boundary particles in the default `"sph"` sub-App, and
/// synchronize the [`FootpadTelemetry`] pivot `(x_cm, z_cm, z_floor_cutoff)`.
///
/// Allocation-free linear SoA pass with disjoint per-particle writes.
pub fn set_footpad_rigid_velocity(parent: &mut App, lander: &RigidLander2Dof) {
    set_footpad_rigid_velocity_in(parent, DEFAULT_SPH_SUBAPP, lander);
}

/// Variant of [`set_footpad_rigid_velocity`] targeting an explicitly named SPH
/// sub-App.
pub fn set_footpad_rigid_velocity_in(
    parent: &mut App,
    sph_subapp: &str,
    lander: &RigidLander2Dof,
) {
    let cell = parent.get_mut_resource(TypeId::of::<SubApps>()).unwrap();
    let mut gd = cell.borrow_mut();
    let subs = gd.downcast_mut::<SubApps>().unwrap();
    let sph_sub = subs.find(sph_subapp).expect("sph sub-app");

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

/// Advance the default `"sph"` sub-App for `n_steps` of size `dt` under
/// prescribed translational rigid-body kinematics `(lander.vx, lander.vz)`.
pub fn advance_sph_prescribed_rigid(
    parent: &mut App,
    lander: &mut RigidLander2Dof,
    dt: f64,
    n_steps: usize,
) -> FootpadTelemetry {
    advance_sph_prescribed_rigid_in(parent, DEFAULT_SPH_SUBAPP, lander, dt, n_steps)
}

/// Variant of [`advance_sph_prescribed_rigid`] targeting an explicitly named
/// SPH sub-App.
pub fn advance_sph_prescribed_rigid_in(
    parent: &mut App,
    sph_subapp: &str,
    lander: &mut RigidLander2Dof,
    dt: f64,
    n_steps: usize,
) -> FootpadTelemetry {
    let mut last = FootpadTelemetry::default();
    for _ in 0..n_steps {
        set_footpad_rigid_velocity_in(parent, sph_subapp, lander);
        {
            let cell = parent.get_mut_resource(TypeId::of::<SubApps>()).unwrap();
            let mut gd = cell.borrow_mut();
            let subs = gd.downcast_mut::<SubApps>().unwrap();
            subs.tick(sph_subapp);
        }
        lander.x_cm += lander.vx * dt;
        lander.z_cm += lander.vz * dt;
        last = read_footpad_telemetry_in(parent, sph_subapp);
    }
    last
}

/// Advance the default `"sph"` sub-App for `n_steps` of size `dt` with two-way
/// planar `(x, z, θ)` rigid-body footpad coupling.
///
/// On each SPH step:
/// 1. Applies rigid-body velocities and syncs the telemetry pivot via
///    [`set_footpad_rigid_velocity`].
/// 2. Advances the `"sph"` sub-App by one tick.
/// 3. Reads [`FootpadTelemetry`] via [`read_footpad_telemetry`].
/// 4. Integrates `lander` via [`RigidLander2Dof::integrate_step`].
pub fn advance_sph_two_way_2dof(
    parent: &mut App,
    lander: &mut RigidLander2Dof,
    dt: f64,
    n_steps: usize,
) -> FootpadTelemetry {
    advance_sph_two_way_2dof_in(parent, DEFAULT_SPH_SUBAPP, lander, dt, n_steps)
}

/// Variant of [`advance_sph_two_way_2dof`] targeting an explicitly named SPH
/// sub-App.
pub fn advance_sph_two_way_2dof_in(
    parent: &mut App,
    sph_subapp: &str,
    lander: &mut RigidLander2Dof,
    dt: f64,
    n_steps: usize,
) -> FootpadTelemetry {
    let mut last = FootpadTelemetry::default();
    for _ in 0..n_steps {
        set_footpad_rigid_velocity_in(parent, sph_subapp, lander);
        {
            let cell = parent.get_mut_resource(TypeId::of::<SubApps>()).unwrap();
            let mut gd = cell.borrow_mut();
            let subs = gd.downcast_mut::<SubApps>().unwrap();
            subs.tick(sph_subapp);
        }
        last = read_footpad_telemetry_in(parent, sph_subapp);
        lander.integrate_step(&last, dt);
    }
    last
}

// ─── Under-Pad Two-Branch Fluidization & y = 0 Contact Displacement Probe ───

/// Flat SoA snapshot of initial free-particle positions indexed by particle tag.
///
/// Replaces per-particle hash maps with O(1) contiguous SoA columns
/// (`x0`, `y0`, `z0`) for allocation-free, cache-friendly, GPU-ready
/// displacement probes in [`measure_under_pad_states`].
#[derive(Clone, Debug, Default)]
pub struct InitialBedPositions {
    tag_offset: u64,
    x0: Vec<f64>,
    y0: Vec<f64>,
    z0: Vec<f64>,
    count: usize,
}

impl InitialBedPositions {
    /// Capture initial positions of all free SPH particles (`is_boundary <= 0.5`)
    /// from the default `"sph"` sub-App.
    pub fn capture(parent: &App) -> Self {
        Self::capture_in(parent, DEFAULT_SPH_SUBAPP)
    }

    /// Variant of [`InitialBedPositions::capture`] targeting an explicitly named
    /// SPH sub-App.
    pub fn capture_in(parent: &App, sph_subapp: &str) -> Self {
        let mut out = Self::default();
        inspect_subapp_resource(parent, sph_subapp, |atoms: &Atom| {
            inspect_subapp_resource(parent, sph_subapp, |reg: &AtomDataRegistry| {
                let sph = reg.expect::<SphAtom>("SphAtom");
                let n = atoms.nlocal() as usize;
                let mut min_tag = u64::MAX;
                let mut max_tag = 0u64;
                let mut count = 0usize;
                for i in 0..n {
                    if sph.is_boundary[i] <= 0.5 {
                        let t = atoms.tag[i] as u64;
                        if t < min_tag {
                            min_tag = t;
                        }
                        if t > max_tag {
                            max_tag = t;
                        }
                        count += 1;
                    }
                }
                if count == 0 {
                    return;
                }
                let len = (max_tag - min_tag + 1) as usize;
                let mut x0 = vec![f64::NAN; len];
                let mut y0 = vec![f64::NAN; len];
                let mut z0 = vec![f64::NAN; len];
                for i in 0..n {
                    if sph.is_boundary[i] <= 0.5 {
                        let idx = (atoms.tag[i] as u64 - min_tag) as usize;
                        let p = atoms.pos[i];
                        x0[idx] = p[0];
                        y0[idx] = p[1];
                        z0[idx] = p[2];
                    }
                }
                out = Self {
                    tag_offset: min_tag,
                    x0,
                    y0,
                    z0,
                    count,
                };
            });
        });
        out
    }

    /// Number of captured free particles.
    #[inline]
    pub fn len(&self) -> usize {
        self.count
    }

    /// Returns `true` if no free particles were captured.
    #[inline]
    pub fn is_empty(&self) -> bool {
        self.count == 0
    }

    /// O(1) allocation-free lookup of the initial position `[x0, y0, z0]` for a
    /// particle `tag`.
    #[inline]
    pub fn get(&self, tag: u64) -> Option<[f64; 3]> {
        let idx = tag.checked_sub(self.tag_offset)? as usize;
        let x = *self.x0.get(idx)?;
        if x.is_finite() {
            Some([x, self.y0[idx], self.z0[idx]])
        } else {
            None
        }
    }
}

/// Configuration for probing two-branch granular bed state directly beneath
/// the `-x` (left) and `+x` (right) footpads in a `y = 0` centerline slice.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct PadBedProbeConfig {
    /// Half-thickness of the `|y| <= y_slice_half` centerline probe slab \[m\].
    pub y_slice_half: f64,
    /// Horizontal half-width around each footpad center \[m\].
    pub half_x: f64,
    /// Vertical probe depth below each footpad bottom plane \[m\].
    pub depth_probe: f64,
    /// Vertical margin above each footpad bottom plane included in the probe \[m\].
    pub z_above_pad: f64,
    /// Reference initial bed top elevation \[m\] used to cap the probe top
    /// (`z_pad.min(z_bed_top)`).
    pub z_bed_top: f64,
    /// Lower bed floor clamp \[m\] (e.g. `-H_BED`).
    pub z_bed_floor: f64,
    /// Critical (close-packed) bulk density `ρ_c` \[kg/m³\] separating
    /// enduring-contact (`ρ >= ρ_c`) from dilated (`ρ < ρ_c`) granular states.
    pub rho_c: f64,
    /// Minimum granular temperature `T` \[m²/s²\] for a dilated particle
    /// (`ρ < ρ_c`) to count toward `collisional_frac`.
    pub collisional_temp_threshold: f64,
}

/// Aggregated two-branch granular bed state and local displacement statistics
/// directly underneath a single footpad.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct PadBedState {
    /// Number of free SPH particles inside the under-pad probe box.
    pub n_particles: usize,
    /// Mean bulk density ratio `ρ / ρ_c`.
    pub mean_rho_ratio: f64,
    /// Minimum bulk density ratio `ρ / ρ_c`.
    pub min_rho_ratio: f64,
    /// Mean granular temperature `T` \[m²/s²\].
    pub mean_temp: f64,
    /// Maximum granular temperature `T` \[m²/s²\].
    pub max_temp: f64,
    /// Mean granular pressure `p` \[Pa\].
    pub mean_pressure: f64,
    /// Fraction of probed particles in the enduring-contact branch (`ρ >= ρ_c`).
    pub contact_frac: f64,
    /// Fraction of probed particles in the dilated collisional branch
    /// (`ρ < ρ_c` and `T > collisional_temp_threshold`).
    pub collisional_frac: f64,
    /// Mean vertical displacement `Δz = z - z_0` \[m\] relative to
    /// [`InitialBedPositions`].
    pub mean_disp_z: f64,
    /// Maximum Euclidean displacement `‖r - r_0‖` \[m\] relative to
    /// [`InitialBedPositions`].
    pub max_disp_mag: f64,
}

/// Measure the two-branch granular state (`ρ/ρ_c`, granular temperature `T`,
/// enduring-contact vs collisional-KT branch fraction, granular pressure) and
/// local `y = 0` particle displacement directly underneath the `-x` (left) and
/// `+x` (right) footpads in `|y| <= cfg.y_slice_half` from the default `"sph"`
/// sub-App.
///
/// Allocation-free linear SoA pass.
pub fn measure_under_pad_states(
    parent: &App,
    lander: &RigidLander2Dof,
    cfg: &PadBedProbeConfig,
    init_pos: &InitialBedPositions,
) -> (PadBedState, PadBedState) {
    measure_under_pad_states_in(parent, DEFAULT_SPH_SUBAPP, lander, cfg, init_pos)
}

/// Variant of [`measure_under_pad_states`] targeting an explicitly named SPH
/// sub-App.
pub fn measure_under_pad_states_in(
    parent: &App,
    sph_subapp: &str,
    lander: &RigidLander2Dof,
    cfg: &PadBedProbeConfig,
    init_pos: &InitialBedPositions,
) -> (PadBedState, PadBedState) {
    let x_left = lander.x_pad_left();
    let x_right = lander.x_pad_right();
    let z_left = lander.z_pad_left().min(cfg.z_bed_top);
    let z_right = lander.z_pad_right().min(cfg.z_bed_top);
    let pads = [(0usize, x_left, z_left), (1usize, x_right, z_right)];

    let mut acc = [(0usize, 0.0, f64::INFINITY, 0.0, 0.0, 0.0, 0usize, 0usize, 0.0, 0.0); 2];

    inspect_subapp_resource(parent, sph_subapp, |atoms: &Atom| {
        inspect_subapp_resource(parent, sph_subapp, |reg: &AtomDataRegistry| {
            let sph = reg.expect::<SphAtom>("SphAtom");
            for i in 0..atoms.nlocal() as usize {
                if sph.is_boundary[i] > 0.5 {
                    continue;
                }
                let p = atoms.pos[i];
                if p[1].abs() > cfg.y_slice_half {
                    continue;
                }
                for (k, xp, zp) in pads {
                    if (p[0] - xp).abs() <= cfg.half_x
                        && p[2] >= (zp - cfg.depth_probe).max(cfg.z_bed_floor)
                        && p[2] <= zp + cfg.z_above_pad
                    {
                        let rho = sph.density[i];
                        let rho_r = rho / cfg.rho_c;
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
                        if rho >= cfg.rho_c {
                            a.6 += 1;
                        } else if temp > cfg.collisional_temp_threshold {
                            a.7 += 1;
                        }
                        if let Some(p0) = init_pos.get(atoms.tag[i] as u64) {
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

#[cfg(test)]
mod tests {
    use super::*;
    use grass_multi::MultiAppExt;
    use grass_scheduler::ResMut;

    #[test]
    fn shared_lander_state_pose_and_motion_callback() {
        let state = SharedLanderState::new(0.12, -0.05, 0.40, -1.25, true, 0.28, 0.22);
        assert!((state.z_hull() - 0.90).abs() < 1e-15);
        assert!((state.z_nozzle() - 0.68).abs() < 1e-15);

        let pose = state.hull_pose();
        assert_eq!(pose.position, [0.12, -0.05, 0.90]);
        assert_eq!(pose.velocity, [0.0, 0.0, -1.25]);

        let shared = Arc::new(Mutex::new(state));
        let motion = SharedLanderState::prescribed_motion(Arc::clone(&shared));
        let eval_pose = match &motion {
            PrescribedMotion::Custom(f) => f(0.0),
            _ => panic!("expected PrescribedMotion::Custom"),
        };
        assert_eq!(eval_pose.position, [0.12, -0.05, 0.90]);
        assert_eq!(eval_pose.velocity, [0.0, 0.0, -1.25]);

        // Mutate shared state and confirm callback sees live update
        {
            let mut guard = shared.lock().unwrap();
            guard.z_pad = -0.01;
            guard.vz = -0.20;
            guard.nozzle_active = false;
        }
        let eval_pose2 = match &motion {
            PrescribedMotion::Custom(f) => f(0.75),
            _ => panic!("expected PrescribedMotion::Custom"),
        };
        assert!((eval_pose2.position[2] - (-0.01 + 0.28 + 0.22)).abs() < 1e-15);
        assert_eq!(eval_pose2.velocity, [0.0, 0.0, -0.20]);
    }

    #[test]
    fn vertical_integrator_free_fall_without_contact_damping() {
        let cfg = VerticalLanderConfig::new(35.0, 3.73, 400.0, -0.288, -0.34);
        let dt = 3.0e-4;
        // Below contact threshold (f_pad_z = 0.5 <= 1.0): strut damping stays off
        let (z1, v1) = cfg.integrate_step(0.10, -0.50, 0.5, dt);
        let expected_az = (0.5 / 35.0) - 3.73;
        let expected_v1 = -0.50 + expected_az * dt;
        let expected_z1 = 0.10 + expected_v1 * dt;
        assert!((v1 - expected_v1).abs() < 1e-15);
        assert!((z1 - expected_z1).abs() < 1e-15);
    }

    #[test]
    fn vertical_integrator_damped_spring_settles_to_weight_equilibrium() {
        let cfg = VerticalLanderConfig::new(35.0, 3.73, 400.0, -0.288, -0.34);
        let k_bed = 20_000.0; // N/m linear elastic bed surrogate
        let dt = 3.0e-4;
        let mut z = 0.0;
        let mut vz = -0.4667;
        for _ in 0..8000 {
            let f_pad = if z < 0.0 { -k_bed * z } else { 0.0 };
            let (zn, vn) = cfg.integrate_step(z, vz, f_pad, dt);
            z = zn;
            vz = vn;
        }
        let z_eq = -(cfg.mass * cfg.gravity) / k_bed;
        assert!(
            (z - z_eq).abs() < 1e-5,
            "expected equilibrium z={z_eq:.6}, got {z:.6}"
        );
        assert!(vz.abs() < 1e-4, "expected settled |vz| < 1e-4, got {vz:.6}");
    }

    #[test]
    fn vertical_integrator_floor_clamp_blocks_downward_allows_upward() {
        let cfg = VerticalLanderConfig::new(35.0, 3.73, 400.0, -0.288, -0.34);
        let dt = 3.0e-4;
        // At floor with downward velocity and no bed reaction -> clamped to 0
        let (z_clamped, v_clamped) = cfg.integrate_step(-0.288, -0.5, 0.0, dt);
        assert_eq!(v_clamped, 0.0);
        assert_eq!(z_clamped, -0.288);

        // At floor with strong upward bed force -> allowed to rebound upward
        let (z_up, v_up) = cfg.integrate_step(-0.288, 0.0, 500.0, dt);
        assert!(v_up > 0.0);
        assert!(z_up > -0.288);
    }

    /// Build a minimal parent App containing an `"sph"` sub-App with 3 synthetic
    /// particles:
    /// - particle 0: static floor boundary (`is_boundary = 1.0, z = -0.38`)
    /// - particle 1: free granular particle (`is_boundary = 0.0, z = -0.10`)
    /// - particle 2: driven footpad boundary (`is_boundary = 1.0, z = 0.05`)
    fn build_mock_sph_parent(spring_k: f64) -> App {
        let mut sph = App::new();
        let mut atoms = Atom::new();
        unsafe {
            atoms.push_test_atom(1, [0.0, 0.0, -0.38], 0.01, 1.0);
            atoms.push_test_atom(2, [0.0, 0.0, -0.10], 0.01, 1.0);
            atoms.push_test_atom(3, [0.0, 0.0, 0.05], 0.01, 1.0);
            atoms.set_layout_unchecked(3, 0, 3);
        }

        sph.add_resource(atoms);
        sph.add_resource(AtomDataRegistry::new());
        soil_core::register_atom_data_in_app(&mut sph, SphAtom::new());
        {
            let reg = sph.get_resource_ref::<AtomDataRegistry>().unwrap();
            let mut sph_data = reg.expect_mut::<SphAtom>("SphAtom");
            sph_data.is_boundary[0] = 1.0;
            sph_data.is_boundary[1] = 0.0;
            sph_data.is_boundary[2] = 1.0;
            sph_data.boundary_vel[0] = [0.0, 0.0, 0.0];
            sph_data.boundary_vel[1] = [0.0, 0.0, 0.0];
            sph_data.boundary_vel[2] = [0.0, 0.0, -1e-9];
        }
        sph.add_resource(SphPlateForce {
            force: [0.0, 0.0, 42.5],
            z: 0.05,
            n: 1,
        });

        #[derive(Clone, Copy)]
        struct MockSpringBed {
            k: f64,
            dt: f64,
        }
        sph.add_resource(MockSpringBed {
            k: spring_k,
            dt: 3.0e-4,
        });

        fn mock_sph_step(
            mut atoms: ResMut<Atom>,
            reg: Res<AtomDataRegistry>,
            bed: Res<MockSpringBed>,
            mut plate: ResMut<SphPlateForce>,
        ) {
            let sph = reg.expect::<SphAtom>("SphAtom");
            // Advance driven footpad particle 2 by its prescribed boundary_vel
            atoms.pos[2][2] += sph.boundary_vel[2][2] * bed.dt;
            let z = atoms.pos[2][2];
            plate.force = [0.0, 0.0, if z < 0.0 { -bed.k * z } else { 0.0 }];
            plate.z = z;
            plate.n = 1;
        }
        sph.add_update_system(mock_sph_step, ParticleSimScheduleSet::Force);

        let mut parent = App::new();
        parent.add_subapp("sph", sph);
        parent.prepare();
        {
            let cell = parent.get_mut_resource(TypeId::of::<SubApps>()).unwrap();
            let mut gd = cell.borrow_mut();
            let subs = gd.downcast_mut::<SubApps>().unwrap();
            subs.prepare("sph");
        }
        parent
    }

    #[test]
    fn set_footpad_velocity_and_read_footpad_force_on_sph_subapp() {
        let mut parent = build_mock_sph_parent(10_000.0);
        let z_cutoff = -0.34;

        // Read initial SphPlateForce
        let pf0 = read_footpad_force(&parent);
        assert_eq!(pf0.force, [0.0, 0.0, 42.5]);
        assert_eq!(pf0.n, 1);

        // Non-zero velocity updates only particle 2 (footpad), not floor (0) or free (1)
        set_footpad_velocity(&mut parent, -0.75, z_cutoff);
        inspect_subapp_resource(&parent, "sph", |reg: &AtomDataRegistry| {
            let sph = reg.expect::<SphAtom>("SphAtom");
            assert_eq!(sph.boundary_vel[0], [0.0, 0.0, 0.0]);
            assert_eq!(sph.boundary_vel[1], [0.0, 0.0, 0.0]);
            assert_eq!(sph.boundary_vel[2], [0.0, 0.0, -0.75]);
        });

        // Zero velocity applies FOOTPAD_REST_SENTINEL_VZ so SphPlateForce stays active
        set_footpad_velocity(&mut parent, 0.0, z_cutoff);
        inspect_subapp_resource(&parent, "sph", |reg: &AtomDataRegistry| {
            let sph = reg.expect::<SphAtom>("SphAtom");
            assert_eq!(sph.boundary_vel[0], [0.0, 0.0, 0.0]);
            assert_eq!(sph.boundary_vel[2], [0.0, 0.0, FOOTPAD_REST_SENTINEL_VZ]);
        });
    }

    #[test]
    fn lander_footpad_plugin_registers_resources_and_two_way_steps() {
        let mut parent = build_mock_sph_parent(20_000.0);
        // Place footpad at bed surface z = 0.0
        {
            let cell = parent.get_mut_resource(TypeId::of::<SubApps>()).unwrap();
            let mut gd = cell.borrow_mut();
            let subs = gd.downcast_mut::<SubApps>().unwrap();
            let sph_sub = subs.find("sph").unwrap();
            let mut atom_c = sph_sub
                .resource_cell(TypeId::of::<Atom>())
                .unwrap()
                .borrow_mut();
            atom_c.downcast_mut::<Atom>().unwrap().pos[2][2] = 0.0;
        }

        let shared = Arc::new(Mutex::new(SharedLanderState::new(
            0.0, 0.0, 0.0, -0.45, false, 0.28, 0.22,
        )));
        let cfg = VerticalLanderConfig::new(35.0, 3.73, 400.0, -0.288, -0.34);
        parent.add_plugins(LanderFootpadPlugin::new(Arc::clone(&shared), cfg));

        // Verify resources registered
        {
            let handle = parent
                .get_resource_ref::<LanderFootpadHandle>()
                .expect("LanderFootpadHandle registered");
            handle.set_kinematics(0.0, -0.45, false);
            assert_eq!(handle.snapshot().vz, -0.45);
            let reg_cfg = *parent
                .get_resource_ref::<VerticalLanderConfig>()
                .expect("VerticalLanderConfig registered");
            assert_eq!(reg_cfg, cfg);
        }

        // Run two-way stepping and confirm bed reaction brakes downward motion
        let mut z_pad = 0.0;
        let mut vz = -0.45;
        let pf = advance_sph_two_way_footpads(&mut parent, &cfg, &mut z_pad, &mut vz, 3.0e-4, 400);
        assert!(pf.force[2] > 0.0, "expected positive bed reaction force");
        assert!(
            vz > -0.45,
            "expected bed reaction to brake downward velocity, got vz={vz}"
        );
        assert!(z_pad < 0.0, "expected footpad penetration below z=0");
    }

    fn make_test_lander_2dof() -> RigidLander2Dof {
        RigidLander2Dof {
            x_cm: 0.0,
            z_cm: 0.46,
            vx: 0.0,
            vz: 0.0,
            theta: 0.0,
            omega_y: 0.0,
            mass: 35.0,
            i_yy: 1.2,
            gravity: 3.73,
            c_strut_z: 300.0,
            c_strut_theta: 3.0,
            contact_force_threshold: DEFAULT_CONTACT_FORCE_THRESHOLD,
            h_cm_above_pad: 0.46,
            r_pad: 0.22,
            z_pad_floor: -0.328,
            z_floor_cutoff: -0.38,
            x_cm_max: 0.25,
            theta_max: 0.785,
        }
    }

    #[test]
    fn footpad_telemetry_sample_quadrants_and_pitch_torque() {
        let mut sph = App::new();
        let mut atoms = Atom::new();
        unsafe {
            // 0: static floor boundary (must be ignored by z_floor_cutoff)
            atoms.push_test_atom(1, [-0.22, 0.0, -0.40], 0.01, 1.0);
            // 1: free particle (must be ignored because is_boundary == 0)
            atoms.push_test_atom(2, [0.22, 0.0, -0.05], 0.01, 1.0);
            // 2: -x pad (idx 0)
            atoms.push_test_atom(3, [-0.22, 0.0, 0.02], 0.01, 1.0);
            // 3: +x pad (idx 1)
            atoms.push_test_atom(4, [0.22, 0.0, 0.04], 0.01, 1.0);
            // 4: -y pad (idx 2)
            atoms.push_test_atom(5, [0.0, -0.22, 0.01], 0.01, 1.0);
            // 5: +y pad (idx 3)
            atoms.push_test_atom(6, [0.0, 0.22, 0.03], 0.01, 1.0);
            atoms.set_layout_unchecked(6, 0, 6);
        }
        atoms.force[0] = [0.0, 0.0, 999.0];
        atoms.force[1] = [0.0, 0.0, 888.0];
        atoms.force[2] = [10.0, 0.0, 60.0]; // rx=-0.22, rz=-0.44 => tau = (-0.44)*10 - (-0.22)*60 = 8.8
        atoms.force[3] = [-4.0, 0.0, 20.0]; // rx=+0.22, rz=-0.42 => tau = (-0.42)*(-4) - (0.22)*20 = -2.72
        atoms.force[4] = [0.0, 2.0, 30.0]; // rx=0, rz=-0.45 => tau = 0
        atoms.force[5] = [0.0, -2.0, 40.0]; // rx=0, rz=-0.43 => tau = 0

        sph.add_resource(atoms);
        sph.add_resource(AtomDataRegistry::new());
        soil_core::register_atom_data_in_app(&mut sph, SphAtom::new());
        {
            let reg = sph.get_resource_ref::<AtomDataRegistry>().unwrap();
            let mut sph_data = reg.expect_mut::<SphAtom>("SphAtom");
            sph_data.is_boundary[0] = 1.0;
            sph_data.is_boundary[1] = 0.0;
            sph_data.is_boundary[2] = 1.0;
            sph_data.is_boundary[3] = 1.0;
            sph_data.is_boundary[4] = 1.0;
            sph_data.is_boundary[5] = 1.0;
        }
        sph.add_resource(FootpadTelemetry::new(0.0, 0.46, -0.38));
        sph.add_update_system(sample_footpad_forces, ParticleSimScheduleSet::PostForce);
        sph.prepare();
        sph.run();

        let tel = *sph.get_resource_ref::<FootpadTelemetry>().unwrap();
        assert_eq!(tel.pad_n, [1, 1, 1, 1]);
        assert_eq!(tel.pad_force[0], [10.0, 0.0, 60.0]);
        assert_eq!(tel.pad_force[1], [-4.0, 0.0, 20.0]);
        assert_eq!(tel.pad_force[2], [0.0, 2.0, 30.0]);
        assert_eq!(tel.pad_force[3], [0.0, -2.0, 40.0]);
        assert_eq!(tel.total_force, [6.0, 0.0, 150.0]);
        assert!((tel.pad_z_mean[0] - 0.02).abs() < 1e-15);
        assert!((tel.pad_z_min[3] - 0.03).abs() < 1e-15);
        let expected_tau = (-0.44 * 10.0 - (-0.22) * 60.0) + (-0.42 * (-4.0) - 0.22 * 20.0);
        assert!(
            (tel.torque_y - expected_tau).abs() < 1e-12,
            "expected torque_y={expected_tau}, got {}",
            tel.torque_y
        );
    }

    #[test]
    fn rigid_lander_2dof_kinematics_damping_and_clamps() {
        let mut lander = make_test_lander_2dof();
        assert!((lander.z_pad_center() - 0.0).abs() < 1e-15);
        assert!((lander.z_pad_left() - 0.0).abs() < 1e-15);
        assert!((lander.z_pad_right() - 0.0).abs() < 1e-15);
        assert!((lander.x_pad_left() + 0.22).abs() < 1e-15);
        assert!((lander.x_pad_right() - 0.22).abs() < 1e-15);

        // Positive theta pitches +x (right) pad DOWN and -x (left) pad UP
        lander.theta = 0.1;
        assert!(lander.z_pad_left() > lander.z_pad_center());
        assert!(lander.z_pad_right() < lander.z_pad_center());

        // Asymmetric bed force (stronger on +x pad) produces negative torque_y -> pitches -x down
        let mut lander2 = make_test_lander_2dof();
        let mut tel = FootpadTelemetry::new(0.0, 0.46, -0.38);
        tel.pad_force[0] = [0.0, 0.0, 10.0];
        tel.pad_force[1] = [0.0, 0.0, 90.0];
        tel.total_force = [0.0, 0.0, 100.0];
        // tau_y = -(-0.22)*10 - (0.22)*90 = -17.6 N*m
        tel.torque_y = -17.6;
        lander2.integrate_step(&tel, 1.0e-3);
        assert!(lander2.omega_y < 0.0);
        assert!(lander2.theta < 0.0);

        // Lateral travel clamp at x_cm_max
        lander2.x_cm = 0.25;
        lander2.vx = 0.1;
        tel.total_force[0] = 50.0;
        lander2.integrate_step(&tel, 1.0e-3);
        assert_eq!(lander2.vx, 0.0);
        assert_eq!(lander2.x_cm, 0.25);

        // Pitch clamp at theta_max
        lander2.theta = 0.80;
        lander2.omega_y = 0.5;
        tel.torque_y = 20.0;
        lander2.integrate_step(&tel, 1.0e-3);
        assert_eq!(lander2.omega_y, 0.0);
        assert_eq!(lander2.theta, 0.80);

        // Floor penetration clamp
        lander2.theta = 0.0;
        lander2.z_cm = lander2.z_pad_floor + lander2.h_cm_above_pad;
        lander2.vz = -0.5;
        tel.total_force = [0.0, 0.0, 0.0];
        lander2.integrate_step(&tel, 1.0e-3);
        assert_eq!(lander2.vz, 0.0);
    }

    /// Build a mock coupled parent App with a 2-pad (-x, +x) SPH sub-App,
    /// `FootpadTelemetry` + `sample_footpad_forces`, and asymmetric spring bed
    /// stiffnesses (`k_left` under -x pad, `k_right` under +x pad).
    fn build_mock_2dof_parent(k_left: f64, k_right: f64) -> App {
        let mut sph = App::new();
        let mut atoms = Atom::new();
        unsafe {
            // 0: static floor boundary
            atoms.push_test_atom(10, [0.0, 0.0, -0.40], 0.01, 1.0);
            // 1: free particle under -x pad (consolidated)
            atoms.push_test_atom(11, [-0.22, 0.0, -0.05], 0.01, 1.0);
            // 2: free particle under +x pad (dilated collisional)
            atoms.push_test_atom(12, [0.22, 0.0, -0.05], 0.01, 1.0);
            // 3: free particle outside y=0 slice (must be excluded by probe)
            atoms.push_test_atom(13, [-0.22, 0.20, -0.05], 0.01, 1.0);
            // 4: driven -x footpad particle
            atoms.push_test_atom(14, [-0.22, 0.0, 0.0], 0.01, 1.0);
            // 5: driven +x footpad particle
            atoms.push_test_atom(15, [0.22, 0.0, 0.0], 0.01, 1.0);
            atoms.set_layout_unchecked(6, 0, 6);
        }

        sph.add_resource(atoms);
        sph.add_resource(AtomDataRegistry::new());
        soil_core::register_atom_data_in_app(&mut sph, SphAtom::new());
        {
            let reg = sph.get_resource_ref::<AtomDataRegistry>().unwrap();
            let mut sph_data = reg.expect_mut::<SphAtom>("SphAtom");
            sph_data.is_boundary[0] = 1.0;
            sph_data.is_boundary[1] = 0.0;
            sph_data.is_boundary[2] = 0.0;
            sph_data.is_boundary[3] = 0.0;
            sph_data.is_boundary[4] = 1.0;
            sph_data.is_boundary[5] = 1.0;

            sph_data.density[1] = 1620.0; // >= rho_c (1590) -> contact branch
            sph_data.temperature[1] = 1e-5;
            sph_data.pressure[1] = 1200.0;

            sph_data.density[2] = 1350.0; // < rho_c -> collisional branch
            sph_data.temperature[2] = 0.04;
            sph_data.pressure[2] = 180.0;

            sph_data.density[3] = 500.0; // off-slice outlier
            sph_data.temperature[3] = 9.0;
            sph_data.pressure[3] = 9999.0;
        }
        sph.add_resource(FootpadTelemetry::new(0.0, 0.46, -0.38));

        #[derive(Clone, Copy)]
        struct AsymBed {
            k_left: f64,
            k_right: f64,
            dt: f64,
        }
        sph.add_resource(AsymBed {
            k_left,
            k_right,
            dt: 3.0e-4,
        });

        fn mock_2dof_step(
            mut atoms: ResMut<Atom>,
            reg: Res<AtomDataRegistry>,
            bed: Res<AsymBed>,
        ) {
            let sph = reg.expect::<SphAtom>("SphAtom");
            for (idx, k) in [(4usize, bed.k_left), (5usize, bed.k_right)] {
                let v = sph.boundary_vel[idx];
                atoms.pos[idx][0] += v[0] * bed.dt;
                atoms.pos[idx][2] += v[2] * bed.dt;
                let z = atoms.pos[idx][2];
                atoms.force[idx] = [0.0, 0.0, if z < 0.0 { -k * z } else { 0.0 }];
            }
        }
        sph.add_update_system(mock_2dof_step, ParticleSimScheduleSet::Force);
        sph.add_update_system(sample_footpad_forces, ParticleSimScheduleSet::PostForce);

        let mut parent = App::new();
        parent.add_subapp("sph", sph);
        parent.prepare();
        {
            let cell = parent.get_mut_resource(TypeId::of::<SubApps>()).unwrap();
            let mut gd = cell.borrow_mut();
            let subs = gd.downcast_mut::<SubApps>().unwrap();
            subs.prepare("sph");
        }
        parent
    }

    #[test]
    fn set_footpad_rigid_velocity_and_two_way_2dof_asymmetric_tilt() {
        let mut parent = build_mock_2dof_parent(4_000.0, 20_000.0);
        let mut lander = make_test_lander_2dof();
        lander.vx = 0.2;
        lander.vz = -0.5;
        lander.omega_y = 1.0;

        // Verify exact rigid-body velocity v_i = (vx, 0, vz) + (0, omega_y, 0) × (r - r_cm)
        set_footpad_rigid_velocity(&mut parent, &lander);
        inspect_subapp_resource(&parent, "sph", |reg: &AtomDataRegistry| {
            let sph = reg.expect::<SphAtom>("SphAtom");
            // Floor (0) and free particles (1..3) untouched
            assert_eq!(sph.boundary_vel[0], [0.0, 0.0, 0.0]);
            assert_eq!(sph.boundary_vel[1], [0.0, 0.0, 0.0]);
            // Pad 4 at (-0.22, 0, 0): rx=-0.22, rz=-0.46
            assert!((sph.boundary_vel[4][0] - (0.2 + 1.0 * (-0.46))).abs() < 1e-15);
            assert!((sph.boundary_vel[4][2] - (-0.5 - 1.0 * (-0.22))).abs() < 1e-15);
            // Pad 5 at (+0.22, 0, 0): rx=+0.22, rz=-0.46
            assert!((sph.boundary_vel[5][0] - (0.2 + 1.0 * (-0.46))).abs() < 1e-15);
            assert!((sph.boundary_vel[5][2] - (-0.5 - 1.0 * 0.22)).abs() < 1e-15);
        });

        // Verify rest sentinel when vx = vz = omega_y = 0
        lander.vx = 0.0;
        lander.vz = 0.0;
        lander.omega_y = 0.0;
        set_footpad_rigid_velocity(&mut parent, &lander);
        inspect_subapp_resource(&parent, "sph", |reg: &AtomDataRegistry| {
            let sph = reg.expect::<SphAtom>("SphAtom");
            assert_eq!(sph.boundary_vel[4], [0.0, 0.0, FOOTPAD_REST_SENTINEL_VZ]);
            assert_eq!(sph.boundary_vel[5], [0.0, 0.0, FOOTPAD_REST_SENTINEL_VZ]);
        });

        // Two-way 2-DOF touchdown onto softer -x bed (k_left=4000 < k_right=20000):
        // -x pad should sink deeper than +x pad, producing negative pitch angle theta < 0
        lander.vz = -0.5;
        let tel = advance_sph_two_way_2dof(&mut parent, &mut lander, 3.0e-4, 250);
        assert!(tel.total_force[2] > 0.0, "expected positive bed reaction");
        assert!(
            lander.theta < -1e-3,
            "expected negative pitch tilt toward softer -x bed, got theta={}",
            lander.theta
        );
        assert!(
            lander.z_pad_left() < lander.z_pad_right(),
            "expected -x pad deeper than +x pad"
        );
    }

    #[test]
    fn initial_bed_positions_and_measure_under_pad_states_soa() {
        let parent = build_mock_2dof_parent(10_000.0, 10_000.0);
        let init_pos = InitialBedPositions::capture(&parent);
        assert_eq!(init_pos.len(), 3);
        assert!(init_pos.get(10).is_none()); // floor boundary excluded
        assert!(init_pos.get(14).is_none()); // footpad boundary excluded
        assert_eq!(init_pos.get(11), Some([-0.22, 0.0, -0.05]));
        assert_eq!(init_pos.get(12), Some([0.22, 0.0, -0.05]));

        // Displace free particles 1 and 2 downward/laterally
        {
            let subs = parent.get_resource_ref::<SubApps>().unwrap();
            let sph_sub = subs.find("sph").unwrap();
            let mut atom_c = sph_sub
                .resource_cell(TypeId::of::<Atom>())
                .unwrap()
                .borrow_mut();
            let atoms = atom_c.downcast_mut::<Atom>().unwrap();
            atoms.pos[1] = [-0.22, 0.0, -0.08]; // dz = -0.03, mag = 0.03
            atoms.pos[2] = [0.25, 0.0, -0.09]; // dx = 0.03, dz = -0.04, mag = 0.05
        }

        let lander = make_test_lander_2dof();
        let probe_cfg = PadBedProbeConfig {
            y_slice_half: 0.054,
            half_x: 0.096,
            depth_probe: 0.16,
            z_above_pad: 0.03,
            z_bed_top: 0.0,
            z_bed_floor: -0.40,
            rho_c: 1590.0,
            collisional_temp_threshold: 1.0e-8,
        };
        let (pad_l, pad_r) = measure_under_pad_states(&parent, &lander, &probe_cfg, &init_pos);

        // Left pad sees only particle 1 (particle 3 is at y=0.20 > 0.054)
        assert_eq!(pad_l.n_particles, 1);
        assert!((pad_l.mean_rho_ratio - 1620.0 / 1590.0).abs() < 1e-12);
        assert_eq!(pad_l.contact_frac, 1.0);
        assert_eq!(pad_l.collisional_frac, 0.0);
        assert!((pad_l.mean_pressure - 1200.0).abs() < 1e-12);
        assert!((pad_l.mean_disp_z + 0.03).abs() < 1e-12);
        assert!((pad_l.max_disp_mag - 0.03).abs() < 1e-12);

        // Right pad sees only particle 2 (dilated collisional)
        assert_eq!(pad_r.n_particles, 1);
        assert!((pad_r.mean_rho_ratio - 1350.0 / 1590.0).abs() < 1e-12);
        assert_eq!(pad_r.contact_frac, 0.0);
        assert_eq!(pad_r.collisional_frac, 1.0);
        assert!((pad_r.mean_temp - 0.04).abs() < 1e-12);
        assert!((pad_r.max_temp - 0.04).abs() < 1e-12);
        assert!((pad_r.mean_pressure - 180.0).abs() < 1e-12);
        assert!((pad_r.mean_disp_z + 0.04).abs() < 1e-12);
        assert!((pad_r.max_disp_mag - 0.05).abs() < 1e-12);
    }
}
