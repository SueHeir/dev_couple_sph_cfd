//! Reusable rocket-lander / rigid-footpad coupling plugin for granular-SPH ↔ CFD
//! plume–surface interaction (`sph_cfd::lander`).
//!
//! Provides the parent-side coupling primitives shared by 3-D lander touchdown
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
//! - [`LanderFootpadPlugin`] — GRASS [`Plugin`] registering
//!   [`LanderFootpadHandle`] and [`VerticalLanderConfig`] on the parent `App`.
//!
//! ## GPU-Aware Design
//!
//! [`set_footpad_velocity_in`] iterates linearly over flat SoA `Atom` / `SphAtom`
//! arrays with zero heap allocations and disjoint per-particle writes (no atomics).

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
}
