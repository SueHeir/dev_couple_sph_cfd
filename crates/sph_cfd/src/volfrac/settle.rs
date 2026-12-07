//! Reusable hydrostatic damped-settling helper for granular SPH beds
//! (`sph_cfd::volfrac::settle`).
//!
//! Granular SPH beds initialized on a regular lattice under gravity exhibit
//! elastic/acoustic ringing when released immediately. A two-phase settling
//! protocol brings the bed to clean hydrostatic equilibrium before coupled CFD
//! flow begins:
//!
//! 1. **Damped equilibration (`damped_steps` ticks):** advances the SPH sub-App
//!    without advancing CFD and multiplies local particle velocities by
//!    `damp ∈ [0.0, 1.0]` after each tick.
//! 2. **Undamped verification (`verify_steps` ticks):** advances the SPH sub-App
//!    without artificial damping so that no artificial damping remains active
//!    once flow starts and residual equilibrium can be inspected via
//!    [`HydrostaticSettleStats`].
//!
//! Setting `damped_steps = 0` (via [`HydrostaticSettleConfig::undamped`])
//! recovers pure undamped settling bit-for-bit identically to
//! [`super::settle_sph_subapp`].
//!
//! ## GPU-Ready SoA Design
//!
//! All velocity-damping and equilibrium-diagnostic hot loops are allocation-free
//! and atomic-free (pure `i`-centric elementwise operations where each index `i`
//! writes only its own slot). Flat Structure-of-Arrays (SoA) column helpers
//! ([`damp_velocities_soa`]) are provided alongside the `Atom::vel` (`[[f64; 3]]`)
//! kernel ([`damp_velocities_vec3`]) for a future device-resident path.

use std::any::TypeId;

use grass_app::prelude::*;
use grass_multi::SubApps;
use sph_core::prelude::{Atom, AtomDataRegistry, SphAtom};

/// Configuration for two-phase hydrostatic SPH bed settling.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct HydrostaticSettleConfig {
    /// Number of SPH ticks during which local particle velocities are scaled by
    /// `damp` after each tick.
    pub damped_steps: usize,
    /// Number of undamped SPH verification ticks after the damped phase.
    pub verify_steps: usize,
    /// Per-tick multiplicative velocity damping factor in `[0.0, 1.0]` applied
    /// during the damped phase (e.g., `0.985`).
    pub damp: f64,
    /// Name of the SPH sub-App inside [`SubApps`] (default `"sph"`).
    pub subapp_name: &'static str,
}

impl HydrostaticSettleConfig {
    /// Construct a two-phase damped + undamped hydrostatic settling config
    /// targeting the default `"sph"` sub-App.
    pub const fn new(damped_steps: usize, verify_steps: usize, damp: f64) -> Self {
        Self {
            damped_steps,
            verify_steps,
            damp,
            subapp_name: "sph",
        }
    }

    /// Construct a pure undamped settling config (`damped_steps = 0`,
    /// `verify_steps = steps`, `damp = 1.0`) targeting the default `"sph"`
    /// sub-App. Bit-for-bit equivalent to [`super::settle_sph_subapp`].
    pub const fn undamped(steps: usize) -> Self {
        Self {
            damped_steps: 0,
            verify_steps: steps,
            damp: 1.0,
            subapp_name: "sph",
        }
    }

    /// Override the target sub-App name inside [`SubApps`].
    pub const fn with_subapp(mut self, subapp_name: &'static str) -> Self {
        self.subapp_name = subapp_name;
        self
    }

    /// Validate that `damp` is finite and lies in `[0.0, 1.0]`.
    #[inline]
    pub fn validate(&self) {
        assert!(
            self.damp.is_finite() && (0.0..=1.0).contains(&self.damp),
            "HydrostaticSettleConfig::damp must be finite and in [0.0, 1.0], got {}",
            self.damp
        );
    }
}

impl Default for HydrostaticSettleConfig {
    fn default() -> Self {
        Self::new(600, 150, 0.985)
    }
}

/// Equilibrium diagnostics measured in a single allocation-free pass at the end
/// of hydrostatic bed settling.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct HydrostaticSettleStats {
    /// Number of damped ticks executed.
    pub damped_steps: usize,
    /// Number of undamped verification ticks executed.
    pub verify_steps: usize,
    /// Total number of local atoms (`atoms.nlocal()`).
    pub n_local: usize,
    /// Number of free (non-boundary) granular particles (`is_boundary <= 0.5`),
    /// or `n_local` if `SphAtom` is not registered.
    pub n_free: usize,
    /// Maximum free-particle speed `max ||v_i||` \[m/s\] after settling.
    pub max_speed: f64,
    /// Root-mean-square free-particle speed `sqrt(mean ||v_i||^2)` \[m/s\].
    pub rms_speed: f64,
    /// Mean SPH contact pressure of free particles \[Pa\] (`0.0` if `SphAtom`
    /// is absent or `n_free == 0`).
    pub mean_pressure: f64,
    /// Mean vertical coordinate `z` of free particles \[m\] (`0.0` if
    /// `n_free == 0`).
    pub mean_z: f64,
}

/// Allocation-free, atomic-free SoA velocity damping kernel for flat
/// `(vx, vy, vz)` particle columns (future GPU / CubeCL path).
///
/// Multiplies each element `i` in `0..vx.len()` by `damp`.
///
/// # Panics
///
/// Panics if the three slices have different lengths or if `damp` is not finite
/// and in `[0.0, 1.0]`.
#[inline]
pub fn damp_velocities_soa(vx: &mut [f64], vy: &mut [f64], vz: &mut [f64], damp: f64) {
    assert_eq!(
        vx.len(),
        vy.len(),
        "damp_velocities_soa: vx.len() ({}) != vy.len() ({})",
        vx.len(),
        vy.len()
    );
    assert_eq!(
        vx.len(),
        vz.len(),
        "damp_velocities_soa: vx.len() ({}) != vz.len() ({})",
        vx.len(),
        vz.len()
    );
    assert!(
        damp.is_finite() && (0.0..=1.0).contains(&damp),
        "damp_velocities_soa: damp must be finite and in [0.0, 1.0], got {damp}"
    );
    let n = vx.len();
    for i in 0..n {
        vx[i] *= damp;
        vy[i] *= damp;
        vz[i] *= damp;
    }
}

/// Allocation-free, atomic-free elementwise velocity damping kernel over
/// `soil_core::Atom::vel[..nlocal]`.
///
/// Branchless over `0..vel.len()`: frozen/boundary particles already carry zero
/// velocity (`0.0 * damp == 0.0`), matching the exact FP operation order of a
/// future device kernel.
///
/// # Panics
///
/// Panics if `damp` is not finite and in `[0.0, 1.0]`.
#[inline]
pub fn damp_velocities_vec3(vel: &mut [[f64; 3]], damp: f64) {
    assert!(
        damp.is_finite() && (0.0..=1.0).contains(&damp),
        "damp_velocities_vec3: damp must be finite and in [0.0, 1.0], got {damp}"
    );
    for v in vel.iter_mut() {
        v[0] *= damp;
        v[1] *= damp;
        v[2] *= damp;
    }
}

/// Measure settled-bed equilibrium statistics in a single allocation-free pass
/// over `Atom` (and optional `SphAtom`) columns.
fn measure_sph_stats(
    atoms: &Atom,
    sph_opt: Option<&SphAtom>,
    damped_steps: usize,
    verify_steps: usize,
) -> HydrostaticSettleStats {
    let n_local = atoms.nlocal() as usize;
    let mut stats = HydrostaticSettleStats {
        damped_steps,
        verify_steps,
        n_local,
        ..Default::default()
    };

    let mut n_free = 0usize;
    let mut max_v2 = 0.0_f64;
    let mut sum_v2 = 0.0_f64;
    let mut sum_p = 0.0_f64;
    let mut sum_z = 0.0_f64;

    if let Some(sph) = sph_opt {
        for i in 0..n_local {
            if sph.is_boundary[i] > 0.5 {
                continue;
            }
            let v = atoms.vel[i];
            let v2 = v[0] * v[0] + v[1] * v[1] + v[2] * v[2];
            if v2 > max_v2 {
                max_v2 = v2;
            }
            sum_v2 += v2;
            sum_p += sph.pressure[i];
            sum_z += atoms.pos[i][2];
            n_free += 1;
        }
    } else {
        for i in 0..n_local {
            let v = atoms.vel[i];
            let v2 = v[0] * v[0] + v[1] * v[1] + v[2] * v[2];
            if v2 > max_v2 {
                max_v2 = v2;
            }
            sum_v2 += v2;
            sum_z += atoms.pos[i][2];
            n_free += 1;
        }
    }

    stats.n_free = n_free;
    if n_free > 0 {
        let inv_n = 1.0 / (n_free as f64);
        stats.max_speed = max_v2.sqrt();
        stats.rms_speed = (sum_v2 * inv_n).sqrt();
        stats.mean_pressure = sum_p * inv_n;
        stats.mean_z = sum_z * inv_n;
    }
    stats
}

/// Allocation-free, atomic-free velocity damping on `soil_core::Atom::vel`
/// over the `0..atoms.nlocal()` local atoms.
#[inline]
fn damp_atom_velocities(atoms: &mut Atom, damp: f64) {
    let n = atoms.nlocal() as usize;
    for v in atoms.vel.iter_mut().take(n) {
        v[0] *= damp;
        v[1] *= damp;
        v[2] *= damp;
    }
}

/// Settle the `"sph"` sub-App inside a coupled parent `App` under gravity to
/// hydrostatic equilibrium: `damped_steps` ticks with per-tick velocity damping
/// `damp`, followed by `verify_steps` undamped verification ticks.
///
/// CFD is not advanced during settling. Returns [`HydrostaticSettleStats`]
/// measured at the end of the verification phase.
///
/// # Panics
///
/// Panics if `damp` is not finite and in `[0.0, 1.0]`, or if `parent` has no
/// `SubApps` / `"sph"` sub-App / `Atom` resource (when `damped_steps > 0`).
pub fn settle_sph_bed_hydrostatic(
    parent: &mut App,
    damped_steps: usize,
    verify_steps: usize,
    damp: f64,
) -> HydrostaticSettleStats {
    settle_sph_bed_hydrostatic_with_config(
        parent,
        HydrostaticSettleConfig::new(damped_steps, verify_steps, damp),
    )
}

/// Config-driven entry point for two-phase hydrostatic SPH bed settling inside
/// a coupled parent `App`.
///
/// See [`HydrostaticSettleConfig`] for damped vs. pure-undamped usage.
pub fn settle_sph_bed_hydrostatic_with_config(
    parent: &mut App,
    config: HydrostaticSettleConfig,
) -> HydrostaticSettleStats {
    config.validate();
    let cell = parent
        .get_mut_resource(TypeId::of::<SubApps>())
        .expect("parent App missing SubApps resource");
    let mut gd = cell.borrow_mut();
    let subs = gd
        .downcast_mut::<SubApps>()
        .expect("SubApps downcast failed");

    for _ in 0..config.damped_steps {
        subs.tick(config.subapp_name);
        let sph_sub = subs
            .find(config.subapp_name)
            .unwrap_or_else(|| panic!("sub-App '{}' not found in SubApps", config.subapp_name));
        let mut atom_c = sph_sub
            .resource_cell(TypeId::of::<Atom>())
            .expect("SPH sub-App missing Atom resource")
            .borrow_mut();
        let atoms = atom_c.downcast_mut::<Atom>().expect("Atom downcast failed");
        damp_atom_velocities(atoms, config.damp);
    }

    // Undamped verification phase: no artificial damping is active once flow starts.
    for _ in 0..config.verify_steps {
        subs.tick(config.subapp_name);
    }

    let sph_sub = subs
        .find(config.subapp_name)
        .unwrap_or_else(|| panic!("sub-App '{}' not found in SubApps", config.subapp_name));
    let Some(atom_cell) = sph_sub.resource_cell(TypeId::of::<Atom>()) else {
        return HydrostaticSettleStats {
            damped_steps: config.damped_steps,
            verify_steps: config.verify_steps,
            ..Default::default()
        };
    };
    let atom_b = atom_cell.borrow();
    let atoms = atom_b.downcast_ref::<Atom>().expect("Atom resource");
    let reg_b = sph_sub
        .resource_cell(TypeId::of::<AtomDataRegistry>())
        .map(|c| c.borrow());
    let sph_opt = reg_b
        .as_ref()
        .and_then(|r| r.downcast_ref::<AtomDataRegistry>())
        .and_then(|reg| reg.get::<SphAtom>());
    measure_sph_stats(atoms, sph_opt.as_deref(), config.damped_steps, config.verify_steps)
}

/// Settle a standalone SPH `App` (not wrapped in `SubApps`) using the same
/// two-phase damped equilibration + undamped verification protocol.
pub fn settle_sph_app_hydrostatic(
    sph_app: &mut App,
    config: HydrostaticSettleConfig,
) -> HydrostaticSettleStats {
    config.validate();

    for _ in 0..config.damped_steps {
        sph_app.run();
        let mut atom_c = sph_app
            .resource_cell(TypeId::of::<Atom>())
            .expect("SPH App missing Atom resource")
            .borrow_mut();
        let atoms = atom_c.downcast_mut::<Atom>().expect("Atom downcast failed");
        damp_atom_velocities(atoms, config.damp);
    }

    for _ in 0..config.verify_steps {
        sph_app.run();
    }

    let Some(atom_cell) = sph_app.resource_cell(TypeId::of::<Atom>()) else {
        return HydrostaticSettleStats {
            damped_steps: config.damped_steps,
            verify_steps: config.verify_steps,
            ..Default::default()
        };
    };
    let atom_b = atom_cell.borrow();
    let atoms = atom_b.downcast_ref::<Atom>().expect("Atom resource");
    let reg_b = sph_app
        .resource_cell(TypeId::of::<AtomDataRegistry>())
        .map(|c| c.borrow());
    let sph_opt = reg_b
        .as_ref()
        .and_then(|r| r.downcast_ref::<AtomDataRegistry>())
        .and_then(|reg| reg.get::<SphAtom>());
    measure_sph_stats(atoms, sph_opt.as_deref(), config.damped_steps, config.verify_steps)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::volfrac::settle_sph_subapp;
    use grass_multi::MultiAppExt;
    use grass_scheduler::ResMut;
    use sph_core::prelude::*;

    /// Simple harmonic oscillator system on `Atom` (`a_z = -omega^2 * z`) using
    /// symplectic Euler so undamped motion rings forever while damped settling
    /// exponentially removes kinetic energy.
    #[derive(Clone, Copy)]
    struct OscillatorParams {
        omega2: f64,
        dt: f64,
        ticks: usize,
    }

    fn oscillator_step_system(mut atoms: ResMut<Atom>, mut params: ResMut<OscillatorParams>) {
        let n = atoms.nlocal() as usize;
        let omega2 = params.omega2;
        let dt = params.dt;
        for i in 0..n {
            let z = atoms.pos[i][2];
            atoms.vel[i][2] -= omega2 * z * dt;
            atoms.pos[i][2] += atoms.vel[i][2] * dt;
        }
        params.ticks += 1;
    }

    fn build_oscillator_sph_app(z0: f64, vz0: f64) -> App {
        let mut app = App::new();
        let mut atoms = Atom::new();
        // SAFETY: test-only Atom with no registered AtomDataRegistry columns,
        // and layout matches the 2 pushed local atoms.
        unsafe {
            atoms.push_test_atom(1, [0.0, 0.0, z0], 0.001, 1.0);
            atoms.push_test_atom(2, [0.01, 0.0, -z0], 0.001, 1.0);
            atoms.set_layout_unchecked(2, 0, 2);
        }
        atoms.vel[0] = [0.25, -0.15, vz0];
        atoms.vel[1] = [-0.20, 0.10, -vz0];
        app.add_resource(atoms);
        app.add_resource(OscillatorParams {
            omega2: 400.0,
            dt: 0.005,
            ticks: 0,
        });
        app.add_update_system(oscillator_step_system, ParticleSimScheduleSet::Force);
        app
    }

    fn wrap_in_parent(sph_app: App) -> App {
        let mut parent = App::new();
        parent.add_subapp("sph", sph_app);
        parent.prepare();
        if let Some(cell) = parent.resource_cell(TypeId::of::<SubApps>()) {
            let mut br = cell.borrow_mut();
            if let Some(subs) = br.downcast_mut::<SubApps>() {
                subs.prepare("sph");
            }
        }
        parent
    }

    #[test]
    fn damp_velocities_soa_and_vec3_match_exact_decay() {
        let mut vx = [1.5, -2.0, 0.0, 3.25];
        let mut vy = [-0.5, 4.0, 0.0, -1.75];
        let mut vz = [0.25, -0.75, 0.0, 2.5];
        let mut vec3 = [
            [vx[0], vy[0], vz[0]],
            [vx[1], vy[1], vz[1]],
            [vx[2], vy[2], vz[2]],
            [vx[3], vy[3], vz[3]],
        ];

        let damp = 0.985;
        let steps = 40;
        for _ in 0..steps {
            damp_velocities_soa(&mut vx, &mut vy, &mut vz, damp);
            damp_velocities_vec3(&mut vec3, damp);
        }

        // Bit-for-bit identical between SoA and vec3 paths.
        for i in 0..vec3.len() {
            assert_eq!(vx[i].to_bits(), vec3[i][0].to_bits());
            assert_eq!(vy[i].to_bits(), vec3[i][1].to_bits());
            assert_eq!(vz[i].to_bits(), vec3[i][2].to_bits());
        }

        // Matches analytic damp^steps decay to machine precision.
        let factor = damp.powi(steps as i32);
        assert!((vx[0] - 1.5 * factor).abs() < 1e-13);
        assert!((vy[1] - 4.0 * factor).abs() < 1e-13);
        assert_eq!(vx[2], 0.0);
        assert_eq!(vy[2], 0.0);
        assert_eq!(vz[2], 0.0);

        // Edge cases: damp == 1.0 (identity), damp == 0.0 (zero), empty slices.
        let before = vec3;
        damp_velocities_vec3(&mut vec3, 1.0);
        assert_eq!(vec3, before);
        damp_velocities_vec3(&mut vec3, 0.0);
        assert_eq!(vec3, [[0.0; 3]; 4]);
        damp_velocities_soa(&mut [], &mut [], &mut [], 0.95);
        damp_velocities_vec3(&mut [], 0.95);
    }

    #[test]
    #[should_panic(expected = "must be finite and in [0.0, 1.0]")]
    fn damp_velocities_rejects_amplifying_factor() {
        let mut v = [[1.0, 2.0, 3.0]];
        damp_velocities_vec3(&mut v, 1.05);
    }

    #[test]
    #[should_panic(expected = "must be finite and in [0.0, 1.0]")]
    fn damp_velocities_soa_rejects_nan() {
        let mut vx = [1.0];
        let mut vy = [1.0];
        let mut vz = [1.0];
        damp_velocities_soa(&mut vx, &mut vy, &mut vz, f64::NAN);
    }

    #[test]
    fn settle_sph_bed_hydrostatic_undamped_matches_settle_sph_subapp() {
        let mut p1 = wrap_in_parent(build_oscillator_sph_app(0.05, 0.3));
        let mut p2 = wrap_in_parent(build_oscillator_sph_app(0.05, 0.3));

        let stats =
            settle_sph_bed_hydrostatic_with_config(&mut p1, HydrostaticSettleConfig::undamped(75));
        settle_sph_subapp(&mut p2, 75);

        assert_eq!(stats.damped_steps, 0);
        assert_eq!(stats.verify_steps, 75);
        assert_eq!(stats.n_local, 2);
        assert_eq!(stats.n_free, 2);

        let subs1 = p1.get_resource_ref::<SubApps>().unwrap();
        let subs2 = p2.get_resource_ref::<SubApps>().unwrap();
        let sph1 = subs1.find("sph").unwrap();
        let sph2 = subs2.find("sph").unwrap();
        let a1_c = sph1.resource_cell(TypeId::of::<Atom>()).unwrap().borrow();
        let a2_c = sph2.resource_cell(TypeId::of::<Atom>()).unwrap().borrow();
        let a1 = a1_c.downcast_ref::<Atom>().unwrap();
        let a2 = a2_c.downcast_ref::<Atom>().unwrap();

        for i in 0..2 {
            for k in 0..3 {
                assert_eq!(a1.pos[i][k].to_bits(), a2.pos[i][k].to_bits());
                assert_eq!(a1.vel[i][k].to_bits(), a2.vel[i][k].to_bits());
            }
        }
    }

    #[test]
    fn settle_sph_bed_hydrostatic_damps_oscillation_and_runs_undamped_verify() {
        let mut p_damped = wrap_in_parent(build_oscillator_sph_app(0.05, 0.4));
        let mut p_undamped = wrap_in_parent(build_oscillator_sph_app(0.05, 0.4));

        let s_damped = settle_sph_bed_hydrostatic(&mut p_damped, 250, 50, 0.96);
        let s_undamped =
            settle_sph_bed_hydrostatic_with_config(&mut p_undamped, HydrostaticSettleConfig::undamped(300));

        assert_eq!(s_damped.damped_steps, 250);
        assert_eq!(s_damped.verify_steps, 50);
        assert!(
            s_damped.rms_speed < 0.05 * s_undamped.rms_speed,
            "expected damped settling to strongly attenuate ringing: damped={}, undamped={}",
            s_damped.rms_speed,
            s_undamped.rms_speed
        );
        assert!(s_damped.max_speed < 0.05 * s_undamped.max_speed);

        // Verify total ticks executed == damped_steps + verify_steps.
        let subs = p_damped.get_resource_ref::<SubApps>().unwrap();
        let sph = subs.find("sph").unwrap();
        let p_c = sph
            .resource_cell(TypeId::of::<OscillatorParams>())
            .unwrap()
            .borrow();
        let params = p_c.downcast_ref::<OscillatorParams>().unwrap();
        assert_eq!(params.ticks, 300);

        // Verify standalone App helper produces bit-for-bit identical result.
        let mut standalone = build_oscillator_sph_app(0.05, 0.4);
        standalone.prepare();
        let s_standalone = settle_sph_app_hydrostatic(
            &mut standalone,
            HydrostaticSettleConfig::new(250, 50, 0.96),
        );
        assert_eq!(s_standalone, s_damped);
    }

    #[test]
    fn settle_sph_bed_hydrostatic_equilibrates_real_sph_granular_bed() {
        let make_sph = |tag: &str| {
            let dump_dir = std::env::temp_dir()
                .join(format!("sph_cfd_test_settle_{tag}"))
                .to_string_lossy()
                .into_owned();
            let sp = 0.004;
            let bin = 4.0 * sp;
            let toml = format!(
                "[comm]\nprocessors_x=1\nprocessors_y=1\nprocessors_z=1\n\
                 [domain]\nx_low=0.0\nx_high=0.012\ny_low=0.0\ny_high=0.012\nz_low=-0.008\nz_high=0.024\n\
                 boundary_x=\"periodic\"\nboundary_y=\"periodic\"\nboundary_z=\"fixed\"\n\
                 [neighbor]\nnewton=false\nskin_fraction=1.2\nbin_size={bin}\n\
                 [gravity]\ngx=0.0\ngy=0.0\ngz=-9.81\n\
                 [sph]\n[[sph.materials]]\nname=\"grain\"\nmu_s=0.65\nmu_2=0.91\ni0=0.28\n\
                 rho_s=2650.0\nrho_c=1590.0\nbulk_modulus=5.0e4\npoisson=0.3\nd=2.75e-4\nrestitution=0.7\n\
                 [[sph.insert]]\nmaterial=\"grain\"\nregion_min=[0.0,0.0,-0.008]\nregion_max=[0.012,0.012,0.0]\n\
                 spacing={sp}\nfrozen=true\n\
                 [[sph.insert]]\nmaterial=\"grain\"\nregion_min=[0.0,0.0,0.0]\nregion_max=[0.012,0.012,0.016]\n\
                 spacing={sp}\nrest_density=1590.0\n\
                 [output]\ndir=\"{dump_dir}\"\n\
                 [[run]]\nname=\"run\"\nsteps=100000\ndt=4.0e-5\n"
            );
            let mut app = App::new();
            app.add_resource(grass_io::Config::from_str(&toml));
            app.add_resource(grass_io::Input {
                filename: format!("test_settle_{tag}"),
                output_dir: Some(dump_dir),
            });
            app.add_plugins(CorePlugins)
                .add_plugins(SphDefaultPlugins)
                .add_plugins(SphGravityPlugin);
            wrap_in_parent(app)
        };

        let mut p_damped = make_sph("damped");
        let mut p_undamped = make_sph("undamped");

        let s_damped = settle_sph_bed_hydrostatic(&mut p_damped, 400, 100, 0.985);
        let s_undamped = settle_sph_bed_hydrostatic_with_config(
            &mut p_undamped,
            HydrostaticSettleConfig::undamped(500),
        );

        assert!(s_damped.n_free > 0, "expected free SPH particles");
        assert_eq!(s_damped.n_free, s_undamped.n_free);
        assert!(
            s_damped.n_local > s_damped.n_free,
            "expected frozen floor particles to be excluded from n_free"
        );
        assert!(
            s_damped.mean_pressure.is_finite() && s_damped.mean_pressure > 0.0,
            "expected positive hydrostatic contact pressure, got {}",
            s_damped.mean_pressure
        );
        assert!(
            s_damped.rms_speed.is_finite() && s_damped.rms_speed < s_undamped.rms_speed,
            "expected damped settling to reduce residual SPH ringing: damped={}, undamped={}",
            s_damped.rms_speed,
            s_undamped.rms_speed
        );
    }
}
