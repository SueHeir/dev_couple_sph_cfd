//! Reusable reflective lower-floor SPH boundary guard plugin
//! (`sph_cfd::volfrac::floor_guard`).
//!
//! When a granular SPH bed sits in a domain with `boundary_z = "fixed"`,
//! `soil_core`'s `pbc` deletes any particle whose `z` coordinate falls below
//! `z_low`. In deep-crater or high-energy-impact cases on coarse SPH grids, an
//! energetic free particle (`sph.is_boundary[i] <= 0.5`) can occasionally
//! tunnel past a 2-layer frozen floor through `z_low`, breaking SPH mass
//! conservation.
//!
//! [`FloorZGuardPlugin`] registers [`FloorZGuardConfig`] and schedules
//! [`enforce_floor_z_guard`] in [`ParticleSimScheduleSet::PostInitialIntegration`]
//! (before `PreExchange` / `pbc`). Placing `z_min` inside the frozen floor
//! layer (for example `z_bed_bottom - 1.0 * spacing`, one spacing above `z_low`)
//! makes the guard a strict zero-diff no-op whenever free particles stay above
//! the frozen floor while reflecting any tunneling particle before `pbc` can
//! delete it.
//!
//! ## GPU-Ready SoA Design
//!
//! All enforcement loops are allocation-free and atomic-free (pure `i`-centric
//! elementwise operations where each index `i` writes only its own slot). A
//! flat Structure-of-Arrays (SoA) column helper ([`enforce_floor_z_guard_soa`])
//! is provided alongside the `Atom::pos` / `Atom::vel` (`[[f64; 3]]`) kernel
//! ([`enforce_floor_z_guard_vec3`]) for a future device-resident path. Under
//! MPI, each rank enforces the guard strictly on its owned local particles
//! (`0..atoms.nlocal()`) prior to `PreExchange`, making the operation
//! rank-local and decomposition-invariant.

use grass_app::prelude::*;
use grass_scheduler::{Res, ResMut};
use sph_core::prelude::{Atom, AtomDataRegistry, ParticleSimScheduleSet, SphAtom};

/// Default normal restitution coefficient applied to downward vertical velocity
/// (`vz < 0`) upon lower-floor reflection.
pub const DEFAULT_FLOOR_GUARD_RESTITUTION: f64 = 0.5;

/// Configuration for the reflective lower-floor SPH boundary guard
/// ([`FloorZGuardPlugin`] / [`enforce_floor_z_guard`]).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct FloorZGuardConfig {
    /// Minimum allowed vertical coordinate `z_min` \[m\] for free SPH particles
    /// (`is_boundary <= 0.5`).
    pub z_min: f64,
    /// Normal restitution coefficient `e >= 0.0` applied to downward vertical
    /// velocity (`vz < 0`) upon reflection: `vz' = -e * vz`.
    pub restitution: f64,
}

impl FloorZGuardConfig {
    /// Construct a [`FloorZGuardConfig`] with explicit `z_min` and
    /// `restitution`, panicking if either parameter is non-finite or if
    /// `restitution < 0.0`.
    pub fn new(z_min: f64, restitution: f64) -> Self {
        let cfg = Self { z_min, restitution };
        cfg.validate();
        cfg
    }

    /// Construct a [`FloorZGuardConfig`] placed `1.0 * spacing` below the bed
    /// bottom `z_bed_bottom` (i.e. inside a 2-layer frozen floor, `1.0 * spacing`
    /// above `z_low = z_bed_bottom - 2.0 * spacing`).
    pub fn below_bed(z_bed_bottom: f64, spacing: f64, restitution: f64) -> Self {
        assert!(
            spacing.is_finite() && spacing >= 0.0,
            "FloorZGuardConfig::below_bed spacing must be finite and >= 0.0, got {spacing}"
        );
        Self::new(z_bed_bottom - spacing, restitution)
    }

    /// Validate that `z_min` is finite and `restitution` is finite and
    /// non-negative.
    #[inline]
    pub fn validate(&self) {
        assert!(
            self.z_min.is_finite(),
            "FloorZGuardConfig::z_min must be finite, got {}",
            self.z_min
        );
        assert!(
            self.restitution.is_finite() && self.restitution >= 0.0,
            "FloorZGuardConfig::restitution must be finite and >= 0.0, got {}",
            self.restitution
        );
    }
}

/// GRASS [`Plugin`] that registers [`FloorZGuardConfig`] and schedules
/// [`enforce_floor_z_guard`] in [`ParticleSimScheduleSet::PostInitialIntegration`]
/// (prior to `PreExchange` / `pbc`).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct FloorZGuardPlugin {
    pub config: FloorZGuardConfig,
}

impl FloorZGuardPlugin {
    /// Create a [`FloorZGuardPlugin`] with explicit `z_min` and `restitution`.
    pub fn new(z_min: f64, restitution: f64) -> Self {
        Self {
            config: FloorZGuardConfig::new(z_min, restitution),
        }
    }

    /// Create a [`FloorZGuardPlugin`] from an existing [`FloorZGuardConfig`].
    pub fn from_config(config: FloorZGuardConfig) -> Self {
        config.validate();
        Self { config }
    }

    /// Create a [`FloorZGuardPlugin`] placed `1.0 * spacing` below
    /// `z_bed_bottom`.
    pub fn below_bed(z_bed_bottom: f64, spacing: f64, restitution: f64) -> Self {
        Self {
            config: FloorZGuardConfig::below_bed(z_bed_bottom, spacing, restitution),
        }
    }
}

impl Plugin for FloorZGuardPlugin {
    fn build(&self, app: &mut App) {
        self.config.validate();
        app.add_resource(self.config);
        app.add_update_system(
            enforce_floor_z_guard,
            ParticleSimScheduleSet::PostInitialIntegration,
        );
    }
}

/// Flat Structure-of-Arrays (SoA) reflective lower-floor guard kernel.
///
/// Reflects any free particle (`is_boundary[i] <= 0.5`) with `pos_z[i] < z_min`
/// back onto `z_min` and, if `vel_z[i] < 0.0`, sets `vel_z[i] = -restitution * vel_z[i]`.
/// Returns the number of reflected particles.
///
/// Allocation-free, atomic-free, and strictly `i`-centric (GPU-ready).
#[inline]
pub fn enforce_floor_z_guard_soa(
    pos_z: &mut [f64],
    vel_z: &mut [f64],
    is_boundary: &[f64],
    z_min: f64,
    restitution: f64,
) -> usize {
    let n = pos_z.len().min(vel_z.len()).min(is_boundary.len());
    let mut reflected = 0usize;
    for i in 0..n {
        if is_boundary[i] <= 0.5 && pos_z[i] < z_min {
            pos_z[i] = z_min;
            if vel_z[i] < 0.0 {
                vel_z[i] *= -restitution;
            }
            reflected += 1;
        }
    }
    reflected
}

/// `[[f64; 3]]` reflective lower-floor guard kernel operating on `Atom::pos`
/// and `Atom::vel` slices.
///
/// Horizontal coordinates `(x, y)` and horizontal velocities `(vx, vy)` are
/// untouched. Returns the number of reflected particles.
#[inline]
pub fn enforce_floor_z_guard_vec3(
    pos: &mut [[f64; 3]],
    vel: &mut [[f64; 3]],
    is_boundary: &[f64],
    z_min: f64,
    restitution: f64,
) -> usize {
    let n = pos.len().min(vel.len()).min(is_boundary.len());
    let mut reflected = 0usize;
    for i in 0..n {
        if is_boundary[i] <= 0.5 && pos[i][2] < z_min {
            pos[i][2] = z_min;
            if vel[i][2] < 0.0 {
                vel[i][2] *= -restitution;
            }
            reflected += 1;
        }
    }
    reflected
}

/// SPH system scheduled in [`ParticleSimScheduleSet::PostInitialIntegration`]
/// (before `PreExchange` / `pbc`) that enforces [`FloorZGuardConfig`] on all
/// local free SPH particles (`sph.is_boundary[i] <= 0.5`).
pub fn enforce_floor_z_guard(
    guard: Res<FloorZGuardConfig>,
    mut atoms: ResMut<Atom>,
    registry: Res<AtomDataRegistry>,
) {
    let sph = registry.expect::<SphAtom>("SphAtom");
    let z_min = guard.z_min;
    let e = guard.restitution;
    for i in 0..atoms.nlocal() as usize {
        if sph.is_boundary[i] <= 0.5 && atoms.pos[i][2] < z_min {
            atoms.pos[i][2] = z_min;
            if atoms.vel[i][2] < 0.0 {
                atoms.vel[i][2] *= -e;
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use sph_core::prelude::{CorePlugins, SphDefaultPlugins, SphGravityPlugin};

    #[test]
    fn config_and_plugin_constructors_work() {
        let cfg = FloorZGuardConfig::below_bed(-0.40, 0.045, DEFAULT_FLOOR_GUARD_RESTITUTION);
        assert!((cfg.z_min - (-0.445)).abs() < 1e-15);
        assert_eq!(cfg.restitution, 0.5);

        let p1 = FloorZGuardPlugin::new(-0.445, 0.5);
        let p2 = FloorZGuardPlugin::from_config(cfg);
        let p3 = FloorZGuardPlugin::below_bed(-0.40, 0.045, 0.5);
        assert_eq!(p1.config.restitution, p2.config.restitution);
        assert!((p1.config.z_min - p3.config.z_min).abs() < 1e-15);
    }

    #[test]
    #[should_panic(expected = "restitution must be finite and >= 0.0")]
    fn rejects_negative_restitution() {
        let _ = FloorZGuardConfig::new(-0.4, -0.1);
    }

    #[test]
    #[should_panic(expected = "z_min must be finite")]
    fn rejects_non_finite_z_min() {
        let _ = FloorZGuardConfig::new(f64::NAN, 0.5);
    }

    #[test]
    fn soa_and_vec3_kernels_reflect_free_particles_and_preserve_boundaries() {
        let mut pos = vec![
            [0.1, -0.2, -0.50], // free, below z_min, downward -> reflect
            [0.3, 0.4, -0.46],  // free, below z_min, upward -> clamp z, keep vz
            [0.5, 0.6, -0.45],  // free, exactly at z_min -> untouched
            [0.7, 0.8, -0.20],  // free, above z_min -> untouched
            [0.9, -0.1, -0.52], // boundary, below z_min -> untouched
        ];
        let mut vel = vec![
            [1.5, -2.5, -4.0],
            [-0.5, 0.25, 1.2],
            [0.1, 0.2, -3.0],
            [0.3, 0.4, -5.0],
            [0.0, 0.0, -9.0],
        ];
        let is_boundary = vec![0.0, 0.0, 0.0, 0.0, 1.0];

        let mut pos_z: Vec<f64> = pos.iter().map(|p| p[2]).collect();
        let mut vel_z: Vec<f64> = vel.iter().map(|v| v[2]).collect();

        let n_vec3 = enforce_floor_z_guard_vec3(&mut pos, &mut vel, &is_boundary, -0.45, 0.5);
        let n_soa = enforce_floor_z_guard_soa(&mut pos_z, &mut vel_z, &is_boundary, -0.45, 0.5);
        assert_eq!(n_vec3, 2);
        assert_eq!(n_soa, 2);

        // Particle 0: reflected with e = 0.5, horizontal components preserved
        assert_eq!(pos[0], [0.1, -0.2, -0.45]);
        assert_eq!(vel[0], [1.5, -2.5, 2.0]);
        // Particle 1: z clamped, upward vz preserved
        assert_eq!(pos[1], [0.3, 0.4, -0.45]);
        assert_eq!(vel[1], [-0.5, 0.25, 1.2]);
        // Particle 2: at z_min -> untouched
        assert_eq!(pos[2][2], -0.45);
        assert_eq!(vel[2][2], -3.0);
        // Particle 3: above z_min -> untouched
        assert_eq!(pos[3][2], -0.20);
        assert_eq!(vel[3][2], -5.0);
        // Particle 4: boundary -> untouched
        assert_eq!(pos[4], [0.9, -0.1, -0.52]);
        assert_eq!(vel[4], [0.0, 0.0, -9.0]);

        // SoA matches Vec3 bit-for-bit
        for i in 0..pos.len() {
            assert_eq!(pos_z[i].to_bits(), pos[i][2].to_bits());
            assert_eq!(vel_z[i].to_bits(), vel[i][2].to_bits());
        }
    }

    #[test]
    fn zero_restitution_stops_downward_velocity_cleanly() {
        let mut pos_z = vec![-0.5];
        let mut vel_z = vec![-3.25];
        let is_boundary = vec![0.0];
        let n = enforce_floor_z_guard_soa(&mut pos_z, &mut vel_z, &is_boundary, -0.4, 0.0);
        assert_eq!(n, 1);
        assert_eq!(pos_z[0], -0.4);
        assert_eq!(vel_z[0], 0.0);
        assert!(vel_z[0].is_sign_positive());
    }

    #[test]
    fn strict_noop_when_all_free_particles_above_z_min() {
        let pos_init = vec![[0.0, 0.0, -0.1], [0.1, 0.2, 0.0], [0.2, -0.1, -0.6]];
        let vel_init = vec![[1.0, 2.0, -3.0], [-1.0, 0.5, -0.1], [0.0, 0.0, -2.0]];
        let is_boundary = vec![0.0, 0.0, 1.0];
        let mut pos = pos_init.clone();
        let mut vel = vel_init.clone();
        let n = enforce_floor_z_guard_vec3(&mut pos, &mut vel, &is_boundary, -0.45, 0.5);
        assert_eq!(n, 0);
        for i in 0..pos.len() {
            for k in 0..3 {
                assert_eq!(pos[i][k].to_bits(), pos_init[i][k].to_bits());
                assert_eq!(vel[i][k].to_bits(), vel_init[i][k].to_bits());
            }
        }
    }

    fn build_floor_guard_test_sph_app(tag: &str, with_guard: bool) -> (App, f64) {
        let dump_dir = std::env::temp_dir()
            .join(format!("sph_cfd_floor_guard_unit_{tag}"))
            .to_string_lossy()
            .into_owned();
        let sp = 0.005;
        let z_bed_bottom = 0.0;
        let z_low = z_bed_bottom - 2.0 * sp; // -0.010
        let z_min = z_bed_bottom - 1.0 * sp; // -0.005
        let bin = 4.0 * sp;
        let toml = format!(
            "[comm]\nprocessors_x=1\nprocessors_y=1\nprocessors_z=1\n\
             [domain]\nx_low=0.0\nx_high=0.02\ny_low=0.0\ny_high=0.02\nz_low={z_low}\nz_high=0.04\n\
             boundary_x=\"periodic\"\nboundary_y=\"periodic\"\nboundary_z=\"fixed\"\n\
             [neighbor]\nnewton=false\nskin_fraction=1.2\nbin_size={bin}\n\
             [gravity]\ngx=0.0\ngy=0.0\ngz=-9.81\n\
             [sph]\n[[sph.materials]]\nname=\"grain\"\nmu_s=0.38\nmu_2=0.64\ni0=0.28\n\
             rho_s=2500.0\nrho_c=1500.0\nbulk_modulus=3.75e6\npoisson=0.3\nd=5e-4\nrestitution=0.7\n\
             [[sph.insert]]\nmaterial=\"grain\"\nregion_min=[0.0,0.0,{z_low}]\nregion_max=[0.02,0.02,{z_bed_bottom}]\n\
             spacing={sp}\nfrozen=true\n\
             [[sph.insert]]\nmaterial=\"grain\"\nregion_min=[0.0,0.0,{z_bed_bottom}]\nregion_max=[0.02,0.02,0.02]\n\
             spacing={sp}\nrest_density=1500.0\n\
             [output]\ndir=\"{dump_dir}\"\n\
             [[run]]\nname=\"guard_test\"\nsteps=100000\ndt=1e-4\n"
        );
        let mut app = App::new();
        app.add_resource(grass_io::Config::from_str(&toml));
        app.add_resource(grass_io::Input {
            filename: format!("floor_guard_unit_{tag}"),
            output_dir: Some(dump_dir),
        });
        app.add_plugins(CorePlugins)
            .add_plugins(SphDefaultPlugins)
            .add_plugins(SphGravityPlugin);
        if with_guard {
            app.add_plugins(FloorZGuardPlugin::below_bed(
                z_bed_bottom,
                sp,
                DEFAULT_FLOOR_GUARD_RESTITUTION,
            ));
        }
        app.prepare();
        (app, z_min)
    }

    fn count_free_and_mass(app: &App) -> (usize, f64, f64) {
        let atoms = app.get_resource_ref::<Atom>().unwrap();
        let reg = app.get_resource_ref::<AtomDataRegistry>().unwrap();
        let sph = reg.expect::<SphAtom>("SphAtom");
        let mut n_free = 0usize;
        let mut mass = 0.0f64;
        let mut min_z = f64::INFINITY;
        for i in 0..atoms.nlocal() as usize {
            if sph.is_boundary[i] <= 0.5 {
                n_free += 1;
                mass += sph.particle_mass[i];
                min_z = min_z.min(atoms.pos[i][2]);
            }
        }
        (n_free, mass, min_z)
    }

    fn launch_lowest_free_particle_downward(app: &mut App, vz_down: f64) {
        use std::any::TypeId;
        let idx = {
            let atoms = app.get_resource_ref::<Atom>().unwrap();
            let reg = app.get_resource_ref::<AtomDataRegistry>().unwrap();
            let sph = reg.expect::<SphAtom>("SphAtom");
            let mut target = None;
            let mut lowest_z = f64::INFINITY;
            for i in 0..atoms.nlocal() as usize {
                if sph.is_boundary[i] <= 0.5 && atoms.pos[i][2] < lowest_z {
                    lowest_z = atoms.pos[i][2];
                    target = Some(i);
                }
            }
            target.expect("expected at least one free particle")
        };
        let atom_cell = app.get_mut_resource(TypeId::of::<Atom>()).unwrap();
        let mut atom_gd = atom_cell.borrow_mut();
        let atoms = atom_gd.downcast_mut::<Atom>().unwrap();
        // Place just above the frozen floor with strong downward velocity so it
        // tunnels past z_low within a few steps unless FloorZGuardPlugin reflects it.
        atoms.pos[idx][2] = -0.004;
        atoms.vel[idx][2] = vz_down;
    }

    #[test]
    fn plugin_prevents_fixed_z_pbc_mass_loss_in_live_sph_app() {
        let (mut guarded, z_min) = build_floor_guard_test_sph_app("guarded", true);
        let (mut unguarded, _) = build_floor_guard_test_sph_app("unguarded", false);

        let (n0_g, m0_g, _) = count_free_and_mass(&guarded);
        let (n0_u, m0_u, _) = count_free_and_mass(&unguarded);
        assert_eq!(n0_g, n0_u);
        assert!(n0_g > 0);
        assert_eq!(m0_g.to_bits(), m0_u.to_bits());

        launch_lowest_free_particle_downward(&mut guarded, -120.0);
        launch_lowest_free_particle_downward(&mut unguarded, -120.0);

        for _ in 0..10 {
            guarded.run();
            unguarded.run();
        }

        let (n1_g, m1_g, min_z_g) = count_free_and_mass(&guarded);
        let (n1_u, m1_u, _) = count_free_and_mass(&unguarded);

        // Guarded run: bit-exact SPH mass conservation and all free particles >= z_min
        assert_eq!(n1_g, n0_g, "guarded SPH app must not lose any free particles");
        assert_eq!(
            (m1_g - m0_g).abs() / m0_g,
            0.0,
            "guarded SPH app must achieve bit-exact 0.000e0 mass conservation"
        );
        assert!(
            min_z_g >= z_min - 1e-12,
            "expected all free particles >= z_min={z_min}, got min_z={min_z_g}"
        );

        // Unguarded control: particle tunnels past z_low and is deleted by fixed-z pbc
        assert!(
            n1_u < n0_u && m1_u < m0_u,
            "expected unguarded control to lose tunneling particle (n0={n0_u}, n1={n1_u})"
        );
    }
}
