//! Reusable momentum-conserving sub-cell circular pipe-jet nozzle boundary
//! condition for volume-averaged compressible CFD (`sph_cfd::volfrac`).
//!
//! Designed for 3-D Cartesian [`UniformMesh`] plume–surface interaction (PSI)
//! benchmarks (e.g., Metzger 2009 subsonic pipe-jet scour, Stubbs & Mehta 2025
//! sonic/supersonic cratering, and rocket landing demos) where a circular
//! nozzle on the top (`ZHi`) boundary spans only a few Cartesian cells.
//!
//! ## Momentum-Flux Conservation
//!
//! Each top-face cell `(ix, iy)` is sampled on an `nsub × nsub` midpoint
//! sub-grid to compute its circular-nozzle area-overlap fraction `f(ix, iy)`.
//! The raw fractions are normalized by
//!
//! ```text
//! norm = sqrt(A_target / Σ f(ix, iy)² dx dy)
//! vel_scale(ix, iy) = min(f(ix, iy) * norm, max_vel_scale)
//! ```
//!
//! so that, whenever unclamped, the discrete jet momentum flux
//! `Σ ρ (U_e · vel_scale)² dx dy` equals the exact circular-pipe momentum flux
//! `ρ U_e² A_target` on any Cartesian grid (full 3-D circle `A_target = π R²`
//! or half-domain viewing-window `A_target = ½ π R²`).
//!
//! ## GPU-Ready SoA Layout
//!
//! Active nozzle columns (`vel_scale > 1e-6`) are pre-packed at construction
//! time into flat Structure-of-Arrays (SoA) buffers (`active_int_cells`,
//! `active_ghost_cells`, `active_vel_scale`). The hot boundary system
//! [`pipe_jet_nozzle_bc_system`] performs zero heap allocations per step and
//! writes disjoint ghost cells per active column with no atomics, ready for a
//! future device kernel path.

use std::f64::consts::PI;

use cfd_boundary::BoundaryCondition;
use cfd_eos::{Eos, EosResource};
use cfd_state::{CfdState, ConsVar, PrimVar};
use field_core::{BoundarySide, FieldRegistry, FvMesh, MeshScheduleSet, StructuredMesh, UniformMesh};
use grass_app::prelude::*;
use grass_scheduler::Res;

use super::{PorosityField, R_GAS};

/// Default ideal-gas ratio of specific heats for dry air (`γ = 1.4`).
pub const GAMMA_AIR: f64 = 1.4;

/// Threshold below which a top-face cell is considered outside the nozzle
/// footprint and left to the ambient `ZHi` boundary condition.
const ACTIVE_SCALE_EPS: f64 = 1e-6;

/// Configuration for [`PipeJetNozzleBc`].
#[derive(Clone, Copy, Debug)]
pub struct PipeJetNozzleConfig {
    /// Target exit velocity magnitude `U_e` \[m/s\] (directed downward along `-z`).
    pub u_jet: f64,
    /// Circular nozzle inner radius `R_pipe` \[m\].
    pub r_pipe: f64,
    /// Static gas temperature at the nozzle exit `T_jet` \[K\].
    pub t_jet: f64,
    /// Optional prescribed exit static pressure `p_jet` \[Pa\].
    ///
    /// - `None`: subsonic inflow — static pressure is extrapolated from the
    ///   adjacent interior cell and floored at `p_min`.
    /// - `Some(p)`: supersonic / pressure-prescribed inflow — static pressure
    ///   is set to `p.max(p_min)`.
    pub p_jet: Option<f64>,
    /// Minimum static pressure floor \[Pa\] (e.g., `0.5 * p_amb`).
    pub p_min: f64,
    /// Specific gas constant `R` \[J/(kg·K)\] for `ρ = p / (R T_jet)`.
    pub r_gas: f64,
    /// Nozzle axis horizontal center `[x_c, y_c]` \[m\] on the `ZHi` face.
    pub center_xy: [f64; 2],
    /// Half-domain viewing-window flag (`true` sets target area to `0.5 π R²`;
    /// `false` sets target area to `π R²`).
    pub half_window: bool,
    /// Sub-cell quadrature samples per horizontal axis (`nsub × nsub` points).
    pub subcell_samples: usize,
    /// Upper clamp on per-cell velocity scale `f * norm`.
    pub max_vel_scale: f64,
}

impl PipeJetNozzleConfig {
    /// Construct a subsonic circular pipe-jet configuration (pressure
    /// extrapolated from interior cells, floored at `0.5 * p_amb`, dry-air
    /// [`R_GAS`], centered at `[0.0, 0.0]`, 8×8 sub-cell quadrature,
    /// `max_vel_scale = 1.5`).
    pub fn subsonic(
        u_jet: f64,
        r_pipe: f64,
        t_jet: f64,
        p_amb: f64,
        half_window: bool,
    ) -> Self {
        Self {
            u_jet,
            r_pipe,
            t_jet,
            p_jet: None,
            p_min: 0.5 * p_amb,
            r_gas: R_GAS,
            center_xy: [0.0, 0.0],
            half_window,
            subcell_samples: 8,
            max_vel_scale: 1.5,
        }
    }

    /// Construct a supersonic / pressure-prescribed circular nozzle
    /// configuration (`p_jet = Some(p_exit)`, dry-air [`R_GAS`], centered at
    /// `[0.0, 0.0]`, 8×8 sub-cell quadrature, `max_vel_scale = 1.5`).
    pub fn supersonic(
        u_jet: f64,
        r_pipe: f64,
        t_jet: f64,
        p_exit: f64,
        half_window: bool,
    ) -> Self {
        Self {
            u_jet,
            r_pipe,
            t_jet,
            p_jet: Some(p_exit),
            p_min: 0.0,
            r_gas: R_GAS,
            center_xy: [0.0, 0.0],
            half_window,
            subcell_samples: 8,
            max_vel_scale: 1.5,
        }
    }
}

/// Momentum-conserving sub-cell circular pipe-jet boundary condition on `ZHi`.
///
/// Stores both the dense `nx × ny` velocity-scale map (for inspection) and
/// contiguous SoA active-column buffers (`active_int_cells`,
/// `active_ghost_cells`, `active_vel_scale`) for allocation-free updates.
#[derive(Clone, Debug)]
pub struct PipeJetNozzleBc {
    /// Target exit velocity magnitude \[m/s\] (downward along `-z`).
    /// May be mutated between steps (e.g., throttle ramp) without rebuilding.
    pub u_jet: f64,
    /// Static temperature \[K\].
    pub t_jet: f64,
    /// Optional prescribed exit static pressure \[Pa\] (`None` = subsonic
    /// interior pressure extrapolation).
    pub p_jet: Option<f64>,
    /// Minimum static pressure floor \[Pa\].
    pub p_min: f64,
    /// Specific gas constant `R` \[J/(kg·K)\].
    pub r_gas: f64,
    /// Dense per-`(ix, iy)` velocity scale (`iy * nx + ix`), length `nx * ny`.
    vel_scale: Vec<f64>,
    /// Precomputed interior top-layer cell index for each active column.
    active_int_cells: Vec<usize>,
    /// Precomputed `ZHi` ghost cell indices laid out as `k * ng + g`.
    active_ghost_cells: Vec<usize>,
    /// Precomputed velocity scale for each active column.
    active_vel_scale: Vec<f64>,
    /// Discrete effective momentum area `Σ vel_scale² dx dy` \[m²\].
    effective_momentum_area: f64,
    /// Target circular-pipe area inside the domain \[m²\].
    target_area: f64,
    nx: usize,
    ny: usize,
    ng: usize,
}

impl PipeJetNozzleBc {
    /// Build a [`PipeJetNozzleBc`] for `mesh` with explicit horizontal cell
    /// widths `dx`, `dy` and [`PipeJetNozzleConfig`].
    pub fn new(mesh: &UniformMesh, dx: f64, dy: f64, cfg: PipeJetNozzleConfig) -> Self {
        let [nx, ny, nz] = mesh.dims();
        let ng = mesh.n_ghost();
        let nsub = cfg.subcell_samples.max(1);
        let sub_w = 1.0 / ((nsub * nsub) as f64);
        let r2 = cfg.r_pipe * cfg.r_pipe;
        let [xc, yc] = cfg.center_xy;

        let mut frac = vec![0.0; nx * ny];
        let mut mom_sum = 0.0;
        for iy in 0..ny {
            for ix in 0..nx {
                let c = mesh.idx_raw(ix + ng, iy + ng, ng);
                let ctr = mesh.cell_centroid(c);
                let x0 = ctr[0] - 0.5 * dx;
                let y0 = ctr[1] - 0.5 * dy;
                let mut f = 0.0;
                for sy in 0..nsub {
                    let yy = y0 + (sy as f64 + 0.5) * dy / (nsub as f64) - yc;
                    for sx in 0..nsub {
                        let xx = x0 + (sx as f64 + 0.5) * dx / (nsub as f64) - xc;
                        if xx * xx + yy * yy <= r2 {
                            f += sub_w;
                        }
                    }
                }
                frac[iy * nx + ix] = f;
                mom_sum += f * f * dx * dy;
            }
        }

        let target_area = if cfg.half_window {
            0.5 * PI * r2
        } else {
            PI * r2
        };
        let norm = if mom_sum > 0.0 {
            (target_area / mom_sum).sqrt()
        } else {
            1.0
        };

        let vel_scale: Vec<f64> = frac
            .into_iter()
            .map(|f| (f * norm).min(cfg.max_vel_scale))
            .collect();

        let mut active_int_cells = Vec::new();
        let mut active_ghost_cells = Vec::new();
        let mut active_vel_scale = Vec::new();
        let mut effective_momentum_area = 0.0;

        for iy in 0..ny {
            for ix in 0..nx {
                let scale = vel_scale[iy * nx + ix];
                effective_momentum_area += scale * scale * dx * dy;
                if scale <= ACTIVE_SCALE_EPS {
                    continue;
                }
                let c_int = mesh.idx_raw(ix + ng, iy + ng, ng + nz - 1);
                active_int_cells.push(c_int);
                active_vel_scale.push(scale);
                for g in 0..ng {
                    active_ghost_cells.push(mesh.idx_raw(ix + ng, iy + ng, ng + nz + g));
                }
            }
        }

        Self {
            u_jet: cfg.u_jet,
            t_jet: cfg.t_jet,
            p_jet: cfg.p_jet,
            p_min: cfg.p_min,
            r_gas: cfg.r_gas,
            vel_scale,
            active_int_cells,
            active_ghost_cells,
            active_vel_scale,
            effective_momentum_area,
            target_area,
            nx,
            ny,
            ng,
        }
    }

    /// Horizontal mesh dimensions `(nx, ny)`.
    #[inline]
    pub fn dims(&self) -> (usize, usize) {
        (self.nx, self.ny)
    }

    /// Number of ghost layers `ng` on `ZHi`.
    #[inline]
    pub fn n_ghost(&self) -> usize {
        self.ng
    }

    /// Dense per-`(ix, iy)` velocity-scale grid (row-major `iy * nx + ix`).
    #[inline]
    pub fn vel_scale_grid(&self) -> &[f64] {
        &self.vel_scale
    }

    /// Velocity scale for top-face cell `(ix, iy)`.
    #[inline]
    pub fn vel_scale(&self, ix: usize, iy: usize) -> f64 {
        self.vel_scale[iy * self.nx + ix]
    }

    /// Number of active top-face columns overlapping the nozzle footprint.
    #[inline]
    pub fn n_active(&self) -> usize {
        self.active_int_cells.len()
    }

    /// Contiguous SoA slice of active top-layer interior cell indices.
    #[inline]
    pub fn active_int_cells(&self) -> &[usize] {
        &self.active_int_cells
    }

    /// Contiguous SoA slice of active `ZHi` ghost cell indices (`k * ng + g`).
    #[inline]
    pub fn active_ghost_cells(&self) -> &[usize] {
        &self.active_ghost_cells
    }

    /// Contiguous SoA slice of active per-column velocity scales.
    #[inline]
    pub fn active_vel_scale(&self) -> &[f64] {
        &self.active_vel_scale
    }

    /// Discrete effective momentum area `Σ vel_scale² dx dy` \[m²\].
    #[inline]
    pub fn effective_momentum_area(&self) -> f64 {
        self.effective_momentum_area
    }

    /// Target circular-pipe area inside the domain \[m²\].
    #[inline]
    pub fn target_area(&self) -> f64 {
        self.target_area
    }

    /// Apply the circular pipe-jet inflow directly to `state` using `por` and
    /// `eos`. Performs zero heap allocations and writes disjoint ghost cells.
    pub fn apply(&self, state: &mut CfdState, por: &PorosityField, eos: &dyn Eos) {
        let ng = self.ng;
        let rt = self.r_gas * self.t_jet;
        for (k, (&c_int, &scale)) in self
            .active_int_cells
            .iter()
            .zip(self.active_vel_scale.iter())
            .enumerate()
        {
            let eps = por.eps[c_int].clamp(1e-6, 1.0);
            let p_ext = match self.p_jet {
                Some(p_exit) => p_exit.max(self.p_min),
                None => {
                    let u_intr = state.u[c_int] * (1.0 / eps);
                    eos.pressure(&u_intr).max(self.p_min)
                }
            };
            let rho = p_ext / rt;
            let w_jet = -self.u_jet * scale;
            let ghost_intr =
                eos.prim_to_cons(&PrimVar::new(rho, 0.0, 0.0, w_jet, p_ext, self.t_jet));
            let ghost_eps = ghost_intr * eps;
            let base = k * ng;
            for g in 0..ng {
                let c_ghost = self.active_ghost_cells[base + g];
                state.u[c_ghost] = ghost_eps;
            }
        }
    }
}

/// Apply circular pipe-jet inflow on `ZHi` ghost cells where the nozzle
/// overlaps the top boundary.
///
/// Register in [`MeshScheduleSet::Boundary`] **after**
/// [`super::VolumeAveragedBoundaryPlugin`] so ambient `ZHi` cells retain their
/// outer boundary condition (e.g., [`super::BackPressureOutlet`]) while active
/// nozzle cells receive the momentum-conserving jet inflow state.
pub fn pipe_jet_nozzle_bc_system(
    mesh: Res<UniformMesh>,
    reg: Res<FieldRegistry>,
    eos_res: Res<EosResource>,
    nozzle: Res<PipeJetNozzleBc>,
) {
    debug_assert_eq!(mesh.dims()[0], nozzle.nx);
    debug_assert_eq!(mesh.dims()[1], nozzle.ny);
    debug_assert_eq!(mesh.n_ghost(), nozzle.ng);
    let mut state = reg.expect_mut::<CfdState>("CfdState");
    let por = reg.expect::<PorosityField>("PorosityField");
    let eos = eos_res.0.as_ref();
    nozzle.apply(&mut state, &por, eos);
}

/// GRASS [`Plugin`] that registers a [`PipeJetNozzleBc`] resource and schedules
/// [`pipe_jet_nozzle_bc_system`] in [`MeshScheduleSet::Boundary`].
///
/// Add this plugin **after** [`super::VolumeAveragedBoundaryPlugin`] so the
/// nozzle inflow overwrites only the active `ZHi` footprint cells.
#[derive(Clone, Debug)]
pub struct PipeJetNozzlePlugin {
    pub bc: PipeJetNozzleBc,
}

impl PipeJetNozzlePlugin {
    pub fn new(bc: PipeJetNozzleBc) -> Self {
        Self { bc }
    }
}

impl Plugin for PipeJetNozzlePlugin {
    fn build(&self, app: &mut App) {
        app.add_resource(self.bc.clone());
        app.add_update_system(pipe_jet_nozzle_bc_system, MeshScheduleSet::Boundary);
    }
}

// ─── Compressible sonic / transonic nozzle state & BC ────────────────────────

/// Compressible exit thermodynamic state of a constant-area sonic/transonic
/// circular nozzle.
#[derive(Clone, Copy, Debug)]
pub struct CompressibleNozzleState {
    /// Target mass flow rate `ṁ` \[kg/s\].
    pub mdot_kg_s: f64,
    /// Exit Mach number `M_e` (`1.0` when choked).
    pub mach_e: f64,
    /// Exit jet velocity magnitude `u_e = M_e a_e` \[m/s\].
    pub u_e: f64,
    /// Exit static temperature `T_e` \[K\].
    pub t_e: f64,
    /// Exit static pressure `p_e` \[Pa\].
    pub p_e: f64,
    /// Exit static density `ρ_e` \[kg/m³\].
    pub rho_e: f64,
    /// Exit stagnation pressure `p_0` \[Pa\].
    pub p0_e: f64,
    /// Effective compressible thrust `J = ṁ u_e + (p_e - p_amb) A_e` \[N\].
    pub thrust_n: f64,
    /// Whether the nozzle exit is choked (`M_e = 1`).
    pub choked: bool,
    /// Ideal-gas ratio of specific heats `γ`.
    pub gamma: f64,
    /// Specific gas constant `R` \[J/(kg·K)\].
    pub r_gas: f64,
    /// Ambient static pressure `p_amb` \[Pa\].
    pub p_amb: f64,
    /// Stagnation temperature `T_0` \[K\].
    pub t0: f64,
}

impl CompressibleNozzleState {
    /// Exit state that passes `mdot_kg_s` through a constant-area circular nozzle of
    /// diameter `d_noz` at stagnation temperature `t0`, with arbitrary ideal-gas
    /// properties `(gamma, r_gas)`. Always `ρ_e u_e A_e = ṁ`.
    ///
    /// Up to the flow that is sonic at ambient pressure, the exit is subsonic at
    /// `p_e = p_amb` with thrust `J = ṁ u_e`. Above it, the exit is sonic and
    /// underexpanded (`p_e > p_amb`) with `J = ṁ u_e + (p_e - p_amb) A_e`.
    pub fn from_mdot_gas(
        mdot_kg_s: f64,
        d_noz: f64,
        p_amb: f64,
        t0: f64,
        gamma: f64,
        r_gas: f64,
    ) -> Self {
        let area = 0.25 * PI * d_noz * d_noz;
        // At ambient pressure, ρ u = M (1 + k M²)^½ γ p / a_0 with k = (γ - 1) / 2.
        let k = 0.5 * (gamma - 1.0);
        let flux = mdot_kg_s / area * (r_gas * t0 / gamma).sqrt() / p_amb;
        let choked = flux * flux >= 1.0 + k;
        let mach_e = if choked {
            1.0
        } else {
            // Root of k M⁴ + M² = flux², written so that it stays exact at small flow.
            let f2 = flux * flux;
            (2.0 * f2 / (1.0 + (1.0 + 4.0 * k * f2).sqrt())).sqrt()
        };
        let factor = 1.0 + k * mach_e * mach_e;
        let t_e = t0 / factor;
        let u_e = mach_e * (gamma * r_gas * t_e).sqrt();
        let p_e = if choked { mdot_kg_s * r_gas * t_e / (u_e * area) } else { p_amb };
        let rho_e = p_e / (r_gas * t_e);
        let thrust_n = mdot_kg_s * u_e + (p_e - p_amb) * area;
        let p0_e = p_e * factor.powf(gamma / (gamma - 1.0));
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
            gamma,
            r_gas,
            p_amb,
            t0,
        }
    }

    /// [`Self::from_mdot_gas`] for dry air (`γ = 1.4`, `R = R_GAS`).
    pub fn from_mdot(mdot_kg_s: f64, d_noz: f64, p_amb: f64, t0: f64) -> Self {
        Self::from_mdot_gas(mdot_kg_s, d_noz, p_amb, t0, GAMMA_AIR, R_GAS)
    }

    /// Compute a sonic or subsonic exit state for nozzle pressure ratio
    /// `npr = p_0 / p_amb` with arbitrary ideal-gas properties `(gamma, r_gas)`.
    pub fn from_npr_gas(
        npr: f64,
        d_noz: f64,
        p_amb: f64,
        t0: f64,
        gamma: f64,
        r_gas: f64,
    ) -> Self {
        let area = 0.25 * PI * d_noz * d_noz;
        let crit = (0.5 * (gamma + 1.0)).powf(gamma / (gamma - 1.0));
        let p0_e = npr * p_amb;
        let (mach_e, p_e, choked) = if npr >= crit {
            (1.0, p0_e / crit, true)
        } else {
            let m2 = (2.0 / (gamma - 1.0)) * (npr.powf((gamma - 1.0) / gamma) - 1.0).max(0.0);
            (m2.sqrt(), p_amb, false)
        };
        let factor = 1.0 + 0.5 * (gamma - 1.0) * mach_e * mach_e;
        let t_e = t0 / factor;
        let a_e = (gamma * r_gas * t_e).sqrt();
        let u_e = mach_e * a_e;
        let rho_e = p_e / (r_gas * t_e);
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
            gamma,
            r_gas,
            p_amb,
            t0,
        }
    }

    /// Compute a sonic or subsonic exit state for dry air (`γ = 1.4`, `R = R_GAS`).
    pub fn from_npr(npr: f64, d_noz: f64, p_amb: f64, t0: f64) -> Self {
        Self::from_npr_gas(npr, d_noz, p_amb, t0, GAMMA_AIR, R_GAS)
    }
}

/// Fully developed turbulent round jet of Hussein, Capp & George, *J. Fluid Mech.* **258**,
/// 31–75 (1994), at a distance from its nozzle, for solvers that cannot let a jet spread.
///
/// The half-width is `spread * (distance - origin_diameters * d_nozzle)`, the profile
/// Gaussian and the static pressure ambient. **All of the thrust is in the mean flow.** In
/// the measurements the mean flow carries 85 % and turbulence most of the rest, so this
/// centreline is about 8 % faster than the measured one.
#[derive(Clone, Copy, Debug)]
pub struct RoundJet {
    /// Thrust \[N\].
    pub thrust_n: f64,
    /// Nozzle diameter \[m\].
    pub d_nozzle: f64,
    /// Distance from the nozzle \[m\].
    pub distance: f64,
    /// Half-width per distance from the virtual origin.
    pub spread: f64,
    /// Virtual origin downstream of the nozzle, in nozzle diameters.
    pub origin_diameters: f64,
}

impl RoundJet {
    /// Measured by laser-Doppler and flying hot-wire: spread `0.094`, origin at `4 D`.
    pub fn new(thrust_n: f64, d_nozzle: f64, distance: f64) -> Self {
        Self { thrust_n, d_nozzle, distance, spread: 0.094, origin_diameters: 4.0 }
    }

    /// Radius at which the speed is half that of the centreline \[m\].
    pub fn half_width(&self) -> f64 {
        self.spread * (self.distance - self.origin_diameters * self.d_nozzle)
    }

    /// Centreline speed at gas density `rho` \[m/s\].
    pub fn centre_speed(&self, rho: f64) -> f64 {
        (self.thrust_n / rho * 2.0 * std::f64::consts::LN_2 / PI).sqrt() / self.half_width()
    }

    /// Speed at radius `r`, relative to the centreline.
    pub fn shape(&self, r: f64) -> f64 {
        (-std::f64::consts::LN_2 * (r / self.half_width()).powi(2)).exp()
    }
}

/// Outlet to still air. Gas that leaves sees the back pressure; gas that enters comes
/// from rest at ambient pressure and temperature.
///
/// [`super::BackPressureOutlet`] gives entering gas the interior velocity, so next to a
/// nozzle it feeds a co-flow that adds momentum to the jet.
#[derive(Clone, Copy, Debug)]
pub struct StillAirOutlet {
    /// Ambient pressure \[Pa\].
    pub p_amb: f64,
    /// Ambient temperature \[K\].
    pub t_amb: f64,
    /// Specific gas constant [J/(kg·K)].
    pub r_gas: f64,
}

impl BoundaryCondition for StillAirOutlet {
    fn ghost(&self, interior: &ConsVar, side: BoundarySide, eos: &dyn Eos) -> ConsVar {
        let outflow = match side {
            BoundarySide::XLo => -interior.rho_u,
            BoundarySide::XHi => interior.rho_u,
            BoundarySide::YLo => -interior.rho_v,
            BoundarySide::YHi => interior.rho_v,
            BoundarySide::ZLo => -interior.rho_w,
            BoundarySide::ZHi => interior.rho_w,
        };
        if outflow > 0.0 {
            let outlet = super::BackPressureOutlet { p_out: self.p_amb, r_gas: self.r_gas };
            return outlet.ghost(interior, side, eos);
        }
        let rho = self.p_amb / (self.r_gas * self.t_amb);
        eos.prim_to_cons(&PrimVar::new(rho, 0.0, 0.0, 0.0, self.p_amb, self.t_amb))
    }

    fn name(&self) -> &'static str {
        "StillAirOutlet"
    }
}

/// Configuration for [`SonicNozzleBc`].
#[derive(Clone, Copy, Debug)]
pub struct SonicNozzleConfig {
    /// Target compressible exit thermodynamic state.
    pub state: CompressibleNozzleState,
    /// Circular nozzle inner radius `R_nozzle` \[m\].
    pub r_nozzle: f64,
    /// Nozzle axis horizontal center `[x_c, y_c]` \[m\] on the `ZHi` face.
    pub center_xy: [f64; 2],
    /// Sub-cell quadrature samples per horizontal axis (`nsub × nsub` points).
    pub subcell_samples: usize,
    /// Upper clamp on per-cell velocity scale `f * norm`.
    pub max_vel_scale: f64,
}

impl SonicNozzleConfig {
    /// Construct a centered circular sonic-nozzle configuration (`center_xy = [0.0, 0.0]`,
    /// `16×16` sub-cell quadrature, `max_vel_scale = 1.0`).
    pub fn new(state: CompressibleNozzleState, r_nozzle: f64) -> Self {
        Self {
            state,
            r_nozzle,
            center_xy: [0.0, 0.0],
            subcell_samples: 16,
            max_vel_scale: 1.0,
        }
    }
}

/// Momentum- and thrust-conserving sub-cell compressible sonic/transonic nozzle
/// boundary condition on `ZHi`.
///
/// Solves via bisection for a velocity-scale normalization factor so that the
/// discrete Cartesian ghost patch delivers exact compressible thrust
/// `J = Σ (ρ_static w² + (p_static - p_amb)) dx dy = noz.thrust_n` using the
/// exact isentropic static temperature and static pressure applied in
/// [`sonic_nozzle_bc_system`].
///
/// Like [`PipeJetNozzleBc`], active columns are pre-packed into flat SoA arrays
/// so [`SonicNozzleBc::apply`] performs zero heap allocations and writes
/// disjoint ghost cells.
#[derive(Clone, Debug)]
pub struct SonicNozzleBc {
    /// Compressible exit thermodynamic state.
    pub noz: CompressibleNozzleState,
    /// Dense per-`(ix, iy)` velocity scale (`iy * nx + ix`), length `nx * ny`.
    vel_scale: Vec<f64>,
    /// Precomputed interior top-layer cell index for each active column.
    active_int_cells: Vec<usize>,
    /// Precomputed `ZHi` ghost cell indices laid out as `k * ng + g`.
    active_ghost_cells: Vec<usize>,
    /// Precomputed velocity scale for each active column.
    active_vel_scale: Vec<f64>,
    /// Discrete compressible thrust delivered by the normalized patch \[N\].
    discrete_thrust_n: f64,
    nx: usize,
    ny: usize,
    ng: usize,
}

impl SonicNozzleBc {
    /// Build a [`SonicNozzleBc`] for `mesh` with explicit horizontal cell
    /// widths `dx`, `dy` and [`SonicNozzleConfig`].
    pub fn new(mesh: &UniformMesh, dx: f64, dy: f64, cfg: SonicNozzleConfig) -> Self {
        let r2 = cfg.r_nozzle * cfg.r_nozzle;
        Self::with_shape(mesh, dx, dy, cfg, |d2| if d2 <= r2 { 1.0 } else { 0.0 })
    }

    /// The jet `jet` in place of the nozzle, in still air at `p_amb` and stagnation
    /// temperature `t0`. The profile is cut where it falls below a thousandth.
    pub fn round_jet(
        mesh: &UniformMesh,
        dx: f64,
        dy: f64,
        jet: RoundJet,
        p_amb: f64,
        t0: f64,
    ) -> Self {
        let u = jet.centre_speed(p_amb / (R_GAS * t0));
        let state = CompressibleNozzleState {
            u_e: u,
            thrust_n: jet.thrust_n,
            choked: false,
            ..CompressibleNozzleState::from_npr(1.0, jet.d_nozzle, p_amb, t0)
        };
        let mut cfg = SonicNozzleConfig::new(state, 0.0);
        cfg.max_vel_scale = 2.0;
        Self::with_shape(mesh, dx, dy, cfg, |d2| {
            let s = jet.shape(d2.sqrt());
            if s < 1e-3 { 0.0 } else { s }
        })
    }

    /// `shape` maps the squared distance from the axis to the speed, relative to `u_e`.
    fn with_shape(
        mesh: &UniformMesh,
        dx: f64,
        dy: f64,
        cfg: SonicNozzleConfig,
        shape: impl Fn(f64) -> f64,
    ) -> Self {
        let [nx, ny, nz] = mesh.dims();
        let ng = mesh.n_ghost();
        let noz = cfg.state;
        let nsub = cfg.subcell_samples.max(1);
        let sub_w = 1.0 / ((nsub * nsub) as f64);
        let [xc, yc] = cfg.center_xy;
        let max_scale = cfg.max_vel_scale;

        let mut frac = vec![0.0; nx * ny];
        let mut mom_sum = 0.0;
        for iy in 0..ny {
            for ix in 0..nx {
                let c = mesh.idx_raw(ix + ng, iy + ng, ng);
                let ctr = mesh.cell_centroid(c);
                let x0 = ctr[0] - 0.5 * dx;
                let y0 = ctr[1] - 0.5 * dy;
                let mut f = 0.0;
                for sy in 0..nsub {
                    let yy = y0 + (sy as f64 + 0.5) * dy / (nsub as f64) - yc;
                    for sx in 0..nsub {
                        let xx = x0 + (sx as f64 + 0.5) * dx / (nsub as f64) - xc;
                        f += sub_w * shape(xx * xx + yy * yy);
                    }
                }
                frac[iy * nx + ix] = f;
                mom_sum += f * f * dx * dy;
            }
        }

        // Solve for `norm` so the discrete ZHi ghost patch delivers exact target
        // compressible thrust `J = sum((rho_static * w_jet^2 + (p_static - p_amb)) * dx * dy)`
        // using the exact thermodynamic state applied in `sonic_nozzle_bc_system`.
        let cp = noz.gamma * noz.r_gas / (noz.gamma - 1.0);
        let eval_thrust = |norm: f64| -> f64 {
            let mut j = 0.0;
            for &f in &frac {
                if f <= 0.0 {
                    continue;
                }
                let s = (f * norm).min(max_scale);
                let w = noz.u_e * s;
                let t_s = (noz.t0 - 0.5 * w * w / cp).max(0.5 * noz.t_e);
                let p_s = if noz.choked {
                    noz.p_amb + (noz.p_e - noz.p_amb) * s
                } else {
                    noz.p_amb
                };
                let rho_s = p_s / (noz.r_gas * t_s);
                j += (rho_s * w * w + (p_s - noz.p_amb)) * dx * dy;
            }
            j
        };
        let norm = if mom_sum > 0.0 {
            let mut lo = 0.0_f64;
            let mut hi = (noz.thrust_n
                / ((noz.p_amb / (noz.r_gas * noz.t0)) * noz.u_e * noz.u_e * mom_sum))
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
        let discrete_thrust_n = eval_thrust(norm);
        let vel_scale: Vec<f64> = frac.into_iter().map(|f| (f * norm).min(max_scale)).collect();

        let mut active_int_cells = Vec::new();
        let mut active_ghost_cells = Vec::new();
        let mut active_vel_scale = Vec::new();
        for iy in 0..ny {
            for ix in 0..nx {
                let scale = vel_scale[iy * nx + ix];
                if scale <= ACTIVE_SCALE_EPS {
                    continue;
                }
                let c_int = mesh.idx_raw(ix + ng, iy + ng, ng + nz - 1);
                active_int_cells.push(c_int);
                active_vel_scale.push(scale);
                for g in 0..ng {
                    active_ghost_cells.push(mesh.idx_raw(ix + ng, iy + ng, ng + nz + g));
                }
            }
        }

        Self {
            noz,
            vel_scale,
            active_int_cells,
            active_ghost_cells,
            active_vel_scale,
            discrete_thrust_n,
            nx,
            ny,
            ng,
        }
    }

    /// Horizontal mesh dimensions `(nx, ny)`.
    #[inline]
    pub fn dims(&self) -> (usize, usize) {
        (self.nx, self.ny)
    }

    /// Number of ghost layers `ng` on `ZHi`.
    #[inline]
    pub fn n_ghost(&self) -> usize {
        self.ng
    }

    /// Dense per-`(ix, iy)` velocity-scale grid (row-major `iy * nx + ix`).
    #[inline]
    pub fn vel_scale_grid(&self) -> &[f64] {
        &self.vel_scale
    }

    /// Velocity scale for top-face cell `(ix, iy)`.
    #[inline]
    pub fn vel_scale(&self, ix: usize, iy: usize) -> f64 {
        self.vel_scale[iy * self.nx + ix]
    }

    /// Number of active top-face columns overlapping the nozzle footprint.
    #[inline]
    pub fn n_active(&self) -> usize {
        self.active_int_cells.len()
    }

    /// Contiguous SoA slice of active top-layer interior cell indices.
    #[inline]
    pub fn active_int_cells(&self) -> &[usize] {
        &self.active_int_cells
    }

    /// Contiguous SoA slice of active `ZHi` ghost cell indices (`k * ng + g`).
    #[inline]
    pub fn active_ghost_cells(&self) -> &[usize] {
        &self.active_ghost_cells
    }

    /// Contiguous SoA slice of active per-column velocity scales.
    #[inline]
    pub fn active_vel_scale(&self) -> &[f64] {
        &self.active_vel_scale
    }

    /// Discrete compressible thrust delivered by the normalized `ZHi` patch \[N\].
    #[inline]
    pub fn discrete_thrust_n(&self) -> f64 {
        self.discrete_thrust_n
    }

    /// Apply compressible sonic/transonic nozzle inflow directly to `state`
    /// using `por` and `eos`. Performs zero heap allocations and writes
    /// disjoint ghost cells.
    pub fn apply(&self, state: &mut CfdState, por: &PorosityField, eos: &dyn Eos) {
        let ng = self.ng;
        let noz = self.noz;
        let cp = noz.gamma * noz.r_gas / (noz.gamma - 1.0);
        for (k, (&c_int, &scale)) in self
            .active_int_cells
            .iter()
            .zip(self.active_vel_scale.iter())
            .enumerate()
        {
            let eps = por.eps[c_int].clamp(1e-6, 1.0);
            let w_jet = -noz.u_e * scale;
            let t_static = (noz.t0 - 0.5 * w_jet * w_jet / cp).max(0.5 * noz.t_e);
            let p_static = if noz.choked {
                noz.p_amb + (noz.p_e - noz.p_amb) * scale
            } else {
                noz.p_amb
            };
            let rho_static = p_static / (noz.r_gas * t_static);
            let ghost_intr = eos.prim_to_cons(&PrimVar::new(
                rho_static,
                0.0,
                0.0,
                w_jet,
                p_static,
                t_static,
            ));
            let ghost_eps = ghost_intr * eps;
            let base = k * ng;
            for g in 0..ng {
                let c_ghost = self.active_ghost_cells[base + g];
                state.u[c_ghost] = ghost_eps;
            }
        }
    }
}

/// Apply compressible sonic/transonic nozzle inflow on `ZHi` ghost cells where
/// the nozzle overlaps the top boundary.
///
/// Register in [`MeshScheduleSet::Boundary`] **after**
/// [`super::VolumeAveragedBoundaryPlugin`] so ambient `ZHi` cells retain their
/// outer boundary condition while active nozzle cells receive the compressible
/// jet inflow state.
pub fn sonic_nozzle_bc_system(
    mesh: Res<UniformMesh>,
    reg: Res<FieldRegistry>,
    eos_res: Res<EosResource>,
    nozzle: Res<SonicNozzleBc>,
) {
    debug_assert_eq!(mesh.dims()[0], nozzle.nx);
    debug_assert_eq!(mesh.dims()[1], nozzle.ny);
    debug_assert_eq!(mesh.n_ghost(), nozzle.ng);
    let mut state = reg.expect_mut::<CfdState>("CfdState");
    let por = reg.expect::<PorosityField>("PorosityField");
    let eos = eos_res.0.as_ref();
    nozzle.apply(&mut state, &por, eos);
}

/// GRASS [`Plugin`] that registers a [`SonicNozzleBc`] resource and schedules
/// [`sonic_nozzle_bc_system`] in [`MeshScheduleSet::Boundary`].
///
/// Add this plugin **after** [`super::VolumeAveragedBoundaryPlugin`] so the
/// nozzle inflow overwrites only the active `ZHi` footprint cells.
#[derive(Clone, Debug)]
pub struct SonicNozzlePlugin {
    pub bc: SonicNozzleBc,
}

impl SonicNozzlePlugin {
    pub fn new(bc: SonicNozzleBc) -> Self {
        Self { bc }
    }
}

impl Plugin for SonicNozzlePlugin {
    fn build(&self, app: &mut App) {
        app.add_resource(self.bc.clone());
        app.add_update_system(sonic_nozzle_bc_system, MeshScheduleSet::Boundary);
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::collections::HashSet;

    use cfd_boundary::{BoundaryRegistry, SlipWall};
    use cfd_eos::IdealGas;
    use cfd_solver::{CfdStatePlugin, IdealGasPlugin};
    use cfd_state::ConsVar;
    use field_core::{BoundarySide, FieldDefaultPlugins, UniformMeshConfig, Vec3};

    use crate::volfrac::{BackPressureOutlet, PorosityPlugin, VolumeAveragedBoundaryPlugin};

    fn make_mesh(nx: usize, ny: usize, nz: usize, ng: usize, half_window: bool) -> (UniformMesh, f64, f64) {
        let half_xy = 0.05;
        let y_lo = if half_window { 0.0 } else { -half_xy };
        let cfg = UniformMeshConfig {
            nx,
            ny,
            nz,
            ng,
            bounds_lo: [-half_xy, y_lo, -0.048],
            bounds_hi: [half_xy, half_xy, 0.0762],
            ..Default::default()
        };
        let dx = (2.0 * half_xy) / (nx as f64);
        let dy = (half_xy - y_lo) / (ny as f64);
        (UniformMesh::from_config(&cfg), dx, dy)
    }

    #[test]
    fn nozzle_state_passes_the_given_flow() {
        let (d, p, t0) = (4.93e-3, 101_325.0, 294.0);
        let area = 0.25 * PI * d * d;
        for mdot in [1.0e-6, 1.0e-3, 5.2e-3, 7.0e-3, 8.5e-3, 8.62e-3, 8.64e-3, 12.0e-3] {
            let s = CompressibleNozzleState::from_mdot(mdot, d, p, t0);
            let flow = s.rho_e * s.u_e * area;
            assert!((flow / mdot - 1.0).abs() < 1e-12, "{mdot} kg/s: state carries {flow}");
            assert!((s.p_e / (s.rho_e * s.r_gas * s.t_e) - 1.0).abs() < 1e-12);
            let total = s.t_e + 0.5 * s.u_e * s.u_e * (s.gamma - 1.0) / (s.gamma * s.r_gas);
            assert!((total / t0 - 1.0).abs() < 1e-12);
            // Sonic at ambient pressure passes 8.63 g/s.
            assert_eq!(s.choked, mdot > 8.63e-3, "{mdot} kg/s");
            assert_eq!(s.p_e > p, s.choked);
        }
        // Mach number and thrust at the flows of Stubbs (2024).
        for (mdot, mach, thrust) in [(5.2e-3, 0.635, 1.092), (7.0e-3, 0.833, 1.878), (8.5e-3, 0.987, 2.638)] {
            let s = CompressibleNozzleState::from_mdot(mdot, d, p, t0);
            assert!((s.mach_e - mach).abs() < 1e-3, "Mach {}", s.mach_e);
            assert!((s.thrust_n - thrust).abs() < 1e-3, "thrust {}", s.thrust_n);
        }
    }

    #[test]
    fn still_air_enters_from_rest_and_gas_leaves_freely() {
        let (eos, p, t) = (IdealGas::air(), 101_325.0, 294.0);
        let air = StillAirOutlet { p_amb: p, t_amb: t, r_gas: R_GAS };
        let gas = |w: f64| eos.prim_to_cons(&PrimVar::new(p / (R_GAS * t), 3.0, 0.0, w, p, t));
        let entering = air.ghost(&gas(-20.0), BoundarySide::ZHi, &eos);
        assert_eq!([entering.rho_u, entering.rho_v, entering.rho_w], [0.0; 3]);
        let leaving = air.ghost(&gas(20.0), BoundarySide::ZHi, &eos);
        assert!(leaving.rho_w > 0.0);
    }

    #[test]
    fn round_jet_does_not_depend_on_the_grid() {
        let (p, t) = (101_325.0, 294.0);
        let d = 4.93e-3;
        // Hussein et al.: U_0 / U_c = (x / D - 4) / 5.8 with 85 % of the thrust in the mean flow.
        let jet = RoundJet::new(2.667, d, 55.0 * d);
        let rho = p / (R_GAS * t);
        let u0_d = (2.667 / rho * 4.0 / PI).sqrt();
        let measured = 5.8 * u0_d / (51.0 * d);
        let mean_share = (measured / jet.centre_speed(rho)).powi(2);
        assert!((mean_share - 0.85).abs() < 0.01, "mean flow carries {mean_share:.3}");
        assert!((jet.half_width() - 0.0236).abs() < 1e-4);
        for n in [24usize, 32, 48] {
            let mesh = UniformMesh::from_config(&UniformMeshConfig {
                nx: n,
                ny: n,
                nz: 8,
                ng: 2,
                bounds_lo: [-0.1, -0.1, 0.0],
                bounds_hi: [0.1, 0.1, 0.1],
                ..Default::default()
            });
            let dx = 0.2 / n as f64;
            let bc = SonicNozzleBc::round_jet(&mesh, dx, dx, jet, p, t);
            assert!((bc.discrete_thrust_n() / 2.667 - 1.0).abs() < 1e-9);
            // Cells average the profile, which lowers the first cell by at most 3 %.
            let point = jet.shape(dx / 2f64.sqrt());
            let ratio = bc.vel_scale(n / 2, n / 2) / point;
            assert!((ratio - 1.0).abs() < 0.03, "{n} cells: centre speed off by {ratio}");
        }
    }

    #[test]
    fn momentum_flux_conservation_full_and_half_window() {
        let r_pipe = 0.5 * 0.0095;
        let u_jet = 30.0;
        let t_amb = 293.0;
        let p_amb = 101_325.0;
        let eos = IdealGas::air();
        let rho_amb = p_amb / (R_GAS * t_amb);

        for (nx, ny, nz, half_window) in [
            (24, 24, 28, false),
            (32, 32, 36, false),
            (24, 12, 28, true),
            (32, 16, 36, true),
        ] {
            let (mesh, dx, dy) = make_mesh(nx, ny, nz, 2, half_window);
            let cfg = PipeJetNozzleConfig::subsonic(u_jet, r_pipe, t_amb, p_amb, half_window);
            let bc = PipeJetNozzleBc::new(&mesh, dx, dy, cfg);

            assert!(bc.n_active() > 0);
            let rel_area_err =
                (bc.effective_momentum_area() - bc.target_area()).abs() / bc.target_area();
            assert!(
                rel_area_err < 1e-12,
                "momentum area mismatch (nx={nx}, ny={ny}, half={half_window}): rel_err={rel_area_err:.3e}"
            );

            // Apply to uniform ambient state and verify discrete momentum flux matches ρ U_e² A_target.
            let n_tot = mesh.n_cells_total();
            let u0 = eos.prim_to_cons(&PrimVar::new(rho_amb, 0.0, 0.0, 0.0, p_amb, t_amb));
            let mut state = CfdState {
                u: vec![u0; n_tot],
                u0: vec![u0; n_tot],
                rhs: vec![ConsVar::ZERO; n_tot],
            };
            let por = PorosityField {
                eps: vec![1.0; n_tot],
                ..PorosityField::default()
            };

            bc.apply(&mut state, &por, &eos);

            let ng = mesh.n_ghost();
            let mut discrete_mom_flux = 0.0;
            for iy in 0..ny {
                for ix in 0..nx {
                    let c_g = mesh.idx_raw(ix + ng, iy + ng, ng + nz);
                    let prim = eos.cons_to_prim(&state.u[c_g]);
                    discrete_mom_flux += prim.rho * prim.w * prim.w * dx * dy;
                }
            }
            let exact_mom_flux = rho_amb * u_jet * u_jet * bc.target_area();
            let rel_mom_err = (discrete_mom_flux - exact_mom_flux).abs() / exact_mom_flux;
            assert!(
                rel_mom_err < 1e-12,
                "momentum flux mismatch (nx={nx}, ny={ny}, half={half_window}): rel_err={rel_mom_err:.3e}"
            );
        }
    }

    #[test]
    fn subsonic_pressure_extrapolation_floor_and_porosity_scaling() {
        let (mesh, dx, dy) = make_mesh(24, 24, 28, 2, false);
        let p_amb = 101_325.0;
        let t_jet = 293.0;
        let u_jet = 30.0;
        let cfg = PipeJetNozzleConfig::subsonic(u_jet, 0.00475, t_jet, p_amb, false);
        let bc = PipeJetNozzleBc::new(&mesh, dx, dy, cfg);
        let eos = IdealGas::air();

        let n_tot = mesh.n_cells_total();
        let rho_amb = p_amb / (R_GAS * t_jet);
        let u_amb = eos.prim_to_cons(&PrimVar::new(rho_amb, 0.0, 0.0, 0.0, p_amb, t_jet));
        let mut state = CfdState {
            u: vec![u_amb; n_tot],
            u0: vec![u_amb; n_tot],
            rhs: vec![ConsVar::ZERO; n_tot],
        };
        let mut por = PorosityField {
            eps: vec![1.0; n_tot],
            ..PorosityField::default()
        };

        // Pick first active column with elevated pressure & partial porosity,
        // and second active column with pressure below p_min floor.
        assert!(bc.n_active() >= 2);
        let c0 = bc.active_int_cells()[0];
        let c1 = bc.active_int_cells()[1];
        let eps0 = 0.72;
        let p0 = 115_000.0;
        por.eps[c0] = eps0;
        state.u[c0] =
            eos.prim_to_cons(&PrimVar::new(p0 / (R_GAS * t_jet), 0.0, 0.0, -5.0, p0, t_jet)) * eps0;

        let p_low = 0.2 * p_amb; // below default 0.5 * p_amb floor
        state.u[c1] = eos.prim_to_cons(&PrimVar::new(
            p_low / (R_GAS * t_jet),
            0.0,
            0.0,
            0.0,
            p_low,
            t_jet,
        ));

        bc.apply(&mut state, &por, &eos);

        let ng = bc.n_ghost();
        // Column 0: extrapolated p0, scaled by eps0 in all ghost layers.
        for g in 0..ng {
            let cg = bc.active_ghost_cells()[g];
            let prim = eos.cons_to_prim(&(state.u[cg] * (1.0 / eps0)));
            assert!((prim.p - p0).abs() < 1e-6);
            assert!((prim.rho - p0 / (R_GAS * t_jet)).abs() < 1e-10);
            assert!((prim.w + u_jet * bc.active_vel_scale()[0]).abs() < 1e-12);
        }
        // Column 1: floored at 0.5 * p_amb.
        let expected_p1 = 0.5 * p_amb;
        for g in 0..ng {
            let cg = bc.active_ghost_cells()[ng + g];
            let prim = eos.cons_to_prim(&state.u[cg]);
            assert!((prim.p - expected_p1).abs() < 1e-6);
            assert!((prim.rho - expected_p1 / (R_GAS * t_jet)).abs() < 1e-10);
            assert!((prim.w + u_jet * bc.active_vel_scale()[1]).abs() < 1e-12);
        }

        // Inactive corner cell on ZHi must remain completely untouched.
        let c_corner_ghost = mesh.idx_raw(ng, ng, ng + 28);
        assert_eq!(state.u[c_corner_ghost].rho, u_amb.rho);
        assert_eq!(eos.cons_to_prim(&state.u[c_corner_ghost]).w, 0.0);
    }

    #[test]
    fn supersonic_prescribed_pressure_ignores_interior_pressure() {
        let (mesh, dx, dy) = make_mesh(24, 24, 28, 2, false);
        let p_exit = 25_000.0;
        let t_exit = 210.0;
        let u_exit = 310.0;
        let cfg = PipeJetNozzleConfig::supersonic(u_exit, 0.00475, t_exit, p_exit, false);
        let bc = PipeJetNozzleBc::new(&mesh, dx, dy, cfg);
        let eos = IdealGas::air();

        let n_tot = mesh.n_cells_total();
        let u_amb = eos.prim_to_cons(&PrimVar::new(1.2, 0.0, 0.0, 0.0, 101_325.0, 293.0));
        let mut state = CfdState {
            u: vec![u_amb; n_tot],
            u0: vec![u_amb; n_tot],
            rhs: vec![ConsVar::ZERO; n_tot],
        };
        let por = PorosityField {
            eps: vec![1.0; n_tot],
            ..PorosityField::default()
        };

        bc.apply(&mut state, &por, &eos);

        let cg = bc.active_ghost_cells()[0];
        let prim = eos.cons_to_prim(&state.u[cg]);
        assert!((prim.p - p_exit).abs() < 1e-6);
        assert!((prim.rho - p_exit / (R_GAS * t_exit)).abs() < 1e-10);
        assert!((prim.w + u_exit * bc.active_vel_scale()[0]).abs() < 1e-11);
    }

    #[test]
    fn off_center_nozzle_and_dynamic_throttle_update() {
        let (mesh, dx, dy) = make_mesh(24, 24, 28, 2, false);
        let mut cfg = PipeJetNozzleConfig::subsonic(20.0, 0.006, 293.0, 101_325.0, false);
        cfg.center_xy = [0.015, -0.012];
        let mut bc = PipeJetNozzleBc::new(&mesh, dx, dy, cfg);

        let rel_area_err =
            (bc.effective_momentum_area() - bc.target_area()).abs() / bc.target_area();
        assert!(rel_area_err < 1e-12);

        // Mean centroid of active cells should lie near [0.015, -0.012].
        let mut sx = 0.0;
        let mut sy = 0.0;
        let mut sw = 0.0;
        for (&c_int, &scale) in bc.active_int_cells().iter().zip(bc.active_vel_scale().iter()) {
            let ctr = mesh.cell_centroid(c_int);
            sx += ctr[0] * scale;
            sy += ctr[1] * scale;
            sw += scale;
        }
        assert!((sx / sw - 0.015).abs() < dx);
        assert!((sy / sw + 0.012).abs() < dy);

        // Dynamic throttle update (e.g., rocket landing ramp) takes effect immediately.
        let eos = IdealGas::air();
        let n_tot = mesh.n_cells_total();
        let u_amb = eos.prim_to_cons(&PrimVar::new(1.2, 0.0, 0.0, 0.0, 101_325.0, 293.0));
        let mut state = CfdState {
            u: vec![u_amb; n_tot],
            u0: vec![u_amb; n_tot],
            rhs: vec![ConsVar::ZERO; n_tot],
        };
        let por = PorosityField {
            eps: vec![1.0; n_tot],
            ..PorosityField::default()
        };

        bc.u_jet = 45.0;
        bc.apply(&mut state, &por, &eos);
        let cg = bc.active_ghost_cells()[0];
        let prim = eos.cons_to_prim(&state.u[cg]);
        assert!((prim.w + 45.0 * bc.active_vel_scale()[0]).abs() < 1e-12);
    }

    #[test]
    fn soa_active_arrays_match_dense_grid_and_are_disjoint() {
        let (mesh, dx, dy) = make_mesh(8, 8, 10, 2, false);
        let cfg = PipeJetNozzleConfig::subsonic(30.0, 0.00475, 293.0, 101_325.0, false);
        let bc = PipeJetNozzleBc::new(&mesh, dx, dy, cfg);

        let dense_active = bc
            .vel_scale_grid()
            .iter()
            .filter(|&&s| s > ACTIVE_SCALE_EPS)
            .count();
        assert_eq!(bc.n_active(), dense_active);
        assert_eq!(bc.active_vel_scale().len(), bc.n_active());
        assert_eq!(bc.active_ghost_cells().len(), bc.n_active() * bc.n_ghost());

        // All ghost cell indices must be unique (atomic-free GPU parallel write safety).
        let unique_ghosts: HashSet<usize> = bc.active_ghost_cells().iter().copied().collect();
        assert_eq!(unique_ghosts.len(), bc.active_ghost_cells().len());

        // Coarse grid clamp is respected.
        for &s in bc.vel_scale_grid() {
            assert!(s <= cfg.max_vel_scale + 1e-15);
        }
    }

    #[test]
    fn plugin_overwrites_nozzle_footprint_after_ambient_boundary() {
        let p_amb = 101_325.0;
        let t_amb = 293.0;
        let rho_amb = p_amb / (R_GAS * t_amb);
        let cfg_mesh = UniformMeshConfig {
            nx: 16,
            ny: 16,
            nz: 16,
            ng: 2,
            bounds_lo: [-0.05, -0.05, -0.048],
            bounds_hi: [0.05, 0.05, 0.0762],
            ..Default::default()
        };
        let dx = 0.10 / 16.0;
        let dy = 0.10 / 16.0;
        let m = UniformMesh::from_config(&cfg_mesh);
        let bc = PipeJetNozzleBc::new(
            &m,
            dx,
            dy,
            PipeJetNozzleConfig::subsonic(30.0, 0.00475, t_amb, p_amb, false),
        );

        let mut bcs = BoundaryRegistry::default();
        let outlet = BackPressureOutlet {
            p_out: p_amb,
            r_gas: R_GAS,
        };
        bcs.set(BoundarySide::XLo, outlet);
        bcs.set(BoundarySide::XHi, outlet);
        bcs.set(BoundarySide::YLo, outlet);
        bcs.set(BoundarySide::YHi, outlet);
        bcs.set(BoundarySide::ZLo, SlipWall);
        bcs.set(BoundarySide::ZHi, outlet);

        let mut app = App::new();
        app.add_plugins(FieldDefaultPlugins { mesh: cfg_mesh })
            .add_plugins(CfdStatePlugin::new(move |_x: Vec3| {
                IdealGas::air().prim_to_cons(&PrimVar::new(rho_amb, 0.0, 0.0, 0.0, p_amb, t_amb))
            }))
            .add_plugins(IdealGasPlugin)
            .add_plugins(PorosityPlugin::pure_gas())
            .add_plugins(VolumeAveragedBoundaryPlugin::<UniformMesh>::new(bcs))
            .add_plugins(PipeJetNozzlePlugin::new(bc.clone()));
        app.prepare();
        {
            let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
            let mut por = reg.expect_mut::<PorosityField>("PorosityField");
            por.eps.fill(1.0);
        }
        app.run();

        let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
        let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
        let eos_res = app.get_resource_ref::<EosResource>().unwrap();
        let eos = eos_res.0.as_ref();
        let state = reg.expect::<CfdState>("CfdState");

        // Active nozzle ghost cells have downward jet velocity and ambient density/pressure.
        for (&cg, &scale) in bc
            .active_ghost_cells()
            .iter()
            .step_by(bc.n_ghost())
            .zip(bc.active_vel_scale().iter())
        {
            let prim = eos.cons_to_prim(&state.u[cg]);
            assert!(
                (prim.w + 30.0 * scale).abs() < 1e-10,
                "expected w={}, got {}",
                -30.0 * scale,
                prim.w
            );
            assert!((prim.p - p_amb).abs() < 1e-6);
            assert!((prim.rho - rho_amb).abs() < 1e-10);
        }
        // Ambient ZHi corner ghost cell stays at zero velocity from BackPressureOutlet.
        let ng = mesh.n_ghost();
        let c_amb = mesh.idx_raw(ng, ng, ng + 16);
        let prim_amb = eos.cons_to_prim(&state.u[c_amb]);
        assert!(
            prim_amb.w.abs() < 1e-12 && (prim_amb.p - p_amb).abs() < 1e-6,
            "expected ambient w=0, p={p_amb}, got prim_amb={prim_amb:?}"
        );
    }

    #[test]
    fn compressible_nozzle_state_choked_and_subsonic_npr() {
        let d_noz = 4.93e-3;
        let p_amb = 101_325.0;
        let t0 = 294.0;

        // Subsonic NPR < critical (~1.8929)
        let sub = CompressibleNozzleState::from_npr(1.2, d_noz, p_amb, t0);
        assert!(!sub.choked);
        assert!(sub.mach_e > 0.0 && sub.mach_e < 1.0);
        assert!((sub.p_e - p_amb).abs() < 1e-12);
        assert!((sub.thrust_n - sub.mdot_kg_s * sub.u_e).abs() < 1e-12);

        // Choked underexpanded NPR = 3.5
        let choked = CompressibleNozzleState::from_npr(3.5, d_noz, p_amb, t0);
        assert!(choked.choked);
        assert!((choked.mach_e - 1.0).abs() < 1e-12);
        assert!(choked.p_e > 1.8 * p_amb);
        assert!((choked.t_e - t0 / 1.2).abs() < 1e-12);
        let area = 0.25 * PI * d_noz * d_noz;
        let expected_j = choked.mdot_kg_s * choked.u_e + (choked.p_e - p_amb) * area;
        assert!((choked.thrust_n - expected_j).abs() / expected_j < 1e-14);
    }

    #[test]
    fn sonic_nozzle_bc_conserves_discrete_thrust_and_porosity_scaling() {
        let d_noz = 4.93e-3;
        let r_noz = 0.5 * d_noz;
        let p_amb = 101_325.0;
        let t0 = 294.0;
        let half_xy = 0.10;
        let cfg_mesh = UniformMeshConfig {
            nx: 24,
            ny: 24,
            nz: 32,
            ng: 2,
            bounds_lo: [-half_xy, -half_xy, -0.072],
            bounds_hi: [half_xy, half_xy, 55.0 * d_noz],
            ..Default::default()
        };
        let mesh = UniformMesh::from_config(&cfg_mesh);
        let dx = 2.0 * half_xy / 24.0;
        let eos = IdealGas::air();

        // Check both adapted (p_e == p_amb) and underexpanded (p_e > p_amb) sonic states.
        for noz in [
            CompressibleNozzleState::from_mdot(5.2e-3, d_noz, p_amb, t0),
            CompressibleNozzleState::from_mdot(8.5e-3, d_noz, p_amb, t0),
            CompressibleNozzleState::from_npr(3.5, d_noz, p_amb, t0),
        ] {
            let bc = SonicNozzleBc::new(&mesh, dx, dx, SonicNozzleConfig::new(noz, r_noz));
            assert!(bc.n_active() > 0);
            let rel_err = (bc.discrete_thrust_n() - noz.thrust_n).abs() / noz.thrust_n;
            assert!(
                rel_err < 1e-9,
                "discrete thrust mismatch: {} vs {} (rel={rel_err:.3e})",
                bc.discrete_thrust_n(),
                noz.thrust_n
            );

            // Disjoint ghost cells for GPU-safe writes.
            let unique_ghosts: HashSet<usize> = bc.active_ghost_cells().iter().copied().collect();
            assert_eq!(unique_ghosts.len(), bc.active_ghost_cells().len());

            // Verify applied ghost-cell state reproduces exact discrete thrust.
            let n_tot = mesh.n_cells_total();
            let rho_amb = p_amb / (R_GAS * t0);
            let u_amb = eos.prim_to_cons(&PrimVar::new(rho_amb, 0.0, 0.0, 0.0, p_amb, t0));
            let mut state = CfdState {
                u: vec![u_amb; n_tot],
                u0: vec![u_amb; n_tot],
                rhs: vec![ConsVar::ZERO; n_tot],
            };
            let mut por = PorosityField {
                eps: vec![1.0; n_tot],
                ..PorosityField::default()
            };
            bc.apply(&mut state, &por, &eos);

            let ng = mesh.n_ghost();
            let mut j_applied = 0.0;
            for iy in 0..24 {
                for ix in 0..24 {
                    let cg = mesh.idx_raw(ix + ng, iy + ng, ng + 32);
                    let prim = eos.cons_to_prim(&state.u[cg]);
                    j_applied += (prim.rho * prim.w * prim.w + (prim.p - p_amb)) * dx * dx;
                }
            }
            assert!(
                (j_applied - noz.thrust_n).abs() / noz.thrust_n < 1e-9,
                "applied thrust mismatch: {j_applied} vs {}",
                noz.thrust_n
            );

            // Verify porosity scaling on active column 0.
            let eps0 = 0.75;
            let c_int0 = bc.active_int_cells()[0];
            por.eps[c_int0] = eps0;
            bc.apply(&mut state, &por, &eos);
            let cg0 = bc.active_ghost_cells()[0];
            let prim0 = eos.cons_to_prim(&(state.u[cg0] * (1.0 / eps0)));
            assert!((prim0.w + noz.u_e * bc.active_vel_scale()[0]).abs() < 1e-10);
        }
    }

    #[test]
    fn sonic_nozzle_plugin_overwrites_footprint_after_ambient_boundary() {
        let d_noz = 4.93e-3;
        let r_noz = 0.5 * d_noz;
        let p_amb = 101_325.0;
        let t0 = 294.0;
        let rho_amb = p_amb / (R_GAS * t0);
        let cfg_mesh = UniformMeshConfig {
            nx: 16,
            ny: 16,
            nz: 16,
            ng: 2,
            bounds_lo: [-0.08, -0.08, -0.05],
            bounds_hi: [0.08, 0.08, 0.20],
            ..Default::default()
        };
        let dx = 0.16 / 16.0;
        let m = UniformMesh::from_config(&cfg_mesh);
        let noz = CompressibleNozzleState::from_mdot(8.5e-3, d_noz, p_amb, t0);
        let bc = SonicNozzleBc::new(&m, dx, dx, SonicNozzleConfig::new(noz, r_noz));

        let mut bcs = BoundaryRegistry::default();
        let outlet = BackPressureOutlet {
            p_out: p_amb,
            r_gas: R_GAS,
        };
        bcs.set(BoundarySide::XLo, outlet);
        bcs.set(BoundarySide::XHi, outlet);
        bcs.set(BoundarySide::YLo, outlet);
        bcs.set(BoundarySide::YHi, outlet);
        bcs.set(BoundarySide::ZLo, SlipWall);
        bcs.set(BoundarySide::ZHi, outlet);

        let mut app = App::new();
        app.add_plugins(FieldDefaultPlugins { mesh: cfg_mesh })
            .add_plugins(CfdStatePlugin::new(move |_x: Vec3| {
                IdealGas::air().prim_to_cons(&PrimVar::new(rho_amb, 0.0, 0.0, 0.0, p_amb, t0))
            }))
            .add_plugins(IdealGasPlugin)
            .add_plugins(PorosityPlugin::pure_gas())
            .add_plugins(VolumeAveragedBoundaryPlugin::<UniformMesh>::new(bcs))
            .add_plugins(SonicNozzlePlugin::new(bc.clone()));
        app.prepare();
        {
            let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
            let mut por = reg.expect_mut::<PorosityField>("PorosityField");
            por.eps.fill(1.0);
        }
        app.run();

        let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
        let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
        let eos_res = app.get_resource_ref::<EosResource>().unwrap();
        let eos = eos_res.0.as_ref();
        let state = reg.expect::<CfdState>("CfdState");

        for (&cg, &scale) in bc
            .active_ghost_cells()
            .iter()
            .step_by(bc.n_ghost())
            .zip(bc.active_vel_scale().iter())
        {
            let prim = eos.cons_to_prim(&state.u[cg]);
            assert!((prim.w + noz.u_e * scale).abs() < 1e-10);
        }
        let ng = mesh.n_ghost();
        let c_amb = mesh.idx_raw(ng, ng, ng + 16);
        let prim_amb = eos.cons_to_prim(&state.u[c_amb]);
        assert!(prim_amb.w.abs() < 1e-12 && (prim_amb.p - p_amb).abs() < 1e-6);
    }
}
