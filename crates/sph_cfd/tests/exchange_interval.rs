//! One exchange must give the parcels the impulse the gas lost, or stop.

use std::panic::{catch_unwind, AssertUnwindSafe};

use cfd_boundary::{BoundaryRegistry, Periodic, SlipWall, StructuredBoundaryPlugin};
use cfd_eos::{Eos, IdealGas};
use cfd_riemann::Hllc;
use cfd_solver::{CfdStatePlugin, IdealGasPlugin, IntegratorPlugin, SolverConfig, SolverPlugin};
use cfd_state::{CfdState, PrimVar};
use field_core::*;
use grass_app::prelude::*;
use sph_cfd::volfrac::*;

const RHO_S: f64 = 2650.0;
const CFD_DT: f64 = 1.0e-6;

fn build(law: GranularDragLaw, cfd_ticks: usize, sph_ticks: usize, sph_dt: f64) -> App {
    let hi = [0.04, 0.04, 0.08];
    let sph = build_sph_bed_app(&SphBedConfig {
        domain_min: [0.0; 3],
        domain_max: hi,
        boundary: ["periodic", "periodic", "fixed"],
        bin_size: 0.012,
        gravity_z: 0.0,
        material: SphBedMaterial {
            name: "s".into(),
            mu_s: 0.38,
            mu_2: 0.64,
            i0: 0.28,
            rho_s: RHO_S,
            rho_c: 1590.0,
            bulk_modulus: 1.0e5,
            poisson: 0.3,
            d_grain: 3.0e-4,
            restitution: 0.7,
        },
        inserts: vec![SphInsertBox {
            min: [0.0, 0.0, 0.02],
            max: [0.04, 0.04, 0.04],
            spacing: 0.005,
            frozen: false,
            rest_density: None,
        }],
        dt: sph_dt,
        run_steps: 1000,
        filename: "exchange_interval".into(),
        dump_dir: std::env::temp_dir()
            .join("sph_cfd_exchange_interval")
            .to_string_lossy()
            .into_owned(),
    });
    let mut bcs = BoundaryRegistry::default();
    for side in [
        BoundarySide::XLo,
        BoundarySide::XHi,
        BoundarySide::YLo,
        BoundarySide::YHi,
    ] {
        bcs.set(side, Periodic);
    }
    bcs.set(BoundarySide::ZLo, SlipWall);
    bcs.set(BoundarySide::ZHi, SlipWall);
    let mesh = UniformMeshConfig {
        nx: 4,
        ny: 4,
        nz: 8,
        ng: 2,
        bounds_lo: [0.0; 3],
        bounds_hi: hi,
        ..Default::default()
    };
    let mut cfd = App::new();
    cfd.add_plugins(FieldDefaultPlugins { mesh })
        .add_plugins(CfdStatePlugin::new(|_x: Vec3| {
            IdealGas::air().prim_to_cons(&PrimVar::new(1.2, 50.0, 0.0, 0.0, 1.0e5, 290.0))
        }))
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
                include_pressure_grad: false,
                ..Default::default()
            },
            law,
        ))
        .add_plugins(SolverPlugin::<UniformMesh>::new(SolverConfig {
            cfl: 0.4,
            fixed_dt: Some(CFD_DT),
            viscous: false,
        }));
    let pcfg = PorosityConfig {
        kernel: DepositionKernel::Trilinear,
        wrap: BoundaryWrap {
            periodic: [true, true, false],
        },
        eps_min: 0.1,
    };
    let parent = couple_sph_cfd_volfrac(sph, cfd, RHO_S, pcfg, cfd_ticks, sph_ticks);
    predeposit_initial_porosity(&parent, RHO_S, pcfg);
    parent
}

fn gas_momentum(parent: &App) -> f64 {
    inspect_subapp_resource(parent, "cfd", |mesh: &UniformMesh| {
        inspect_subapp_resource(parent, "cfd", |reg: &FieldRegistry| {
            let state = reg.expect::<CfdState>("CfdState");
            (0..mesh.n_cells_total())
                .filter(|&c| mesh.is_local_cell(c))
                .map(|c| state.u[c].rho_u * mesh.cell_volume(c))
                .sum()
        })
    })
}

fn parcel_impulse(parent: &App, interval: f64) -> f64 {
    inspect_subapp_resource(parent, "sph", |forces: &SphVolFracForces| {
        forces.forces.iter().map(|f| f.drag[0] * interval).sum()
    })
}

const DRAG: GranularDragLaw = GranularDragLaw::Gidaspow { diameter: 3.0e-4 };

fn equal_intervals_balance_the_impulse() {
    for (sph_ticks, sph_dt) in [(1, CFD_DT), (4, CFD_DT / 4.0)] {
        let mut parent = build(DRAG, 3, sph_ticks, sph_dt);
        for _ in 0..3 {
            let before = gas_momentum(&parent);
            parent.run();
            let lost = before - gas_momentum(&parent);
            let given = parcel_impulse(&parent, CFD_DT);
            assert!(lost > 0.0);
            assert!(
                (lost - given).abs() <= 1e-9 * lost,
                "lost {lost:e}, given {given:e}"
            );
        }
    }
}

fn unequal_intervals_stop() {
    for (label, cfd_ticks, sph_ticks, sph_dt) in [
        ("two CFD steps over an equal interval", 6, 1, 2.0 * CFD_DT),
        ("longer SPH interval", 3, 1, 1.5 * CFD_DT),
        ("unfinished CFD step", 2, 1, CFD_DT),
    ] {
        let mut parent = build(DRAG, cfd_ticks, sph_ticks, sph_dt);
        let error = catch_unwind(AssertUnwindSafe(|| {
            parent.run();
        }))
        .expect_err(label);
        let message = error.downcast_ref::<String>().expect(label);
        assert!(
            message.contains("one exchange advances CFD"),
            "{label}: {message}"
        );
    }
}

fn unequal_intervals_run_without_a_force_or_with_consent() {
    build(GranularDragLaw::Zero, 3, 2, CFD_DT).run();
    let mut parent = build(DRAG, 3, 2, CFD_DT);
    allow_unequal_exchange_intervals(&mut parent, "one gas step, two equal SPH steps");
    parent.run();
}

#[test]
fn exchange_interval_is_checked() {
    equal_intervals_balance_the_impulse();
    unequal_intervals_stop();
    unequal_intervals_run_without_a_force_or_with_consent();
}
