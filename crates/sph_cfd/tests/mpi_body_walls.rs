//! Immersed bodies must not leak gas or hide a loss under the porous flux, at either order.
//!
//! ```bash
//! cargo test -p sph_cfd --features mpi-routing --test mpi_body_walls --no-run
//! mpirun -np 4 <test-bin> --nocapture
//! ```

use cfd_boundary::{BoundaryRegistry, SlipWall};
use cfd_eos::{Eos, IdealGas};
use cfd_ibm::{
    FreshCellPolicy, IbmBudget, MovingBodyIbmPlugin, MovingNozzle, MovingRigidBody,
    NozzleStateSpec, PrescribedMotion, RigidBodyShape,
};
use cfd_riemann::Hllc;
use cfd_solver::{
    CfdStatePlugin, IdealGasPlugin, IntegratorPlugin, SolverConfig, SolverPlugin, SolverState,
};
use cfd_state::{CfdState, ConsVar, PrimVar, SolidWallThermal};
use field_core::*;
use grass_app::prelude::*;
use grass_scheduler::Res;
use sph_cfd::volfrac::*;

const P: f64 = 1_000.0;
const T: f64 = 250.0;
const DT: f64 = 5.0e-6;
/// Share of one cell's gas that the deliberate loss removes on every stage.
const LOSS: f64 = 1.0e-8;

#[derive(Clone, Copy, PartialEq)]
enum Flux {
    First,
    Second,
    /// Second order without [`BodyWallPlugin`].
    SecondOpenWalls,
}

#[derive(Clone, Copy)]
struct Case {
    flux: Flux,
    shape: RigidBodyShape,
    velocity: Vec3,
    nozzle: bool,
    loss: bool,
}

fn lose_mass(mesh: Res<UniformMesh>, reg: Res<FieldRegistry>, solver: Res<SolverState>) {
    let mut state = reg.expect_mut::<CfdState>("CfdState");
    let c = mesh.idx_raw(3, 3, 3);
    let rho = state.u[c].rho;
    state.rhs[c].rho -= LOSS * rho / solver.dt;
}

/// Wind of 100 m/s past a body in a sealed box, 100 steps. Returns the summed budget.
fn run(comm: &CommHandle, case: Case) -> IbmBudget {
    let gas =
        |u: f64| IdealGas::air().prim_to_cons(&PrimVar::new(P / (R_GAS * T), u, 0.0, 0.0, P, T));
    let mesh = UniformMeshConfig {
        nx: 16,
        ny: 16,
        nz: 16,
        ng: 2,
        bounds_lo: [-0.6; 3],
        bounds_hi: [0.6; 3],
        ..Default::default()
    };
    let mut bcs = BoundaryRegistry::default();
    for side in [
        BoundarySide::XLo,
        BoundarySide::XHi,
        BoundarySide::YLo,
        BoundarySide::YHi,
        BoundarySide::ZLo,
        BoundarySide::ZHi,
    ] {
        bcs.set(side, SlipWall);
    }
    let body = MovingRigidBody::new(
        0,
        case.shape,
        PrescribedMotion::ConstantVelocity {
            x0: [0.0; 3],
            velocity: case.velocity,
            angle_z: 0.0,
            omega_z: 0.0,
        },
    );
    let nozzle = MovingNozzle::new(
        0,
        [0.0, 0.0, -0.22],
        [0.0, 0.0, -1.0],
        0.08,
        NozzleStateSpec::TotalConditions {
            p0: 9_500.0,
            t0: 1_800.0,
            mach_exit: 2.0,
        },
    )
    .into_3d();
    let mut app = App::new();
    app.add_plugins(CommPlugin)
        .add_plugins(FieldRegistryPlugin)
        .add_plugins(UniformMeshPlugin::new(mesh))
        .add_plugins(CfdStatePlugin::new(move |_x: Vec3| gas(100.0)))
        .add_plugins(IdealGasPlugin)
        .add_plugins(PorosityPlugin::pure_gas())
        .add_plugins(VolumeAveragedBoundaryPlugin::<UniformMesh>::new(bcs))
        .add_plugins(IntegratorPlugin::rk3());
    if case.flux == Flux::First {
        app.add_plugins(VolumeAveragedFluxPlugin::<UniformMesh>::new(Hllc));
    } else {
        app.add_plugins(VolumeAveragedMusclPlugin::<UniformMesh>::new(
            Hllc,
            IntrinsicLimiter::Minmod,
        ));
    }
    app.add_plugins(
        MovingBodyIbmPlugin::new(vec![body], gas(0.0))
            .with_nozzles(if case.nozzle { vec![nozzle] } else { vec![] })
            .with_fresh_cell_policy(FreshCellPolicy::NormalInterpolated)
            .with_wall_thermal(SolidWallThermal::MovingAdiabatic),
    );
    if case.flux == Flux::Second {
        app.add_plugins(BodyWallPlugin);
    }
    if case.loss {
        app.add_update_system(lose_mass, MeshScheduleSet::PostFlux);
    }
    app.add_plugins(SolverPlugin::<UniformMesh>::new(SolverConfig {
        cfl: 0.3,
        fixed_dt: Some(DT),
        viscous: false,
    }));
    app.prepare();
    for _ in 0..3 * 100 {
        app.run();
    }
    let mut b = *app.get_resource_ref::<IbmBudget>().unwrap();
    let sum = |u: ConsVar| {
        ConsVar::new(
            comm.all_reduce_sum(u.rho),
            comm.all_reduce_sum(u.rho_u),
            comm.all_reduce_sum(u.rho_v),
            comm.all_reduce_sum(u.rho_w),
            comm.all_reduce_sum(u.rho_e),
        )
    };
    for field in [
        &mut b.initial_fluid,
        &mut b.current_fluid,
        &mut b.domain_boundary_flux,
        &mut b.ibm_wall_flux,
        &mut b.nozzle_flux,
        &mut b.covered_removed,
        &mut b.fresh_added,
        &mut b.redistributed,
    ] {
        *field = sum(*field);
    }
    b.n_covered_total = comm.all_reduce_sum(b.n_covered_total as f64) as u64;
    b
}

/// Relative mass and energy error of the budget.
fn closure(b: &IbmBudget) -> f64 {
    let e = b.closure_error();
    (e.rho.abs() / b.initial_fluid.rho).max(e.rho_e.abs() / b.initial_fluid.rho_e)
}

fn mass_change(b: &IbmBudget) -> f64 {
    (b.current_fluid.rho / b.initial_fluid.rho - 1.0).abs()
}

/// A plate across the whole box, its faces on cell faces.
const PLATE: RigidBodyShape = RigidBodyShape::RoundedBox2D {
    half_extents: [0.15, 5.0],
    corner_radius: 0.0,
};
const SPHERE: RigidBodyShape = RigidBodyShape::Sphere { radius: 0.22 };

#[test]
fn bodies_do_not_leak_and_the_budget_shows_a_loss() {
    let comm = CommHandle::new();
    let say = |text: String| {
        if comm.is_root() {
            println!("np={} {text}", comm.size());
        }
    };
    let still_plate = |flux| Case {
        flux,
        shape: PLATE,
        velocity: [0.0; 3],
        nozzle: false,
        loss: false,
    };
    for (name, flux) in [("first order", Flux::First), ("second order", Flux::Second)] {
        let change = mass_change(&run(&comm, still_plate(flux)));
        say(format!(
            "{name}, plate at rest: gas mass changes by {change:.1e}"
        ));
        assert!(
            change < 1e-12,
            "{name}: gas crosses a plate at rest, {change:e}"
        );

        for (what, shape, velocity, nozzle) in [
            ("sphere at rest", SPHERE, [0.0; 3], false),
            ("sphere at rest with nozzle", SPHERE, [0.0; 3], true),
            (
                "moving sphere with nozzle",
                SPHERE,
                [0.0, 0.0, -180.0],
                true,
            ),
            ("moving plate", PLATE, [180.0, 0.0, 0.0], false),
        ] {
            let case = |loss| Case {
                flux,
                shape,
                velocity,
                nozzle,
                loss,
            };
            let clean = run(&comm, case(false));
            let lossy = closure(&run(&comm, case(true)));
            let moved = velocity != [0.0; 3];
            assert_eq!(moved, clean.n_covered_total > 0);
            say(format!(
                "{name}, {what}: budget closes to {:.1e}, with a loss {lossy:.1e}; through the walls {:.2e} of the gas",
                closure(&clean),
                clean.ibm_wall_flux.rho / clean.initial_fluid.rho
            ));
            assert!(
                closure(&clean) < 1e-12,
                "{name}, {what}: {:e}",
                closure(&clean)
            );
            assert!(
                lossy > 1e-11,
                "{name}, {what}: the loss is hidden, {lossy:e}"
            );
        }
    }
    let open = run(&comm, still_plate(Flux::SecondOpenWalls));
    say(format!(
        "second order without BodyWallPlugin: gas mass changes by {:.1e}, budget error {:.1e}",
        mass_change(&open),
        closure(&open)
    ));
    assert!(mass_change(&open) > 1e-9 && closure(&open) > 1e-9);

    let too_early = std::panic::catch_unwind(|| {
        App::new().add_plugins(BodyWallPlugin);
    });
    assert!(too_early.is_err(), "BodyWallPlugin must refuse to come before the flux");
    comm.finalize();
}
