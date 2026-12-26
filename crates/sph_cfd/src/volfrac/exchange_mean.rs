//! Mean gas force over an exchange, for drivers that take many gas steps per exchange.

use super::*;

/// Time integrals of the parcel forces since the last [`take_exchange_mean`].
#[derive(Clone, Debug, Default)]
pub struct ExchangeMean {
    time: f64,
    gas: Vec<PointForce>,
    erosion: Vec<[f64; 3]>,
}

/// Collects [`ExchangeMean`] on the gas sub-App (TVD-RK3 only). Add it after the drag and
/// Shields plugins. The driver calls [`take_exchange_mean`] before each import.
pub struct ExchangeMeanPlugin;

impl Plugin for ExchangeMeanPlugin {
    fn build(&self, app: &mut App) {
        app.add_resource(ExchangeMean::default());
        app.add_update_system(collect_exchange_mean, MeshScheduleSet::PostFlux);
    }
}

fn collect_exchange_mean(
    solver: Res<SolverState>,
    forces: Res<InterphaseForceField>,
    sink: Option<Res<SubgridShieldsSinkField>>,
    mut mean: ResMut<ExchangeMean>,
) {
    if solver.rk_stage != RkStage::Third {
        return;
    }
    let dt = solver.dt;
    mean.time += dt;
    mean.gas.resize(forces.step_forces.len(), PointForce::default());
    for (sum, f) in mean.gas.iter_mut().zip(&forces.step_forces) {
        for d in 0..3 {
            sum.drag[d] += dt * f.drag[d];
            sum.pressure_grad[d] += dt * f.pressure_grad[d];
        }
    }
    if let Some(sink) = sink {
        mean.erosion.resize(sink.step_forces.len(), [0.0; 3]);
        for (sum, f) in mean.erosion.iter_mut().zip(&sink.step_forces) {
            for d in 0..3 {
                sum[d] += dt * f[d];
            }
        }
    }
}

/// Replace the force of the last gas step by the time mean since the last call, which the
/// next import hands to the parcels. Returns the gas time it covers \[s\].
pub fn take_exchange_mean(parent: &App) -> f64 {
    let mut taken = ExchangeMean::default();
    with_subapp_resource(parent, "cfd", |mean: &mut ExchangeMean| taken = std::mem::take(mean));
    let ExchangeMean { time, gas, erosion } = taken;
    assert!(time > 0.0, "no gas step since the last exchange");
    let scale = |v: [f64; 3]| v.map(|x| x / time);
    with_subapp_resource(parent, "cfd", |f: &mut InterphaseForceField| {
        assert_eq!(f.step_forces.len(), gas.len(), "the parcels changed within an exchange");
        f.step_forces.clear();
        f.step_forces.extend(gas.iter().map(|s| PointForce {
            drag: scale(s.drag),
            pressure_grad: scale(s.pressure_grad),
        }));
    });
    if !erosion.is_empty() {
        with_subapp_resource(parent, "cfd", |sink: &mut SubgridShieldsSinkField| {
            assert_eq!(sink.step_forces.len(), erosion.len());
            sink.step_forces.clear();
            sink.step_forces.extend(erosion.iter().map(|&s| scale(s)));
        });
    }
    time
}
