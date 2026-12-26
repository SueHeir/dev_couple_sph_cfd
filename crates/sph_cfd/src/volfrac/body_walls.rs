//! Keeps the second-order porous flux from pushing gas through immersed bodies.

use cfd_state::{ConsVar, SolidMask};
use field_core::{FieldRegistry, MeshScheduleSet, StructuredMesh, UniformMesh};
use grass_app::prelude::*;
use grass_scheduler::{Res, ResMut};

use super::IntrinsicMusclSlopes;

/// Gives [`super::VolumeAveragedMusclPlugin`] plain mirrored states at body faces.
///
/// A wall cell inside a body holds the mirror of the gas outside. Reconstructing either side
/// breaks that symmetry, so gas crosses the wall. This drops the slope across every face
/// between gas and body, on both sides of it. `cfd_ibm::MovingBodyIbmPlugin` evaluates
/// these faces the same way for its nozzle correction and its budget.
///
/// # Panics
///
/// When built before the flux plugin: it would then run first and change nothing.
#[derive(Clone, Copy, Debug, Default)]
pub struct BodyWallPlugin;

impl Plugin for BodyWallPlugin {
    fn build(&self, app: &mut App) {
        assert!(
            app.get_resource_ref::<IntrinsicMusclSlopes>().is_some(),
            "add BodyWallPlugin after VolumeAveragedMusclPlugin; before it, bodies would leak"
        );
        app.add_update_system(drop_slopes_at_body_faces, MeshScheduleSet::PreFlux);
    }
}

fn drop_slopes_at_body_faces(
    mesh: Res<UniformMesh>,
    reg: Res<FieldRegistry>,
    mut slopes: ResMut<IntrinsicMusclSlopes>,
) {
    let mask = reg.expect::<SolidMask>("SolidMask not registered");
    let ng = mesh.n_ghost();
    let dims = mesh.dims();
    // The first ghost layer too: a neighbouring rank reconstructs from the same slopes.
    let lo = ng - 1;
    let hi = dims.map(|n| n + ng);
    for k in lo..=hi[2] {
        for j in lo..=hi[1] {
            for i in lo..=hi[0] {
                let c = mesh.idx_raw(i, j, k);
                for axis in 0..3 {
                    let mut at = [i, j, k];
                    let reaches = |at: [usize; 3]| mask.solid[mesh.idx_raw(at[0], at[1], at[2])];
                    at[axis] += 1;
                    let above = at[axis] < dims[axis] + 2 * ng && reaches(at) != mask.solid[c];
                    at[axis] -= 2;
                    let below = reaches(at) != mask.solid[c];
                    if above || below {
                        slopes.0[c][axis] = ConsVar::ZERO;
                    }
                }
            }
        }
    }
}
