use sph_cfd::bed::{bed_fluid_force_z, measure_umf, Parcel};
use sph_cfd::drag::SeamMode;

const EPS_BED: f64 = 3.0 / 8.0;
const MU: f64 = 1.0 / 150.0;
const ERGUN: SeamMode = SeamMode {
    macdonald: false,
    omit_pressure_grad: false,
    corrupt_eps_power: false,
};

fn bed(volumes: [f64; 2]) -> ([Parcel; 2], [f64; 2]) {
    let parcels = std::array::from_fn(|i| Parcel {
        center: [0.0, 0.0, i as f64],
        v_solid: volumes[i],
    });
    (parcels, volumes.map(|v| 1.0 - v / 4.0))
}

fn assert_close(actual: f64, expected: f64) {
    assert!(
        (actual - expected).abs() <= 1e-12,
        "expected {expected}, got {actual}"
    );
}

#[test]
fn pressure_load_sums_local_voidage_contributions() {
    let (parcels, eps) = bed([2.0, 3.0]);
    let load = |mode| {
        bed_fluid_force_z(
            &parcels,
            &eps,
            &[0, 1],
            EPS_BED,
            3.0 / 8.0,
            1.0,
            MU,
            1.0,
            1.0,
            mode,
        )
    };
    let full = load(ERGUN);
    let without_pressure = load(SeamMode {
        omit_pressure_grad: true,
        ..ERGUN
    });
    assert_close(full, 73.0);
    assert_close(without_pressure, 24.75);

    // At unit interstitial speed the pressure load is V_s (r² + 7r/4), r = (1-ε)/ε.
    let pressure = |v: f64, r: f64| v * (r * r + 1.75 * r);
    let first = pressure(2.0, 1.0);
    let second = pressure(3.0, 3.0);
    assert_close(first, 5.5);
    assert_close(second, 42.75);
    assert_close(full - without_pressure, first + second);
}

#[test]
fn uniform_redistribution_raises_onset_at_fixed_weight_and_bulk_voidage() {
    let onset = |volumes| {
        let (parcels, eps) = bed(volumes);
        measure_umf(
            &parcels,
            &eps,
            &[0, 1],
            EPS_BED,
            1.0,
            73.0 / 5.0,
            MU,
            1.0,
            1.0,
            ERGUN,
        )
    };
    let contrast = onset([2.0, 3.0]);
    let uniform = onset([2.5, 2.5]);
    let a: f64 = 14.0 / 3.0;
    let b: f64 = 40.0 / 9.0;
    let x = ((b * b + 4.0 * a * (68.0 / 5.0)).sqrt() - b) / (2.0 * a);
    assert_close(contrast, 3.0 / 8.0);
    assert_close(uniform, EPS_BED * x);
    assert!(uniform > contrast);
}
