use cfd_state::{CfdState, EddyViscosity};
use cfd_turbulence::SstState;
use field_core::FieldData;
use sph_cfd::volfrac::{clamp_porous_bed_eddy_viscosity, damp_porous_bed_sst_state, PorosityField};

const THRESHOLD: f64 = 0.75;
const DENSE: f64 = 0.5;
const EXPOSED: f64 = 0.75;

fn fields(n: usize) -> (CfdState, PorosityField, SstState) {
    let mut state = CfdState::default();
    state.resize(n);
    let mut por = PorosityField::default();
    por.resize(n);
    let mut sst = SstState::default();
    sst.resize(n);
    (state, por, sst)
}

#[test]
fn exposure_histories_retain_only_the_final_exposed_run() {
    const N: usize = 256;
    let (mut state, mut por, mut sst) = fields(N);
    let mut eddy = EddyViscosity::default();
    eddy.resize(N);
    eddy.k.fill(0.0);
    eddy.mu_t.fill(0.0);
    for i in 0..N {
        let m = 1.0 + (i % 2) as f64;
        state.u[i].rho = m;
        sst.q[i].rho_k = m;
        sst.q[i].rho_omega = 4.0 * m;
    }

    for bit in (0..8).rev() {
        for i in 0..N {
            por.eps[i] = if i & (1 << bit) != 0 { EXPOSED } else { DENSE };
            let m = state.u[i].rho;
            sst.q[i].rho_k += m;
            sst.q[i].rho_omega += 2.0 * m;
            eddy.k[i] += 1.0;
            eddy.mu_t[i] += 3.0;
        }
        damp_porous_bed_sst_state(&por, &state, &mut sst, THRESHOLD, 1.0, 4.0);
        clamp_porous_bed_eddy_viscosity(&por, &mut eddy, THRESHOLD);
    }

    let mut counts = [0; 9];
    for i in 0..N {
        let m = state.u[i].rho;
        let age = sst.q[i].rho_k / m - 1.0;
        assert_eq!(age, f64::from(i.trailing_ones()), "history {i:08b}");
        counts[age as usize] += 1;
        assert_eq!(sst.q[i].rho_omega / m, 4.0 + 2.0 * age, "history {i:08b}");
        assert_eq!(eddy.k[i], age, "history {i:08b}");
        assert_eq!(eddy.mu_t[i], 3.0 * age, "history {i:08b}");
    }
    assert_eq!(counts, [128, 64, 32, 16, 8, 4, 2, 1, 1]);
}

#[test]
fn rotating_dense_cell_produces_centered_ring_autocorrelation() {
    const N: usize = 16;
    let (mut state, mut por, mut sst) = fields(N);
    for i in 0..N {
        state.u[i].rho = 1.0;
        sst.q[i].rho_k = 23.0;
        sst.q[i].rho_omega = 11.0;
    }

    for dense in 0..N {
        por.eps.fill(EXPOSED);
        por.eps[dense] = DENSE;
        for i in 0..N {
            sst.q[i].rho_k += state.u[i].rho;
        }
        damp_porous_bed_sst_state(&por, &state, &mut sst, THRESHOLD, 1.0, 4.0);
    }

    let k: [f64; N] = std::array::from_fn(|i| sst.q[i].rho_k / state.u[i].rho);
    let mean = k.iter().sum::<f64>() / N as f64;
    assert_eq!(mean, 8.5);
    let centered = k.map(|value| value - mean);
    for d in 0..N {
        let actual = (0..N)
            .map(|i| centered[i] * centered[(i + d) % N])
            .sum::<f64>()
            / N as f64;
        let expected = 255.0 / 12.0 - (d * (N - d)) as f64 / 2.0;
        assert!(
            (actual - expected).abs() <= 1e-12,
            "lag {d}: {actual} != {expected}"
        );
    }
}
