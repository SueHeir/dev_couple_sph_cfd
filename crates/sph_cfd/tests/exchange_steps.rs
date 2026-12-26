use sph_cfd::volfrac::exchange_steps;

#[test]
fn covers_whole_bed_steps() {
    for (couple_dt, dt, steps, covered) in [
        (5.0e-3, 3.0e-4, 17, 5.1e-3),
        (5.0e-3, 6.0e-5, 83, 4.98e-3),
        (5.0e-3, 4.0e-5, 125, 5.0e-3),
        (1.0e-5, 3.0e-4, 1, 3.0e-4),
    ] {
        let (n, t) = exchange_steps(couple_dt, dt);
        assert_eq!(n, steps);
        assert!((t - covered).abs() < 1e-15, "{t} s instead of {covered} s");
    }
}
