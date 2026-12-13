use sph_cfd::volfrac::floor_guard::{enforce_floor_z_guard_soa, enforce_floor_z_guard_vec3};

#[test]
fn soa_reflection_delivers_vertical_impulse_and_dissipates_energy_once() {
    let masses = [2.0, 3.0];
    let free = [0.0; 2];
    let mut z = [-0.5, -0.25];
    let incoming = [-4.0, -2.0];
    let mut vz = incoming;

    let hits = enforce_floor_z_guard_soa(&mut z, &mut vz, &free, 0.0, 0.5);
    assert_eq!(hits, 2);
    assert_eq!(z, [0.0; 2]);

    let mut impulse = 0.0;
    let mut energy_loss = 0.0;
    for (i, mass) in masses.iter().enumerate() {
        impulse += mass * (vz[i] - incoming[i]);
        energy_loss += 0.5 * mass * (incoming[i].powi(2) - vz[i].powi(2));
    }
    assert_eq!(impulse, 21.0);
    assert_eq!(energy_loss, 16.5);

    let reflected = vz;
    let hits = enforce_floor_z_guard_soa(&mut z, &mut vz, &free, 0.0, 0.5);
    assert_eq!(hits, 0);
    assert_eq!(vz, reflected);
}

#[test]
fn vec3_unit_masses_receive_angular_impulse_without_tangential_change() {
    let initial_pos = [[2.0, -1.0, -0.25], [-2.0, 3.0, -0.5]];
    let incoming = [[1.5, -2.0, -4.0], [-0.5, 3.0, -8.0]];
    let mut pos = initial_pos;
    let mut vel = incoming;

    let hits = enforce_floor_z_guard_vec3(&mut pos, &mut vel, &[0.0; 2], 0.0, 0.25);
    assert_eq!(hits, 2);

    let mut horizontal = [0.0; 2];
    let mut angular = [0.0; 3];
    for (i, [x, y, z]) in initial_pos.into_iter().enumerate() {
        assert_eq!(pos[i], [x, y, 0.0]);
        assert_eq!(vel[i][..2], incoming[i][..2]);
        let [dpx, dpy, dpz] = std::array::from_fn(|k| vel[i][k] - incoming[i][k]);
        horizontal[0] += dpx;
        horizontal[1] += dpy;
        angular[0] += y * dpz - z * dpy;
        angular[1] += z * dpx - x * dpz;
        angular[2] += x * dpy - y * dpx;
    }
    assert_eq!(horizontal, [0.0; 2]);
    assert_eq!(angular, [25.0, 10.0, 0.0]);
}
