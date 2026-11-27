//! Exploration of 2026-11-27 (step 2 of the uniform AC field, DEC-52), kept as a record: an
//! isolated plate driven by the uniform field, its dipole's response χ(ω) fitted over whole
//! periods, against the lumped Drude model χ = α/(1 + iωα/(Aσ(ω))) (α the continuum's static
//! polarizability, prototypes/uniform_field/dh_plate.py; σ(ω) the Boltzmann equation's,
//! common::mobility). It ran as temporary tests appended to crates/physics/tests/uniform_field.rs
//! (`cargo test --release -p physics --test uniform_field u4_explore -- --ignored --nocapture`).
//!
//! Results. u4 (the tests' metal, U2's plate 12 × 6, E₀ 0.1, 10 periods from t = 8): |χ| 15.1,
//! 12.4, 7.53, 4.30, 2.36 at ω = 0.5, 1, 2, 3, 5 against the lumped 15.4, 13.2, 8.06, 4.92,
//! 2.26 (2-13 %; overdamped, no peak: ω_r τ ≈ 0.5). u5 (a level candidate: 16 × 16, density 8,
//! thermal speed 2, ℓ 4, 25 per area; ω_p = 10, the lumped resonance ~7 with Q ~ 6): at E₀
//! 0.05 the macroparticles' thermal dipole (~7, each carrying 0.32) swamped the response; at
//! E₀ 0.5 over 20 periods |χ| 52, 89, 141, 128, 84, 78, 89, 71, 29 at ω = 3, 5, 6, 6.5, 7, 7.5,
//! 8, 9, 11 against the lumped 52, 86, 145, 209, 242, 169, 110, 59, 28: the peak at ω ≈ 6-6.5
//! (purely out of phase at 6.5), Q ~ 3 instead of 6 (wall scattering at ℓ = L/4, the strong
//! drive), the lumped model right off resonance.
//!
//! Superseded (2026-11-28) by U4 (`u4_a_plate_driven_across_its_response` in
//! crates/physics/tests/uniform_field.rs; PHYSICS.md §2.11): the reading above was wrong. The
//! broad peak is the square's band of modes (its corners), not wall scattering or the drive's
//! strength (linear: the same at half the drive); the kinetic theory of the same metal
//! (prototypes/uniform_field/kinetic.py) reproduces the measured χ(ω) within 2.5 %, where the
//! one-pole model misses the peak by 70 %.

/// An isolated plate `size` (w × b) of a metal of charge density `density`, thermal speed
/// `v_t`, mean free path `ell`, `per_area` carriers per area, in `E₀ sin ωt` along x. Its
/// dipole's response `χ = (S + iC)/E₀` from `p ≈ S sin ωt + C cos ωt` over whole periods from
/// `t0` (so `p = Im(χ E₀ e^{iωt})`).
#[allow(clippy::too_many_arguments)]
fn driven_plate(
    w: f64,
    b: f64,
    density: f64,
    v_t: f64,
    ell: f64,
    per_area: f64,
    dt: f64,
    e0: f64,
    omega: f64,
    t0: f64,
    periods: f64,
) -> (f64, f64) {
    const A: f64 = 0.00125;
    let (lo, hi) = (DVec3::ZERO, DVec3::new(w, b, 0.0));
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    let count = libm::round(w * b / (2.0 * A * ell)) as usize;
    let cores = Lattice::random_cores(lo, hi, count, A, 31);
    let material = physics::lattice::Material {
        background: density,
        core_radius: A,
        charge_per_mass: -1.0,
        thermal_speed: v_t,
    };
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    let carriers = libm::round(w * b * per_area) as usize;
    let lattice = Lattice::new(lo, hi, material, cores, carriers, 47);
    let centre = 0.5 * (lo + hi);
    let tube = Tube {
        arena: Some((lo - DVec3::new(2.0, 2.0, 0.0), hi + DVec3::new(2.0, 2.0, 0.0))),
        e_wave: Some(UniformWave {
            waveform: Waveform::Sine {
                offset: 0.0,
                amplitude: e0,
                omega,
                phase: 0.0,
            },
            direction: DVec3::new(1.0, 0.0, 0.0),
            origin: centre,
        }),
        lattices: vec![lattice],
        ..Tube::new(
            common::small_floating_electrode(lo - DVec3::new(40.0, 40.0, 0.0)),
            0.05,
            dt,
        )
    };
    let t1 = t0 + periods * std::f64::consts::TAU / omega;
    let mut s = tube.state();
    let (mut ss, mut cc, mut n) = (0.0, 0.0, 0.0);
    while s.t < t1 {
        tube.step(&mut s);
        if s.t < t0 {
            continue;
        }
        let p: f64 = s.x.iter().zip(&s.charge).map(|(x, q)| q * (x.x - centre.x)).sum();
        ss += p * libm::sin(omega * s.t);
        cc += p * libm::cos(omega * s.t);
        n += 1.0;
    }
    (2.0 * ss / n / e0, 2.0 * cc / n / e0)
}

/// Exploration (temporary): U2's plate driven at several frequencies, against the lumped
/// Drude model `χ = α/(1 + iωα/(A σ(ω)))` with the continuum's α and the Boltzmann σ(ω).
#[test]
#[ignore = "exploration"]
fn u4_explore() {
    let kappa = 2.0; // 1/ℓ, ℓ = 0.5
    let alpha = DEBYE_HUCKEL_MOMENT;
    let area = 72.0;
    for omega in [0.5, 1.0, 2.0, 3.0, 5.0] {
        let (re, im) = driven_plate(12.0, 6.0, 1.0, 1.0, 0.5, 200.0, 0.02, 0.1, omega, 8.0, 10.0);
        let sigma = common::mobility(kappa, omega);
        // χ = α / (1 + iωα/(Aσ)).
        let z = common::Complex64::new(0.0, omega * alpha) / (sigma * area);
        let chi = common::Complex64::new(alpha, 0.0) / (common::Complex64::new(1.0, 0.0) + z);
        println!("ω {omega}: measured χ = {re:.3} {im:+.3}i (|χ| {:.3}), lumped {:.3} {:+.3}i (|χ| {:.3})",
            (re * re + im * im).sqrt(), chi.re, chi.im, (chi.re * chi.re + chi.im * chi.im).sqrt());
    }
}

/// Exploration (temporary): a plate 16 × 16 of a dense metal with a long free path (density 8,
/// thermal speed 2, ℓ 4: ω_p = 10, its lumped resonance ~7, ω_r τ ~ 6) driven across its
/// resonance, against the lumped model (the continuum's α 42.44, the Boltzmann σ(ω) scaled to
/// the thermal speed: `μ_v(κ, ω) = μ₁(κ, ω/v)/v`).
#[test]
#[ignore = "exploration"]
fn u5_explore() {
    let (kappa, v_t, density, alpha, area) = (0.25, 2.0, 8.0, 42.44, 256.0);
    for omega in [3.0, 5.0, 6.0, 6.5, 7.0, 7.5, 8.0, 9.0, 11.0] {
        let (re, im) = driven_plate(16.0, 16.0, density, v_t, 4.0, 25.0, 0.02, 0.5, omega, 8.0, 20.0);
        let sigma = common::mobility(kappa, omega / v_t) * (density / v_t);
        let z = common::Complex64::new(0.0, omega * alpha) / (sigma * area);
        let chi = common::Complex64::new(alpha, 0.0) / (common::Complex64::new(1.0, 0.0) + z);
        println!("ω {omega}: measured |χ| {:.2} ({re:.2} {im:+.2}i), lumped |χ| {:.2} ({:.2} {:+.2}i)",
            (re * re + im * im).sqrt(), (chi.re * chi.re + chi.im * chi.im).sqrt(), chi.re, chi.im);
    }
}
