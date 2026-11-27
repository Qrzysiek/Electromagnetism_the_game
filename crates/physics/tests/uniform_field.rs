//! Validation of the uniform electric field (`physics::tube::UniformWave`, PHYSICS.md §2.11,
//! *A uniform field*; DEC-52): the electrodes' response against the exact conductor in a
//! uniform field, its symmetries, and an isolated metal's screening and polarization.

use physics::DVec3;
use physics::bem::Bias;
use physics::circuit::Waveform;
use physics::lattice::Lattice;
use physics::tube::{Tube, UniformWave};
use physics::zinv::{Electrode, Electrodes, Section};
use rayon::prelude::*;

mod common;
use common::Complex64;

/// A tube of `electrodes` in the uniform field `f ê` (DC), its potential 0 at `origin`, stepped
/// once (the floating electrodes take their potentials in the step).
fn in_field(electrodes: Electrodes, f: f64, direction: DVec3, origin: DVec3) -> (Tube, Vec<f64>) {
    let tube = Tube {
        e_wave: Some(UniformWave {
            waveform: Waveform::Dc(f),
            direction,
            origin,
        }),
        ..Tube::new(electrodes, 0.05, 0.01)
    };
    let mut s = tube.state();
    tube.step(&mut s);
    let sigma = tube.surface_density(&s);
    (tube, sigma)
}

/// The electrodes' surface charge's dipole moment about `about` and its net charge (per unit
/// length).
fn moment(tube: &Tube, sigma: &[f64], about: DVec3) -> (DVec3, f64) {
    let (mut p, mut q) = (DVec3::ZERO, 0.0);
    for ((a, b), s) in tube.electrodes.segments.iter().zip(sigma) {
        let dq = s * (*b - *a).length();
        p += (0.5 * (*a + *b) - about) * dq;
        q += dq;
    }
    (p, q)
}

fn rod(radius: f64, bias: Bias, segment: f64) -> Electrodes {
    Electrodes::new(
        vec![Electrode {
            section: Section::Circle {
                center: DVec3::ZERO,
                radius,
            },
            bias,
        }],
        &[],
        segment,
    )
}

/// U1, a conducting rod in a uniform field: floating (no net charge) in `E₀ x̂`, its surface
/// charge `σ = E₀ cos θ / 2π` (the exterior potential `−E₀ (r − a²/r) cos θ`; k = 1), a dipole
/// `p = E₀ a²/2` along the field, no net charge, and potential 0 (the field's 0 at its
/// centre). Required: `p` within 0.5 % (the electrodes' mesh: a 126-gon of segments 0.1 on a
/// radius 2, collocated at the midpoints; the electrodes' own solves are held to this),
/// the net charge below 1e-9 of `a E₀`, the potential below 1e-9 of `a E₀`. Its symmetries,
/// exactly: the field reversed reverses `p` bit for bit, doubled doubles it (a linear
/// response computed linearly), and turned a quarter turn turns `p` with it (the 126-gon is
/// not symmetric under a quarter turn: within the mesh's 0.5 %). A grounded rod gives the
/// same (by symmetry it draws no charge in a field whose potential is 0 at its centre).
#[test]
fn u1_a_rod_in_a_uniform_field() {
    let (a, e0, seg) = (2.0, 1.0, 0.1);
    let x = DVec3::new(1.0, 0.0, 0.0);
    let (tube, sigma) = in_field(rod(a, Bias::Charge(0.0), seg), e0, x, DVec3::ZERO);
    let (p, q) = moment(&tube, &sigma, DVec3::ZERO);
    let exact = 0.5 * e0 * a * a;
    let error = p.x / exact - 1.0;
    println!(
        "U1: p = ({:.6}, {:.2e}) against {exact}: {:.2e}; net charge {q:.2e}; {} segments",
        p.x,
        p.y,
        error,
        tube.electrodes.segments.len()
    );
    common::measured("U1.error_percent", 100.0 * error.abs(), 2);
    assert!(error.abs() < 5e-3, "p {:.6} against {exact}", p.x);
    assert!(q.abs() < 1e-9 * a * e0, "net charge {q:e}");
    assert!(p.y.abs() < 1e-9 * exact, "p across the field {:e}", p.y);
    let mut s = tube.state();
    tube.step(&mut s);
    assert!(
        s.potentials[0].abs() < 1e-9 * a * e0,
        "potential {:e}",
        s.potentials[0]
    );

    // Reversed and doubled: exactly.
    let (t2, s2) = in_field(rod(a, Bias::Charge(0.0), seg), -e0, x, DVec3::ZERO);
    let (p2, _) = moment(&t2, &s2, DVec3::ZERO);
    assert_eq!(
        p2.x.to_bits(),
        (-p.x).to_bits(),
        "reversed: {} against {}",
        p2.x,
        -p.x
    );
    let (t3, s3) = in_field(rod(a, Bias::Charge(0.0), seg), 2.0 * e0, x, DVec3::ZERO);
    let (p3, _) = moment(&t3, &s3, DVec3::ZERO);
    assert_eq!(
        p3.x.to_bits(),
        (2.0 * p.x).to_bits(),
        "doubled: {} against {}",
        p3.x,
        2.0 * p.x
    );
    // A quarter turn.
    let y = DVec3::new(0.0, 1.0, 0.0);
    let (t4, s4) = in_field(rod(a, Bias::Charge(0.0), seg), e0, y, DVec3::ZERO);
    let (p4, _) = moment(&t4, &s4, DVec3::ZERO);
    println!("U1: turned, p = ({:.2e}, {:.6})", p4.x, p4.y);
    common::measured("U1.turned_percent", 100.0 * (p4.y / exact - 1.0).abs(), 2);
    assert!(
        (p4.y / exact - 1.0).abs() < 5e-3 && p4.x.abs() < 1e-9 * exact,
        "turned: {p4:?}"
    );
    // Grounded.
    let (t5, s5) = in_field(rod(a, Bias::Potential(0.0), seg), e0, x, DVec3::ZERO);
    let (p5, q5) = moment(&t5, &s5, DVec3::ZERO);
    assert!((p5.x / exact - 1.0).abs() < 5e-3, "grounded: {}", p5.x);
    assert!(q5.abs() < 1e-9 * a * e0, "grounded, net charge {q5:e}");
}

/// An envelope (a `Section::Frame`, half-extents 20 × 15, segments 0.5) about the origin, with
/// a floating rod of radius 2 inside at the origin if `rod`.
fn boxed(rod: bool) -> Electrodes {
    let mut electrodes = Vec::new();
    if rod {
        electrodes.push(Electrode {
            section: Section::Circle {
                center: DVec3::ZERO,
                radius: 2.0,
            },
            bias: Bias::Charge(0.0),
        });
    }
    electrodes.push(Electrode {
        section: Section::Frame {
            center: DVec3::ZERO,
            half_width: 20.0,
            half_height: 15.0,
            segment: 0.5,
        },
        bias: Bias::Grounded,
    });
    Electrodes::new(electrodes, &[], 0.1)
}

/// U3, the field inside an envelope: a level's board sits in a grounded envelope, which would
/// shield it from a field from outside; the envelope holds the field's potential instead (its
/// source). Empty, the field inside is `E₀ x̂` exactly (the envelope then carries no charge):
/// required within 1e-9 of E₀ at five points (the centre and 5 from each wall's middle). With a
/// floating rod of radius 2 at its centre, the rod's dipole is the free one, `E₀ a²/2`, but for
/// the envelope's images: required within 2 % (the images' correction goes as `(a/L)²`, here
/// about 1 %; the mesh's 0.05 %).
#[test]
fn u3_an_envelope_holds_the_field() {
    let x = DVec3::new(1.0, 0.0, 0.0);
    let (tube, sigma) = in_field(boxed(false), 1.0, x, DVec3::ZERO);
    let s = tube.state();
    for y in [
        DVec3::ZERO,
        DVec3::new(15.0, 0.0, 0.0),
        DVec3::new(-15.0, 0.0, 0.0),
        DVec3::new(0.0, 10.0, 0.0),
        DVec3::new(0.0, -10.0, 0.0),
    ] {
        let mut e = DVec3::ZERO;
        for ((a, b), d) in tube.electrodes.segments.iter().zip(&sigma) {
            e += physics::zinv::segment_field_fast(*a, *b, y) * *d;
        }
        let total = e + DVec3::new(1.0, 0.0, 0.0);
        println!("U3: the empty envelope's field at {y:?}: {total:?}");
        assert!((total - x).length() < 1e-9, "at {y:?}: {total:?}");
    }
    drop(s);
    let (tube, sigma) = in_field(boxed(true), 1.0, x, DVec3::ZERO);
    // The rod's own segments: the electrode 0.
    let rod: Vec<f64> = sigma
        .iter()
        .enumerate()
        .map(|(j, d)| {
            if tube.electrodes.owner_of(j) == 0 {
                *d
            } else {
                0.0
            }
        })
        .collect();
    let (p, q) = moment(&tube, &rod, DVec3::ZERO);
    let error = p.x / 2.0 - 1.0;
    println!(
        "U3: the rod in the envelope: p = {:.5} against 2 ({error:.2e}), net charge {q:.1e}",
        p.x
    );
    common::measured("U3.rod_percent", 100.0 * error.abs(), 2);
    assert!(error.abs() < 0.02, "p {:.5}", p.x);
    assert!(q.abs() < 1e-9, "net charge {q:e}");
}

/// The tests' metal (`common::metal`: background 1, `q/m = −1`, thermal speed 1), mean free
/// path 0.5, in the rectangle `lo..hi` with `carriers`, isolated (a small floating electrode
/// far away, OP-1), in the uniform field `e0 x̂` switched on over `ramp`.
fn plate(lo: DVec3, hi: DVec3, carriers: usize, dt: f64, e0: f64, ramp: f64) -> Tube {
    const A: f64 = 0.00125;
    const MEAN_FREE_PATH: f64 = 0.5;
    let (w, b) = (hi.x - lo.x, hi.y - lo.y);
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    let count = libm::round(w * b / (2.0 * A * MEAN_FREE_PATH)) as usize;
    let cores = Lattice::random_cores(lo, hi, count, A, 31);
    let lattice = Lattice::new(lo, hi, common::metal(A), cores, carriers, 47);
    let corner = lo - DVec3::new(40.0, 40.0, 0.0);
    Tube {
        arena: Some((
            lo - DVec3::new(2.0, 2.0, 0.0),
            hi + DVec3::new(2.0, 2.0, 0.0),
        )),
        e_wave: Some(UniformWave {
            waveform: Waveform::Pulse {
                low: 0.0,
                high: e0,
                delay: 0.0,
                rise: ramp,
                width: 1e9,
                fall: 0.0,
                period: 0.0,
            },
            direction: DVec3::new(1.0, 0.0, 0.0),
            origin: 0.5 * (lo + hi),
        }),
        lattices: vec![lattice],
        ..Tube::new(common::small_floating_electrode(corner), 0.05, dt)
    }
}

/// The dipole moment along the field of a perfectly conducting rectangle `lo..hi` (a floating
/// box electrode) per unit field.
fn conductor_moment(lo: DVec3, hi: DVec3) -> f64 {
    let centre = 0.5 * (lo + hi);
    let electrodes = Electrodes::new(
        vec![Electrode {
            section: Section::Rect {
                center: centre,
                angle: 0.0,
                half_length: 0.5 * (hi.x - lo.x),
                half_thickness: 0.5 * (hi.y - lo.y),
            },
            bias: Bias::Charge(0.0),
        }],
        &[],
        0.05,
    );
    let (tube, sigma) = in_field(electrodes, 1.0, DVec3::new(1.0, 0.0, 0.0), centre);
    moment(&tube, &sigma, centre).0.x
}

/// The continuum's dipole per unit field of U2's plate (`prototypes/uniform_field/dh_plate.py`:
/// Debye–Hückel inside, Laplace outside, finite differences extrapolated to h = 0).
const DEBYE_HUCKEL_MOMENT: f64 = 16.11;

/// U2, an isolated metal plate in a uniform field: the tests' metal (thermal speed 1,
/// background 1: `ω_p = √(4π)`, the Debye length `λ_D = v_T/ω_p` = 0.282; `ω_p τ` = 1.8) in a
/// rectangle 12 × 6 with 14 400 carriers (200 per area), in `±E₀ x̂` (E₀ 0.1: `qE₀ℓ/kT` = 0.05,
/// linear) switched on over 2, measured over t = 8–80 (the polarization settles within a few
/// τ; the dielectric relaxation 1/(4πσ) ≈ 0.3) in blocks of 4: the response is half the
/// difference of the two signs' runs (from the same carriers: what the noise has in common
/// cancels). Its carriers gather in a Debye layer on each face across the field and cancel the
/// field inside: the response of the mean field along x over the plate's middle (15 points,
/// its central half) is 0 within the measurement's noise, required below 10 % of E₀ (three
/// times that noise, ~3.5 %: the carriers' graininess). Its dipole moment against the same
/// model as a continuum (Debye–Hückel inside the plate, Laplace outside: `DEBYE_HUCKEL_MOMENT`,
/// 0.895 of a perfect conductor's, whose screening charge sits on the face), required within
/// 5 % (the statistics ~2 %; the continuum's mesh and the linearization, 0.5 % each). The
/// first version compared one sign over t = 8–20 with the conductor shortened by `λ_D` at
/// each end and required 3 % inside: its field's noise there was ~10 % of E₀ and the
/// shortened conductor 3 % off the continuum (PHYSICS.md §2.11).
#[test]
#[ignore = "a measurement (about a minute in release): run with --ignored (PHYSICS.md §2.11)"]
fn u2_a_metal_plate_screens_and_polarizes() {
    let (lo, hi) = (DVec3::ZERO, DVec3::new(12.0, 6.0, 0.0));
    let (e0, dt, t0, t1, block) = (0.1, 0.02, 8.0, 80.0, 200.0);
    let centre = 0.5 * (lo + hi);
    let probes: Vec<DVec3> = (0..5)
        .flat_map(|i| {
            (0..3).map(move |j| DVec3::new(3.0 + 1.5 * f64::from(i), 1.5 + 1.5 * f64::from(j), 0.0))
        })
        .collect();
    #[allow(clippy::cast_precision_loss)]
    let n_probes = probes.len() as f64;
    let runs: Vec<(Vec<f64>, Vec<f64>)> = [e0, -e0]
        .iter()
        .map(|&f| {
            let tube = plate(lo, hi, 14_400, dt, f, 2.0);
            let mut s = tube.state();
            let (mut ps, mut es) = (Vec::new(), Vec::new());
            let (mut p, mut e, mut n) = (0.0, 0.0, 0.0);
            while s.t < t1 {
                tube.step(&mut s);
                if s.t < t0 {
                    continue;
                }
                // The carriers' dipole about the centre (the background's is 0 there).
                p +=
                    s.x.iter()
                        .zip(&s.charge)
                        .map(|(x, q)| q * (x.x - centre.x))
                        .sum::<f64>();
                e += probes.iter().map(|y| tube.field_at(&s, *y).x).sum::<f64>() / n_probes;
                n += 1.0;
                if n >= block {
                    ps.push(p / n);
                    es.push(e / n);
                    (p, e, n) = (0.0, 0.0, 0.0);
                }
            }
            (ps, es)
        })
        .collect();
    let response = |a: &[f64], b: &[f64]| -> (f64, f64) {
        let d: Vec<f64> = a.iter().zip(b).map(|(x, y)| 0.5 * (x - y)).collect();
        #[allow(clippy::cast_precision_loss)]
        let k = d.len() as f64;
        let m = d.iter().sum::<f64>() / k;
        let sd = (d.iter().map(|x| (x - m) * (x - m)).sum::<f64>() / (k - 1.0)).sqrt();
        (m, sd / k.sqrt())
    };
    let (p, p_err) = response(&runs[0].0, &runs[1].0);
    let (inside, inside_err) = response(&runs[0].1, &runs[1].1);
    let continuum = e0 * DEBYE_HUCKEL_MOMENT;
    let conductor = e0 * conductor_moment(lo, hi);
    println!(
        "U2: p = {p:.4} ± {p_err:.4} against the continuum's {continuum:.4} ({:.4} ± {:.4}) and \
         a perfect conductor's {conductor:.4} ({:.4}); the field inside {:.2e} ± {:.1e} of E₀",
        p / continuum,
        p_err / continuum,
        p / conductor,
        inside / e0,
        inside_err / e0
    );
    common::measured("U2.ratio", p / continuum, 3);
    common::measured("U2.ratio_err", p_err / continuum, 1);
    common::measured("U2.continuum_conductor", continuum / conductor, 3);
    common::measured("U2.inside_percent", 100.0 * inside / e0, 1);
    common::measured("U2.inside_err_percent", 100.0 * inside_err / e0, 1);
    assert!(
        (inside / e0).abs() < 0.1,
        "the field inside {:.3} of E₀",
        inside / e0
    );
    assert!(
        (p / continuum - 1.0).abs() < 0.05,
        "p {p:.4} against {continuum:.4}"
    );
}

/// A plate of metal for U4, driven by `±E₀ sin ωt x̂`: its size, its carriers' charge density
/// (`q/m = −1`), thermal speed and mean free path (cores of radius 0.00125), macroparticles per
/// area, the drive's amplitude, the start-up's end and the shortest window.
#[derive(Clone, Copy)]
struct DrivenPlate {
    size: (f64, f64),
    density: f64,
    thermal_speed: f64,
    mean_free_path: f64,
    per_area: f64,
    e0: f64,
    t0: f64,
    window: f64,
}

impl DrivenPlate {
    /// One run's response `χ = (S + iC)/E₀`, `p ≈ S sin ωt + C cos ωt` its dipole along x
    /// fitted over whole periods from `t0` (`p = Im(χ E₀ e^{iωt})`, the continuum's
    /// convention), from the cores and carriers of `seed`, driven at `sign · E₀`.
    fn chi(&self, omega: f64, seed: u64, sign: f64) -> Complex64 {
        const A: f64 = 0.00125;
        let (w, b) = self.size;
        let (lo, hi) = (DVec3::ZERO, DVec3::new(w, b, 0.0));
        #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
        let count = libm::round(w * b / (2.0 * A * self.mean_free_path)) as usize;
        let cores = Lattice::random_cores(lo, hi, count, A, 31 + 1000 * seed);
        let material = physics::lattice::Material {
            background: self.density,
            core_radius: A,
            charge_per_mass: -1.0,
            thermal_speed: self.thermal_speed,
        };
        #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
        let carriers = libm::round(w * b * self.per_area) as usize;
        let lattice = Lattice::new(lo, hi, material, cores, carriers, 47 + 1000 * seed);
        let centre = 0.5 * (lo + hi);
        let e0 = sign * self.e0;
        let tube = Tube {
            arena: Some((
                lo - DVec3::new(2.0, 2.0, 0.0),
                hi + DVec3::new(2.0, 2.0, 0.0),
            )),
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
                0.02,
            )
        };
        let period = std::f64::consts::TAU / omega;
        let t1 = self.t0 + libm::ceil(self.window / period).max(10.0) * period;
        let mut s = tube.state();
        let (mut ss, mut cc, mut n) = (0.0, 0.0, 0.0);
        while s.t < t1 {
            tube.step(&mut s);
            if s.t < self.t0 {
                continue;
            }
            let p: f64 =
                s.x.iter()
                    .zip(&s.charge)
                    .map(|(x, q)| q * (x.x - centre.x))
                    .sum();
            ss += p * libm::sin(omega * s.t);
            cc += p * libm::cos(omega * s.t);
            n += 1.0;
        }
        Complex64::new(2.0 * ss / n / e0, 2.0 * cc / n / e0)
    }
}

/// The kinetic theory's response `χ(ω)` of U4's plates (`prototypes/uniform_field/kinetic.py`:
/// the model's own Boltzmann equation, its specular walls unfolded into the bulk medium (the
/// Kliewer–Fuchs method), the carriers' rods of radius 0.05, cells of 0.05; the mesh's error
/// below 0.1 %): `(ω, Re χ, Im χ)`.
const U4_OVERDAMPED: [(f64, f64, f64); 3] = [
    (1.0, 7.1607, -10.1880),
    (2.0, 0.1089, -7.4657),
    (5.0, -1.4455, -1.6662),
];
const U4_RESONANT: [(f64, f64, f64); 6] = [
    (3.0, 51.8489, -6.5256),
    (6.0, 73.5858, -119.2360),
    (6.5, 4.0136, -123.7136),
    (7.0, -14.4257, -89.2038),
    (8.0, -34.1773, -80.7518),
    (11.0, -28.3653, -7.3316),
];

/// U4, an isolated plate driven across its response (PHYSICS.md §2.11, *A uniform field*):
/// the measured `χ(ω)` against the kinetic theory's, required within 5 % of `|χ|` at each
/// frequency (set before measuring: the statistics ~1–1.5 % from 4 seeds × both signs, the
/// reference's numerics 0.1 %, the dilute medium's correction ~1 %). Two metals: the tests'
/// (U2's plate 12 × 6, `ω_p τ` ≈ 1.8, overdamped), and a dense one with a long free path
/// (16 × 16, density 8, thermal speed 2, ℓ = 4: `ω_p` = 10, `λ_D` = 0.2), whose square
/// responds over a band of modes (its corners) where a disc would ring at `ω_p/√2`: below,
/// at and past its main peak (6), its dip (7), its second hump (8), above `ω_p` (11). The
/// first reference, the hydrodynamic model of the same metal (`hydro_plate.py`), lay 6–9 %
/// off at the main peak: a fluid's pressure misses what the carriers crossing the screening
/// layer do. `U4_OMEGAS=case:w1,w2,…` measures other frequencies instead (case `overdamped`
/// or `resonant`), on a plate `U4_SCALE` times as large and at a drive `U4_E0` if given.
#[test]
#[ignore = "a measurement (minutes in release): run with --ignored (PHYSICS.md §2.11)"]
fn u4_a_plate_driven_across_its_response() {
    const SEEDS: u64 = 4;
    let overdamped = DrivenPlate {
        size: (12.0, 6.0),
        density: 1.0,
        thermal_speed: 1.0,
        mean_free_path: 0.5,
        per_area: 200.0,
        e0: 0.2,
        t0: 8.0,
        window: 60.0,
    };
    let resonant = DrivenPlate {
        size: (16.0, 16.0),
        density: 8.0,
        thermal_speed: 2.0,
        mean_free_path: 4.0,
        per_area: 25.0,
        e0: 0.5,
        t0: 20.0,
        window: 60.0,
    };
    let cases: Vec<(&str, DrivenPlate, Vec<f64>)> = if let Ok(list) = std::env::var("U4_OMEGAS") {
        let (name, omegas) = list.split_once(':').expect("U4_OMEGAS=case:w1,w2,…");
        let omegas = omegas.split(',').map(|w| w.parse().expect("ω")).collect();
        let (name, mut plate) = if name == "overdamped" {
            ("overdamped", overdamped)
        } else {
            ("resonant", resonant)
        };
        // The checks of PHYSICS.md's U4: a plate `U4_SCALE` times as large (its carriers per
        // area kept), a drive `U4_E0`.
        let knob = |name: &str| {
            std::env::var(name)
                .ok()
                .map(|v| v.parse::<f64>().expect(name))
        };
        if let Some(k) = knob("U4_SCALE") {
            plate.size = (k * plate.size.0, k * plate.size.1);
        }
        if let Some(e0) = knob("U4_E0") {
            plate.e0 = e0;
        }
        vec![(name, plate, omegas)]
    } else {
        vec![
            (
                "overdamped",
                overdamped,
                U4_OVERDAMPED.iter().map(|r| r.0).collect(),
            ),
            (
                "resonant",
                resonant,
                U4_RESONANT.iter().map(|r| r.0).collect(),
            ),
        ]
    };
    let mut worst: f64 = 0.0;
    // The test's own run records what PHYSICS.md quotes; a measurement of other setups not.
    let recording = std::env::var("U4_OMEGAS").is_err();
    for (name, plate, omegas) in cases {
        let jobs: Vec<(usize, u64, f64)> = (0..omegas.len())
            .flat_map(|k| (0..SEEDS).flat_map(move |seed| [(k, seed, 1.0), (k, seed, -1.0)]))
            .collect();
        let runs: Vec<(usize, u64, Complex64)> = jobs
            .into_par_iter()
            .map(|(k, seed, sign)| (k, seed, plate.chi(omegas[k], seed, sign)))
            .collect();
        let reference = if name == "overdamped" {
            &U4_OVERDAMPED[..]
        } else {
            &U4_RESONANT[..]
        };
        for (k, &omega) in omegas.iter().enumerate() {
            // Each seed's two signs averaged (the even orders and their common noise cancel).
            let per_seed: Vec<Complex64> = (0..SEEDS)
                .map(|seed| {
                    let both: Vec<Complex64> = runs
                        .iter()
                        .filter(|r| r.0 == k && r.1 == seed)
                        .map(|r| r.2)
                        .collect();
                    (both[0] + both[1]) * 0.5
                })
                .collect();
            #[allow(clippy::cast_precision_loss)]
            let m = SEEDS as f64;
            let mean = per_seed.iter().fold(Complex64::new(0.0, 0.0), |a, b| a + b) / m;
            let var = per_seed.iter().map(|c| (c - mean).norm_sqr()).sum::<f64>() / (m - 1.0);
            let err = (var / m).sqrt();
            if let Some(&(_, re, im)) = reference.iter().find(|r| (r.0 - omega).abs() < 1e-9) {
                let c = Complex64::new(re, im);
                let dev = (mean - c).norm() / c.norm();
                worst = worst.max(dev);
                if recording {
                    let id = format!("U4.{name}_{omega}");
                    common::measured(&format!("{id}_chi"), mean.norm(), 4);
                    common::measured(&format!("{id}_percent"), 100.0 * dev, 2);
                    common::measured(&format!("{id}_err_percent"), 100.0 * err / c.norm(), 2);
                }
                println!(
                    "U4 {name} ω {omega}: χ = {:.3} {:+.3}i ± {err:.3} (|χ| {:.3}) against the \
                     continuum's {re:.3} {im:+.3}i (|χ| {:.3}): off by {:.2} % ± {:.2} %",
                    mean.re,
                    mean.im,
                    mean.norm(),
                    c.norm(),
                    100.0 * dev,
                    100.0 * err / c.norm()
                );
            } else {
                println!(
                    "U4 {name} ω {omega}: χ = {:.3} {:+.3}i ± {err:.3} (|χ| {:.3}, ± {:.2} %)",
                    mean.re,
                    mean.im,
                    mean.norm(),
                    100.0 * err / mean.norm()
                );
            }
        }
    }
    if recording {
        common::measured("U4.worst_percent", 100.0 * worst, 2);
    }
    assert!(
        worst < 0.05,
        "χ off the kinetic theory's by {:.2} %",
        100.0 * worst
    );
}
