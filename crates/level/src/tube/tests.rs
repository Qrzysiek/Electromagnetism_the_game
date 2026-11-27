use super::sim::{Fold, correlation_time, decay_time, fourier_at, spread_ratio};
use super::*;

/// The picture between two frames: a particle in both moves linearly, one absorbed
/// before the second stays where it was, the surface densities and potentials are
/// interpolated; before the first frame the first, after the last the last.
#[test]
fn frames_interpolate() {
    let frame = |t: f64, x: Vec<[f32; 2]>, id: Vec<u32>, sigma: f32| TubeFrame {
        self_b: Vec::new(),
        t,
        q: vec![-1.0; x.len()],
        kind: vec![KIND_NEGATIVE; x.len()],
        x,
        id,
        sigma: vec![sigma; 3],
        potentials: vec![sigma; 2],
        currents: Vec::new(),
        heat: 0.0,
        paths: Vec::new(),
        cells: Vec::new(),
    };
    let run = TubeRun {
        frames: vec![
            frame(1.0, vec![[0.0, 0.0], [5.0, 5.0]], vec![7, 8], 1.0),
            // Particle 8 absorbed, 9 emitted, 7 moved and now listed second.
            frame(2.0, vec![[9.0, 9.0], [1.0, 2.0]], vec![9, 7], 3.0),
        ],
        ..TubeRun::default()
    };
    let mid = run.frame_between(1.25).unwrap();
    assert!((mid.t - 1.25).abs() < 1e-12);
    assert_eq!(mid.x, vec![[0.25, 0.5], [5.0, 5.0]]);
    assert_eq!(mid.id, vec![7, 8]);
    assert_eq!(mid.sigma, vec![1.5; 3]);
    assert_eq!(mid.potentials, vec![1.5; 2]);
    assert_eq!(run.frame_between(0.5).unwrap().x, run.frames[0].x);
    assert_eq!(run.frame_between(3.0).unwrap().x, run.frames[1].x);
}

/// A carrier recorded at every step (`TubeFrame::paths`) moves along its steps between
/// frames, not straight across: turning a corner between frames 0.3 apart (steps of
/// 0.1: from (0, 0) to (1, 0), (1, 1) and (0, 1)), at t = 1.15 it is halfway up the
/// corner's side, (1, 0.5) (straight across it would be at (0, 0.5)); its trail from
/// t = 1.0 to 1.25 goes round the corner; an unrecorded carrier moves straight.
#[test]
fn sampled_carriers_follow_their_steps() {
    let frame = |t: f64, x: Vec<[f32; 2]>, paths: Vec<(u32, Vec<[f32; 2]>)>| TubeFrame {
        t,
        q: vec![-1.0; x.len()],
        kind: vec![KIND_NEGATIVE; x.len()],
        id: vec![7, 8],
        x,
        paths,
        ..TubeFrame::default()
    };
    let run = TubeRun {
        frames: vec![
            frame(1.0, vec![[0.0, 0.0], [0.0, 0.0]], Vec::new()),
            frame(
                1.3,
                vec![[0.0, 1.0], [0.0, 1.0]],
                vec![(7, vec![[1.0, 0.0], [1.0, 1.0], [0.0, 1.0]])],
            ),
        ],
        dt: 0.1,
        fine_every: 7,
        ..TubeRun::default()
    };
    let mid = run.frame_between(1.15).unwrap();
    let close = |a: [f32; 2], b: [f32; 2]| (a[0] - b[0]).abs() < 1e-5 && (a[1] - b[1]).abs() < 1e-5;
    assert!(close(mid.x[0], [1.0, 0.5]), "sampled: {:?}", mid.x[0]);
    assert!(close(mid.x[1], [0.0, 0.5]), "straight: {:?}", mid.x[1]);
    let trail = run.trail(7, 1.0, 1.25);
    let expected = [[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.5, 1.0]];
    assert_eq!(trail.len(), expected.len(), "{trail:?}");
    for (a, b) in trail.iter().zip(expected) {
        assert!(close(*a, b), "{trail:?}");
    }
}

/// A metal's carriers that its contacts take or give off between frames move between
/// them (the owner, 2026-10-26: they stood still, then vanished, and the new ones
/// appeared all at once). A metal 10 × 2 with contacts on both short sides, thermal
/// speed 2 (mean speed 2√(π/2) ≈ 2.507), frames 1 apart, steps 0.1. Taken: an unsampled
/// carrier at (1, 1) goes straight to the left face, (0, 1), in 1/2.507 = 0.399: at
/// t = 1.2 halfway, at 1.5 gone; a sampled one follows its two recorded steps (at 1.15
/// halfway between them, 9.8) and is gone after them. Given off: an unsampled carrier
/// at (1.5, 1) in the next frame leaves the face at 2 − 1.5/2.507 = 1.402 (absent at
/// 1.3, halfway at 1.701); a sampled one from its first recorded step, 1.7 (absent at
/// 1.65, between its first two steps at 1.75).
#[test]
fn contacts_take_and_give_off_carriers_between_frames() {
    let frame = |t: f64, x: Vec<[f32; 2]>, id: Vec<u32>, paths| TubeFrame {
        t,
        q: vec![-1.0; x.len()],
        kind: vec![KIND_NEGATIVE; x.len()],
        x,
        id,
        paths,
        ..TubeFrame::default()
    };
    let run = TubeRun {
        frames: vec![
            frame(1.0, vec![[1.0, 1.0], [9.5, 1.0]], vec![1, 14], Vec::new()),
            frame(
                2.0,
                vec![[1.5, 1.0], [8.0, 1.0]],
                vec![3, 21],
                vec![
                    (14, vec![[9.7, 1.0], [9.9, 1.0]]),
                    (21, vec![[9.6, 1.0], [9.0, 1.0], [8.5, 1.0], [8.0, 1.0]]),
                ],
            ),
        ],
        metals: vec![MetalView {
            lo: DVec3::ZERO,
            hi: DVec3::new(10.0, 2.0, 0.0),
            thermal_speed: 2.0,
            contacts: vec![[[0.0, 0.0], [0.0, 2.0]], [[10.0, 0.0], [10.0, 2.0]]],
            ..MetalView::default()
        }],
        dt: 0.1,
        fine_every: 7,
        ..TubeRun::default()
    };
    let at = |t: f64, id: u32| {
        let f = run.frame_between(t).unwrap();
        f.id.iter().position(|i| *i == id).map(|k| f.x[k])
    };
    let near = |x: Option<[f32; 2]>, want: f32| {
        x.is_some_and(|x| (x[0] - want).abs() < 2e-3 && (x[1] - 1.0).abs() < 1e-6)
    };
    assert!(
        near(at(1.2, 1), 0.499),
        "taken, unsampled: {:?}",
        at(1.2, 1)
    );
    assert_eq!(at(1.5, 1), None, "taken, unsampled, gone");
    assert!(
        near(at(1.15, 14), 9.8),
        "taken, sampled: {:?}",
        at(1.15, 14)
    );
    assert_eq!(at(1.25, 14), None, "taken, sampled, gone");
    assert_eq!(at(1.3, 3), None, "given off, unsampled, not yet");
    assert!(
        near(at(1.701, 3), 0.75),
        "given off, unsampled: {:?}",
        at(1.701, 3)
    );
    assert_eq!(at(1.65, 21), None, "given off, sampled, not yet");
    assert!(
        near(at(1.75, 21), 9.3),
        "given off, sampled: {:?}",
        at(1.75, 21)
    );
}

/// The Fourier measures of a potential goal: `3 sin(ω t + φ)` plus a drift and an
/// offset, sampled uniformly over whole periods, gives the amplitude 3 and the phase φ
/// (degrees) to rounding, for phases all round the circle; a phase goal compares a value
/// at its turn nearest the goal's middle.
#[test]
fn amplitude_and_phase() {
    let omega = 2.0 * std::f64::consts::PI / 1.5;
    for phi in [-170.0_f64, -90.0, -10.0, 0.0, 45.0, 135.0, 179.0] {
        let samples: Vec<(f64, f64)> = (0..600)
            .map(|k| {
                let t = 10.0 + f64::from(k) * 0.025;
                (
                    t,
                    3.0 * libm::sin(omega * t + phi.to_radians()) + 0.2 * t - 5.0,
                )
            })
            .collect();
        let (a, p) = fourier_at(&samples, omega);
        assert!((a - 3.0).abs() < 1e-9, "amplitude {a} at {phi}");
        assert!((p - phi).abs() < 1e-7, "phase {p} for {phi}");
    }
    let goal = PotentialGoal {
        electrode: 0,
        reference: None,
        measure: Measure::Phase,
        omega,
        min: 150.0,
        max: 210.0,
        start: 0.0,
        end: 1.0,
        period: 0.0,
    };
    assert!((goal.compared(-170.0) - 190.0).abs() < 1e-12);
    assert!((goal.compared(170.0) - 170.0).abs() < 1e-12);
    let mean = PotentialGoal {
        measure: Measure::Mean,
        ..goal
    };
    assert!((mean.compared(-170.0) + 170.0).abs() < 1e-12);
}

/// The noise measures (DEC-42). A kick's decay: an exponential of time constant 3 from its
/// peak (a rise before it, a negative one, an undershoot after it) gives 3 to the linear
/// interpolation's error (`dt²/8τ` of a step's span, ~1e-6); one that never falls to 1/e
/// gives the time from its peak to the window's end. A spread ratio: two signals one an
/// offset multiple of the other give the multiple to rounding.
#[test]
fn decay_and_spread_measures() {
    let kicked = |sign: f64| -> Vec<(f64, f64)> {
        (0..2000)
            .map(|k| {
                let t = f64::from(k) * 0.01;
                let v = if t < 1.0 {
                    28.0 * t
                } else {
                    30.0 * libm::exp(-(t - 1.0) / 3.0) - 2.0 * libm::exp(-(t - 1.0) / 0.5)
                        + 2.0 * (1.0 - libm::exp(-(t - 1.0) / 0.5)) * libm::exp(-(t - 1.0) / 30.0)
                };
                (t, sign * v)
            })
            .collect()
    };
    // The exact crossing of 30 e^(-s/3) - 2 e^(-2s) + 2 (1 - e^(-2s)) e^(-s/30) = 28/e
    // (Newton's method on the closed form).
    let f = |s: f64| {
        30.0 * libm::exp(-s / 3.0) - 2.0 * libm::exp(-2.0 * s)
            + 2.0 * (1.0 - libm::exp(-2.0 * s)) * libm::exp(-s / 30.0)
            - 28.0 / std::f64::consts::E
    };
    let mut s = 3.0;
    for _ in 0..50 {
        s -= f(s) / ((f(s + 1e-7) - f(s - 1e-7)) / 2e-7);
    }
    for sign in [1.0, -1.0] {
        let d = decay_time(&kicked(sign));
        assert!((d - s).abs() < 1e-4, "decay {d} against {s} (sign {sign})");
    }
    let slow: Vec<(f64, f64)> = (0..100)
        .map(|k| (f64::from(k), 10.0 - 0.01 * f64::from(k)))
        .collect();
    assert!((decay_time(&slow) - 99.0).abs() < 1e-12);
    assert!(decay_time(&[]).abs() < 1e-12 && decay_time(&[(1.0, 0.0), (2.0, 0.0)]).abs() < 1e-12);
    let pairs: Vec<(f64, f64)> = (0..5000)
        .map(|k| {
            let b = libm::sin(0.37 * f64::from(k)) + 0.3 * libm::cos(1.1 * f64::from(k)) - 2.0;
            (-2.5 * b + 11.0, b)
        })
        .collect();
    assert!(
        (spread_ratio(&pairs) - 2.5).abs() < 1e-12,
        "{}",
        spread_ratio(&pairs)
    );
    assert!(spread_ratio(&[(1.0, 4.0), (3.0, 4.0)]).abs() < 1e-12);
}

/// A folded goal (`PotentialGoal::period`, DEC-42). A square wave's steady response through
/// a single pole, `±x₀ e^(−s/τ)` after each edge with `x₀ = J/(1 + e^(−P/2τ))` (its periodic
/// state), sampled on steps that the period's bins hold exactly: the folded decay is τ to the
/// linear interpolation's error (~1e-5 here). With a noise of a twentieth of the jump on
/// every sample (white, from a fixed linear congruential sequence) over 50 kicks, τ to the
/// bins' averaged noise, `e σ/(x₀ √N)` ≈ 2 % of it: within 6 %. The residual removes the
/// periodic part: two potentials each a different periodic response plus a multiple of the
/// same noise give the multiple's ratio to rounding (the bins' means absorb the same share of
/// either noise).
#[test]
fn folded_decay_and_residual() {
    let (period, tau, dt, jump) = (16.0, 2.5, 0.04, 10.0);
    let x0 = jump / (1.0 + libm::exp(-period / (2.0 * tau)));
    let response = |t: f64| {
        let s = t.rem_euclid(period);
        if s < period / 2.0 {
            x0 * libm::exp(-s / tau)
        } else {
            -x0 * libm::exp(-(s - period / 2.0) / tau)
        }
    };
    let mut seed: u64 = 12345;
    let mut noise = move || {
        // A uniform noise of unit variance from a 64-bit linear congruential sequence.
        seed = seed
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        #[allow(clippy::cast_precision_loss)]
        let u = (seed >> 11) as f64 / (1_u64 << 53) as f64;
        (u - 0.5) * libm::sqrt(12.0)
    };
    let steps = 50 * 400;
    let start = 32.0;
    let fold = Fold::new(start, period, dt);
    assert_eq!(fold.bins, 400);
    let clean: Vec<(f64, f64)> = (0..steps)
        .map(|k| {
            let t = start + f64::from(k) * dt;
            (t, response(t))
        })
        .collect();
    let d = fold.decay(&clean);
    assert!(
        (d - tau).abs() < 1e-4,
        "clean folded decay {d} against {tau}"
    );
    let noisy: Vec<(f64, f64)> = clean
        .iter()
        .map(|&(t, v)| (t, v + 0.05 * jump * noise()))
        .collect();
    let d = fold.decay(&noisy);
    assert!(
        (d / tau - 1.0).abs() < 0.06,
        "noisy folded decay {d} against {tau}"
    );
    let shared: Vec<f64> = (0..steps).map(|_| noise()).collect();
    let own: Vec<(f64, f64)> = clean
        .iter()
        .zip(&shared)
        .map(|(&(t, v), n)| (t, v + 2.0 * n))
        .collect();
    let reference: Vec<(f64, f64)> = clean
        .iter()
        .zip(&shared)
        .map(|(&(t, v), n)| (t, 0.3 * v - 1.0 + n))
        .collect();
    let pairs: Vec<(f64, f64)> = fold
        .residual(&own)
        .iter()
        .zip(&fold.residual(&reference))
        .map(|(a, b)| (a.1, b.1))
        .collect();
    let r = spread_ratio(&pairs);
    assert!((r - 2.0).abs() < 1e-9, "residual spread ratio {r}");
    // Unfolded, the periodic response swamps the noise's ratio.
    let raw: Vec<(f64, f64)> = own
        .iter()
        .zip(&reference)
        .map(|(a, b)| (a.1, b.1))
        .collect();
    assert!((spread_ratio(&raw) - 2.0).abs() > 0.1);
}

/// A noise's correlation time (`correlation_time`, DEC-42): an AR(1) sequence, `x_(k+1) =
/// φ x_k + √(1 − φ²) ξ_k` with `φ = e^(−1/20)` (the discrete Ornstein–Uhlenbeck process: its
/// autocorrelation exactly `φ^k`), gives 20 steps, 0.5 at a step of 0.025. Over 400 000 steps
/// (20 000 correlation times) the estimate scatters by about `√(2τ/T)` = 1 %: within 5 %. A
/// constant has none.
#[test]
fn correlation_time_of_an_ar1_noise() {
    // splitmix64 and Box–Muller: a deterministic normal sequence.
    let mut state = 0x9e37_79b9_7f4a_7c15_u64;
    let mut uniform = move || {
        state = state.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = state;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        z ^= z >> 31;
        #[allow(clippy::cast_precision_loss)]
        let u = ((z >> 11) as f64 + 0.5) / (1_u64 << 53) as f64;
        u
    };
    let phi = libm::exp(-1.0 / 20.0);
    let mut x = 0.0;
    let xs: Vec<f64> = (0..400_000)
        .map(|_| {
            let normal = libm::sqrt(-2.0 * libm::log(uniform()))
                * libm::cos(2.0 * std::f64::consts::PI * uniform());
            x = phi * x + libm::sqrt(1.0 - phi * phi) * normal;
            x
        })
        .collect();
    let tau = correlation_time(&xs, 0.025).expect("a correlation time");
    assert!(
        (tau / 0.5 - 1.0).abs() < 0.05,
        "correlation time {tau} against 0.5"
    );
    assert!(correlation_time(&[2.0; 100], 0.1).is_none());
}

/// The self-field's grid (`self_field_grid`): it covers the board and `SELF_FIELD_MARGIN` round
/// it, `SELF_FIELD_CELL` apart, its sides rounded up to powers of two, centred on the board.
#[test]
fn self_field_grid_covers_the_board() {
    let d = self_field_grid(40.0, 20.0, 3.0, SELF_FIELD_CELL);
    assert_eq!((d.nx + 1, d.ny + 1), (256, 128));
    assert!((d.h - SELF_FIELD_CELL).abs() < 1e-15);
    // A finer cell (`TubeSpec::self_field_cell`): the same board and margin covered.
    let f = self_field_grid(40.0, 20.0, 3.0, 0.125);
    assert!((f.h - 0.125).abs() < 1e-15);
    assert!(f.nx + 1 >= 2 * (d.nx + 1) && f.ny + 1 >= 2 * (d.ny + 1));
    #[allow(clippy::cast_precision_loss)]
    let far = (
        d.origin.0 + (d.nx + 1) as f64 * d.h,
        d.origin.1 + (d.ny + 1) as f64 * d.h,
    );
    assert!(d.origin.0 <= -SELF_FIELD_MARGIN && d.origin.1 <= -SELF_FIELD_MARGIN);
    assert!(far.0 >= 40.0 + SELF_FIELD_MARGIN && far.1 >= 20.0 + SELF_FIELD_MARGIN);
    assert!(((d.origin.0 + far.0) / 2.0 - 20.0).abs() < 1e-12);
    assert!(((d.origin.1 + far.1) / 2.0 - 10.0).abs() < 1e-12);
}

/// A tube level's speed of light: its issues (the step at most `SELF_FIELD_MAX_STEP`, the
/// speed within `SPEED_OF_LIGHT_RANGE`), and the engine's tube built with the self-field
/// exactly when the level has one.
#[test]
fn speed_of_light_turns_the_self_field_on() {
    let mut level = crate::shipped("ohms_law");
    let issues = |l: &Level| {
        let mut out = Vec::new();
        l.tube_issues(&l.reference_solution, &mut out);
        out
    };
    assert!(issues(&level).is_empty(), "{:?}", issues(&level));
    assert!(
        level
            .tube_sim(&level.reference_solution, 1)
            .tube
            .darwin
            .is_none()
    );
    let spec = level.tube.as_mut().expect("a tube level");
    spec.speed_of_light = Some(3.0);
    assert!(issues(&level).iter().any(|i| i.contains("step is at most")));
    level.tube.as_mut().expect("a tube level").step = 0.01;
    assert!(issues(&level).is_empty(), "{:?}", issues(&level));
    let sim = level.tube_sim(&level.reference_solution, 1);
    let d = sim.tube.darwin.as_ref().expect("the self-field");
    assert!((d.mu0 - 4.0 * std::f64::consts::PI / 9.0).abs() < 1e-12);
    level.tube.as_mut().expect("a tube level").speed_of_light = Some(0.1);
    assert!(issues(&level).iter().any(|i| i.contains("speed of light")));
}

/// With the self-field the engine's tube takes each circuit's path from the ground terminal
/// (`LeadPlan::circuit_paths`, DEC-27), and its state the leads' field: Ohm's law's two
/// contacts, grounded and the player's supply, both lead branches. Without it, no leads. And
/// what the leads' EMF does not model yet is refused: an electrode inside a grounded ring.
#[test]
fn self_field_tube_takes_the_paths() {
    let mut level = crate::shipped("ohms_law");
    assert!(
        level
            .tube_sim(&level.reference_solution, 1)
            .tube
            .leads
            .is_empty()
    );
    let spec = level.tube.as_mut().expect("a tube level");
    spec.speed_of_light = Some(3.0);
    spec.step = 0.01;
    let paths = level.tube_leads(&level.reference_solution).circuit_paths();
    let sim = level.tube_sim(&level.reference_solution, 1);
    assert_eq!(sim.tube.leads, paths);
    let s = sim.tube.state();
    let leads = s.leads.as_ref().expect("the leads' field");
    assert_eq!(leads.electrodes, vec![0, 1]);
    // An electrode inside a grounded ring: Ion diode's inner electrode in its coaxial anode.
    let mut ring = crate::shipped("ion_diode");
    let spec = ring.tube.as_mut().expect("a tube level");
    spec.speed_of_light = Some(3.0);
    spec.step = 0.01;
    let mut out = Vec::new();
    ring.tube_issues(&ring.reference_solution, &mut out);
    assert!(
        out.iter().any(|i| i.contains("inside a grounded ring")),
        "{out:?}"
    );
}

/// The self-field drawn (`TubeFrame::self_b`): a level with a speed of light records its
/// carriers' own `B_z` on the board's display grid in every frame, `SELF_B_SPACING` apart; a
/// level without one records none, and its run has no such grid.
#[test]
fn frames_carry_the_self_field() {
    let mut level = crate::shipped("ohms_law");
    let plain = level.tube_run(&level.reference_solution, 1, 0.2);
    assert!(plain.self_b_grid.is_none());
    assert!(plain.frames.iter().all(|f| f.self_b.is_empty()));
    let spec = level.tube.as_mut().expect("a tube level");
    spec.speed_of_light = Some(3.0);
    spec.step = 0.01;
    let run = level.tube_run(&level.reference_solution, 1, 0.2);
    let g = run.self_b_grid.expect("the self-field's display grid");
    let max = level.grid.position(level.grid.max_node());
    assert_eq!(g, DisplayGrid::board(max.x, max.y, SELF_B_SPACING));
    assert!(!run.frames.is_empty());
    assert!(run.frames.iter().all(|f| f.self_b.len() == g.nx * g.ny));
    // The carriers' thermal currents make a field at once.
    let last = run.frames.last().expect("a frame");
    assert!(last.self_b.iter().any(|b| *b != 0.0));
    let between = run.frame_between(last.t - 0.005).expect("a frame between");
    assert_eq!(between.self_b.len(), g.nx * g.ny);
}
