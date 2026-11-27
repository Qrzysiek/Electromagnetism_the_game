//! Searching for player placements that solve a level (SPEC §7.2).

use crate::{Element, ElementKind, Level, Node};
use physics::trajectory::{Outcome, RunSettings, run};
use rayon::prelude::*;

/// Deterministic pseudo-random numbers (SplitMix64).
pub struct Rng(u64);

impl Rng {
    pub fn new(seed: u64) -> Self {
        Self(seed)
    }

    pub fn next_u64(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    /// Uniform in [0, 1) with 53 random bits.
    #[allow(clippy::cast_precision_loss)] // 53-bit integers are exact in f64
    pub fn unit(&mut self) -> f64 {
        (self.next_u64() >> 11) as f64 / (1u64 << 53) as f64
    }

    /// Uniform integer in `0..n`.
    pub fn below(&mut self, n: usize) -> usize {
        usize::try_from(self.next_u64() % n as u64).expect("fits")
    }
}

/// Every single element the player may place (all free nodes × allowed signed values of
/// every allowed kind, plates in every allowed orientation, and the power supplies of the
/// tunable electrodes).
pub fn single_element_options(level: &Level) -> Vec<Element> {
    let m = level.grid.max_node();
    let z_range = if level.grid.is_2d() { 0..=0 } else { 0..=m[2] };
    // (kind, value, angle, frequency, speed)
    type Kind = (ElementKind, f64, f64, Option<f64>, Option<f64>);
    let mut kinds: Vec<Kind> = Vec::new();
    for &q in &level.limits.magnitudes {
        if level.limits.allow_positive {
            kinds.push((ElementKind::Charge, q, 0.0, None, None));
        }
        if level.limits.allow_negative {
            kinds.push((ElementKind::Charge, -q, 0.0, None, None));
        }
    }
    if level.limits.max_magnets > 0 {
        for &mu in &level.limits.magnet_strengths {
            kinds.push((ElementKind::Magnet, mu, 0.0, None, None));
            kinds.push((ElementKind::Magnet, -mu, 0.0, None, None));
        }
    }
    if level.limits.max_antennas > 0 {
        let omegas: Vec<Option<f64>> = if level.limits.antenna_omegas.is_empty() {
            vec![None]
        } else {
            level
                .limits
                .antenna_omegas
                .iter()
                .copied()
                .map(Some)
                .collect()
        };
        for &p in &level.limits.antenna_amplitudes {
            for a in crate::ANTENNA_ANGLES {
                for &w in &omegas {
                    kinds.push((ElementKind::Antenna, p, a, w, None));
                    kinds.push((ElementKind::Antenna, -p, a, w, None));
                }
            }
        }
    }
    if level.limits.max_plates > 0 {
        for &v in &level.limits.plate_voltages {
            for a in crate::PLATE_ANGLES {
                kinds.push((ElementKind::Plate, v, a, None, None));
            }
        }
    }
    if level.limits.max_free > 0 {
        for &q in &level.limits.free_charges {
            for &v in &level.limits.free_speeds {
                // At rest the direction does not matter: one option.
                let angles: &[f64] = if v == 0.0 {
                    &[0.0]
                } else {
                    &crate::FREE_ANGLES
                };
                for &a in angles {
                    kinds.push((ElementKind::Free, q, a, None, Some(v)));
                }
            }
        }
    }
    let mut out = Vec::new();
    // Power supplies sit on the centres of the tunable electrodes and coils; one that sets
    // a sine's frequency tries each listed frequency with each level.
    for (centre, target) in level.supply_targets() {
        let omegas: Vec<Option<f64>> = if level.supply_frequencies(target).is_some() {
            level
                .limits
                .supply_omegas
                .iter()
                .copied()
                .map(Some)
                .collect()
        } else {
            vec![None]
        };
        let levels: &[f64] = if level.frequency_only(target) {
            &[0.0]
        } else {
            level.supply_list(target)
        };
        for &v in levels {
            for &w in &omegas {
                let s = Element {
                    omega: w,
                    ..Element::supply(centre, v)
                };
                if level.check_placement(&[s]).is_ok() {
                    out.push(s);
                }
            }
        }
    }
    // Capacitors on the contacts that take one, at each listed capacitance (DEC-44).
    for (centre, _) in level.capacitor_targets() {
        for &c in &level.limits.capacitances {
            let e = Element::capacitor(centre, c);
            if level.check_placement(&[e]).is_ok() {
                out.push(e);
            }
        }
    }
    // Cuts through the metals (any length and angle are allowed; the search tries these):
    // from edge to edge along every interior row and column, and from each edge to the
    // middle along them; across a ring's walls, from its edge to its hole's (opening the
    // turn).
    if level.limits.max_cuts > 0
        && let Some(spec) = &level.tube
    {
        for metal in &spec.metals {
            let [[x0, y0, _], [x1, y1, _]] = metal.corners;
            let (mx, my) = ((x0 + x1) / 2, (y0 + y1) / 2);
            let mut add = |a: Node, b: Node| {
                let e = level.cut_between(a, b);
                if level.check_placement(&[e]).is_ok() {
                    out.push(e);
                }
            };
            for y in y0 + 1..y1 {
                add([x0, y, 0], [x1, y, 0]);
                add([x0, y, 0], [mx, y, 0]);
                add([x1, y, 0], [mx, y, 0]);
            }
            for x in x0 + 1..x1 {
                add([x, y0, 0], [x, y1, 0]);
                add([x, y0, 0], [x, my, 0]);
                add([x, y1, 0], [x, my, 0]);
            }
            if let Some([a, b]) = metal.hole {
                let (hx0, hx1) = (a[0].min(b[0]), a[0].max(b[0]));
                let (hy0, hy1) = (a[1].min(b[1]), a[1].max(b[1]));
                for y in hy0 + 1..hy1 {
                    add([x0, y, 0], [hx0, y, 0]);
                    add([hx1, y, 0], [x1, y, 0]);
                }
                for x in hx0 + 1..hx1 {
                    add([x, y0, 0], [x, hy0, 0]);
                    add([x, hy1, 0], [x, y1, 0]);
                }
            }
        }
    }
    for z in z_range {
        for y in 0..=m[1] {
            for x in 0..=m[0] {
                for &(kind, value, angle_deg, omega, speed) in &kinds {
                    let e = Element {
                        node: [x, y, z],
                        kind,
                        value,
                        angle_deg,
                        omega,
                        speed,
                    };
                    if level.check_placement(&[e]).is_ok() {
                        out.push(e);
                    }
                }
            }
        }
    }
    out
}

/// Search objective at the preview tolerance, summed over all shots: 0 for a shot that
/// arrives, otherwise its closest approach to its detector before the flight ended (a
/// continuous measure of how near the placement is to a solution). The outcome is
/// `Arrived` only if every shot arrives; otherwise that of the first shot that does not.
pub fn objective(level: &Level, placement: &[Element]) -> (f64, Outcome) {
    let mut rs = RunSettings::with_tolerance(level.physics.tolerances.preview);
    rs.record = false;
    // Searches stay within the cost budget (level::cost): a placement whose flight needs
    // more steps (e.g. ions trapped gyrating until the time limit) counts as failed
    // instead of costing minutes. Found with the analysis log.
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    {
        rs.max_steps = crate::cost::STEPS_LIMIT as u64;
    }
    if level.is_tube() {
        return level.tube_objective(placement);
    }
    if level.has_beams() {
        return beam_objective(level, placement, &rs);
    }
    let mut score = 0.0;
    let mut outcome = Outcome::Arrived;
    for scn in level.scenarios(placement) {
        let tr = run(&scn, &rs);
        if tr.outcome != Outcome::Arrived {
            let d = tr
                .margins
                .as_ref()
                .and_then(|m| m.detector)
                .unwrap_or(f64::INFINITY);
            score += d.max(0.0);
            // In the detector but outside its acceptance: how far outside (radians or
            // relative energy), so that the search can improve on it.
            if tr.outcome == Outcome::Rejected {
                let a = tr
                    .margins
                    .as_ref()
                    .and_then(|m| m.acceptance)
                    .unwrap_or(1.0);
                score += (-a).max(0.0) + 1e-3;
            }
            score += gate_shortfall(&tr);
            if outcome == Outcome::Arrived {
                outcome = tr.outcome;
            }
        }
    }
    (score, outcome)
}

/// For a flight that did not pass every gate: the distance to the first gate it did not
/// pass (its closest approach), and how far outside that gate's conditions it entered,
/// so that the search is guided through the stages in order.
fn gate_shortfall(tr: &physics::trajectory::Trajectory) -> f64 {
    let Some(m) = tr.margins.as_ref() else {
        return 0.0;
    };
    for (k, &g) in m.gates.iter().enumerate() {
        let acc = m.gate_acceptance.get(k).copied().flatten();
        let passed = g <= 0.0 && acc.is_none_or(|a| a >= 0.0);
        if !passed {
            let distance = if g.is_finite() { g.max(0.0) } else { 50.0 };
            return distance + acc.map_or(0.0, |a| (-a).max(0.0)) + 1e-3;
        }
    }
    0.0
}

/// Beam version of `objective`: for each beam shot that falls short of its required
/// transmission, the detector distances (plus gate shortfalls) of the closest of its
/// missing particles (as many as are missing). `Arrived` only if every shot reaches its transmission.
fn beam_objective(level: &Level, placement: &[Element], rs: &RunSettings) -> (f64, Outcome) {
    let shots = level.beam_shots(placement);
    let goals = level.goal_particles();
    let mut score = 0.0;
    let mut outcome = Outcome::Arrived;
    for scn in level.beam_scenarios(placement, physics::conductor::Resolution::Preview) {
        let r = physics::beam::run_beam(&scn, rs);
        // Goal particles: their distance to their detectors.
        for &i in &goals {
            let t = &r.trajectories[i];
            if t.outcome != Outcome::Arrived {
                let m = t.margins.as_ref();
                score += m.and_then(|m| m.detector).unwrap_or(f64::INFINITY).max(0.0)
                    + gate_shortfall(t)
                    + 1e-3;
                if outcome == Outcome::Arrived {
                    outcome = t.outcome;
                }
            }
        }
        for (s, shot) in level.shots.iter().enumerate() {
            let mine: Vec<&physics::trajectory::Trajectory> = r
                .trajectories
                .iter()
                .zip(&shots)
                .filter(|(_, k)| **k == s)
                .map(|(t, _)| t)
                .collect();
            let need = shot.beam.map_or(1.0, |b| b.transmission);
            #[allow(
                clippy::cast_precision_loss,
                clippy::cast_possible_truncation,
                clippy::cast_sign_loss
            )]
            let required = (need * mine.len() as f64 - 1e-9).ceil() as usize;
            let arrived = mine
                .iter()
                .filter(|t| t.outcome == Outcome::Arrived)
                .count();
            if arrived >= required {
                continue;
            }
            let mut missing: Vec<f64> = mine
                .iter()
                .filter(|t| t.outcome != Outcome::Arrived)
                .map(|t| {
                    let m = t.margins.as_ref();
                    let d = m.and_then(|m| m.detector).unwrap_or(f64::INFINITY).max(0.0);
                    let a = if t.outcome == Outcome::Rejected {
                        (-m.and_then(|m| m.acceptance).unwrap_or(1.0)).max(0.0) + 1e-3
                    } else {
                        0.0
                    };
                    d + a + gate_shortfall(t)
                })
                .collect();
            missing.sort_by(f64::total_cmp);
            score += missing.iter().take(required - arrived).sum::<f64>();
            if outcome == Outcome::Arrived {
                outcome = mine
                    .iter()
                    .map(|t| t.outcome)
                    .find(|o| *o != Outcome::Arrived)
                    .unwrap_or(Outcome::Timeout);
            }
        }
    }
    (score, outcome)
}

/// Whether a placement is a verified solution: every shot arrives, verified (beams: every
/// beam shot reaches its verified transmission).
pub fn is_verified_solution(level: &Level, placement: &[Element]) -> bool {
    if level.check_placement(placement).is_err() {
        return false;
    }
    if level.is_tube() {
        // No shots: the tube's verdict (every goal, from both runs). Through the shots'
        // verdicts below, an empty list, every placement of a tube level counted as verified.
        return level.setup_issues(placement).is_empty()
            && level.tube_verdict(placement).status == crate::tube::TubeStatus::Met;
    }
    if level.has_beams() {
        return level.beams_solved(&level.verify_beams(placement));
    }
    level
        .verify_flights(placement)
        .iter()
        .all(|v| v.outcome() == Outcome::Arrived && v.status.is_verified())
}

/// All verified single-element solutions (exhaustive).
pub fn single_element_solutions(level: &Level) -> Vec<Element> {
    single_element_options(level)
        .into_par_iter()
        .filter(|c| objective(level, &[*c]).1 == Outcome::Arrived)
        .filter(|c| is_verified_solution(level, &[*c]))
        .collect()
}

fn canonical(mut p: Vec<Element>) -> Vec<Element> {
    p.sort_by(|a, b| a.node.cmp(&b.node).then(a.value.total_cmp(&b.value)));
    p
}

/// Random-restart simulated annealing for placements of exactly `k` elements. Returns the
/// distinct verified solutions found.
pub fn anneal(
    level: &Level,
    k: usize,
    restarts: u64,
    iterations: u32,
    seed: u64,
) -> Vec<Vec<Element>> {
    let options = single_element_options(level);
    let mut found: Vec<Vec<Element>> = (0..restarts)
        .into_par_iter()
        .filter_map(|r| anneal_once(level, &options, k, iterations, seed.wrapping_add(r)))
        .map(canonical)
        .collect();
    found.sort_by(|a, b| {
        let key = |p: &Vec<Element>| {
            p.iter()
                .map(|c| (c.node, c.value.to_bits()))
                .collect::<Vec<_>>()
        };
        key(a).cmp(&key(b))
    });
    found.dedup();
    found
}

fn anneal_once(
    level: &Level,
    options: &[Element],
    k: usize,
    iterations: u32,
    seed: u64,
) -> Option<Vec<Element>> {
    let mut rng = Rng::new(seed);
    let mut current: Vec<Element> = Vec::with_capacity(k);
    while current.len() < k {
        let c = options[rng.below(options.len())];
        let mut trial = current.clone();
        trial.push(c);
        if level.check_placement(&trial).is_ok() {
            current = trial;
        }
    }
    let (mut score, _) = objective(level, &current);
    // Allowed (value, orientation, frequency, speed) combinations per kind.
    type Choice = (f64, f64, Option<f64>, Option<f64>);
    let values = |kind: ElementKind| -> Vec<Choice> {
        let mut v: Vec<Choice> = options
            .iter()
            .filter(|c| c.kind == kind)
            .map(|c| (c.value, c.angle_deg, c.omega, c.speed))
            .collect();
        let key = |x: &Choice| {
            (
                x.0.to_bits(),
                x.1.to_bits(),
                x.2.map(f64::to_bits),
                x.3.map(f64::to_bits),
            )
        };
        v.sort_by(|a, b| {
            a.0.total_cmp(&b.0)
                .then(a.1.total_cmp(&b.1))
                .then(key(a).2.cmp(&key(b).2))
                .then(key(a).3.cmp(&key(b).3))
        });
        v.dedup_by(|a, b| key(a) == key(b));
        v
    };
    let charge_values = values(ElementKind::Charge);
    let magnet_values = values(ElementKind::Magnet);
    let antenna_values = values(ElementKind::Antenna);
    let plate_values = values(ElementKind::Plate);
    let supply_values = values(ElementKind::Supply);
    let free_values = values(ElementKind::Free);
    let cut_values = values(ElementKind::Cut);
    let capacitor_values = values(ElementKind::Capacitor);
    for it in 0..iterations {
        if score == 0.0 && is_verified_solution(level, &current) {
            return Some(current);
        }
        let temperature = 2.0 * (1.0 - f64::from(it) / f64::from(iterations));
        let mut trial = current.clone();
        let i = rng.below(k);
        match rng.below(3) {
            0 => {
                // Move by up to 3 nodes in x and y.
                let dx = i64::try_from(rng.below(7)).unwrap() - 3;
                let dy = i64::try_from(rng.below(7)).unwrap() - 3;
                let n: Node = trial[i].node;
                trial[i].node = [n[0] + dx, n[1] + dy, n[2]];
            }
            1 => {
                let v = match trial[i].kind {
                    ElementKind::Charge => &charge_values,
                    ElementKind::Magnet => &magnet_values,
                    ElementKind::Antenna => &antenna_values,
                    ElementKind::Plate => &plate_values,
                    ElementKind::Supply => &supply_values,
                    ElementKind::Free => &free_values,
                    ElementKind::Cut => &cut_values,
                    ElementKind::Capacitor => &capacitor_values,
                };
                (
                    trial[i].value,
                    trial[i].angle_deg,
                    trial[i].omega,
                    trial[i].speed,
                ) = v[rng.below(v.len())];
            }
            _ => trial[i] = options[rng.below(options.len())],
        }
        if level.check_placement(&trial).is_err() {
            continue;
        }
        let (s, _) = objective(level, &trial);
        let accept = s <= score || {
            let u = rng.unit();
            temperature > 0.0 && u < libm::exp(-(s - score) / temperature.max(1e-9))
        };
        if accept {
            current = trial;
            score = s;
        }
    }
    (score == 0.0 && is_verified_solution(level, &current)).then_some(current)
}
