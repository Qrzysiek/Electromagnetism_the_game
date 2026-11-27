//! Difficulty analysis of a level (SPEC §7.6).
//!
//! A good puzzle has a large configuration space, a small solution set (so guessing or
//! brute force is hopeless), and a "distance to solution" that changes fairly smoothly
//! under small changes (so a player can learn from attempts). This module measures:
//!
//! - **configuration space**: number of distinct player placements within the limits;
//! - **random solution rate**: fraction of uniformly random placements that solve the
//!   level (pure guessing);
//! - **heuristic search**: how often, and how fast, a local search that only sees the
//!   distance objective (like a player watching the preview) finds a solution;
//! - **smoothness**: rank correlation of the distance between a placement and a
//!   neighbouring one (one small move).

use std::collections::HashMap;
use std::sync::Mutex;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::time::Instant;

use physics::trajectory::Outcome;
use rayon::prelude::*;

use crate::solve::{Rng, is_verified_solution, objective, single_element_options};
use crate::{Element, ElementKind, Level};

/// Results per placement, shared by all samples and search runs: a placement is flown
/// once however often it is drawn (small configuration spaces, e.g. power supplies,
/// would otherwise repeat the same expensive flights thousands of times). Counts of
/// evaluations are unaffected: they measure a player's attempts.
/// A placement as bits, independent of element order.
type Key = Vec<[u64; 7]>;

#[derive(Default)]
struct Memo {
    objective: Mutex<HashMap<Key, (f64, Outcome)>>,
    verified: Mutex<HashMap<Key, bool>>,
    /// Distinct placements flown, and the total and largest wall time of their
    /// objectives (for the progress log).
    flown: AtomicUsize,
    seconds: Mutex<(f64, f64)>,
}

/// An objective evaluation slower than this is logged with its placement.
const SLOW_SECONDS: f64 = 1.0;

/// Progress of one phase of the analysis, logged to stderr every 10 %.
struct Progress {
    what: String,
    total: usize,
    done: AtomicUsize,
    start: Instant,
}

impl Progress {
    fn new(what: String, total: usize) -> Self {
        eprintln!("[analyze] {what}: {total} …");
        Self {
            what,
            total,
            done: AtomicUsize::new(0),
            start: Instant::now(),
        }
    }

    fn tick(&self) {
        let n = self.done.fetch_add(1, Ordering::Relaxed) + 1;
        if self.total >= 10 && (n * 10 / self.total) != ((n - 1) * 10 / self.total) {
            eprintln!(
                "[analyze] {}: {n}/{} after {:.1} s",
                self.what,
                self.total,
                self.start.elapsed().as_secs_f64()
            );
        }
    }
}

fn key(p: &[Element]) -> Key {
    let mut k: Vec<[u64; 7]> = p
        .iter()
        .map(|e| {
            [
                e.node[0].cast_unsigned(),
                e.node[1].cast_unsigned(),
                e.node[2].cast_unsigned(),
                e.kind as u64,
                e.value.to_bits(),
                e.angle_deg.to_bits(),
                e.omega.map_or(u64::MAX, f64::to_bits),
            ]
        })
        .collect();
    k.sort_unstable();
    k
}

impl Memo {
    fn objective(&self, level: &Level, p: &[Element]) -> (f64, Outcome) {
        let k = key(p);
        if let Some(r) = self.objective.lock().expect("memo").get(&k) {
            return *r;
        }
        let start = Instant::now();
        let r = objective(level, p);
        let t = start.elapsed().as_secs_f64();
        self.flown.fetch_add(1, Ordering::Relaxed);
        {
            let mut s = self.seconds.lock().expect("memo");
            s.0 += t;
            s.1 = s.1.max(t);
        }
        if t > SLOW_SECONDS {
            eprintln!(
                "[analyze] slow evaluation: {t:.1} s, outcome {:?}, placement {:?}",
                r.1,
                p.iter()
                    .map(|e| (e.kind, e.node, e.value))
                    .collect::<Vec<_>>()
            );
        }
        self.objective.lock().expect("memo").insert(k, r);
        r
    }

    fn report(&self, phase: &str, start: Instant) {
        let (total, max) = *self.seconds.lock().expect("memo");
        eprintln!(
            "[analyze] {phase} done in {:.1} s; {} distinct placements flown so far, {:.1} s \
             of flights, slowest {:.2} s",
            start.elapsed().as_secs_f64(),
            self.flown.load(Ordering::Relaxed),
            total,
            max
        );
    }

    /// Whether `p` is a verified solution (only flown if its objective says it arrives).
    fn solves(&self, level: &Level, p: &[Element]) -> bool {
        if self.objective(level, p).1 != Outcome::Arrived {
            return false;
        }
        let k = key(p);
        if let Some(r) = self.verified.lock().expect("memo").get(&k) {
            return *r;
        }
        let r = is_verified_solution(level, p);
        self.verified.lock().expect("memo").insert(k, r);
        r
    }
}

#[derive(Clone, Debug)]
pub struct Analysis {
    /// log10 of the number of distinct placements.
    pub config_space_log10: f64,
    pub random_samples: usize,
    pub random_solutions: usize,
    pub search_runs: usize,
    pub search_successes: usize,
    /// Mean number of objective evaluations of the successful searches.
    pub search_mean_evaluations: f64,
    /// Evaluation budget per search run.
    pub search_budget: u32,
    /// Spearman rank correlation of the objective across one-move neighbours.
    pub smoothness: f64,
}

impl Analysis {
    /// Upper estimate of the random solution rate (rule of three when none were found).
    pub fn random_rate(&self) -> f64 {
        #[allow(clippy::cast_precision_loss)]
        let (s, n) = (self.random_solutions as f64, self.random_samples as f64);
        if self.random_solutions == 0 {
            3.0 / n
        } else {
            s / n
        }
    }

    pub fn search_rate(&self) -> f64 {
        #[allow(clippy::cast_precision_loss)]
        let r = self.search_successes as f64 / self.search_runs.max(1) as f64;
        r
    }

    /// Expected objective evaluations for the heuristic search to find a solution
    /// (restarting after each failed run); infinite if it never succeeded.
    pub fn expected_search_effort(&self) -> f64 {
        let p = self.search_rate();
        if p == 0.0 {
            return f64::INFINITY;
        }
        // Failed runs cost the full budget; the successful one its mean.
        f64::from(self.search_budget) * (1.0 - p) / p + self.search_mean_evaluations
    }

    /// Expected evaluations for random guessing to find a solution.
    pub fn expected_guess_effort(&self) -> f64 {
        1.0 / self.random_rate()
    }
}

fn ln_choose(n: u64, k: u64) -> f64 {
    #[allow(clippy::cast_precision_loss)]
    (0..k)
        .map(|i| libm::log((n - i) as f64) - libm::log((i + 1) as f64))
        .sum()
}

/// log10 of the number of placements: subsets of at most `max` options of each kind.
fn config_space_log10(level: &Level, options: &[Element]) -> f64 {
    let count = |kind: ElementKind| options.iter().filter(|e| e.kind == kind).count() as u64;
    let subsets = |n: u64, max: u64| -> f64 {
        // ln Σ_{j=0..max} C(n, j), via log-sum-exp.
        let terms: Vec<f64> = (0..=max.min(n)).map(|j| ln_choose(n, j)).collect();
        let m = terms.iter().copied().fold(f64::NEG_INFINITY, f64::max);
        m + libm::log(terms.iter().map(|t| libm::exp(t - m)).sum::<f64>())
    };
    let ln = subsets(
        count(ElementKind::Charge),
        u64::from(level.limits.max_charges),
    ) + subsets(
        count(ElementKind::Magnet),
        u64::from(level.limits.max_magnets),
    ) + subsets(
        count(ElementKind::Antenna),
        u64::from(level.limits.max_antennas),
    ) + subsets(
        count(ElementKind::Plate),
        u64::from(level.limits.max_plates),
    ) + subsets(count(ElementKind::Free), u64::from(level.limits.max_free));
    // Each supply: off or one of its listed values.
    #[allow(clippy::cast_precision_loss)]
    let supplies: f64 = level
        .supply_targets()
        .iter()
        .map(|&(_, t)| libm::log(level.supply_list(t).len() as f64 + 1.0))
        .sum();
    (ln + supplies) / std::f64::consts::LN_10
}

/// A random valid placement: a random number of elements of each kind, each a random
/// allowed option, and each power supply off or at a random listed potential (at least
/// one element in total). Empty only if the level offers the player nothing.
fn random_placement(level: &Level, options: &[Element], rng: &mut Rng) -> Vec<Element> {
    if options.is_empty() {
        return Vec::new();
    }
    let by_kind = |k: ElementKind| -> Vec<Element> {
        options.iter().copied().filter(|e| e.kind == k).collect()
    };
    let (charges, magnets, antennas, plates, frees) = (
        by_kind(ElementKind::Charge),
        by_kind(ElementKind::Magnet),
        by_kind(ElementKind::Antenna),
        by_kind(ElementKind::Plate),
        by_kind(ElementKind::Free),
    );
    let targets = level.supply_targets();
    loop {
        let nc = rng.below(level.limits.max_charges as usize + 1);
        let nm = rng.below(level.limits.max_magnets as usize + 1);
        let na = rng.below(level.limits.max_antennas as usize + 1);
        let np = rng.below(level.limits.max_plates as usize + 1);
        let nf = rng.below(level.limits.max_free as usize + 1);
        let mut p: Vec<Element> = Vec::new();
        for &(c, target) in &targets {
            let values = level.supply_list(target);
            let k = rng.below(values.len() + 1);
            if k > 0 {
                p.push(Element::supply(c, values[k - 1]));
            }
        }
        if nc + nm + na + np + nf + p.len() == 0 {
            continue;
        }
        for (pool, n) in [
            (&charges, nc),
            (&magnets, nm),
            (&antennas, na),
            (&plates, np),
            (&frees, nf),
        ] {
            let mut tries = 0;
            while p.iter().filter(|e| pool.contains(e)).count() < n && tries < 100 {
                tries += 1;
                let e = pool[rng.below(pool.len())];
                let mut trial = p.clone();
                trial.push(e);
                if level.check_placement(&trial).is_ok() {
                    p = trial;
                }
            }
        }
        if !p.is_empty() {
            return p;
        }
    }
}

/// One small change: move an element by one or two nodes, change its value to a
/// neighbouring allowed one (or rotate an antenna by one step, or change its frequency
/// to a neighbouring allowed one), flip its sign, or add/remove an element.
fn neighbour(level: &Level, p: &[Element], options: &[Element], rng: &mut Rng) -> Vec<Element> {
    for _ in 0..50 {
        let mut t = p.to_vec();
        match rng.below(5) {
            0 | 1 if !t.is_empty() => {
                let i = rng.below(t.len());
                let d = |r: &mut Rng| i64::try_from(r.below(5)).unwrap() - 2;
                let n = t[i].node;
                t[i].node = [n[0] + d(rng), n[1] + d(rng), n[2]];
            }
            2 if t.iter().any(|e| e.kind == ElementKind::Antenna) && rng.below(2) == 0 => {
                // Rotate an antenna by one allowed step.
                let idx: Vec<usize> = (0..t.len())
                    .filter(|&j| t[j].kind == ElementKind::Antenna)
                    .collect();
                let i = idx[rng.below(idx.len())];
                let angles = crate::ANTENNA_ANGLES;
                let k = angles
                    .iter()
                    .position(|a| a.to_bits() == t[i].angle_deg.to_bits())
                    .unwrap_or(0);
                let k2 = if rng.below(2) == 0 {
                    (k + angles.len() - 1) % angles.len()
                } else {
                    (k + 1) % angles.len()
                };
                t[i].angle_deg = angles[k2];
                // Or, where the level offers frequencies, change to a neighbouring one.
                let omegas = &level.limits.antenna_omegas;
                if !omegas.is_empty() && rng.below(2) == 0 {
                    t[i].angle_deg = p[i].angle_deg;
                    let k = omegas
                        .iter()
                        .position(|w| Some(w.to_bits()) == t[i].omega.map(f64::to_bits))
                        .unwrap_or(0);
                    let k2 = if rng.below(2) == 0 {
                        k.saturating_sub(1)
                    } else {
                        (k + 1).min(omegas.len() - 1)
                    };
                    t[i].omega = Some(omegas[k2]);
                }
            }
            2 if !t.is_empty() => {
                let i = rng.below(t.len());
                let list = match t[i].kind {
                    ElementKind::Charge => &level.limits.magnitudes,
                    ElementKind::Magnet => &level.limits.magnet_strengths,
                    ElementKind::Antenna => &level.limits.antenna_amplitudes,
                    // A free charge: turn it by one step (or change its speed, or its
                    // charge, to a neighbouring listed one).
                    ElementKind::Free => {
                        let step = |list: &[f64], x: f64, up: bool| {
                            let mut sorted = list.to_vec();
                            sorted.sort_by(f64::total_cmp);
                            let k = sorted
                                .iter()
                                .position(|v| v.to_bits() == x.to_bits())
                                .unwrap_or(0);
                            let k2 = if up {
                                (k + 1).min(sorted.len() - 1)
                            } else {
                                k.saturating_sub(1)
                            };
                            sorted[k2]
                        };
                        let up = rng.below(2) == 0;
                        match rng.below(3) {
                            0 => t[i].angle_deg = step(&crate::FREE_ANGLES, t[i].angle_deg, up),
                            1 => {
                                let v = t[i].speed.unwrap_or(0.0);
                                t[i].speed = Some(step(&level.limits.free_speeds, v, up));
                            }
                            _ => t[i].value = step(&level.limits.free_charges, t[i].value, up),
                        }
                        if !t.is_empty() && t != p && level.check_placement(&t).is_ok() {
                            return t;
                        }
                        continue;
                    }
                    // A capacitor: step to a neighbouring listed capacitance (DEC-44).
                    ElementKind::Capacitor => {
                        let mut list = level.limits.capacitances.clone();
                        list.sort_by(f64::total_cmp);
                        let k = list
                            .iter()
                            .position(|c| c.to_bits() == t[i].value.to_bits())
                            .unwrap_or(0);
                        let k2 = if rng.below(2) == 0 {
                            k.saturating_sub(1)
                        } else {
                            (k + 1).min(list.len().saturating_sub(1))
                        };
                        if let Some(&c) = list.get(k2) {
                            t[i].value = c;
                        }
                        if t != p && level.check_placement(&t).is_ok() {
                            return t;
                        }
                        continue;
                    }
                    // A cut: turn it (along x or along y).
                    ElementKind::Cut => {
                        t[i].angle_deg = if t[i].angle_deg == 0.0 { 90.0 } else { 0.0 };
                        if t != p && level.check_placement(&t).is_ok() {
                            return t;
                        }
                        continue;
                    }
                    // Signed lists: step to a neighbouring potential, or turn a plate, or
                    // step a supply's frequency where it has a frequency slider.
                    kind @ (ElementKind::Plate | ElementKind::Supply) => {
                        let target = level
                            .supply_targets()
                            .iter()
                            .find(|(c, _)| *c == t[i].node)
                            .map(|&(_, target)| target);
                        let tuned = kind == ElementKind::Supply
                            && target.is_some_and(|t| level.supply_frequencies(t).is_some());
                        // A frequency-only supply has nothing else to step.
                        let only = target.is_some_and(|t| level.frequency_only(t));
                        if kind == ElementKind::Plate && rng.below(2) == 0 {
                            t[i].angle_deg = if t[i].angle_deg == 0.0 { 90.0 } else { 0.0 };
                        } else if tuned && (only || rng.below(2) == 0) {
                            let mut omegas = level.limits.supply_omegas.clone();
                            omegas.sort_by(f64::total_cmp);
                            let k = omegas
                                .iter()
                                .position(|w| Some(w.to_bits()) == t[i].omega.map(f64::to_bits))
                                .unwrap_or(0);
                            let k2 = if rng.below(2) == 0 {
                                k.saturating_sub(1)
                            } else {
                                (k + 1).min(omegas.len() - 1)
                            };
                            t[i].omega = Some(omegas[k2]);
                        } else {
                            let list = if kind == ElementKind::Plate {
                                &level.limits.plate_voltages
                            } else {
                                level
                                    .supply_targets()
                                    .iter()
                                    .find(|(c, _)| *c == t[i].node)
                                    .map_or(&level.limits.supply_voltages[..], |&(_, target)| {
                                        level.supply_list(target)
                                    })
                            };
                            let mut sorted = list.to_vec();
                            sorted.sort_by(f64::total_cmp);
                            let k = sorted
                                .iter()
                                .position(|v| v.to_bits() == t[i].value.to_bits())
                                .unwrap_or(0);
                            let k2 = if rng.below(2) == 0 {
                                k.saturating_sub(1)
                            } else {
                                (k + 1).min(sorted.len() - 1)
                            };
                            t[i].value = sorted[k2];
                        }
                        if !t.is_empty() && t != p && level.check_placement(&t).is_ok() {
                            return t;
                        }
                        continue;
                    }
                };
                let k = list
                    .iter()
                    .position(|m| m.to_bits() == t[i].value.abs().to_bits())
                    .unwrap_or(0);
                let k2 = if rng.below(2) == 0 {
                    k.saturating_sub(1)
                } else {
                    (k + 1).min(list.len() - 1)
                };
                t[i].value = t[i].value.signum() * list[k2];
            }
            3 if !t.is_empty() => {
                let i = rng.below(t.len());
                if t[i].kind != ElementKind::Cut {
                    t[i].value = -t[i].value;
                }
            }
            _ => {
                if !t.is_empty() && rng.below(2) == 0 {
                    let i = rng.below(t.len());
                    t.remove(i);
                } else {
                    t.push(options[rng.below(options.len())]);
                }
            }
        }
        if !t.is_empty() && t != p && level.check_placement(&t).is_ok() {
            return t;
        }
    }
    p.to_vec()
}

/// Heuristic search that only sees the distance objective: greedy local search with
/// occasional acceptance of worse moves. Returns the evaluations used if it found a
/// verified solution within `budget`.
fn search(level: &Level, options: &[Element], budget: u32, seed: u64, memo: &Memo) -> Option<u32> {
    let mut rng = Rng::new(seed);
    let mut current = random_placement(level, options, &mut rng);
    let (mut score, mut outcome) = memo.objective(level, &current);
    for eval in 1..=budget {
        if outcome == Outcome::Arrived && memo.solves(level, &current) {
            return Some(eval);
        }
        let trial = neighbour(level, &current, options, &mut rng);
        let (s, o) = memo.objective(level, &trial);
        let temperature = 0.5 * (1.0 - f64::from(eval) / f64::from(budget));
        let accept = s <= score || rng.unit() < libm::exp(-(s - score) / temperature.max(1e-9));
        if accept {
            current = trial;
            score = s;
            outcome = o;
        }
    }
    None
}

fn ranks(v: &[f64]) -> Vec<f64> {
    let mut idx: Vec<usize> = (0..v.len()).collect();
    idx.sort_by(|&a, &b| v[a].total_cmp(&v[b]));
    let mut r = vec![0.0; v.len()];
    for (rank, &i) in idx.iter().enumerate() {
        #[allow(clippy::cast_precision_loss)]
        {
            r[i] = rank as f64;
        }
    }
    r
}

fn spearman(a: &[f64], b: &[f64]) -> f64 {
    let (ra, rb) = (ranks(a), ranks(b));
    #[allow(clippy::cast_precision_loss)]
    let n = ra.len() as f64;
    let (ma, mb) = (ra.iter().sum::<f64>() / n, rb.iter().sum::<f64>() / n);
    let cov: f64 = ra.iter().zip(&rb).map(|(x, y)| (x - ma) * (y - mb)).sum();
    let va: f64 = ra.iter().map(|x| (x - ma).powi(2)).sum();
    let vb: f64 = rb.iter().map(|y| (y - mb).powi(2)).sum();
    cov / (va * vb).sqrt()
}

pub fn analyze(level: &Level, samples: usize, runs: usize, budget: u32, seed: u64) -> Analysis {
    let options = single_element_options(level);
    let config_space_log10 = config_space_log10(level, &options);
    let memo = Memo::default();
    let name = &level.name;

    // Random guessing.
    let start = Instant::now();
    let progress = Progress::new(format!("{name}: random placements"), samples);
    let random_solutions = (0..samples)
        .into_par_iter()
        .filter(|&i| {
            let mut rng = Rng::new(seed ^ (i as u64).wrapping_mul(0x9E37_79B9));
            let p = random_placement(level, &options, &mut rng);
            let ok = memo.solves(level, &p);
            progress.tick();
            ok
        })
        .count();
    memo.report(&format!("{name}: random placements"), start);

    // Heuristic search.
    let start = Instant::now();
    let progress = Progress::new(format!("{name}: search runs"), runs);
    let results: Vec<Option<u32>> = (0..runs)
        .into_par_iter()
        .map(|r| {
            let found = search(
                level,
                &options,
                budget,
                seed.wrapping_add(1000 + r as u64),
                &memo,
            );
            progress.tick();
            found
        })
        .collect();
    memo.report(&format!("{name}: search"), start);
    let successes: Vec<u32> = results.into_iter().flatten().collect();
    #[allow(clippy::cast_precision_loss)]
    let search_mean_evaluations = if successes.is_empty() {
        f64::NAN
    } else {
        successes.iter().map(|&e| f64::from(e)).sum::<f64>() / successes.len() as f64
    };

    // Smoothness.
    let start = Instant::now();
    let pairs: Vec<(f64, f64)> = (0..samples.min(400))
        .into_par_iter()
        .map(|i| {
            let mut rng = Rng::new(seed ^ 0xABCD ^ (i as u64).wrapping_mul(31));
            let p = random_placement(level, &options, &mut rng);
            let q = neighbour(level, &p, &options, &mut rng);
            (memo.objective(level, &p).0, memo.objective(level, &q).0)
        })
        .collect();
    memo.report(&format!("{name}: smoothness"), start);
    let (a, b): (Vec<f64>, Vec<f64>) = pairs.into_iter().unzip();

    Analysis {
        config_space_log10,
        random_samples: samples,
        random_solutions,
        search_runs: runs,
        search_successes: successes.len(),
        search_mean_evaluations,
        search_budget: budget,
        smoothness: spearman(&a, &b),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A level whose only choices are power supplies: its configurations are counted
    /// (off or one of the listed candidate potentials: the player's slider is continuous,
    /// the analysis samples its candidates), random placements exist (this used to loop
    /// forever), and every distinct placement is flown once.
    #[test]
    #[allow(clippy::cast_precision_loss)]
    fn power_supply_levels_are_analysed() {
        let l = crate::shipped("power_supply");
        let a = analyze(&l, 40, 2, 10, 1);
        let configs = 1.0 + l.limits.supply_voltages.len() as f64;
        assert!((a.config_space_log10 - libm::log10(configs)).abs() < 1e-12);
        assert!(a.random_solutions > 0 && a.random_solutions < 40);
        let options = single_element_options(&l);
        let memo = Memo::default();
        let mut rng = Rng::new(3);
        for _ in 0..20 {
            let p = random_placement(&l, &options, &mut rng);
            assert!(!p.is_empty() && l.check_placement(&p).is_ok());
            memo.solves(&l, &p);
        }
        assert!(memo.objective.lock().unwrap().len() <= l.limits.supply_voltages.len());
    }
}
