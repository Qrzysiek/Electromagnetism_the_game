//! Background physics thread. The editor submits the latest setup (level and player
//! elements); stale requests are dropped. The worker builds the scenarios (metal spheres
//! need a one-off factorization per geometry, which must not stall rendering), sends
//! every flight's preview trajectory first, then every flight's verification verdict
//! (SPEC §2.3). Verification uses the field at verification resolution (it differs from
//! the preview's only with metal: spheres, electrodes, player plates; PHYSICS.md
//! §2.6–2.7), and an interacting beam at finite c flies the exact retarded interaction
//! there (the preview the quasi-static one). Every flight is timed for the sandbox's
//! resource meters (`level::cost`).

use std::sync::atomic::{AtomicU64, Ordering};
use std::sync::mpsc::{Receiver, Sender, channel};
use std::sync::{Arc, Mutex};
use std::time::Instant;

use physics::DVec3;
use physics::conductor::Resolution;
use physics::field::{FieldSolver, LevelField};
use physics::trajectory::{Outcome, RunSettings, Scenario, Trajectory, run_cancellable};
use physics::verify::{Status, Tolerances, classify};

pub struct Request {
    pub revision: u64,
    pub level: level::Level,
    pub placement: Vec<level::Element>,
}

#[derive(Clone, Copy, Debug)]
pub struct PathPoint {
    pub t: f64,
    pub x: DVec3,
    pub p: DVec3,
    pub kinetic: f64,
    /// Potential energy relative to the launch point, `q(φ(x) − φ(A)) − m(B_z(x) − B_z(A))`,
    /// with the energy `½ q φ_self` of the particle's own image in metal spheres.
    pub potential: f64,
    /// Energy lost to radiation so far (minus the work of the radiation-reaction force;
    /// 0 when radiation reaction is off).
    pub radiated: f64,
    /// The whole force of the flight: Lorentz force (with the image in metal), the
    /// moment's `m ∇B_z`, and the radiation reaction when the level includes it.
    pub force: DVec3,
    pub speed_over_c: f64,
}

#[derive(Clone, Debug)]
pub struct Preview {
    pub path: Vec<PathPoint>,
    pub outcome: Outcome,
    pub flight_time: f64,
    pub energy_rel_error: f64,
    pub radiated_fraction: f64,
    pub max_speed_over_c: f64,
    /// Radiation reaction included in the dynamics.
    pub radiation_reaction: bool,
    /// Energy lost to radiation (with radiation reaction), relative to T₀.
    pub radiation_loss_fraction: f64,
    /// Largest |F_RR| / |F_Lorentz| (validity of the Landau–Lifshitz treatment).
    pub reaction_ratio_max: f64,
    /// Bound on the electrodes' neglected image force along the path, relative to the
    /// force that matters (`level::electrode_image_force_bound`); 0 without electrodes.
    pub image_force_bound: f64,
    /// With a radiation goal, on arrival: the measured energy per steradian.
    pub radiation: Option<f64>,
    /// With a radiation goal: the spectrum over the goal's directions, `(ω, d²I/dω dΩ)`,
    /// from 0 to `spectrum_top` (twice the band's top; without a band, three times the
    /// flight's largest critical frequency).
    pub spectrum: Vec<(f64, f64)>,
    pub spectrum_top: f64,
}

/// Preview of a beam flight (`level::beam`): every particle's path `(t, x)`, its shot
/// and its outcome.
#[derive(Clone, Debug)]
pub struct BeamPreview {
    pub paths: Vec<Vec<(f64, DVec3)>>,
    pub shots: Vec<usize>,
    pub outcomes: Vec<Outcome>,
    /// Energy drift of the whole system (between removals), relative; NaN at finite c
    /// with interaction (the field carries energy).
    pub energy_rel_error: f64,
    /// Largest radiated energy of a particle (Liénard), relative to its launch energy.
    pub radiated_max: f64,
    /// Quasi-static interaction: the largest estimated relative error of a particle's
    /// interaction impulse (`BeamRun::neglected_retardation`).
    pub retardation_max: f64,
    /// Per particle: world-line samples `(t, x, v, a)` (for the field views; a particle
    /// that left the arena flies on, and its samples go on), and where and when it was
    /// absorbed (None if it flew to the time limit or left the arena).
    pub worldlines: Vec<Vec<(f64, DVec3, DVec3, DVec3)>>,
    pub ends: Vec<Option<(f64, DVec3)>>,
    /// Per particle: its fade in a screening cup, if it entered one (its world line then
    /// goes on uniformly into the cup).
    pub fades: Vec<Option<physics::beam::Fade>>,
    /// The beam's energy budget along the flight.
    pub energy: Vec<physics::beam::EnergySample>,
    /// Flown with the exact retarded interaction.
    pub retarded: bool,
    /// The radiation goals of the flight's particles (PHYSICS.md §3.4): every charge's
    /// radiation together, their far fields added.
    pub radiation: Vec<BeamRadiation>,
}

/// A radiation goal in a beam flight: measured on the particle's arrival (or, for display,
/// over its flight so far), with every charge's radiation up to then, coherently.
#[derive(Clone, Debug)]
pub struct BeamRadiation {
    /// The shot whose detector has the goal.
    pub shot: usize,
    /// Energy per steradian into the goal.
    pub value: f64,
    /// The spectrum over the goal's directions, `(ω, d²I/dω dΩ)`, from 0 to `spectrum_top`.
    pub spectrum: Vec<(f64, f64)>,
    pub spectrum_top: f64,
}

#[derive(Clone, Debug)]
pub enum Response {
    Preview {
        revision: u64,
        /// Flight index (`Level::flight_of`).
        flight: usize,
        preview: Preview,
    },
    Verified {
        revision: u64,
        /// Flight index (`Level::flight_of`).
        flight: usize,
        status: Status,
        outcome: Outcome,
    },
    /// Beam levels: the preview of flight `flight` (one per disturbance).
    BeamPreview {
        revision: u64,
        flight: usize,
        preview: BeamPreview,
    },
    /// Beam levels: each particle's verification verdict and outcome, and the verdict's
    /// own flight when its model differs from the preview's (the exact retarded
    /// interaction at finite c, metal at verification resolution): the views show it
    /// once it arrives.
    BeamVerified {
        revision: u64,
        flight: usize,
        results: Vec<(Status, Outcome)>,
        run: Option<BeamPreview>,
    },
    /// Measured cost so far (after every flight).
    Cost {
        revision: u64,
        cost: level::cost::Cost,
    },
    /// Levels with circuits: the driven quantities over time and the model notes (which
    /// need the solved circuit, so they are made here rather than on the render thread).
    Circuit { revision: u64, view: CircuitView },
    /// A setup the physics cannot compute (`Level::setup_issues`): nothing is flown.
    Invalid { revision: u64, issues: Vec<String> },
    /// Tube levels (`level::tube`): the next piece of the streamed preview run (its
    /// frames; the first also carries the segments; the goal's current once the run has
    /// passed the goal window), and whether the run is complete.
    TubeChunk {
        revision: u64,
        chunk: std::sync::Arc<level::tube::TubeRun>,
        done: bool,
    },
    /// Tube levels: the verification's verdict.
    TubeVerified {
        revision: u64,
        verdict: level::tube::TubeVerdict,
    },
}

/// The circuits of a level (PHYSICS.md §2.10) for the panel.
#[derive(Clone, Debug)]
pub struct CircuitView {
    /// Each driven electrode's potential and each driven coil's strength κ over the
    /// circuit's lab time: (label, samples (t, value)).
    pub plots: Vec<(String, Vec<(f64, f64)>)>,
    pub notes: Vec<level::model::ModelNote>,
}

/// The circuit view of a placement, from its (preview) field.
fn circuit_view(
    level: &level::Level,
    placement: &[level::Element],
    field: &physics::field::LevelField,
) -> CircuitView {
    let mut plots = Vec::new();
    if let Some(d) = &field.drives {
        // Dense enough for the panel to zoom in on the flights (a few % of the circuit's
        // time) with ~100 points.
        let t_end = level.drive_end();
        let times = || (0..=4000).map(move |k| t_end * f64::from(k) / 4000.0);
        for &(e, node) in &d.electrodes {
            let driven = level.electrodes.get(e).is_some_and(|el| el.drive.is_some());
            plots.push((
                format!(
                    "{}{}: potential",
                    level.electrode_name(e),
                    if driven { "" } else { " (floating)" }
                ),
                times()
                    .map(|t| (t, d.solution.potential(node, t)))
                    .collect(),
            ));
        }
        // Loop i is the i-th circular coil, polygon i the i-th polygonal one.
        let nth = |circle: bool, i: usize| {
            level
                .coils
                .iter()
                .enumerate()
                .filter(|(_, c)| matches!(c, level::Coil::Circle { .. }) == circle)
                .nth(i)
                .map_or(i, |(j, _)| j)
        };
        let coils = d
            .loops
            .iter()
            .map(|&(i, k)| (nth(true, i), k))
            .chain(d.polygons.iter().map(|&(i, k)| (nth(false, i), k)));
        for (coil, k) in coils {
            plots.push((
                format!("Coil {}: strength κ", coil + 1),
                times()
                    .map(|t| (t, d.solution.current(k, t) * d.per_current))
                    .collect(),
            ));
        }
    }
    CircuitView {
        plots,
        notes: level.model_notes(placement),
    }
}

pub struct Worker {
    tx: Sender<Request>,
    rx: Mutex<Receiver<Response>>,
    /// Revision of the newest submitted setup: flights of older ones are abandoned
    /// mid-flight, so a stale (possibly slow) computation never delays the current one.
    latest: Arc<AtomicU64>,
}

impl Worker {
    pub fn spawn() -> Self {
        let (req_tx, req_rx) = channel::<Request>();
        let (resp_tx, resp_rx) = channel::<Response>();
        let latest = Arc::new(AtomicU64::new(0));
        let seen = latest.clone();
        std::thread::Builder::new()
            .name("physics".into())
            .spawn(move || worker_loop(&req_rx, &resp_tx, &seen))
            .expect("spawn physics thread");
        Self {
            tx: req_tx,
            rx: Mutex::new(resp_rx),
            latest,
        }
    }

    pub fn submit(&self, req: Request) {
        self.latest.store(req.revision, Ordering::Release);
        let _ = self.tx.send(req);
    }

    pub fn poll(&self) -> Vec<Response> {
        self.rx.lock().unwrap().try_iter().collect()
    }
}

fn latest(rx: &Receiver<Request>, mut req: Request) -> Request {
    while let Ok(newer) = rx.try_recv() {
        req = newer;
    }
    req
}

/// Sends responses to the game and records them, so that a finished computation can be
/// replayed for an identical setup. Shared by a tube level's two threads (its
/// verification beside the display run's stream): the record in the order sent.
struct Sink<'a> {
    tx: &'a Sender<Response>,
    record: Mutex<Vec<Response>>,
}

impl Sink<'_> {
    /// `Err` if the game has gone away.
    fn send(&self, r: Response) -> Result<(), ()> {
        let mut record = self
            .record
            .lock()
            .unwrap_or_else(std::sync::PoisonError::into_inner);
        record.push(r.clone());
        self.tx.send(r).map_err(|_| ())
    }
}

/// Results of recent setups, keyed by their content (level and placement): editing a
/// setup back to one computed before (undo, moving an element back, switching levels
/// back and forth) replays its results instead of computing them again. Only complete
/// computations are kept, the most recent first.
struct ResultCache {
    entries: std::collections::VecDeque<(u64, Vec<Response>)>,
}

/// How many setups the cache keeps.
const CACHE_SETUPS: usize = 24;

impl ResultCache {
    fn key(req: &Request) -> u64 {
        use std::hash::{Hash, Hasher};
        let mut h = std::collections::hash_map::DefaultHasher::new();
        serde_json::to_string(&(&req.level, &req.placement))
            .unwrap_or_default()
            .hash(&mut h);
        h.finish()
    }

    fn get(&mut self, key: u64) -> Option<Vec<Response>> {
        let i = self.entries.iter().position(|e| e.0 == key)?;
        let entry = self.entries.remove(i)?;
        let out = entry.1.clone();
        self.entries.push_front(entry);
        Some(out)
    }

    fn put(&mut self, key: u64, responses: Vec<Response>) {
        self.entries.retain(|e| e.0 != key);
        self.entries.push_front((key, responses));
        self.entries.truncate(CACHE_SETUPS);
    }
}

/// A recorded response for another revision (the same setup).
fn retag(r: Response, revision: u64) -> Response {
    match r {
        Response::Preview {
            flight, preview, ..
        } => Response::Preview {
            revision,
            flight,
            preview,
        },
        Response::Verified {
            flight,
            status,
            outcome,
            ..
        } => Response::Verified {
            revision,
            flight,
            status,
            outcome,
        },
        Response::BeamPreview {
            flight, preview, ..
        } => Response::BeamPreview {
            revision,
            flight,
            preview,
        },
        Response::BeamVerified {
            flight,
            results,
            run,
            ..
        } => Response::BeamVerified {
            revision,
            flight,
            results,
            run,
        },
        Response::Cost { cost, .. } => Response::Cost { revision, cost },
        Response::Circuit { view, .. } => Response::Circuit { revision, view },
        Response::Invalid { issues, .. } => Response::Invalid { revision, issues },
        Response::TubeChunk { chunk, done, .. } => Response::TubeChunk {
            revision,
            chunk,
            done,
        },
        Response::TubeVerified { verdict, .. } => Response::TubeVerified { revision, verdict },
    }
}

/// Runs a metal-field build that a newer setup (another level, an edit) abandons at its
/// next checkpoint (`physics::cancel`); `None` then.
fn unless_stale<T>(newest: &Arc<AtomicU64>, revision: u64, f: impl FnOnce() -> T) -> Option<T> {
    let wanted = newest.clone();
    physics::cancel::cancellable(move || wanted.load(Ordering::Acquire) == revision, f)
}

fn worker_loop(rx: &Receiver<Request>, out: &Sender<Response>, newest: &Arc<AtomicU64>) {
    let mut next: Option<Request> = None;
    let mut cache = ResultCache {
        entries: std::collections::VecDeque::new(),
    };
    'requests: loop {
        let req = match next.take() {
            Some(r) => r,
            None => match rx.recv() {
                Ok(r) => r,
                Err(_) => return,
            },
        };
        let req = latest(rx, req);
        let key = ResultCache::key(&req);
        if let Some(responses) = cache.get(key) {
            for r in responses {
                if out.send(retag(r, req.revision)).is_err() {
                    return;
                }
            }
            continue 'requests;
        }
        let sink = Sink {
            tx: out,
            record: Mutex::new(Vec::new()),
        };
        let tx = &sink;
        let current = |r: u64| newest.load(Ordering::Acquire) == r;
        let issues = req.level.setup_issues(&req.placement);
        if !issues.is_empty() {
            let msg = Response::Invalid {
                revision: req.revision,
                issues,
            };
            if tx.send(msg).is_err() {
                return;
            }
            cache.put(
                key,
                sink.record
                    .into_inner()
                    .unwrap_or_else(std::sync::PoisonError::into_inner),
            );
            continue 'requests;
        }
        if req.level.is_tube() {
            if !tube_request(&req, tx, newest) {
                return;
            }
            // Not cached: a streamed display run holds ~10 MB of frames.
            continue 'requests;
        }
        if req.level.has_beams() {
            if !beam_request(&req, tx, newest) {
                return;
            }
            if current(req.revision) {
                cache.put(
                    key,
                    sink.record
                        .into_inner()
                        .unwrap_or_else(std::sync::PoisonError::into_inner),
                );
            }
            continue 'requests;
        }
        let metal = req.level.has_metal(&req.placement);
        let mut cost = level::cost::Cost::new(&req.level);
        let Some(scenarios) =
            unless_stale(newest, req.revision, || req.level.scenarios(&req.placement))
        else {
            continue 'requests;
        };
        let tolerances: Tolerances = req.level.tolerances();
        if metal {
            // Also builds (and caches) the display systems off the render thread.
            let Some(display) = unless_stale(newest, req.revision, || {
                req.level.field_at(&req.placement, Resolution::Display).0
            }) else {
                continue 'requests;
            };
            cost.add_field(&display);
            cost.add_field(&scenarios[0].field);
        }
        let send_cost = |cost: &level::cost::Cost| {
            tx.send(Response::Cost {
                revision: req.revision,
                cost: *cost,
            })
            .is_ok()
        };
        if !send_cost(&cost) {
            return;
        }
        if req.level.has_drives() {
            let Some(view) = unless_stale(newest, req.revision, || {
                circuit_view(&req.level, &req.placement, &scenarios[0].field)
            }) else {
                continue 'requests;
            };
            if tx
                .send(Response::Circuit {
                    revision: req.revision,
                    view,
                })
                .is_err()
            {
                return;
            }
        }

        let mut previews: Vec<Trajectory> = Vec::new();
        for (shot, scn) in scenarios.iter().enumerate() {
            let start = Instant::now();
            let Some((traj, preview)) =
                preview_shot(scn, tolerances.preview, || current(req.revision))
            else {
                continue 'requests;
            };
            cost.add_preview(start.elapsed().as_secs_f64(), &traj);
            if !send_cost(&cost) {
                return;
            }
            previews.push(traj);
            let msg = Response::Preview {
                revision: req.revision,
                flight: shot,
                preview,
            };
            if tx.send(msg).is_err() {
                return;
            }
            if let Ok(newer) = rx.try_recv() {
                next = Some(newer);
                continue 'requests;
            }
        }
        if !current(req.revision) {
            continue 'requests;
        }
        let fine = if metal {
            let Some(fine) = unless_stale(newest, req.revision, || {
                req.level.scenarios_at(&req.placement, Resolution::Verify)
            }) else {
                continue 'requests;
            };
            cost.add_verification_field(&fine[0].field);
            fine
        } else {
            scenarios
        };
        for (shot, scn) in fine.iter().enumerate() {
            // Skip verification if the setup has already changed.
            if let Ok(newer) = rx.try_recv() {
                next = Some(newer);
                continue 'requests;
            }
            let start = Instant::now();
            let Some(verified) =
                run_cancellable(scn, &RunSettings::with_tolerance(tolerances.verify), |_| {
                    current(req.revision)
                })
            else {
                continue 'requests;
            };
            cost.add_verification(start.elapsed().as_secs_f64(), &verified);
            if !send_cost(&cost) {
                return;
            }
            let status = classify(&previews[shot], &verified, scn.t_max);
            let msg = Response::Verified {
                revision: req.revision,
                flight: shot,
                status,
                outcome: verified.outcome,
            };
            if tx.send(msg).is_err() {
                return;
            }
        }
        // Complete (a newer request would have abandoned it): keep for replay.
        if current(req.revision) {
            cache.put(
                key,
                sink.record
                    .into_inner()
                    .unwrap_or_else(std::sync::PoisonError::into_inner),
            );
        }
    }
}

/// Time between streamed chunks of a tube's preview (internal time units): at the
/// tube's playback rate (1 unit per second at speed 1) one chunk per second of play.
const TUBE_CHUNK: f64 = 1.0;

/// A tube level: the preview streamed to the goal window's end, then the verification
/// and its verdict on a thread of its own while the rest of the display run streams to
/// `tube_display_end`; each piece abandoned when the setup changes. Returns `false` if
/// the game has gone away.
///
/// The playback waits at the stream's last frame until the run is marked done, and
/// loops only then. Until 2026-11-04 the verification ran between the two streams and the
/// done mark came after it: on Self-inductance (display and goal both ending at t = 20)
/// the animation stood at its end for the verification's 46 s, and a level whose display
/// runs on past its goal stood at the goal's end whenever the preview and verification
/// took longer than the goal's window plays.
fn tube_request(req: &Request, tx: &Sink<'_>, newest: &Arc<AtomicU64>) -> bool {
    let Some(spec) = req.level.tube.clone() else {
        return true;
    };
    let verify_end = req.level.tube_verify_end();
    let display_end = req.level.tube_display_end();
    // The preview is the whole display run when both end at the goal's end.
    let whole = verify_end >= display_end - 1e-9 * display_end.abs().max(1.0);
    let rev = req.revision;
    let mut cost = level::cost::Cost::new(&req.level);
    let send_cost = |cost: &level::cost::Cost| {
        tx.send(Response::Cost {
            revision: rev,
            cost: *cost,
        })
        .is_ok()
    };
    let start = Instant::now();
    let Some(mut sim) = unless_stale(newest, rev, || req.level.tube_sim(&req.placement, 1)) else {
        return true;
    };
    // Streams the preview to `until`: Some(true) done, Some(false) the game has gone,
    // None abandoned.
    let stream = |sim: &mut level::tube::TubeSim, until: f64, last: bool| -> Option<bool> {
        loop {
            let next = (sim.t() + TUBE_CHUNK).min(until);
            unless_stale(newest, rev, || sim.advance_to(next))?;
            let finished = sim.t() >= until - 1e-9 * until.abs().max(1.0) || next >= until;
            let msg = Response::TubeChunk {
                revision: rev,
                chunk: Arc::new(sim.take_chunk()),
                done: last && finished,
            };
            if tx.send(msg).is_err() {
                return Some(false);
            }
            if finished {
                return Some(true);
            }
        }
    };
    match stream(&mut sim, verify_end, whole) {
        None => return true,
        Some(false) => return false,
        Some(true) => {}
    }
    cost.add_tube_run(
        start.elapsed().as_secs_f64(),
        sim.segment_count(),
        sim.steps(),
        false,
    );
    if !send_cost(&cost) {
        return false;
    }
    let coarse = sim.results();
    // The verification beside the rest of the display run: the animation plays on (and
    // loops once the run is whole) while the verdict is computed. Its time shares the
    // machine with the stream, as the cost meter's shows.
    std::thread::scope(|scope| {
        let verification = scope.spawn(|| {
            // The display audit checks the preview's maps and needs no verdict: the
            // verification at refine 2 took the machine from its other captures (up to
            // four at a time, each a level's runs).
            if crate::audit::active() {
                return true;
            }
            let start = Instant::now();
            let Some((fine, segments, steps)) = unless_stale(newest, rev, || {
                let mut fine = req.level.tube_sim(&req.placement, 2);
                fine.advance_to(verify_end);
                (fine.results(), fine.segment_count(), fine.steps())
            }) else {
                return true;
            };
            let mut cost = cost;
            cost.add_tube_run(start.elapsed().as_secs_f64(), segments, steps, true);
            send_cost(&cost)
                && tx
                    .send(Response::TubeVerified {
                        revision: rev,
                        verdict: level::tube::TubeVerdict::new(&spec, &coarse, &fine),
                    })
                    .is_ok()
        });
        let streamed = whole || !matches!(stream(&mut sim, display_end, true), Some(false));
        let verified = verification
            .join()
            .unwrap_or_else(|e| std::panic::resume_unwind(e));
        streamed && verified
    })
}

/// A beam level: per flight the preview (every particle's path), then the per-particle
/// verification, with the measured cost. Returns `false` if the game has gone away.
fn beam_request(req: &Request, tx: &Sink<'_>, newest: &Arc<AtomicU64>) -> bool {
    let current = || newest.load(Ordering::Acquire) == req.revision;
    let tol = req.level.tolerances();
    let mut cost = level::cost::Cost::new(&req.level);
    let send_cost = |cost: &level::cost::Cost| {
        tx.send(Response::Cost {
            revision: req.revision,
            cost: *cost,
        })
        .is_ok()
    };
    let shots = req.level.beam_shots(&req.placement);
    let Some(preview_scns) = unless_stale(newest, req.revision, || {
        req.level
            .beam_scenarios(&req.placement, Resolution::Preview)
    }) else {
        return true;
    };
    let mut previews = Vec::new();
    for (flight, scn) in preview_scns.iter().enumerate() {
        let start = Instant::now();
        let Some((run, preview)) = fly_beam(scn, tol.preview, 4, &shots, current) else {
            return true;
        };
        if let Some(t) = run.trajectories.first() {
            cost.add_preview(start.elapsed().as_secs_f64(), t);
        }
        let msg = Response::BeamPreview {
            revision: req.revision,
            flight,
            preview,
        };
        if !send_cost(&cost) || tx.send(msg).is_err() {
            return false;
        }
        previews.push(run);
    }
    // The verdict: metal at verification resolution, and at finite c the exact retarded
    // interaction (the preview above is quasi-static). Its flight is then recorded for
    // the views too (they show it once it arrives).
    let exact = req.level.interacts() && req.level.physics.c.is_some();
    let distinct = req.level.has_metal(&req.placement) || exact;
    let fine = if distinct {
        let Some(fine) = unless_stale(newest, req.revision, || {
            req.level.verification_beam_scenarios(&req.placement)
        }) else {
            return true;
        };
        if req.level.has_metal(&req.placement) {
            cost.add_verification_field(&fine[0].field);
        }
        fine
    } else {
        preview_scns
    };
    for (flight, scn) in fine.iter().enumerate() {
        let start = Instant::now();
        let (verified, run) = if distinct {
            // The verification's steps are shorter: fewer points per step.
            let Some((verified, view)) = fly_beam(scn, tol.verify, 2, &shots, current) else {
                return true;
            };
            (verified, Some(view))
        } else {
            let Some(verified) = physics::beam::run_beam_cancellable(
                scn,
                &RunSettings::with_tolerance(tol.verify),
                |_, _, _| current(),
            ) else {
                return true;
            };
            (verified, None)
        };
        if let Some(t) = verified.trajectories.first() {
            cost.add_verification(start.elapsed().as_secs_f64(), t);
        }
        let results = previews[flight]
            .trajectories
            .iter()
            .zip(&verified.trajectories)
            .map(|(a, b)| (classify(a, b, scn.t_max), b.outcome))
            .collect();
        let msg = Response::BeamVerified {
            revision: req.revision,
            flight,
            results,
            run,
        };
        if !send_cost(&cost) || tx.send(msg).is_err() {
            return false;
        }
    }
    true
}

/// World-line points per step of a beam flight: the field views interpolate between them
/// (the velocity and acceleration linearly), and the part of the field the quasi-static
/// interaction leaves out, now small, must not drown in that interpolation's error (with
/// 2 per step of the verdict's flight, ripples of it showed around a quiet ring; with 8
/// they are gone).
const LINE_POINTS: u32 = 8;

/// A beam flight recorded for the views: every particle's path (`per_step` points of every
/// step), world line (position, velocity, and acceleration from the derivative of the
/// dense output, at `LINE_POINTS + 1` points of every step), outcome, end and fade, and
/// the beam's energy budget. `None` if `go_on` stopped it.
fn fly_beam(
    scn: &physics::beam::BeamScenario<LevelField>,
    tol: f64,
    per_step: u32,
    shots: &[usize],
    go_on: impl Fn() -> bool,
) -> Option<(physics::beam::BeamRun, BeamPreview)> {
    let mut paths: Vec<Vec<(f64, DVec3)>> =
        scn.particles.iter().map(|b| vec![(0.0, b.x0)]).collect();
    let kins: Vec<physics::dynamics::Kinematics> = scn
        .particles
        .iter()
        .map(|b| physics::dynamics::Kinematics::new(b.particle.mass, scn.c))
        .collect();
    let mut lines: Vec<Vec<(f64, DVec3, DVec3, DVec3)>> = vec![Vec::new(); scn.particles.len()];
    let run = physics::beam::run_beam_cancellable(
        scn,
        &RunSettings::with_tolerance(tol),
        |dense, members, p_ref| {
            let (a, b) = (dense.t_start(), dense.t_end());
            let at = |s: u32| a + (b - a) * f64::from(s) / f64::from(per_step);
            let line_at = |s: u32| a + (b - a) * f64::from(s) / f64::from(LINE_POINTS);
            for (k, &i) in members.iter().enumerate() {
                for s in 0..=LINE_POINTS {
                    let t = line_at(s);
                    if lines[i].last().is_some_and(|l| t <= l.0) {
                        continue;
                    }
                    let comp = |c: usize| dense.eval_component(6 * k + c, t);
                    let der = |c: usize| dense.eval_derivative_component(6 * k + c, t);
                    let x = DVec3::new(comp(0), comp(1), comp(2));
                    let p = DVec3::new(comp(3), comp(4), comp(5)) * p_ref[k];
                    let dp = DVec3::new(der(3), der(4), der(5)) * p_ref[k];
                    lines[i].push((t, x, kins[i].velocity(p), kins[i].acceleration(p, dp)));
                }
                for s in 1..=per_step {
                    let t = at(s);
                    let x = DVec3::new(
                        dense.eval_component(6 * k, t),
                        dense.eval_component(6 * k + 1, t),
                        dense.eval_component(6 * k + 2, t),
                    );
                    paths[i].push((t, x));
                }
            }
            go_on()
        },
    )?;
    // Up to each particle's end (ghosts are followed a little further).
    for (path, traj) in paths.iter_mut().zip(&run.trajectories) {
        path.retain(|(t, _)| *t < traj.end.t);
        path.push((traj.end.t, traj.end.x));
    }
    for ((line, traj), fade) in lines.iter_mut().zip(&run.trajectories).zip(&run.fades) {
        if traj.outcome != Outcome::LeftBounds {
            line.retain(|l| l.0 <= traj.end.t);
        }
        // Into a screening cup it flies on uniformly from where it entered (the world
        // line's continuation after its last sample).
        if let Some(f) = fade
            && line.last().is_some_and(|l| l.0 < f.t_off)
        {
            let a = line.last().map_or(DVec3::ZERO, |l| l.3);
            line.push((f.t_off, f.x_off, f.v, a));
        }
    }
    let ends = run
        .trajectories
        .iter()
        .map(|t| {
            (!matches!(t.outcome, Outcome::Timeout | Outcome::LeftBounds))
                .then_some((t.end.t, t.end.x))
        })
        .collect();
    let radiation = beam_radiation(scn, &run, shots);
    let preview = BeamPreview {
        paths,
        shots: shots.to_vec(),
        outcomes: run.trajectories.iter().map(|t| t.outcome).collect(),
        energy_rel_error: run.energy_max_rel_error,
        worldlines: lines,
        ends,
        fades: run.fades.clone(),
        energy: run.energy.clone(),
        retardation_max: run
            .neglected_retardation
            .iter()
            .fold(0.0, |m: f64, &x| m.max(x)),
        radiated_max: run
            .trajectories
            .iter()
            .map(|t| t.radiated_energy / t.kinetic_initial)
            .fold(0.0, f64::max),
        retarded: scn.retarded && scn.c.is_finite(),
        radiation,
    };
    Some((run, preview))
}

/// The radiation goals of a beam flight for display: each measured with every charge's
/// samples up to the goal's particle's end (on arrival the runner's own measure), and the
/// spectrum of them all over the goal's directions.
fn beam_radiation(
    scn: &physics::beam::BeamScenario<LevelField>,
    run: &physics::beam::BeamRun,
    shots: &[usize],
) -> Vec<BeamRadiation> {
    scn.particles
        .iter()
        .enumerate()
        .filter_map(|(i, b)| {
            let w = b.acceptance.and_then(|a| a.radiation)?;
            let t_end = run.trajectories[i].end.t;
            let sources: Vec<(f64, &[physics::spectrum::Emission])> = scn
                .particles
                .iter()
                .zip(&run.trajectories)
                .map(|(p, t)| {
                    let k = t.emission.partition_point(|e| e.0 <= t_end);
                    (p.particle.charge, &t.emission[..k])
                })
                .collect();
            let value = run.trajectories[i]
                .radiation
                .unwrap_or_else(|| w.measure_system(&sources, scn.c));
            let spectrum_top = match w.band {
                Some(_) => 2.0 * w.top_frequency(),
                None => sources
                    .iter()
                    .map(|s| physics::spectrum::display_range(s.1, scn.c))
                    .fold(0.0, f64::max),
            };
            Some(BeamRadiation {
                shot: shots.get(i).copied().unwrap_or(usize::MAX),
                value,
                spectrum: physics::spectrum::system_arc_spectrum(
                    &w,
                    &sources,
                    scn.c,
                    spectrum_top,
                    160,
                ),
                spectrum_top,
            })
        })
        .collect()
}

/// Preview flight with its dense path; `None` if `go_on` stopped it.
fn preview_shot(
    scn: &Scenario<LevelField>,
    tol: f64,
    go_on: impl Fn() -> bool,
) -> Option<(Trajectory, Preview)> {
    let mut dense_points: Vec<(f64, DVec3, DVec3, f64)> = Vec::new();
    let traj = run_cancellable(scn, &RunSettings::with_tolerance(tol), |step| {
        let (a, b) = (step.t_start(), step.t_end());
        for i in 1..=8 {
            let t = a + (b - a) * f64::from(i) / 8.0;
            let (x, p) = step.state(t);
            dense_points.push((t, x, p, -step.radiation_work(t)));
        }
        go_on()
    })?;
    let path = build_path(
        scn,
        &traj.samples[0],
        &dense_points,
        &traj.end,
        -traj.radiation_work,
    );
    let max_speed_over_c = path.iter().map(|p| p.speed_over_c).fold(0.0, f64::max);
    let image_force_bound = level::electrode_image_force_bound(
        scn,
        traj.kinetic_initial,
        path.iter().map(|p| (p.x, p.t)),
    );
    // Charge radiation plus the magnetic moment's (estimate), both neglected.
    let moment_radiation =
        level::moment_radiation_estimate(scn, path.iter().map(|p| (p.x, p.p, p.t)));
    let spectrum_top = match scn.acceptance.and_then(|a| a.radiation) {
        Some(w) if w.band.is_some() => 2.0 * w.top_frequency(),
        Some(_) => physics::spectrum::display_range(&traj.emission, scn.c),
        None => 0.0,
    };
    let preview = Preview {
        path,
        outcome: traj.outcome,
        flight_time: traj.end.t,
        energy_rel_error: traj.energy_max_abs_error / traj.kinetic_initial,
        radiated_fraction: (traj.radiated_energy + moment_radiation) / traj.kinetic_initial,
        max_speed_over_c,
        radiation_reaction: scn.radiation_reaction && scn.c.is_finite(),
        radiation_loss_fraction: -traj.radiation_work / traj.kinetic_initial,
        reaction_ratio_max: traj.reaction_ratio_max,
        image_force_bound,
        // Measured for the verdict on arrival; otherwise for display, on the flight so far.
        radiation: traj.radiation.or_else(|| {
            let w = scn.acceptance.and_then(|a| a.radiation)?;
            (!traj.emission.is_empty())
                .then(|| w.measure(&traj.emission, scn.particle.charge, scn.c))
        }),
        spectrum: match scn.acceptance.and_then(|a| a.radiation) {
            Some(w) if !traj.emission.is_empty() => physics::spectrum::arc_spectrum(
                &w,
                &traj.emission,
                scn.particle.charge,
                scn.c,
                spectrum_top,
                160,
            ),
            _ => Vec::new(),
        },
        spectrum_top,
    };
    Some((traj, preview))
}

fn build_path(
    scn: &Scenario<LevelField>,
    start: &physics::trajectory::Sample,
    dense: &[(f64, DVec3, DVec3, f64)],
    end: &physics::trajectory::Sample,
    radiated_end: f64,
) -> Vec<PathPoint> {
    let kin = physics::dynamics::Kinematics::new(scn.particle.mass, scn.c);
    let (q, moment) = (scn.particle.charge, scn.particle.moment);
    // The force of the flight itself (`trajectory::run` integrates this one).
    let ode = physics::dynamics::ParticleOde::new(&scn.field, &scn.particle, scn.c, 1.0);
    let force = |x: DVec3, p: DVec3, t: f64| {
        let mut f = ode.force(x, p, t);
        if scn.radiation_reaction {
            f += ode.radiation_reaction_force(x, p, t);
        }
        f
    };
    // Potential energy: the external potential, the moment's, and the image's ½ q φ_self.
    let energy = |x: DVec3, t: f64| {
        let f = scn.field.sample(x, t);
        q * f.phi + 0.5 * q * scn.field.self_field(x, q).1 - moment * f.b.z
    };
    let u_a = energy(scn.x0, 0.0);
    let point = |t: f64, x: DVec3, p: DVec3, radiated: f64| {
        let v = kin.velocity(p);
        PathPoint {
            t,
            x,
            p,
            kinetic: kin.kinetic_energy(p),
            potential: energy(x, t) - u_a,
            radiated,
            force: force(x, p, t),
            speed_over_c: if scn.c.is_finite() {
                v.length() / scn.c
            } else {
                0.0
            },
        }
    };
    let mut path = vec![point(start.t, start.x, start.p, 0.0)];
    path.extend(
        dense
            .iter()
            .filter(|(t, _, _, _)| *t < end.t)
            .map(|&(t, x, p, r)| point(t, x, p, r)),
    );
    path.push(point(end.t, end.x, end.p, radiated_end));
    path
}

#[cfg(test)]
mod tests {
    use super::*;

    fn cost(revision: u64) -> Response {
        Response::BeamVerified {
            revision,
            flight: 0,
            results: Vec::new(),
            run: None,
        }
    }

    /// At finite c the verdict of an interacting beam flies the exact retarded
    /// interaction, and the worker sends that flight for the views: flown retarded (the
    /// preview quasi-static), with the verdict's outcomes, a world line for every particle
    /// and a screening cup's fade for every one that entered its detector.
    #[test]
    fn tube_animation_runs_on_while_the_verdict_is_computed() {
        // The playback loops only once the stream is marked done: a run that is whole at
        // the goal's end is marked done before its verification starts (the owner,
        // 2026-11-04: Self-inductance stood at its end for the verification's 46 s), and
        // a display run past the goal's end streams beside the verification, to its end.
        for t_max in [3.0, 6.0] {
            let mut level = level::shipped("vacuum_diode");
            let goal = &mut level.tube.as_mut().expect("a tube level").goals[0];
            goal.start = 1.0;
            goal.end = 3.0;
            level.physics.t_max = t_max;
            let (tx, rx) = channel();
            let sink = Sink {
                tx: &tx,
                record: Mutex::new(Vec::new()),
            };
            let newest = Arc::new(AtomicU64::new(1));
            let req = Request {
                revision: 1,
                placement: level.reference_solution.clone(),
                level,
            };
            assert!(tube_request(&req, &sink, &newest));
            let responses: Vec<Response> = rx.try_iter().collect();
            let chunks: Vec<(usize, bool, f64)> = responses
                .iter()
                .enumerate()
                .filter_map(|(i, r)| match r {
                    Response::TubeChunk { chunk, done, .. } => {
                        Some((i, *done, chunk.frames.last().map_or(f64::NAN, |f| f.t)))
                    }
                    _ => None,
                })
                .collect();
            let verdict = responses
                .iter()
                .position(|r| matches!(r, Response::TubeVerified { .. }))
                .expect("a verdict");
            let done: Vec<_> = chunks.iter().filter(|c| c.1).collect();
            assert_eq!(done.len(), 1, "t_max {t_max}: one chunk marked done");
            assert_eq!(
                done[0].0,
                chunks.last().expect("chunks").0,
                "t_max {t_max}: the last"
            );
            assert!(
                (done[0].2 - t_max).abs() < 0.05,
                "t_max {t_max}: the stream ends at {}",
                done[0].2
            );
            if t_max <= 3.0 {
                assert!(
                    done[0].0 < verdict,
                    "the whole run marked done before the verdict"
                );
            }
        }
    }

    #[test]
    fn the_verdicts_exact_flight_is_sent_for_the_views() {
        // By its slug: the curriculum renumbers the files.
        let level = level::shipped("soft_landing_current");
        let (tx, rx) = channel();
        let sink = Sink {
            tx: &tx,
            record: Mutex::new(Vec::new()),
        };
        let newest = Arc::new(AtomicU64::new(1));
        let req = Request {
            revision: 1,
            placement: level.reference_solution.clone(),
            level,
        };
        assert!(beam_request(&req, &sink, &newest));
        let responses: Vec<Response> = rx.try_iter().collect();
        let preview = responses
            .iter()
            .find_map(|r| match r {
                Response::BeamPreview { preview, .. } => Some(preview),
                _ => None,
            })
            .expect("a preview");
        let (results, run) = responses
            .iter()
            .find_map(|r| match r {
                Response::BeamVerified { results, run, .. } => Some((results, run)),
                _ => None,
            })
            .expect("a verdict");
        let run = run.as_ref().expect("the verdict's flight");
        assert!(run.retarded && !preview.retarded);
        assert_eq!(run.outcomes.len(), results.len());
        for (i, (_, outcome)) in results.iter().enumerate() {
            assert_eq!(run.outcomes[i], *outcome, "particle {i}");
            assert!(!run.worldlines[i].is_empty(), "particle {i}");
            assert_eq!(
                run.fades[i].is_some(),
                *outcome == Outcome::Arrived,
                "particle {i}"
            );
        }
    }

    /// The cache returns what was put under a key, most recent first, forgets the
    /// oldest beyond its size, and replayed responses carry the new revision.
    #[test]
    fn result_cache_replays_and_evicts() {
        let mut c = ResultCache {
            entries: std::collections::VecDeque::new(),
        };
        for k in 0..(CACHE_SETUPS as u64 + 3) {
            c.put(k, vec![cost(k)]);
        }
        assert!(c.get(0).is_none(), "oldest evicted");
        let r = c.get(5).expect("kept");
        assert!(matches!(
            retag(r[0].clone(), 99),
            Response::BeamVerified { revision: 99, .. }
        ));
        assert_eq!(c.entries.front().map(|e| e.0), Some(5), "moved to front");
    }

    /// The pairwise element check (`scripts/pairs.py`, which writes the cases to
    /// `EM_PAIRS` and reads the report from `EM_PAIRS_REPORT`): every case goes through
    /// the worker loop as the game sends it. A placement the game refuses is "rejected";
    /// an accepted one must finish without a panic, within the time limit, with finite
    /// numbers and a verdict for every flight.
    #[test]
    #[ignore = "run by scripts/pairs.py"]
    fn pairwise_cases() {
        let Ok(dir) = std::env::var("EM_PAIRS") else {
            return;
        };
        let report =
            std::env::var("EM_PAIRS_REPORT").unwrap_or_else(|_| format!("{dir}/../report.json"));
        let mut files: Vec<std::path::PathBuf> = std::fs::read_dir(&dir)
            .expect("cases directory")
            .map(|e| e.expect("entry").path())
            .collect();
        files.sort();
        let next = std::sync::atomic::AtomicUsize::new(0);
        let results = Mutex::new(Vec::new());
        let threads = std::thread::available_parallelism().map_or(4, |n| n.get().min(8));
        std::thread::scope(|s| {
            for _ in 0..threads {
                s.spawn(|| {
                    loop {
                        let i = next.fetch_add(1, Ordering::Relaxed);
                        let Some(file) = files.get(i) else {
                            break;
                        };
                        let (name, status, detail) = run_case(file);
                        if status != "ok" && status != "rejected" {
                            eprintln!("[{}/{}] {name}: {status} {detail}", i + 1, files.len());
                        }
                        results.lock().unwrap().push((
                            i,
                            serde_json::json!({"name": name, "status": status, "detail": detail}),
                        ));
                    }
                });
            }
        });
        let mut results = results.into_inner().unwrap();
        results.sort_by_key(|r| r.0);
        let list: Vec<serde_json::Value> = results.into_iter().map(|r| r.1).collect();
        std::fs::write(&report, serde_json::to_string_pretty(&list).unwrap()).expect("report");
    }

    /// Time one case may take (preview and verification of every flight).
    const CASE_TIME_LIMIT: std::time::Duration = std::time::Duration::from_secs(60);

    #[allow(clippy::too_many_lines)]
    fn run_case(file: &std::path::Path) -> (String, &'static str, String) {
        let case: serde_json::Value =
            serde_json::from_str(&std::fs::read_to_string(file).expect("case")).expect("json");
        let name = case["name"].as_str().unwrap_or("?").to_string();
        let level: level::Level = match serde_json::from_value(case["level"].clone()) {
            Ok(l) => l,
            Err(e) => return (name, "bad case", e.to_string()),
        };
        let placement: Vec<level::Element> =
            serde_json::from_value(case["placement"].clone()).expect("placement");
        if let Err(e) = level.check_placement(&placement) {
            return (name, "rejected", crate::editor::describe(&e));
        }
        // A tube level has one verdict (its current), not flights.
        let flights = if level.is_tube() {
            1
        } else {
            level.flight_count()
        };
        let (req_tx, req_rx) = channel::<Request>();
        let (out_tx, out_rx) = channel::<Response>();
        let newest = Arc::new(AtomicU64::new(1));
        let seen = newest.clone();
        let worker = std::thread::spawn(move || worker_loop(&req_rx, &out_tx, &seen));
        req_tx
            .send(Request {
                revision: 1,
                level,
                placement,
            })
            .expect("send");
        // The loop returns once the request is done and nothing else can come.
        drop(req_tx);
        let deadline = Instant::now() + CASE_TIME_LIMIT;
        let mut verdicts = 0;
        let mut problem: Option<(&'static str, String)> = None;
        loop {
            let left = deadline.saturating_duration_since(Instant::now());
            match out_rx.recv_timeout(left) {
                Ok(Response::Preview {
                    flight, preview, ..
                }) => {
                    let bad = preview.path.iter().find(|p| {
                        !(p.t.is_finite()
                            && p.x.is_finite()
                            && p.p.is_finite()
                            && p.kinetic.is_finite()
                            && p.potential.is_finite()
                            && p.radiated.is_finite()
                            && p.force.is_finite())
                    });
                    if let Some(p) = bad {
                        problem.get_or_insert(("nonfinite", format!("flight {flight}: {p:?}")));
                    }
                }
                Ok(Response::Verified { flight, status, .. }) => {
                    verdicts += 1;
                    if matches!(status, Status::Failed) {
                        problem.get_or_insert(("failed", format!("flight {flight}")));
                    }
                }
                Ok(Response::BeamPreview {
                    flight, preview, ..
                }) => {
                    let bad = preview
                        .paths
                        .iter()
                        .flatten()
                        .any(|(t, x)| !t.is_finite() || !x.is_finite());
                    if bad {
                        problem.get_or_insert(("nonfinite", format!("beam flight {flight}")));
                    }
                }
                Ok(Response::BeamVerified {
                    flight, results, ..
                }) => {
                    verdicts += 1;
                    if results.iter().any(|r| matches!(r.0, Status::Failed)) {
                        problem.get_or_insert(("failed", format!("beam flight {flight}")));
                    }
                }
                Ok(Response::Circuit { view, .. }) => {
                    let bad = view
                        .plots
                        .iter()
                        .flat_map(|p| &p.1)
                        .any(|(t, v)| !t.is_finite() || !v.is_finite());
                    if bad {
                        problem.get_or_insert(("nonfinite", "circuit plot".into()));
                    }
                }
                Ok(Response::Cost { .. }) => {}
                Ok(Response::Invalid { issues, .. }) => {
                    return (name, "rejected", issues.join(" "));
                }
                Ok(Response::TubeChunk { chunk, .. }) => {
                    let bad = chunk.frames.iter().any(|f| {
                        f.x.iter().flatten().any(|v| !v.is_finite())
                            || f.sigma.iter().any(|s| !s.is_finite())
                    }) || chunk.currents.iter().flatten().any(|c| !c.is_finite());
                    if bad {
                        problem.get_or_insert(("nonfinite", "tube preview".into()));
                    }
                }
                Ok(Response::TubeVerified { verdict, .. }) => {
                    verdicts += 1;
                    if verdict
                        .currents
                        .iter()
                        .any(|c| !(c.fine.is_finite() && c.error.is_finite()))
                    {
                        problem.get_or_insert(("nonfinite", "tube verdict".into()));
                    }
                }
                Err(std::sync::mpsc::RecvTimeoutError::Timeout) => {
                    // Abandon it (the loop checks the revision) and report.
                    newest.store(2, Ordering::Release);
                    return (
                        name,
                        "slow",
                        format!("no verdict within {CASE_TIME_LIMIT:?}"),
                    );
                }
                Err(std::sync::mpsc::RecvTimeoutError::Disconnected) => break,
            }
        }
        if let Err(payload) = worker.join() {
            let msg = payload
                .downcast_ref::<String>()
                .cloned()
                .or_else(|| payload.downcast_ref::<&str>().map(|s| (*s).to_string()))
                .unwrap_or_default();
            return (name, "panic", msg);
        }
        if let Some((status, detail)) = problem {
            return (name, status, detail);
        }
        if verdicts < flights {
            return (
                name,
                "incomplete",
                format!("{verdicts} of {flights} verdicts"),
            );
        }
        (name, "ok", String::new())
    }
}
