//! The capture mode (`EM_CAPTURE` and its companions, CLAUDE.md): a level opened,
//! set up as asked, its window saved at a frame, and the game closed.

use super::*;

/// `EM_TIMING=1` (with `EM_CAPTURE`): the frame rate, the longest frame and the time
/// shown, a line a second on stderr (the animation must keep running while a tube level's
/// verification computes, DEC-39).
pub(super) fn dev_timing(game: Res<Game>, time: Res<Time>, mut timing: Local<Option<Timing>>) {
    if std::env::var_os("EM_CAPTURE").is_none()
        || !std::env::var("EM_TIMING").is_ok_and(|v| v == "1")
    {
        return;
    }
    timing
        .get_or_insert_with(Timing::new)
        .frame(&game, time.delta_secs_f64());
}

/// `dev_timing`'s tally over the current second.
pub(super) struct Timing {
    since: std::time::Instant,
    start: std::time::Instant,
    frames: u32,
    longest: f64,
}

impl Timing {
    fn new() -> Self {
        let now = std::time::Instant::now();
        Self {
            since: now,
            start: now,
            frames: 0,
            longest: 0.0,
        }
    }

    fn frame(&mut self, game: &Game, dt: f64) {
        self.frames += 1;
        self.longest = self.longest.max(dt);
        let elapsed = self.since.elapsed().as_secs_f64();
        if elapsed >= 1.0 {
            let streaming = game.tube_preview.as_ref().map(|v| !v.done);
            eprintln!(
                "[timing] {:7.2} s: {:5.0} frames/s, longest {:6.1} ms, shown t {:8.3}, {:?}, streaming {:?}",
                self.start.elapsed().as_secs_f64(),
                f64::from(self.frames) / elapsed,
                1e3 * self.longest,
                game.anim_time,
                game.progress(),
                streaming
            );
            self.since = std::time::Instant::now();
            self.frames = 0;
            self.longest = 0.0;
        }
    }
}

/// The time a capture holds the animation at (`EM_TIME`; `verify`: a tube level's
/// verification window's end, its run at its fullest).
pub(super) fn capture_time(game: &Game) -> Option<f64> {
    std::env::var("EM_TIME").ok().and_then(|v| {
        if v == "verify" {
            Some(game.editor.level.tube_verify_end())
        } else {
            v.parse::<f64>().ok()
        }
    })
}

/// Whether the electromagnetic maps' field is the one at the time shown: its snapshot within
/// 0.05 of it, or the last the field can reach short of it (the field shown at t is its own
/// at t plus its smoothing's delay, beyond the run's last frame near its end: a capture at
/// Through the cloud's end waited for it forever). Not a snapshot at the run's end ahead of
/// the time shown: the field that had run there before the time was held earlier (the map
/// audit's first time, after its warm-up at the time the capture holds) restarts from t = 0,
/// and its last snapshot passed for the new time's until the restart's arrived (Thermal
/// noise's energy-flow map, 2026-12-01).
pub(super) fn field_at_time(game: &Game) -> bool {
    game.em_snapshot.as_ref().is_some_and(|s| {
        (s.t - game.anim_time).abs() < 0.05 || s.at_end && s.t < game.anim_time + 0.05
    })
}

/// Developer capture for testing without input: with `EM_CAPTURE=<file.png>` the game
/// opens level `EM_LEVEL` (1-based) or the level file `EM_LEVEL_FILE`, enters the sandbox if `EM_SANDBOX=1`, shows the
/// flight of shot `EM_SHOT` under disturbance `EM_DISTURBANCE` (1-based), selects the map
/// `EM_MAP` (potential, magnetic, waves, particle, off), places `EM_PLACE` (JSON list of
/// elements, or "reference"; in units of 1/`EM_GRID` cell with the grid refined 1-4×), puts
/// the editor's cursor on node `EM_CURSOR` ("x,y"), holds
/// the animation at `EM_TIME` (`verify`: a tube level's verification window's end), lets the
/// physics settle, saves a screenshot of its own window and exits. With `EM_WAIT=1` the
/// screenshot waits until the verdicts are in; with `EM_AUDIT=<report.json>` the display
/// audit (`audit.rs`) compares the field view with the CPU's before the exit. No clicks or
/// keys are sent to the desktop.
pub(super) fn dev_capture(
    mut commands: Commands,
    mut game: ResMut<Game>,
    mut window: Single<&mut Window, With<PrimaryWindow>>,
    mut frame: Local<u32>,
    mut shot_at: Local<Option<u32>>,
    mut exit: MessageWriter<AppExit>,
) {
    let Ok(path) = std::env::var("EM_CAPTURE") else {
        return;
    };
    *frame += 1;
    // Frame of the screenshot (EM_FRAME, default 120); the exit follows 60 frames later.
    let shot = std::env::var("EM_FRAME")
        .ok()
        .and_then(|v| v.parse::<u32>().ok())
        .unwrap_or(120);
    let wait = std::env::var("EM_WAIT").is_ok_and(|v| v == "1");
    // Tube levels: also the whole streamed display run (a refused setup has none: it is
    // settled at once; waiting for its stream timed out every refused case of the
    // pairwise check).
    let streamed = !game.editor.level.is_tube()
        || game.invalid_setup().is_some()
        || game.tube_preview.as_ref().is_some_and(|v| v.done);
    // A field map: its field at the time shown, or at the run's end (`field_at_time`).
    let field = !game.editor.level.is_tube()
        || !matches!(game.map, Some(MapMode::Magnetic | MapMode::EnergyFlow))
        || field_at_time(&game);
    // The map audit of a tube level checks the preview's maps: it need not wait for the
    // verification's verdict (minutes on some levels).
    let verdict = match game.progress() {
        Progress::Done => true,
        Progress::Verifying => audit::active() && game.editor.level.is_tube(),
        Progress::Flying => false,
    };
    let settled = verdict && streamed && field;
    if shot_at.is_none() && *frame >= shot && (!wait || settled) {
        *shot_at = Some(*frame);
        if audit::active() {
            // The display audit takes its screenshots and exits once it has compared.
            audit::start();
        } else {
            commands
                .spawn(bevy::render::view::screenshot::Screenshot::primary_window())
                .observe(bevy::render::view::screenshot::save_to_disk(path.clone()));
        }
    }
    if !audit::active() && shot_at.is_some_and(|f| *frame == f + 60) {
        exit.write(AppExit::Success);
    }
    if let Some(t) = capture_time(&game) {
        game.anim_time = t;
    }
    // The map audit's times and a meter's steps (`audit.rs`): the times it holds.
    if let Some(t) = audit::held_time() {
        game.anim_time = t;
    }
    // A zoom on the board's centre (tube levels: 1 the whole board).
    if let Some(z) = std::env::var("EM_ZOOM")
        .ok()
        .and_then(|v| v.parse::<f32>().ok())
    {
        game.zoom = z.clamp(0.1, 1.0);
    }
    match *frame {
        3 => {
            if let Some(i) = std::env::var("EM_LEVEL")
                .ok()
                .and_then(|v| v.parse::<usize>().ok())
                .filter(|&i| i >= 1 && i <= game.levels.len())
            {
                game.select_level(i - 1);
            }
            // Any level file (the pairwise element check, scripts/pairs.py, writes them).
            if let Some(level) = std::env::var("EM_LEVEL_FILE")
                .ok()
                .and_then(|p| std::fs::read_to_string(p).ok())
                .and_then(|s| level::Level::from_json(&s).ok())
            {
                let i = game.level_index;
                game.levels[i] = level;
                game.load_level(i);
            }
            if std::env::var("EM_SANDBOX").is_ok_and(|v| v == "1") {
                sandbox::enter(&mut game);
            }
            // The flight shown (1-based): its shot and its disturbance.
            if let Some(i) = std::env::var("EM_SHOT")
                .ok()
                .and_then(|v| v.parse::<usize>().ok())
                .filter(|&i| i >= 1)
            {
                game.active_shot = i - 1;
            }
            if let Some(i) = std::env::var("EM_DISTURBANCE")
                .ok()
                .and_then(|v| v.parse::<usize>().ok())
                .filter(|&i| i >= 1)
            {
                game.active_disturbance = i - 1;
            }
            game.radiation_only = std::env::var("EM_RAD_ONLY").is_ok_and(|v| v == "1");
            game.neglected_only = std::env::var("EM_NEGLECTED").is_ok_and(|v| v == "1");
            if std::env::var("EM_LINES").is_ok_and(|v| v == "1") {
                game.show_field_lines = true;
            }
            if std::env::var("EM_HARDCORE").is_ok_and(|v| v == "1") {
                game.editor.set_continuous(true);
            }
            match std::env::var("EM_QUANTITY").as_deref() {
                Ok("E") => game.field_quantity = radiation::FieldQuantity::E,
                Ok("S") => game.field_quantity = radiation::FieldQuantity::S,
                _ => {}
            }
            if let Ok(p) = std::env::var("EM_PART") {
                game.flow_part = match p.as_str() {
                    "own" => radiation::FlowPart::Own,
                    "exchange" => radiation::FlowPart::Exchange,
                    "external" => radiation::FlowPart::External,
                    _ => radiation::FlowPart::Total,
                };
            }
            if std::env::var("EM_TRACERS").is_ok_and(|v| v == "1") {
                game.flow_tracers = true;
            }
            // A supply held in focus (its number in the panel, 1-based): its electrodes
            // highlighted, as when its slider is hovered.
            if let Some(k) = std::env::var("EM_FOCUS")
                .ok()
                .and_then(|v| v.parse::<usize>().ok())
                && let Some((n, _)) = game.editor.level.supply_targets().get(k.wrapping_sub(1))
            {
                let n = *n;
                game.focus_supply(n, 3600.0);
            }
            if std::env::var("EM_AVERAGE").is_ok_and(|v| v == "0") {
                game.flow_average = false;
            }
            if let Some(tau) = std::env::var("EM_TAU").ok().and_then(|v| v.parse().ok()) {
                game.map_tau = tau;
            }
            if let Some(d) = std::env::var("EM_RANGE").ok().and_then(|v| v.parse().ok()) {
                game.field_range_decades = d;
            }
            if std::env::var("EM_LINEAR").is_ok_and(|v| v == "1") {
                game.field_linear = true;
            }
            if let Some(g) = std::env::var("EM_GAIN").ok().and_then(|v| v.parse().ok()) {
                game.field_gain_decades = g;
                game.tube_gain_decades = g;
            }
            if let Some(d) = std::env::var("EM_RANGE").ok().and_then(|v| v.parse().ok()) {
                game.tube_range_decades = d;
            }
            if let Ok(m) = std::env::var("EM_MAP") {
                game.map = map_named(&m);
            }
            // The map audit's maps in turn (`EM_MAPS`): the first.
            if let Some(m) = audit::audit_maps().first() {
                game.map = map_named(m);
            }
            // The grid refinement (1-4, as the Grid buttons): EM_PLACE's nodes are then in
            // units of 1/n cell.
            if let Some(n) = std::env::var("EM_GRID")
                .ok()
                .and_then(|v| v.parse::<u32>().ok())
                .filter(|n| (1..=4).contains(n))
            {
                game.editor.set_refinement(n);
            }
            if let Ok(p) = std::env::var("EM_PLACE") {
                // Player elements as JSON, e.g. the level's reference solution: "reference".
                let placement = if p == "reference" {
                    game.editor.level.reference_solution.clone()
                } else {
                    serde_json::from_str(&p).unwrap_or_default()
                };
                game.editor.set_placement(placement);
            }
            // The editor's cursor on node `EM_CURSOR` ("x,y"; the README's screenshots keep
            // it in a corner, off the board's middle).
            if let Some(node) = std::env::var("EM_CURSOR").ok().and_then(|v| {
                let (x, y) = v.split_once(',')?;
                Some([
                    x.trim().parse::<i64>().ok()?,
                    y.trim().parse::<i64>().ok()?,
                    0,
                ])
            }) {
                game.editor.cursor = node;
            }
        }
        10 if std::env::var("EM_SPHERE_TEST").is_ok() => {
            game.editor.edit_level(|l| {
                l.conductors.push(level::Conductor {
                    center: [20, 14, 0],
                    radius: 2.0,
                    bias: level::ConductorBias::Grounded,
                });
            });
        }
        60 if std::env::var("EM_SPHERE_TEST").is_ok() => {
            game.editor.edit_level(|l| {
                l.conductors.clear();
            });
        }
        _ => {}
    }
    // EM_MAP_AT ("frame:map,..."): the map switched at those frames, as a player would (a
    // regression check: a field map shown again after another kept playing).
    if let Ok(seq) = std::env::var("EM_MAP_AT") {
        for item in seq.split(',') {
            if let Some((f, m)) = item.split_once(':')
                && f.trim().parse::<u32>() == Ok(*frame)
            {
                game.map = map_named(m.trim());
            }
        }
    }
    // EM_LEVEL_AT ("frame:level,..."): the level (1-based) selected at those frames, as
    // the level list does (a regression check: a view of the previous level once stayed
    // over the next one).
    if let Ok(seq) = std::env::var("EM_LEVEL_AT") {
        for item in seq.split(',') {
            if let Some((f, l)) = item.split_once(':')
                && f.trim().parse::<u32>() == Ok(*frame)
                && let Ok(i) = l.trim().parse::<usize>()
                && (1..=game.levels.len()).contains(&i)
            {
                game.select_level(i - 1);
            }
        }
    }
    // EM_MINIMIZE=1: the window minimized at frame 20 and restored at frame 40 (a
    // regression check: minimizing once crashed the game).
    if std::env::var("EM_MINIMIZE").is_ok_and(|v| v == "1") {
        match *frame {
            20 => window.set_minimized(true),
            40 => window.set_minimized(false),
            _ => {}
        }
    }
}
