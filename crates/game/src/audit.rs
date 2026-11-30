//! The display audit (`EM_AUDIT=<report.json>`, with the capture mode's `EM_CAPTURE`): the
//! field view as the GPU drew it, read back from the window, against the colour the CPU's
//! f64 field gives at the same pixels (CLAUDE.md: a shown result is judged against what it
//! is shown beside, in units of what shows; here an 8-bit step of the pixel on screen).
//!
//! Three screenshots of the same state (the animation held by `EM_TIME`), once the capture
//! has settled: the view's quad opaque in a probe colour, which marks the pixels nothing
//! else covers (paths, arrows, bodies' outlines, the panel), repeated until the colour
//! shows (the shader's pipeline compiles in the background); the view as shown (also saved
//! to `EM_CAPTURE`); and the view not drawn, what lies under it. At a sample of the
//! uncovered pixels the CPU's colour (`radiation::shown_colour`) is blended over what lies
//! under, as the GPU blends (linear light, the 8-bit sRGB target), at the pixel's centre
//! and a 4 × 4 grid of points within 0.45 pixels of it, the undrawn colour added where the
//! signed value changes sign among them (a zero, dark, inside the pixel); the shown pixel
//! must lie within one step of their range (the target's rounding, half a step, and the
//! GPU's blend and sRGB encoding). The
//! report gives the excess beyond that by kind (the colour, a pixel drawn where the CPU
//! draws nothing, one left undrawn where it draws), the worst of each and where, and the
//! shown colours' bias and spread against the CPU's; `<report>.png` marks the pixels over
//! the range over the dimmed view (red the colour, yellow drawn in a mask, blue undrawn).
//! `EM_AUDIT_PIXELS` sets how many pixels are checked (20 000), `EM_AUDIT_KEEP=1` keeps the
//! other passes' screenshots and every checked pixel (`<report>.csv`).
//!
//! The radiation views only (waves, particle field, total): the potential maps' sums are
//! emulated in f32 by their tests (`potential.rs`).

use std::sync::Mutex;
use std::sync::atomic::{AtomicBool, Ordering};

use bevy::render::view::screenshot::{Screenshot, ScreenshotCaptured};
use rayon::prelude::*;

use super::*;

/// The screenshots: as shown, the probe pass, the view hidden.
static SHOTS: [Mutex<Option<Image>>; 3] = [const { Mutex::new(None) }; 3];

/// Set by the capture once it has settled (`dev_capture`).
static READY: AtomicBool = AtomicBool::new(false);

/// Frames each pass is drawn before its screenshot.
const SETTLE: u32 = 8;

/// Probe passes tried before giving up (the pipeline never drew).
const TRIES: u32 = 60;

/// The pixels checked, by default (`EM_AUDIT_PIXELS`).
const PIXELS: f64 = 20_000.0;

/// The offsets (pixels) of the footprint's 4 × 4 points about a pixel's centre, which is
/// taken too.
const FOOTPRINT: [f32; 4] = [-0.45, -0.15, 0.15, 0.45];
const FOOTPRINT_POINTS: u32 = 17;

/// The probe colour of the uncovered pixels (`radiation.wgsl`, flag 64).
const PROBE: [u8; 3] = [255, 0, 255];

/// Starts the audit's passes (the capture has settled).
pub(super) fn start() {
    READY.store(true, Ordering::Relaxed);
}

/// Keeps screenshot `k` for the audit.
pub(super) fn keep(k: usize) -> impl FnMut(On<ScreenshotCaptured>) {
    move |shot| {
        *SHOTS[k].lock().expect("not poisoned") = Some(shot.image.clone());
    }
}

/// Whether the capture mode runs the display audit.
pub(super) fn active() -> bool {
    std::env::var_os("EM_CAPTURE").is_some() && std::env::var_os("EM_AUDIT").is_some()
}

#[derive(Default)]
pub(super) struct AuditState {
    /// 0 waiting for the capture to settle, 1 the probe pass, 2 the view as shown, 3 the
    /// view hidden, 4 comparing, 5 done.
    stage: u32,
    frames: u32,
    tries: u32,
}

/// Runs the passes once the capture has settled, compares, writes the report and exits.
#[allow(clippy::needless_pass_by_value)]
pub(super) fn dev_audit(
    mut commands: Commands,
    game: Res<Game>,
    mut view: ResMut<radiation::RadiationView>,
    camera: Single<(&Camera, &GlobalTransform), With<Camera2d>>,
    window: Single<&Window, With<PrimaryWindow>>,
    mut state: Local<AuditState>,
    mut exit: MessageWriter<AppExit>,
) {
    if !active() {
        return;
    }
    let path = std::env::var("EM_AUDIT").unwrap_or_default();
    let taken = |k: usize| SHOTS[k].lock().expect("not poisoned").is_some();
    // Each pass: its flags, and the screenshot it fills.
    let pass = |stage: u32| match stage {
        1 => (64, 1),
        2 => (0, 0),
        _ => (128, 2),
    };
    match state.stage {
        0 if READY.load(Ordering::Relaxed) => {
            state.stage = 1;
            state.frames = 0;
            view.audit_flags = pass(1).0;
        }
        1..=3 => {
            let k = pass(state.stage).1;
            state.frames += 1;
            if state.frames == SETTLE {
                let mut shot = commands.spawn(Screenshot::primary_window());
                shot.observe(keep(k));
                if k == 0
                    && let Ok(capture) = std::env::var("EM_CAPTURE")
                {
                    shot.observe(bevy::render::view::screenshot::save_to_disk(capture));
                }
            }
            if !taken(k) {
                return;
            }
            if state.stage == 1 && !shows_probe() {
                // Not drawn yet: again, a while later.
                *SHOTS[1].lock().expect("not poisoned") = None;
                state.frames = 0;
                state.tries += 1;
                if state.tries >= TRIES {
                    let level = &game.editor.level.name;
                    let report =
                        format!("{{\"level\": {level:?}, \"error\": \"the view never drew\"}}\n");
                    let _ = std::fs::write(&path, report);
                    state.stage = 5;
                    exit.write(AppExit::Success);
                }
                return;
            }
            state.stage += 1;
            state.frames = 0;
            view.audit_flags = pass(state.stage).0;
        }
        4 => {
            view.audit_flags = 0;
            let (cam, at) = *camera;
            let report = compare(&game, &view, cam, at, window.scale_factor(), &path);
            if let Err(e) = std::fs::write(&path, report) {
                eprintln!("display audit: cannot write {path}: {e}");
            }
            state.stage = 5;
            exit.write(AppExit::Success);
        }
        _ => {}
    }
}

/// Whether the probe pass's screenshot shows the probe colour anywhere.
fn shows_probe() -> bool {
    SHOTS[1]
        .lock()
        .expect("not poisoned")
        .as_ref()
        .and_then(|i| i.clone().try_into_dynamic().ok())
        .is_some_and(|d| d.to_rgba8().pixels().any(|p| p.0[..3] == PROBE))
}

/// sRGB's transfer function and its inverse (the 8-bit target's encoding, exact).
fn encode(l: f64) -> f64 {
    if l <= 0.003_130_8 {
        12.92 * l
    } else {
        1.055 * l.powf(1.0 / 2.4) - 0.055
    }
}

fn decode(s: f64) -> f64 {
    if s <= 0.040_45 {
        s / 12.92
    } else {
        ((s + 0.055) / 1.055).powf(2.4)
    }
}

/// One checked pixel: its position, the shown and expected values, the excess.
struct Pixel {
    px: (u32, u32),
    world: Vec2,
    shown: [u8; 3],
    under: [u8; 3],
    lo: [f64; 3],
    hi: [f64; 3],
    centre: [f64; 3],
    /// Of the footprint's points, how many the CPU leaves undrawn (a body, a charge).
    masked: u32,
    /// Steps beyond the allowed range (0 within it).
    excess: f64,
}

/// What kind of disagreement a pixel shows.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
enum Class {
    /// Both draw: the colour differs.
    Colour,
    /// The GPU draws where the CPU leaves the pixel undrawn (every point of the footprint).
    DrawnInMask,
    /// The GPU leaves the pixel undrawn where the CPU draws (every point of the footprint).
    MaskedInField,
}

impl Pixel {
    fn class(&self) -> Class {
        if self.masked == FOOTPRINT_POINTS {
            Class::DrawnInMask
        } else if self.masked == 0 && self.shown == self.under {
            Class::MaskedInField
        } else {
            Class::Colour
        }
    }

    fn json(&self) -> String {
        format!(
            "{{\"excess\": {:.3}, \"pixel\": [{}, {}], \"at\": [{:.4}, {:.4}], \"shown\": {:?}, \"under\": {:?}, \"lo\": [{:.2}, {:.2}, {:.2}], \"hi\": [{:.2}, {:.2}, {:.2}]}}",
            self.excess,
            self.px.0,
            self.px.1,
            self.world.x,
            self.world.y,
            self.shown,
            self.under,
            self.lo[0],
            self.lo[1],
            self.lo[2],
            self.hi[0],
            self.hi[1],
            self.hi[2]
        )
    }

    fn csv(&self) -> String {
        format!(
            "{},{},{:.5},{:.5},{},{},{},{},{},{},{:.3},{:.3},{:.3},{:.3},{:.3},{:.3},{:.3},{:.3},{:.3},{},{:.3}\n",
            self.px.0,
            self.px.1,
            self.world.x,
            self.world.y,
            self.shown[0],
            self.shown[1],
            self.shown[2],
            self.under[0],
            self.under[1],
            self.under[2],
            self.centre[0],
            self.centre[1],
            self.centre[2],
            self.lo[0],
            self.lo[1],
            self.lo[2],
            self.hi[0],
            self.hi[1],
            self.hi[2],
            self.masked,
            self.excess
        )
    }
}

/// The comparison and its report (JSON).
#[allow(
    clippy::cast_possible_truncation,
    clippy::cast_sign_loss,
    clippy::cast_precision_loss,
    clippy::too_many_lines
)]
fn compare(
    game: &Game,
    view: &radiation::RadiationView,
    cam: &Camera,
    at: &GlobalTransform,
    scale: f32,
    path: &str,
) -> String {
    let take = |k: usize| {
        SHOTS[k]
            .lock()
            .expect("not poisoned")
            .take()
            .and_then(|i| i.try_into_dynamic().ok())
            .map(|d| d.to_rgba8())
    };
    let level = &game.editor.level.name;
    let (Some(shown), Some(probe), Some(under)) = (take(0), take(1), take(2)) else {
        return format!("{{\"level\": {level:?}, \"error\": \"a screenshot is missing\"}}\n");
    };
    let Some(summary) = radiation::shown_summary(view) else {
        return format!("{{\"level\": {level:?}, \"error\": \"no radiation view shown\"}}\n");
    };
    let keep = std::env::var("EM_AUDIT_KEEP").is_ok_and(|v| v == "1");
    if keep {
        let _ = probe.save(format!("{path}.probe.png"));
        let _ = under.save(format!("{path}.under.png"));
    }
    let (w, h) = shown.dimensions();
    let uncovered: Vec<(u32, u32)> = (0..h)
        .flat_map(|j| (0..w).map(move |i| (i, j)))
        .filter(|&(i, j)| probe.get_pixel(i, j).0[..3] == PROBE)
        .collect();
    let target = std::env::var("EM_AUDIT_PIXELS")
        .ok()
        .and_then(|v| v.parse::<f64>().ok())
        .unwrap_or(PIXELS);
    let stride = (uncovered.len() as f64 / target).sqrt().ceil().max(1.0) as u32;
    let world = |i: u32, j: u32, dx: f32, dy: f32| {
        cam.viewport_to_world_2d(
            at,
            Vec2::new(i as f32 + 0.5 + dx, j as f32 + 0.5 + dy) / scale,
        )
        .ok()
    };
    let started = std::time::Instant::now();
    let pixels: Vec<Pixel> = uncovered
        .par_iter()
        .filter(|(i, j)| i % stride == 0 && j % stride == 0)
        .filter_map(|&(i, j)| {
            let u = under.get_pixel(i, j).0;
            let dst = [0, 1, 2].map(|k| decode(f64::from(u[k]) / 255.0));
            let mut masked = 0;
            let (mut low, mut high) = (0.0_f64, 0.0_f64);
            let mut expect = |p: Vec2| {
                let x = physics::DVec3::new(f64::from(p.x), f64::from(p.y), 0.0);
                let (col, a, v) = radiation::shown_colour(view, x).unwrap_or_else(|| {
                    masked += 1;
                    ([0.0; 3], 0.0, 0.0)
                });
                low = low.min(v);
                high = high.max(v);
                [0, 1, 2].map(|k| 255.0 * encode(col[k] * a + dst[k] * (1.0 - a)))
            };
            let centre = world(i, j, 0.0, 0.0)?;
            let c = expect(centre);
            let (mut lo, mut hi) = (c, c);
            for dy in FOOTPRINT {
                for dx in FOOTPRINT {
                    let e = expect(world(i, j, dx, dy)?);
                    for k in 0..3 {
                        lo[k] = lo[k].min(e[k]);
                        hi[k] = hi[k].max(e[k]);
                    }
                }
            }
            // A sign change inside the pixel: its zero shows the undrawn colour.
            if low < 0.0 && high > 0.0 {
                for k in 0..3 {
                    let z = 255.0 * encode(dst[k]);
                    lo[k] = lo[k].min(z);
                    hi[k] = hi[k].max(z);
                }
            }
            let s = shown.get_pixel(i, j).0;
            let excess = (0..3)
                .map(|k| {
                    let v = f64::from(s[k]);
                    (lo[k] - 1.0 - v).max(v - hi[k] - 1.0).max(0.0)
                })
                .fold(0.0, f64::max);
            Some(Pixel {
                px: (i, j),
                world: centre,
                shown: [s[0], s[1], s[2]],
                under: [u[0], u[1], u[2]],
                lo,
                hi,
                centre: c,
                masked,
                excess,
            })
        })
        .collect();
    let seconds = started.elapsed().as_secs_f64();
    if keep {
        let mut csv = String::from(
            "px,py,x,y,r,g,b,ur,ug,ub,cr,cg,cb,lor,log,lob,hir,hig,hib,masked,excess\n",
        );
        for p in &pixels {
            csv += &p.csv();
        }
        let _ = std::fs::write(format!("{path}.csv"), csv);
    }
    let over: Vec<&Pixel> = pixels.iter().filter(|p| p.excess > 0.0).collect();
    let class_report = |c: Class| {
        let of: Vec<&&Pixel> = over.iter().filter(|p| p.class() == c).collect();
        let worst = of
            .iter()
            .max_by(|a, b| a.excess.total_cmp(&b.excess))
            .map_or_else(|| "null".to_string(), |p| p.json());
        format!("{{\"count\": {}, \"worst\": {worst}}}", of.len())
    };
    // Where the CPU draws at every point: the shown pixel against the centre's colour, per
    // channel (signed: shown − expected), and the spread of the largest channel's difference.
    let drawn: Vec<&Pixel> = pixels.iter().filter(|p| p.masked == 0).collect();
    let bias = [0, 1, 2].map(|k| {
        drawn
            .iter()
            .map(|p| f64::from(p.shown[k]) - p.centre[k])
            .sum::<f64>()
            / drawn.len() as f64
    });
    let mut diffs: Vec<f64> = drawn
        .iter()
        .map(|p| {
            (0..3)
                .map(|k| (f64::from(p.shown[k]) - p.centre[k]).abs())
                .fold(0.0, f64::max)
        })
        .collect();
    diffs.sort_by(f64::total_cmp);
    let quantile = |q: f64| {
        if diffs.is_empty() {
            0.0
        } else {
            diffs[((diffs.len() - 1) as f64 * q) as usize]
        }
    };
    // The excess map: the shown view dimmed, the pixels beyond the range marked by kind.
    let mut map = shown.clone();
    for p in map.pixels_mut() {
        for k in 0..3 {
            p.0[k] /= 3;
        }
    }
    for p in &over {
        let v = (128.0 + 127.0 * (p.excess / 8.0).min(1.0)) as u8;
        let colour = match p.class() {
            Class::Colour => [v, 0, 0, 255],
            Class::DrawnInMask => [v, v, 0, 255],
            Class::MaskedInField => [0, v / 2, v, 255],
        };
        for dj in 0..stride {
            for di in 0..stride {
                let (i, j) = (p.px.0 + di, p.px.1 + dj);
                if i < w && j < h {
                    map.get_pixel_mut(i, j).0 = colour;
                }
            }
        }
    }
    let image = format!("{path}.png");
    if let Err(e) = map.save(&image) {
        eprintln!("display audit: cannot write {image}: {e}");
    }
    let worst = over.iter().map(|p| p.excess).fold(0.0, f64::max);
    let report = format!(
        "{{\"level\": {level:?}, \"view\": {summary:?}, \"window\": [{w}, {h}], \"uncovered\": {}, \"stride\": {stride}, \"checked\": {}, \"drawn\": {}, \"over\": {}, \"worst\": {worst:.3}, \"colour\": {}, \"drawn_in_mask\": {}, \"masked_in_field\": {}, \"bias\": [{:.3}, {:.3}, {:.3}], \"diff_quantiles\": {{\"50\": {:.2}, \"90\": {:.2}, \"99\": {:.2}, \"max\": {:.2}}}, \"cpu_seconds\": {seconds:.2}}}\n",
        uncovered.len(),
        pixels.len(),
        drawn.len(),
        over.len(),
        class_report(Class::Colour),
        class_report(Class::DrawnInMask),
        class_report(Class::MaskedInField),
        bias[0],
        bias[1],
        bias[2],
        quantile(0.5),
        quantile(0.9),
        quantile(0.99),
        quantile(1.0),
    );
    eprintln!("display audit: {report}");
    report
}
