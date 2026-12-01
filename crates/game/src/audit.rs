//! The display audit (`EM_AUDIT=<report.json>`, with the capture mode's `EM_CAPTURE`): the
//! field view as the GPU drew it, read back from the window, against the colour the CPU's
//! f64 field gives at the same pixels (CLAUDE.md: a shown result is judged against what it
//! is shown beside, in units of what shows; here an 8-bit step of the pixel on screen).
//!
//! Three screenshots of the same state (the animation held by `EM_TIME`), once the capture
//! has settled: the view's quad opaque in a probe colour, which marks the pixels nothing
//! else covers (paths, arrows, bodies' outlines, the panel), repeated until the colour
//! shows (the shader's pipeline compiles in the background); the view as shown (also saved
//! to `EM_CAPTURE`); and the view not drawn, what lies under it. At every uncovered pixel
//! the CPU's colour (`radiation::shown_colour`) is blended over what lies under, as the GPU
//! blends (linear light, the 8-bit sRGB target), at the pixel's centre and, unless the
//! shown pixel lies within a step of that, a 4 × 4 grid of points within 0.45 pixels of it,
//! the undrawn colour added where the signed value changes sign among them (a zero, dark,
//! inside the pixel); the shown pixel must lie within one step of their range (the target's
//! rounding, half a step, and the GPU's blend and sRGB encoding). A magnitude (|E|, the
//! energy flow) vanishes at isolated points, the nulls of its vector, which the 4 × 4
//! points pass by and where its logarithmic colour dips to the undrawn one: for a pixel
//! still beyond the range, Newton's method on the CPU's vector (the Jacobian from the
//! least-squares plane through the points) looks for its null, and the colours at its
//! steps within the footprint join the range (`null_steps`; the report counts the pixels
//! within the range only through them). The
//! report gives the excess beyond that by kind (the colour, a pixel drawn where the CPU
//! draws nothing, one left undrawn where it draws), the worst of each and where, and the
//! shown colours' bias and spread against the CPU's; `<report>.png` marks the pixels over
//! the range over the dimmed view (red the colour, yellow drawn in a mask, blue undrawn).
//! `EM_AUDIT_PIXELS` checks only about that many pixels (every one by default),
//! `EM_AUDIT_KEEP=1` keeps the other passes' screenshots and every checked pixel
//! (`<report>.csv`).
//!
//! A particle level's potential and magnetic maps are checked by their raw values instead
//! (`dev_map_audit`: the f32 the shader colours from, read back from textures, against the
//! f64 field at every pixel shown). The tube levels' maps are checked only by the f32
//! emulations of their sums in `potential.rs`'s tests (DEC-58, open).

use std::sync::Mutex;
use std::sync::atomic::{AtomicBool, Ordering};

use bevy::render::gpu_readback::{Readback, ReadbackComplete};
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

/// The pixels checked, by default every uncovered one (`EM_AUDIT_PIXELS` samples fewer, on
/// a regular stride). A sample of 20 000 (~3 % of a view, until 2026-11-30) met one of the
/// 86 pixels a field's null put over the range (Beam pipe's |E| from the grid; DEC-58's
/// history): a defect confined to a few pixels needs them all.
const PIXELS: f64 = f64::INFINITY;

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
    if !active() || map_audited(&game) {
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
    /// Of the footprint's points, how many the CPU leaves undrawn (a body, a charge); of the
    /// centre alone where the pixel passed there.
    masked: u32,
    /// Steps beyond the allowed range (0 within it).
    excess: f64,
    /// Whether a magnitude's null inside the pixel widened its range (`null_steps`).
    null: bool,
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

/// Newton steps towards a null of a magnitude's vector inside a pixel, at most this many.
const NULL_STEPS: usize = 6;

/// The colours along Newton's method towards a null of a magnitude's vector (E, the energy
/// flow) inside a pixel: started at the pixel's centre (`points[0]`), the Jacobian the
/// least-squares plane through the footprint's vectors (`points`: offsets in pixels and the
/// vector there); each step's colour (`at`: the colour and the vector at an offset) as long
/// as the steps stay within the footprint (0.45 pixels of the centre).
fn null_steps(
    points: &[([f64; 2], [f64; 2])],
    mut at: impl FnMut([f64; 2]) -> Option<([f64; 3], [f64; 2])>,
) -> Vec<[f64; 3]> {
    // The normal equations of w ≈ a + J d in the basis (1, dx, dy), per component.
    let mut m = [[0.0; 3]; 3];
    let mut r = [[0.0; 3]; 2];
    for (d, w) in points {
        let b = [1.0, d[0], d[1]];
        for p in 0..3 {
            for q in 0..3 {
                m[p][q] += b[p] * b[q];
            }
            for c in 0..2 {
                r[c][p] += b[p] * w[c];
            }
        }
    }
    let det3 = |a: [[f64; 3]; 3]| {
        a[0][0] * (a[1][1] * a[2][2] - a[1][2] * a[2][1])
            - a[0][1] * (a[1][0] * a[2][2] - a[1][2] * a[2][0])
            + a[0][2] * (a[1][0] * a[2][1] - a[1][1] * a[2][0])
    };
    let dm = det3(m);
    // Cramer's rule: the coefficient of basis function `k` for component `c`.
    let coef = |c: usize, k: usize| {
        let mut a = m;
        for p in 0..3 {
            a[p][k] = r[c][p];
        }
        det3(a) / dm
    };
    let j = [[coef(0, 1), coef(0, 2)], [coef(1, 1), coef(1, 2)]];
    let det = j[0][0] * j[1][1] - j[0][1] * j[1][0];
    let mut out = Vec::new();
    if dm == 0.0 || det == 0.0 || !det.is_finite() {
        return out;
    }
    let (mut d, mut w) = (points[0].0, points[0].1);
    for _ in 0..NULL_STEPS {
        let step = [
            -(j[1][1] * w[0] - j[0][1] * w[1]) / det,
            -(-j[1][0] * w[0] + j[0][0] * w[1]) / det,
        ];
        let next = [d[0] + step[0], d[1] + step[1]];
        let bound = f64::from(FOOTPRINT[3]);
        if !(next[0].abs() <= bound && next[1].abs() <= bound) {
            break;
        }
        let Some((colour, v)) = at(next) else {
            break;
        };
        out.push(colour);
        (d, w) = (next, v);
        if step[0].hypot(step[1]) < 1e-3 {
            break;
        }
    }
    out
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
        .filter(|&n| n > 0.0)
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
            // The CPU's colour at a point blended over what lies under, whether the CPU
            // draws there, the signed value and a magnitude's vector.
            let expect = |p: Vec2| {
                let x = physics::DVec3::new(f64::from(p.x), f64::from(p.y), 0.0);
                match radiation::shown_colour(view, x) {
                    Some(c) => {
                        let blended = [0, 1, 2]
                            .map(|k| 255.0 * encode(c.rgb[k] * c.alpha + dst[k] * (1.0 - c.alpha)));
                        (blended, true, c.value, c.vector)
                    }
                    None => ([0, 1, 2].map(|k| 255.0 * encode(dst[k])), false, 0.0, None),
                }
            };
            let centre = world(i, j, 0.0, 0.0)?;
            let (c, centre_drawn, v, centre_vector) = expect(centre);
            let mut masked = u32::from(!centre_drawn);
            let (mut low, mut high) = (v.min(0.0), v.max(0.0));
            let (mut lo, mut hi) = (c, c);
            let s = shown.get_pixel(i, j).0;
            // The range always holds the centre: a pixel within a step of the centre's
            // colour passes whatever the rest of its footprint gives (the same verdict at a
            // seventeenth of the CPU's cost, so that every pixel can be checked).
            if centre_drawn && (0..3).all(|k| (f64::from(s[k]) - c[k]).abs() <= 1.0) {
                return Some(Pixel {
                    px: (i, j),
                    world: centre,
                    shown: [s[0], s[1], s[2]],
                    under: [u[0], u[1], u[2]],
                    lo,
                    hi,
                    centre: c,
                    masked,
                    excess: 0.0,
                    null: false,
                });
            }
            // A magnitude's vector at the points, with their offsets (pixels).
            let mut vectors = Vec::with_capacity(FOOTPRINT_POINTS as usize);
            vectors.extend(centre_vector.map(|w| ([0.0, 0.0], w)));
            for dy in FOOTPRINT {
                for dx in FOOTPRINT {
                    let (e, drawn, v, w) = expect(world(i, j, dx, dy)?);
                    masked += u32::from(!drawn);
                    low = low.min(v);
                    high = high.max(v);
                    for k in 0..3 {
                        lo[k] = lo[k].min(e[k]);
                        hi[k] = hi[k].max(e[k]);
                    }
                    vectors.extend(w.map(|w| ([f64::from(dx), f64::from(dy)], w)));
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
            let excess_of = |lo: &[f64; 3], hi: &[f64; 3]| {
                (0..3)
                    .map(|k| {
                        let v = f64::from(s[k]);
                        (lo[k] - 1.0 - v).max(v - hi[k] - 1.0).max(0.0)
                    })
                    .fold(0.0, f64::max)
            };
            let mut excess = excess_of(&lo, &hi);
            // A magnitude's zero inside the pixel (a null of E or of the flow, an isolated
            // point the 4 × 4 points pass by: there the colour falls to the undrawn one,
            // as a log scale's sharpest dip): located by Newton's method on the CPU's
            // field, and the colours at its steps within the footprint join the range.
            let mut null = false;
            if excess > 0.0 && vectors.len() == FOOTPRINT_POINTS as usize {
                for e in null_steps(&vectors, |d: [f64; 2]| {
                    let (e, _, _, w) = expect(world(i, j, d[0] as f32, d[1] as f32)?);
                    Some((e, w?))
                }) {
                    for k in 0..3 {
                        lo[k] = lo[k].min(e[k]);
                        hi[k] = hi[k].max(e[k]);
                    }
                }
                let after = excess_of(&lo, &hi);
                null = after < excess;
                excess = after;
            }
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
                null,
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
    // Where the CPU draws at every point evaluated (the centre alone where the pixel passed
    // there): the shown pixel against the centre's colour, per channel (signed: shown −
    // expected), and the spread of the largest channel's difference.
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
        "{{\"level\": {level:?}, \"view\": {summary:?}, \"window\": [{w}, {h}], \"uncovered\": {}, \"stride\": {stride}, \"checked\": {}, \"drawn\": {}, \"over\": {}, \"worst\": {worst:.3}, \"colour\": {}, \"drawn_in_mask\": {}, \"masked_in_field\": {}, \"within_by_a_null\": {}, \"bias\": [{:.3}, {:.3}, {:.3}], \"diff_quantiles\": {{\"50\": {:.2}, \"90\": {:.2}, \"99\": {:.2}, \"max\": {:.2}}}, \"cpu_seconds\": {seconds:.2}}}\n",
        uncovered.len(),
        pixels.len(),
        drawn.len(),
        over.len(),
        class_report(Class::Colour),
        class_report(Class::DrawnInMask),
        class_report(Class::MaskedInField),
        pixels.iter().filter(|p| p.null && p.excess == 0.0).count(),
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

/// The map audit's readbacks: the raw values (`Φ`, `B_z / b_ref`, `E_x`, `E_y`) and the
/// marks of the pixels written, as rows of f32 RGBA (padded to 256 bytes).
static MAP_DATA: [Mutex<Option<Vec<u8>>>; 2] = [const { Mutex::new(None) }; 2];

/// Whether the capture's map is a particle level's potential or magnetic map, which the
/// map audit checks (`dev_map_audit`) instead of the radiation views' (`dev_audit`).
pub(super) fn map_audited(game: &Game) -> bool {
    !game.editor.level.is_tube() && matches!(game.map, Some(MapMode::Potential | MapMode::Magnetic))
}

#[derive(Default)]
pub(super) struct MapAuditState {
    /// 0 waiting for the capture to settle, 1 the probe pass, 2 the raw values, 3 waiting
    /// for the readbacks, 4 done.
    stage: u32,
    frames: u32,
    tries: u32,
    /// The textures the raw values and the marks are written to.
    images: Option<[Handle<Image>; 2]>,
}

/// The particle levels' potential and magnetic maps checked as the GPU computed them
/// (DEC-58's history): the shader writes the raw values its colours come from (the
/// potential, `B_z / b_ref`) at every pixel into f32 textures (`potential.wgsl`,
/// `params.average.w`), which are read back and compared with the CPU's f64 field the map
/// was drawn from (`Game::map_shown`) at every pixel nothing else covers (a probe pass, as
/// the radiation views'), in units of what shows (`potential::shows_at`: a contour or the
/// turning line a pixel off, a speckle, a quarter of an 8-bit step of the colour). The f32
/// emulations of the shader (`particle_maps_agree_with_the_physics`) check 2500 points of
/// each map in the CPU's arithmetic; this, every pixel in the GPU's.
#[allow(clippy::needless_pass_by_value, clippy::too_many_arguments)]
pub(super) fn dev_map_audit(
    mut commands: Commands,
    game: Res<Game>,
    quad: Res<PotentialQuad>,
    mut materials: ResMut<Assets<potential::PotentialMaterial>>,
    mut images: ResMut<Assets<Image>>,
    camera: Single<(&Camera, &GlobalTransform), With<Camera2d>>,
    window: Single<&Window, With<PrimaryWindow>>,
    mut state: Local<MapAuditState>,
    mut exit: MessageWriter<AppExit>,
) {
    if !active() || !map_audited(&game) {
        return;
    }
    let path = std::env::var("EM_AUDIT").unwrap_or_default();
    let level = game.editor.level.name.clone();
    let fail = |e: &str| format!("{{\"level\": {level:?}, \"kind\": \"map\", \"error\": {e:?}}}\n");
    if state.stage == 0 {
        if !READY.load(Ordering::Relaxed) {
            return;
        }
        let size = UVec2::new(window.physical_width(), window.physical_height());
        state.images = Some([
            images.add(average::meter_image(size)),
            images.add(average::meter_image(size)),
        ]);
        state.stage = 1;
        state.frames = 0;
    }
    let Some([field, marks]) = state.images.clone() else {
        return;
    };
    // Each frame the textures and the pass's flag (a redraw of the map's parameters would
    // drop them).
    if let Some(mut m) = materials.get_mut(&quad.material) {
        m.average_out = field.clone();
        m.glow_out = marks.clone();
        m.params.average.w = match state.stage {
            1 => 2.0,
            2 | 3 => 1.0,
            _ => 0.0,
        };
    }
    match state.stage {
        1 => {
            state.frames += 1;
            if state.frames == SETTLE {
                commands
                    .spawn(Screenshot::primary_window())
                    .observe(keep(1));
            }
            if SHOTS[1].lock().expect("not poisoned").is_none() {
                return;
            }
            if !shows_probe() {
                *SHOTS[1].lock().expect("not poisoned") = None;
                state.frames = 0;
                state.tries += 1;
                if state.tries >= TRIES {
                    let _ = std::fs::write(&path, fail("the map never drew"));
                    state.stage = 4;
                    exit.write(AppExit::Success);
                }
                return;
            }
            state.stage = 2;
            state.frames = 0;
        }
        2 => {
            state.frames += 1;
            if state.frames == SETTLE {
                let mut shot = commands.spawn(Screenshot::primary_window());
                if let Ok(capture) = std::env::var("EM_CAPTURE") {
                    shot.observe(bevy::render::view::screenshot::save_to_disk(capture));
                }
                for (k, image) in [field, marks].into_iter().enumerate() {
                    commands.spawn(Readback::texture(image)).observe(
                        move |done: On<ReadbackComplete>, mut commands: Commands| {
                            let mut slot = MAP_DATA[k].lock().expect("not poisoned");
                            if slot.is_none() {
                                *slot = Some(done.data.clone());
                            }
                            commands.entity(done.entity).despawn();
                        },
                    );
                }
                state.stage = 3;
            }
        }
        3 => {
            let taken: Vec<Option<Vec<u8>>> = MAP_DATA
                .iter()
                .map(|d| d.lock().expect("not poisoned").clone())
                .collect();
            let (Some(values), Some(written)) = (&taken[0], &taken[1]) else {
                return;
            };
            let report = match (&game.map_shown, materials.get(&quad.material)) {
                (Some(shown), Some(m)) => {
                    let (cam, at) = *camera;
                    compare_map(
                        &MapReadback {
                            level: &level,
                            mode: game.map.unwrap_or(MapMode::Potential),
                            params: &m.params,
                            shown,
                            cam,
                            at,
                        },
                        values,
                        written,
                    )
                }
                _ => fail("no map shown"),
            };
            if let Err(e) = std::fs::write(&path, &report) {
                eprintln!("map audit: cannot write {path}: {e}");
            }
            eprintln!("map audit: {report}");
            state.stage = 4;
            exit.write(AppExit::Success);
        }
        _ => {}
    }
}

/// What the map audit compares: the map drawn, its parameters and its f64 reference, and
/// the camera that put it on the screen.
struct MapReadback<'a> {
    level: &'a str,
    mode: MapMode,
    params: &'a potential::PotentialParams,
    shown: &'a potential::MapShown,
    cam: &'a Camera,
    at: &'a GlobalTransform,
}

/// The map audit's comparison and its report (JSON): at every pixel the probe pass found
/// uncovered and the shader wrote, `shows_at` of the map's contour variables (the potential
/// map's `4 U/T₀` and its turning line, the magnetic map's `4 B_z / b_ref`) from the GPU's
/// raw values against the CPU's f64 field, the neighbours one pixel to the right and down
/// giving the pixel-to-pixel change.
#[allow(
    clippy::cast_possible_truncation,
    clippy::cast_sign_loss,
    clippy::cast_precision_loss,
    clippy::too_many_lines
)]
fn compare_map(r: &MapReadback, values: &[u8], written: &[u8]) -> String {
    let take = |k: usize| SHOTS[k].lock().expect("not poisoned").take();
    let fail = |e: &str| {
        format!(
            "{{\"level\": {:?}, \"kind\": \"map\", \"error\": {e:?}}}\n",
            r.level
        )
    };
    let Some(probe) = take(1)
        .and_then(|i| i.try_into_dynamic().ok())
        .map(|d| d.to_rgba8())
    else {
        return fail("the probe's screenshot is missing");
    };
    let (w, h) = probe.dimensions();
    // The readbacks' rows: RGBA f32, padded to 256 bytes.
    let row = (w as usize * 16).div_ceil(256) * 256;
    if values.len() < row * h as usize || written.len() < row * h as usize {
        return fail(&format!(
            "a readback has {} or {} bytes, not {} ({w} × {h})",
            values.len(),
            written.len(),
            row * h as usize
        ));
    }
    let texel = |data: &[u8], i: u32, j: u32| -> [f32; 4] {
        let o = j as usize * row + i as usize * 16;
        [0, 1, 2, 3].map(|c| {
            let b = &data[o + 4 * c..o + 4 * c + 4];
            f32::from_le_bytes([b[0], b[1], b[2], b[3]])
        })
    };
    // A pixel's centre in the world, in f64: the exact pre-image of the GPU's f32 matrices
    // (the camera's projection and transform). Bevy's `viewport_to_world_2d` inverts them in
    // f32, ~6e-5 cells off (2e-3 of a pixel): where the potential map's colour crosses its
    // band within a quarter of a pixel (Jackson's cross section, 78 contour steps a pixel)
    // that alone moved the reference colour by 4.5 steps.
    let world_from_clip = r.at.to_matrix().as_dmat4() * r.cam.clip_from_view().as_dmat4().inverse();
    let world64 = |i: u32, j: u32| {
        let ndc = bevy::math::DVec3::new(
            2.0 * (f64::from(i) + 0.5) / f64::from(w) - 1.0,
            1.0 - 2.0 * (f64::from(j) + 0.5) / f64::from(h),
            1.0,
        );
        let x = world_from_clip.project_point3(ndc);
        physics::DVec3::new(x.x, x.y, 0.0)
    };
    let started = std::time::Instant::now();
    // Every pixel the map shows (the probe's colour) and the shader wrote, with its
    // neighbours: the CPU's f64 values there.
    // The shader marks each pixel it wrote with 1 (the textures start undefined).
    let marked = |i: u32, j: u32| texel(written, i, j)[0] > 0.5;
    let shown_px =
        |i: u32, j: u32| i < w && j < h && probe.get_pixel(i, j).0[..3] == PROBE && marked(i, j);
    let index = |i: u32, j: u32| j as usize * w as usize + i as usize;
    let wanted: Vec<(u32, u32)> = (0..h)
        .flat_map(|j| (0..w).map(move |i| (i, j)))
        .filter(|&(i, j)| {
            shown_px(i, j) || (i > 0 && shown_px(i - 1, j)) || (j > 0 && shown_px(i, j - 1))
        })
        .collect();
    let cpu: std::collections::HashMap<usize, (f64, f64)> = wanted
        .par_iter()
        .map(|&(i, j)| (index(i, j), r.shown.values(world64(i, j))))
        .collect();
    let gpu = |i: u32, j: u32| {
        let v = texel(values, i, j);
        (f64::from(v[0]), f64::from(v[1]))
    };
    let p = r.params;
    let s = r.shown;
    // The potential map's variable 4 U/T₀ from the GPU's values and parameters (f32), and
    // from the CPU's in f64.
    let (phi_w, mom_w, u_a) = (
        f64::from(p.phi_weight),
        f64::from(p.moment_weight),
        f64::from(p.u_a),
    );
    let (q_t, m_t) = (s.q / s.t0, -s.m * s.b_ref / s.t0);
    let u_a64 = {
        let (phi, b) = s.values(s.x0);
        q_t * phi + m_t * b
    };
    let potential_map = r.mode == MapMode::Potential && (phi_w != 0.0 || mom_w != 0.0);
    let limits: Vec<[f64; 3]> = p.limits[..p.limit_count as usize]
        .iter()
        .map(|l| [f64::from(l.x), f64::from(l.y), f64::from(l.z)])
        .collect();
    // Per pixel the worst of the measures, and which.
    let checked: Vec<(u32, u32, f64, &str)> = (0..h)
        .flat_map(|j| (0..w).map(move |i| (i, j)))
        .filter(|&(i, j)| shown_px(i, j))
        .filter_map(|(i, j)| {
            let at = [(i, j), (i + 1, j), (i, j + 1)];
            let mut c64 = [(0.0, 0.0); 3];
            let mut c32 = [(0.0, 0.0); 3];
            for (n, &(a, b)) in at.iter().enumerate() {
                if a >= w || b >= h || !marked(a, b) {
                    return None;
                }
                c64[n] = *cpu.get(&index(a, b))?;
                c32[n] = gpu(a, b);
            }
            let mut worst = (0.0_f64, "");
            let mut take = |v: f64, what: &'static str| {
                if v.is_nan() || v > worst.0 {
                    worst = (if v.is_nan() { f64::INFINITY } else { v }, what);
                }
            };
            if potential_map {
                let k32 = c32.map(|(phi, b)| 4.0 * (phi_w * phi + mom_w * b - u_a));
                let k64 = c64.map(|(phi, b)| 4.0 * (q_t * phi + m_t * b - u_a64));
                take(
                    potential::shows_at(k32, k64, false, potential::RASTER_SNAP),
                    "potential",
                );
                if !limits.is_empty() {
                    let g = |(phi, b): (f64, f64)| {
                        limits
                            .iter()
                            .map(|l| l[0] * phi + l[1] * b - l[2])
                            .fold(f64::INFINITY, f64::min)
                    };
                    take(
                        potential::shows_at(c32.map(g), c64.map(g), true, potential::RASTER_SNAP),
                        "turning line",
                    );
                }
            }
            if r.mode == MapMode::Magnetic {
                take(
                    potential::shows_at(
                        c32.map(|(_, b)| 4.0 * b),
                        c64.map(|(_, b)| 4.0 * b),
                        false,
                        potential::RASTER_SNAP,
                    ),
                    "magnetic",
                );
            }
            Some((i, j, worst.0, worst.1))
        })
        .collect();
    let seconds = started.elapsed().as_secs_f64();
    let over: Vec<&(u32, u32, f64, &str)> = checked.iter().filter(|c| c.2 >= 1.0).collect();
    let worst = checked.iter().max_by(|a, b| a.2.total_cmp(&b.2));
    let worst_json = worst.map_or_else(
        || "null".to_string(),
        |&(i, j, v, what)| {
            let at = world64(i, j);
            // The raw values there and at the two neighbours (Φ, B_z / b_ref): the GPU's,
            // the CPU's.
            let near = [(i, j), (i + 1, j), (i, j + 1)];
            // As JSON arrays (`null` for a value missing or not finite).
            let json = |v: Vec<Option<(f64, f64)>>| {
                let num = |x: f64| {
                    if x.is_finite() {
                        format!("{x:e}")
                    } else {
                        "null".to_string()
                    }
                };
                let items: Vec<String> = v
                    .into_iter()
                    .map(|p| p.map_or_else(|| "null".to_string(), |(a, b)| format!("[{}, {}]", num(a), num(b))))
                    .collect();
                format!("[{}]", items.join(", "))
            };
            let g = json(near.iter().map(|&(a, b)| Some(gpu(a, b))).collect());
            let c = json(near.iter().map(|&(a, b)| cpu.get(&index(a, b)).copied()).collect());
            format!(
                "{{\"excess\": {v:.3}, \"pixel\": [{i}, {j}], \"at\": [{:.6}, {:.6}], \"what\": {what:?}, \"gpu\": {g}, \"cpu\": {c}}}",
                at.x, at.y
            )
        },
    );
    let mut sorted: Vec<f64> = checked.iter().map(|c| c.2).collect();
    sorted.sort_by(f64::total_cmp);
    let quantile = |q: f64| {
        if sorted.is_empty() {
            0.0
        } else {
            sorted[((sorted.len() - 1) as f64 * q) as usize]
        }
    };
    let view = format!(
        "{:?} map t {:.4} phi_weight {:.3e} moment_weight {:.3e} limits {}",
        r.mode,
        s.t,
        p.phi_weight,
        p.moment_weight,
        limits.len()
    );
    format!(
        "{{\"level\": {:?}, \"kind\": \"map\", \"view\": {view:?}, \"window\": [{w}, {h}], \"checked\": {}, \"over\": {}, \"worst\": {:.3}, \"worst_pixel\": {worst_json}, \"shows_quantiles\": {{\"50\": {:.3}, \"90\": {:.3}, \"99\": {:.3}, \"max\": {:.3}}}, \"cpu_seconds\": {seconds:.2}}}\n",
        r.level,
        checked.len(),
        over.len(),
        worst.map_or(0.0, |c| c.2),
        quantile(0.5),
        quantile(0.9),
        quantile(0.99),
        quantile(1.0),
    )
}
