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
//! A particle level's potential and magnetic maps and every map of a tube level are checked
//! by their raw values instead (`dev_map_audit`: the f32 the shader colours from, read back
//! from textures, against the f64 values at every pixel shown).

use std::sync::Mutex;
use std::sync::atomic::{AtomicBool, AtomicU64, Ordering};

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

/// The map audit's readbacks: the raw values (`Φ`, `B_z / b_ref`, `E_x`, `E_y`; on a grid
/// map its sample) and the marks of the pixels written with the glow's sums, as rows of f32
/// RGBA (padded to 256 bytes), each with the attempt that took it.
static MAP_DATA: [Mutex<Option<Taken>>; 2] = [const { Mutex::new(None) }; 2];

/// A readback and the attempt that took it.
type Taken = (u32, Vec<u8>);

/// The time the map audit holds the animation at (`f64` bits; NaN: none, `EM_TIME`'s): the
/// meter's steps (`dev_map_audit`).
static HELD: AtomicU64 = AtomicU64::new(f64::NAN.to_bits());

/// The time the map audit holds the animation at, if any (`dev_capture` shows it).
pub(super) fn held_time() -> Option<f64> {
    let t = f64::from_bits(HELD.load(Ordering::Relaxed));
    (!t.is_nan()).then_some(t)
}

/// The meter's steps the audit drives: a restart and then steps of `τ/2` to the time shown.
const METER_STEPS: usize = 4;

/// Whether the map audited is a tube level's averaged per pixel on the GPU (the meter on, the
/// potential or electric map: `average.rs`).
fn metered(game: &Game) -> bool {
    game.editor.level.is_tube()
        && game.map_tau > 0.0
        && matches!(game.map, Some(MapMode::Potential | MapMode::Electric))
}

/// Whether the capture's map is one the map audit checks (`dev_map_audit`) instead of the
/// radiation views' audit (`dev_audit`): a particle level's potential or magnetic map, any
/// map of a tube level.
pub(super) fn map_audited(game: &Game) -> bool {
    if game.editor.level.is_tube() {
        game.map.is_some()
    } else {
        matches!(game.map, Some(MapMode::Potential | MapMode::Magnetic))
    }
}

#[derive(Default)]
pub(super) struct MapAuditState {
    /// 0 waiting for the capture to settle and the map to be drawn, 1 the probe pass, 2 the
    /// raw values, 3 waiting for the readbacks, 4 done.
    stage: u32,
    frames: u32,
    tries: u32,
    /// The textures the raw values and the marks are written to.
    images: Option<[Handle<Image>; 2]>,
    /// The map's redraw the readbacks were taken of (`Game::map_generation`), and the
    /// attempt: a map redrawn before they arrive is read again.
    generation: u64,
    attempt: u32,
    /// The map audited: its place in `audit_maps`; the time: its place in `audit_times`.
    map: usize,
    time: usize,
    /// The meter's steps driven so far, and the time shown (the last step's).
    k: usize,
    t_end: f64,
}

/// The maps a capture audits in turn (`EM_MAPS`: their capture names, as `EM_MAP`'s,
/// separated by commas; each report at `EM_AUDIT` and its picture at `EM_CAPTURE` with
/// `{map}` replaced by the map's name): a tube level's maps one after another over one run
/// of its preview, which each capture of a single map ran again. Empty: the capture's map
/// alone.
pub(super) fn audit_maps() -> Vec<String> {
    std::env::var("EM_MAPS")
        .map(|v| {
            v.split(',')
                .map(|s| s.trim().to_string())
                .filter(|s| !s.is_empty())
                .collect()
        })
        .unwrap_or_default()
}

/// The times a tube level's capture audits each map at (`EM_TIMES`: fractions of the time it
/// holds, `EM_TIME`, separated by commas, best in increasing order: the field of the
/// electromagnetic maps runs on from one to the next, and restarts from t = 0 for an earlier
/// one), each with its name as written (a report's `{time}` in `EM_AUDIT` and `EM_CAPTURE`).
/// Each map's report at one time alone missed a speckle at another: Self-inductance's
/// potential map, clean at its verification window's end, had 11 pixels over at t = 17.98
/// (the GPU's atan; DEC-58's history). Empty: the time held alone, named "".
pub(super) fn audit_times() -> Vec<(String, f64)> {
    let times: Vec<(String, f64)> = std::env::var("EM_TIMES")
        .map(|v| {
            v.split(',')
                .filter_map(|s| {
                    let s = s.trim();
                    s.parse::<f64>()
                        .ok()
                        .filter(|f| f.is_finite() && *f >= 0.0)
                        .map(|f| (s.to_string(), f))
                })
                .collect()
        })
        .unwrap_or_default();
    if times.is_empty() {
        vec![(String::new(), 1.0)]
    } else {
        times
    }
}

/// Whether the map shown is drawn as the audit compares it: recorded for the map chosen,
/// on a tube level its picture at the time held (`at`, if any), and its electromagnetic
/// maps from the field at the time shown, or at the run's end where it cannot reach it (as
/// the capture waits for it, `dev_capture`).
fn map_drawn(game: &Game, at: Option<f64>) -> bool {
    let near = |t: f64| at.is_none_or(|a| (t - a).abs() <= 1e-9 * (1.0 + a.abs()));
    if game.editor.level.is_tube() {
        let field = !matches!(game.map, Some(MapMode::Magnetic | MapMode::EnergyFlow))
            || near(game.anim_time) && capture::field_at_time(game);
        field
            && game
                .tube_map_shown
                .as_ref()
                .is_some_and(|s| Some(s.mode) == game.map && near(s.frame.t))
    } else {
        game.map_shown.is_some()
    }
}

/// The maps checked as the GPU computed them (DEC-58's history): the shader writes the raw
/// values its colours come from at every pixel into f32 textures (`potential.wgsl`,
/// `params.average.w`): a particle level's potential and `B_z / b_ref`; a tube level's
/// potential and field `E`, or a grid map's sample, and the particles' glow. They are read
/// back and compared with the CPU's f64 values of what the map was drawn from
/// (`Game::map_shown`, `Game::tube_map_shown`: the flight's field; the run's own at the
/// picture shown, every segment and particle summed directly as the probe does; the grid's
/// samples) at every pixel nothing else covers (a probe pass, as the radiation views'), in
/// units of what shows (`potential::shows_at`: a contour or the turning line a pixel off, a
/// speckle, a quarter of an 8-bit step of the colour). The f32 emulations of the shader
/// (`particle_maps_agree_with_the_physics`, `tube_maps_agree_with_the_run`) check 2500 and
/// 900 points of each map in the CPU's arithmetic; this, every pixel in the GPU's. With
/// `EM_MAPS`, each of its maps in turn (`audit_maps`).
#[allow(
    clippy::needless_pass_by_value,
    clippy::too_many_arguments,
    clippy::too_many_lines
)]
pub(super) fn dev_map_audit(
    mut commands: Commands,
    mut game: ResMut<Game>,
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
    let maps = audit_maps();
    let name = maps.get(state.map).cloned().unwrap_or_default();
    let tube = game.editor.level.is_tube();
    let times = if tube {
        audit_times()
    } else {
        vec![(String::new(), 1.0)]
    };
    let (label, fraction) = times.get(state.time).cloned().unwrap_or_default();
    let named = |p: String| p.replace("{map}", &name).replace("{time}", &label);
    let path = named(std::env::var("EM_AUDIT").unwrap_or_default());
    let level = game.editor.level.name.clone();
    let fail = |e: &str| format!("{{\"level\": {level:?}, \"kind\": \"map\", \"error\": {e:?}}}\n");
    // A meter's average is read from its own textures, which the audit leaves bound.
    let meter = metered(&game);
    // The report written: the next map, after the last the first at the next time, or the
    // exit after the last.
    let next = |state: &mut MapAuditState, game: &mut Game, exit: &mut MessageWriter<AppExit>| {
        *SHOTS[1].lock().expect("not poisoned") = None;
        let more_maps = state.map + 1 < maps.len();
        if more_maps || state.time + 1 < times.len() {
            if more_maps {
                state.map += 1;
            } else {
                state.map = 0;
                state.time += 1;
            }
            if let Some(m) = maps.get(state.map) {
                game.map = map_named(m);
            }
            state.stage = 0;
            state.frames = 0;
            state.tries = 0;
            state.attempt += 1;
            state.k = 0;
        } else {
            state.stage = 4;
            exit.write(AppExit::Success);
        }
    };
    if state.stage == 0 {
        if !READY.load(Ordering::Relaxed) {
            return;
        }
        // The time shown: the fraction's of the time held (`audit_times`); past the run's
        // last frame the picture is that frame, at its own time (Self-inductance: its step
        // does not divide its end, 20, and a meter's steps waited for a picture at 20).
        let last = game
            .tube_preview
            .as_ref()
            .and_then(|v| v.run.frames.last())
            .map_or(f64::INFINITY, |f| f.t);
        let held = capture::capture_time(&game).unwrap_or(game.anim_time);
        state.t_end = (fraction * held).min(last);
        // A tube level's map at that time. A meter's steps then go back from it to their
        // first (stage 5), which restarts the meter there: from an earlier time it stepped
        // forward from wherever the map had switched (the potential's meter at the second
        // time, after the electric's at the first, never saw its restart).
        if tube {
            HELD.store(state.t_end.to_bits(), Ordering::Relaxed);
        }
        if !map_drawn(&game, tube.then_some(state.t_end)) {
            return;
        }
        if state.images.is_none() {
            let size = UVec2::new(window.physical_width(), window.physical_height());
            state.images = Some([
                images.add(average::meter_image(size)),
                images.add(average::meter_image(size)),
            ]);
        }
        // A meter: first its steps (stage 5), the time shown their last.
        state.stage = if meter { 5 } else { 1 };
        state.frames = 0;
        state.k = 0;
    }
    let Some([field, marks]) = state.images.clone() else {
        return;
    };
    // Each frame the textures and the pass's flag (a redraw of the map's parameters drops
    // them; this runs after it, `update_map`).
    if let Some(mut m) = materials.get_mut(&quad.material) {
        if !meter {
            m.average_out = field.clone();
            m.glow_out = marks.clone();
        }
        m.params.average.w = match state.stage {
            1 => 2.0,
            2 | 3 if !meter => 1.0,
            _ => 0.0,
        };
    }
    match state.stage {
        5 => {
            // The meter restarted at `t_end − (K − 1) h`, then stepped by `h` to `t_end`, each
            // step one picture (`update_map` records it in `Game::meter_steps`).
            #[allow(clippy::cast_precision_loss)]
            let h = (0.5 * game.map_tau).min(state.t_end / METER_STEPS as f64);
            #[allow(clippy::cast_precision_loss)]
            let at = |k: usize| state.t_end - (METER_STEPS - 1 - k) as f64 * h;
            let t = at(state.k);
            HELD.store(t.to_bits(), Ordering::Relaxed);
            let near = |a: f64, b: f64| (a - b).abs() <= 1e-9 * (1.0 + b.abs());
            let reached = game
                .meter_steps
                .first()
                .is_some_and(|(f, s)| s.reset && near(f.t, at(0)))
                && game.meter_steps.last().is_some_and(|(f, _)| near(f.t, t));
            state.frames += 1;
            if reached {
                state.k += 1;
                state.frames = 0;
                if state.k == METER_STEPS {
                    state.stage = 1;
                }
            } else if state.frames > 600 {
                let _ = std::fs::write(&path, fail("the meter never stepped"));
                next(&mut state, &mut game, &mut exit);
            }
        }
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
                    next(&mut state, &mut game, &mut exit);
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
                if let Ok(capture) = std::env::var("EM_CAPTURE")
                    && !capture.is_empty()
                {
                    shot.observe(bevy::render::view::screenshot::save_to_disk(named(capture)));
                }
                state.generation = game.map_generation;
                let attempt = state.attempt;
                // A meter's: the textures its last step wrote (`maps.rs`, `bind_meter`).
                let read = match (meter, game.map_average.images.as_ref()) {
                    (true, Some(m)) => {
                        [m.field[1 - m.parity].clone(), m.glow[1 - m.parity].clone()]
                    }
                    _ => [field, marks],
                };
                for (k, image) in read.into_iter().enumerate() {
                    commands.spawn(Readback::texture(image)).observe(
                        move |done: On<ReadbackComplete>, mut commands: Commands| {
                            let mut slot = MAP_DATA[k].lock().expect("not poisoned");
                            if slot.as_ref().is_none_or(|(a, _)| *a != attempt) {
                                *slot = Some((attempt, done.data.clone()));
                            }
                            commands.entity(done.entity).despawn();
                        },
                    );
                }
                state.stage = 3;
            }
        }
        3 => {
            let attempt = state.attempt;
            let taken: Vec<Option<Vec<u8>>> = MAP_DATA
                .iter()
                .map(|d| {
                    d.lock()
                        .expect("not poisoned")
                        .as_ref()
                        .filter(|(a, _)| *a == attempt)
                        .map(|(_, v)| v.clone())
                })
                .collect();
            let (Some(values), Some(written)) = (&taken[0], &taken[1]) else {
                return;
            };
            // Redrawn since (a new snapshot of the field, the stream's last frames): the
            // readbacks may hold the map before; read it again.
            if game.map_generation != state.generation {
                state.attempt += 1;
                state.tries += 1;
                state.stage = 2;
                state.frames = 0;
                if state.tries >= TRIES {
                    let _ = std::fs::write(&path, fail("the map kept changing"));
                    next(&mut state, &mut game, &mut exit);
                }
                return;
            }
            let report = match materials.get(&quad.material) {
                Some(m) => match map_reference(&game, &m.params) {
                    Ok(reference) => {
                        let (cam, at) = *camera;
                        compare_map(&level, &reference, cam, at, values, written)
                    }
                    Err(e) => fail(&e),
                },
                None => fail("no map material"),
            };
            if let Err(e) = std::fs::write(&path, &report) {
                eprintln!("map audit: cannot write {path}: {e}");
            }
            eprintln!("map audit: {report}");
            next(&mut state, &mut game, &mut exit);
        }
        _ => {}
    }
}

/// The values a pixel's comparison takes: the texture's four raw values and the glow's two
/// sums (negative, positive).
type MapValues = [f64; 6];

/// A pixel's measure: from the GPU's values and the CPU's at the pixel and its two
/// neighbours, the worst of what shows and which.
type Measure<'a> = dyn Fn(&[MapValues; 3], &[MapValues; 3]) -> (f64, &'static str) + Sync + 'a;

/// What the map audit compares a map's readback with: at a point the f64 values the
/// shader's raw ones stand for, and at a pixel the worst of what shows and which, from the
/// GPU's values and the CPU's at the pixel and its neighbours one pixel along x and along y.
struct MapReference<'a> {
    values: Box<dyn Fn(physics::DVec3) -> MapValues + Sync + 'a>,
    measure: Box<Measure<'a>>,
    view: String,
    /// Read from a meter's textures, `(φ, E_x, E_y, 0)` and the glow's `(neg, pos, 0, 0)`,
    /// which it writes at every pixel of the map; else the audit's, `(φ, B, E_x, E_y)` and
    /// `(1, neg, pos, 0)` (the 1 marks a pixel written).
    meter: bool,
}

/// The reference of the map shown: a tube level's (`tube_reference`) or a particle level's
/// (`particle_reference`), with the parameters the shader drew it with.
fn map_reference<'a>(
    game: &'a Game,
    params: &potential::PotentialParams,
) -> Result<MapReference<'a>, String> {
    let mode = game.map.unwrap_or(MapMode::Potential);
    if game.editor.level.is_tube() {
        let shown = game.tube_map_shown.as_ref().ok_or("no tube map recorded")?;
        let view = game
            .tube_preview
            .as_ref()
            .filter(|v| v.revision == shown.revision)
            .ok_or("the map's run is not the preview's")?;
        if shown.mode != mode {
            return Err(format!(
                "the map recorded is {:?}, not {mode:?}",
                shown.mode
            ));
        }
        let steps = if metered(game) {
            let s = &game.meter_steps;
            if !s.first().is_some_and(|(_, st)| st.reset)
                // The last step's picture is the one recorded with the map (the same frame).
                || !s.last().is_some_and(|(f, _)| f.t.to_bits() == shown.frame.t.to_bits())
            {
                return Err("the meter's steps were not recorded from its restart".to_string());
            }
            Some(s.as_slice())
        } else {
            None
        };
        Ok(tube_reference(&view.run, shown, steps, params))
    } else {
        let shown = game.map_shown.as_ref().ok_or("no map shown")?;
        Ok(particle_reference(shown, mode, params))
    }
}

/// A particle level's potential map (`4 U/T₀` and its turning line) or magnetic map
/// (`4 B_z / b_ref`), from the GPU's values and parameters (f32) and the CPU's in f64.
fn particle_reference<'a>(
    s: &'a potential::MapShown,
    mode: MapMode,
    p: &potential::PotentialParams,
) -> MapReference<'a> {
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
    let potential_map = mode == MapMode::Potential && (phi_w != 0.0 || mom_w != 0.0);
    let limits: Vec<[f64; 3]> = p.limits[..p.limit_count as usize]
        .iter()
        .map(|l| [f64::from(l.x), f64::from(l.y), f64::from(l.z)])
        .collect();
    let view = format!(
        "{mode:?} map t {:.4} phi_weight {:.3e} moment_weight {:.3e} limits {}",
        s.t,
        p.phi_weight,
        p.moment_weight,
        limits.len()
    );
    MapReference {
        values: Box::new(move |x| {
            let (phi, b) = s.values(x);
            [phi, b, 0.0, 0.0, 0.0, 0.0]
        }),
        measure: Box::new(move |g, c| {
            let (c32, c64) = (g.map(|v| (v[0], v[1])), c.map(|v| (v[0], v[1])));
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
            if mode == MapMode::Magnetic {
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
            worst
        }),
        view,
        meter: false,
    }
}

/// A tube level's map: the potential map's `4 U` (its units `tube_units`), the electric
/// map's `4 log₁₀(|E|/e_ref)` on its own colour scale (`Shade::Log`), a grid map's value in
/// its unit (`grid_shows`); and the particles' glow where it is drawn. The CPU's values:
/// the run's own field at the picture shown (`TubeRun::field_at`: every segment exactly,
/// every particle as the probe sums them), the grid's samples interpolated in f64, the
/// glow's Gaussians of every particle outside the metals within its cut. With the meter's
/// `steps` (its pictures and weights since its restart), their average as the meter forms it,
/// `ā ← ā + w (a − ā)`, each picture's values in f64.
#[allow(clippy::cast_possible_truncation, clippy::too_many_lines)]
fn tube_reference<'a>(
    run: &'a level::tube::TubeRun,
    s: &'a potential::TubeMapShown,
    steps: Option<&'a [(level::tube::TubeFrame, average::Step)]>,
    p: &potential::PotentialParams,
) -> MapReference<'a> {
    let glow = p.glow.z > 0.5;
    let (gx, units) = (
        f64::from(p.glow.x),
        [f64::from(p.glow.y), f64::from(p.glow.w)],
    );
    // The particles that glow (outside the metals: the map's first group), by their cells
    // (an index: a particle glows to `3/√gx` from it, the cut).
    let reach = 3.0 / gx.max(1e-30).sqrt() + 0.5 * map_cells::CELL;
    let free = |frame: &level::tube::TubeFrame| -> Vec<FreeCell> {
        if glow {
            map_cells::MapCells::new(run, frame)
                .free
                .cells
                .into_iter()
                .map(|c| (c.centre, c.particles))
                .collect()
        } else {
            Vec::new()
        }
    };
    let sums = move |free: &[FreeCell], x: physics::DVec3| {
        let mut sums = [0.0_f64; 2];
        for (centre, particles) in free {
            if (x.x - centre[0]).abs().max((x.y - centre[1]).abs()) > reach {
                continue;
            }
            for (q, l) in particles {
                let (dx, dy) = (x.x - f64::from(q[0]), x.y - f64::from(q[1]));
                let r2 = (dx * dx + dy * dy) * gx;
                if r2 < 9.0 {
                    sums[usize::from(*l >= 0.0)] += f64::from(l.abs()) * libm::exp(-r2);
                }
            }
        }
        sums
    };
    // The pictures averaged (a meter's steps), or the picture shown alone.
    // `EM_AUDIT_METER_LAST=<n>`: only the last n of the meter's pictures, the first of them
    // a restart (1: the picture shown alone), to show the comparison fails where the meter
    // does not average.
    let last = std::env::var("EM_AUDIT_METER_LAST")
        .ok()
        .and_then(|v| v.parse::<usize>().ok());
    let pictures: Vec<(Vec<FreeCell>, &level::tube::TubeFrame, average::Step)> = match steps {
        Some(st) => {
            let from = last.map_or(0, |n| st.len().saturating_sub(n.max(1)));
            st[from..]
                .iter()
                .enumerate()
                .map(|(k, (f, w))| {
                    let w = if k == 0 {
                        average::Step {
                            w: 1.0,
                            reset: true,
                        }
                    } else {
                        *w
                    };
                    (free(f), f, w)
                })
                .collect()
        }
        None => vec![(
            free(&s.frame),
            &s.frame,
            average::Step {
                w: 1.0,
                reset: true,
            },
        )],
    };
    let averaged = pictures.len();
    let values = move |x: physics::DVec3| {
        if s.grid.is_some() {
            let (v, g) = (s.values(run, x), sums(&pictures[0].0, x));
            return [v[0], v[1], v[2], v[3], g[0], g[1]];
        }
        let mut a = [0.0_f64; 6];
        for (free, frame, step) in &pictures {
            let (phi, e) = run.field_at(frame, x);
            let g = sums(free, x);
            let v = [phi, 0.0, e.x, e.y, g[0], g[1]];
            if step.reset {
                a = v;
            } else {
                for (a, v) in a.iter_mut().zip(v) {
                    *a += step.w * (v - *a);
                }
            }
        }
        a
    };
    let (w32, ua32, e_ref32, unit32) = (p.phi_weight, p.u_a, p.e_ref, p.grid.w);
    let range = s.decades;
    let measure = move |g: &[MapValues; 3], c: &[MapValues; 3]| {
        let mut worst = (0.0_f64, "");
        let mut take = |v: f64, what: &'static str| {
            if v.is_nan() || v > worst.0 {
                worst = (if v.is_nan() { f64::INFINITY } else { v }, what);
            }
        };
        match (&s.grid, s.mode) {
            (Some((_, unit, signed)), _) => {
                let value = |a: &MapValues, unit: f64| {
                    if *signed {
                        a[0] / unit
                    } else {
                        a[1].hypot(a[2]) / unit
                    }
                };
                take(
                    potential::grid_shows(
                        g.map(|a| value(&a, f64::from(unit32))),
                        c.map(|a| value(&a, *unit)),
                        *signed,
                        range,
                        potential::RASTER_SNAP,
                    ),
                    "grid",
                );
            }
            (None, MapMode::Electric) => {
                let k = |a: &MapValues, unit: f64| 4.0 * libm::log10(a[2].hypot(a[3]) / unit);
                take(
                    potential::shows_shaded(
                        g.map(|a| k(&a, f64::from(e_ref32))),
                        c.map(|a| k(&a, s.e_ref)),
                        false,
                        potential::RASTER_SNAP,
                        potential::Shade::Log { range },
                    ),
                    "electric",
                );
            }
            (None, _) => {
                // As the shader forms it, in f32.
                let k32 = g.map(|a| f64::from((w32 * a[0] as f32 - ua32) * 4.0));
                let k64 = c.map(|a| 4.0 * (s.weight * a[0] - s.u_a));
                take(
                    potential::shows_at(k32, k64, false, potential::RASTER_SNAP),
                    "potential",
                );
            }
        }
        if glow {
            take(glow_shows(g, c, units), "glow");
        }
        worst
    };
    let meter = steps.is_some();
    let view = format!(
        "{:?} map t {:.4} weight {:.4e} u_a {:.4e} e_ref {:.4e} decades {} grid {} glow {glow}{}",
        s.mode,
        s.frame.t,
        s.weight,
        s.u_a,
        s.e_ref,
        s.decades,
        s.grid.as_ref().map_or_else(
            || "none".to_string(),
            |(g, unit, signed)| format!(
                "{} × {} at t {:.4} unit {unit:.4e} signed {signed}",
                g.nx, g.ny, g.t
            )
        ),
        if meter {
            format!(" meter: {averaged} pictures")
        } else {
            String::new()
        },
    );
    MapReference {
        values: Box::new(values),
        measure: Box::new(measure),
        view,
        meter,
    }
}

/// A cell's centre and its particles (position, charge per length).
type FreeCell = ([f64; 2], Vec<([f32; 2], f32)>);

/// How far the glow's colour is from the CPU's, in units of what shows: each species' glow
/// `1 − e^{−sum·unit}` (`potential.wgsl`) mixes the map's colour towards its tint by 0.85
/// of it, so a difference shows at most 0.85 of itself in a channel; the two species' summed,
/// in quarters of an 8-bit step, the reference the nearest within the rasterizer's offset.
fn glow_shows(g: &[MapValues; 3], c: &[MapValues; 3], units: [f64; 2]) -> f64 {
    let mut sum = 0.0;
    for (k, unit) in [(4, units[0]), (5, units[1])] {
        let glow = |a: &MapValues| 1.0 - libm::exp(-a[k] * unit);
        let (g3, c3) = (g.map(|a| glow(&a)), c.map(|a| glow(&a)));
        let fw = (c3[1] - c3[0]).abs() + (c3[2] - c3[0]).abs();
        let allow = potential::RASTER_SNAP * fw;
        let near = g3[0].clamp(c3[0] - allow, c3[0] + allow);
        sum += (g3[0] - near).abs();
    }
    sum * 0.85 * 1020.0
}

/// The map audit's comparison and its report (JSON): at every pixel the probe pass found
/// uncovered and the shader wrote, `reference`'s measure of the GPU's raw values against
/// the CPU's f64 ones, the neighbours one pixel to the right and down giving the
/// pixel-to-pixel change.
#[allow(
    clippy::cast_possible_truncation,
    clippy::cast_sign_loss,
    clippy::cast_precision_loss,
    clippy::too_many_lines
)]
fn compare_map(
    level: &str,
    reference: &MapReference,
    cam: &Camera,
    at: &GlobalTransform,
    values: &[u8],
    written: &[u8],
) -> String {
    let take = |k: usize| SHOTS[k].lock().expect("not poisoned").take();
    let fail = |e: &str| format!("{{\"level\": {level:?}, \"kind\": \"map\", \"error\": {e:?}}}\n");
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
    let world_from_clip = at.to_matrix().as_dmat4() * cam.clip_from_view().as_dmat4().inverse();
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
    // The shader marks each pixel it wrote with 1 (the textures start undefined).
    let marked = |i: u32, j: u32| reference.meter || texel(written, i, j)[0] > 0.5;
    let shown_px =
        |i: u32, j: u32| i < w && j < h && probe.get_pixel(i, j).0[..3] == PROBE && marked(i, j);
    let index = |i: u32, j: u32| j as usize * w as usize + i as usize;
    // Every pixel the map shows (the probe's colour) and the shader wrote, with its
    // neighbours: the CPU's f64 values there.
    let wanted: Vec<(u32, u32)> = (0..h)
        .flat_map(|j| (0..w).map(move |i| (i, j)))
        .filter(|&(i, j)| {
            shown_px(i, j) || (i > 0 && shown_px(i - 1, j)) || (j > 0 && shown_px(i, j - 1))
        })
        .collect();
    // `EM_AUDIT_SCALE=<factor>`: the CPU's values scaled by it, to show the comparison
    // fails where it should (DEC-58's history: 1 + 1e-2 flags most of a map).
    let scale = std::env::var("EM_AUDIT_SCALE")
        .ok()
        .and_then(|v| v.parse::<f64>().ok())
        .unwrap_or(1.0);
    let cpu: std::collections::HashMap<usize, MapValues> = wanted
        .par_iter()
        .map(|&(i, j)| {
            let v = (reference.values)(world64(i, j));
            (index(i, j), v.map(|x| x * scale))
        })
        .collect();
    let gpu = |i: u32, j: u32| -> MapValues {
        let (v, m) = (texel(values, i, j), texel(written, i, j));
        if reference.meter {
            [v[0], 0.0, v[1], v[2], m[0], m[1]].map(f64::from)
        } else {
            [v[0], v[1], v[2], v[3], m[1], m[2]].map(f64::from)
        }
    };
    // Per pixel the worst of the measures, and which.
    let checked: Vec<(u32, u32, f64, &str)> = (0..h)
        .flat_map(|j| (0..w).map(move |i| (i, j)))
        .filter(|&(i, j)| shown_px(i, j))
        .collect::<Vec<_>>()
        .par_iter()
        .filter_map(|&(i, j)| {
            let at = [(i, j), (i + 1, j), (i, j + 1)];
            let mut c64 = [[0.0; 6]; 3];
            let mut c32 = [[0.0; 6]; 3];
            for (n, &(a, b)) in at.iter().enumerate() {
                if a >= w || b >= h || !marked(a, b) {
                    return None;
                }
                c64[n] = *cpu.get(&index(a, b))?;
                c32[n] = gpu(a, b);
            }
            let (v, what) = (reference.measure)(&c32, &c64);
            Some((i, j, v, what))
        })
        .collect();
    let seconds = started.elapsed().as_secs_f64();
    let over = checked.iter().filter(|c| c.2 >= 1.0).count();
    let worst = checked.iter().max_by(|a, b| a.2.total_cmp(&b.2));
    // As a JSON number (`null` for one not finite).
    let num = |x: f64| {
        if x.is_finite() {
            format!("{x:e}")
        } else {
            "null".to_string()
        }
    };
    let worst_json = worst.map_or_else(
        || "null".to_string(),
        |&(i, j, v, what)| {
            let at = world64(i, j);
            // The values there and at the two neighbours: the GPU's, the CPU's.
            let near = [(i, j), (i + 1, j), (i, j + 1)];
            let json = |v: Vec<Option<MapValues>>| {
                let items: Vec<String> = v
                    .into_iter()
                    .map(|p| {
                        p.map_or_else(
                            || "null".to_string(),
                            |a| format!("[{}]", a.map(num).join(", ")),
                        )
                    })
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
    format!(
        "{{\"level\": {level:?}, \"kind\": \"map\", \"view\": {:?}, \"window\": [{w}, {h}], \"checked\": {}, \"over\": {over}, \"worst\": {:.3}, \"worst_pixel\": {worst_json}, \"shows_quantiles\": {{\"50\": {:.3}, \"90\": {:.3}, \"99\": {:.3}, \"max\": {:.3}}}, \"cpu_seconds\": {seconds:.2}}}\n",
        reference.view,
        checked.len(),
        worst.map_or(0.0, |c| c.2),
        quantile(0.5),
        quantile(0.9),
        quantile(0.99),
        quantile(1.0),
    )
}
