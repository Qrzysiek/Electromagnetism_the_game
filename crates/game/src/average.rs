//! A meter's time average of a tube level's maps, the player's option (the owner: the
//! fields are volatile, a real instrument integrates). A first-order low-pass, as an RC
//! meter or a power meter's detector: `x̄ ← x̄ + (x − x̄)(1 − e^{−Δt/τ})` over the run's
//! time, one step per picture drawn. The potential and electric maps and the glow average
//! per pixel on the GPU (`potential.wgsl`: each pixel blends the instant it computes into
//! its average, kept in f32 storage textures swapped at each step, DEC-57), exactly the
//! shown map's own values for any sources; the field arrows average their own field here;
//! the electromagnetic maps average B_z and the Poynting vector S per sample (the mean S is
//! what a power meter reads); the electrodes' potentials (the potential map's zero) and the
//! carriers' own field per value. Until 2026-11-30 the potential and electric maps averaged
//! their sources instead, the particles merged on quarter-cell bins at their centroids:
//! the bins' quadrupoles lost, up to 178 times what shows a cell outside a metal against the
//! run's potential averaged alike (Eddy currents) and 975 inside metals.

use bevy::asset::RenderAssetUsages;
use bevy::math::DVec2;
use bevy::prelude::*;
use bevy::render::render_resource::{Extent3d, TextureDimension, TextureFormat, TextureUsages};
use level::tube::TubeFrame;

use crate::em::EmSnapshot;
use crate::potential::MapMode;

/// One step of the average: its weight `1 − e^{−Δt/τ}`, or a restart (the average begins
/// anew from the instant: a new run, map or time going back, the view moved).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Step {
    pub w: f64,
    pub reset: bool,
}

/// The GPU's averages (`potential.wgsl`): the potential and field `(φ, E_x, E_y, 0)` and
/// the glow `(neg, pos, 0, 0)` per pixel of the window, two textures each, the step reading
/// `[parity]` and writing `[1 − parity]`.
pub struct MeterImages {
    pub field: [Handle<Image>; 2],
    pub glow: [Handle<Image>; 2],
    pub size: UVec2,
    pub parity: usize,
}

/// An f32 RGBA image the map's shader reads at a pixel and writes as a storage texture.
#[must_use]
pub fn meter_image(size: UVec2) -> Image {
    let mut image = Image::new_uninit(
        Extent3d {
            width: size.x.max(1),
            height: size.y.max(1),
            depth_or_array_layers: 1,
        },
        TextureDimension::D2,
        TextureFormat::Rgba32Float,
        RenderAssetUsages::RENDER_WORLD,
    );
    // COPY_SRC: the map audit reads its raw values back (`audit.rs`).
    image.texture_descriptor.usage = TextureUsages::TEXTURE_BINDING
        | TextureUsages::STORAGE_BINDING
        | TextureUsages::COPY_DST
        | TextureUsages::COPY_SRC;
    image
}

#[derive(Default)]
pub struct MapAverage {
    revision: Option<u64>,
    mode: Option<MapMode>,
    t: f64,
    potentials: Vec<f64>,
    /// The carriers' own field (`TubeFrame::self_b`).
    self_b: Vec<f64>,
    /// The field arrows' average (`tube_views::tube_field`).
    arrows: Vec<DVec2>,
    em_revision: Option<u64>,
    em_t: f64,
    em: Vec<[f64; 3]>,
    /// The GPU's averages, once the meter is used.
    pub images: Option<MeterImages>,
    /// The view the GPU's averages were taken in (the window's size, the camera's place and
    /// scale): their pixels are the screen's.
    pub view: u64,
}

impl MapAverage {
    /// The step to `frame` (run `revision`, map `mode`) with time constant `tau`, and the
    /// frame with the electrodes' potentials and the carriers' own field averaged.
    pub fn frame(
        &mut self,
        revision: u64,
        mode: Option<MapMode>,
        frame: &TubeFrame,
        tau: f64,
    ) -> (TubeFrame, Step) {
        let potentials: Vec<f64> = frame.potentials.iter().map(|v| f64::from(*v)).collect();
        let self_b: Vec<f64> = frame.self_b.iter().map(|b| f64::from(*b)).collect();
        let restart = self.revision != Some(revision)
            || self.mode != mode
            || frame.t < self.t
            || self.potentials.len() != potentials.len()
            || self.self_b.len() != self_b.len();
        let step = if restart {
            self.revision = Some(revision);
            self.mode = mode;
            self.potentials = potentials;
            self.self_b = self_b;
            Step {
                w: 1.0,
                reset: true,
            }
        } else {
            let w = if frame.t > self.t {
                1.0 - libm_exp(-(frame.t - self.t) / tau.max(1e-9))
            } else {
                0.0
            };
            for (a, n) in self.potentials.iter_mut().zip(&potentials) {
                *a += w * (n - *a);
            }
            for (a, n) in self.self_b.iter_mut().zip(&self_b) {
                *a += w * (n - *a);
            }
            Step { w, reset: false }
        };
        self.t = frame.t;
        #[allow(clippy::cast_possible_truncation)]
        let out = TubeFrame {
            potentials: self.potentials.iter().map(|v| *v as f32).collect(),
            self_b: self.self_b.iter().map(|b| *b as f32).collect(),
            ..frame.clone()
        };
        (out, step)
    }

    /// The field arrows averaged over the same steps (each the field at its point, `now`).
    pub fn arrows(&mut self, now: &mut [(Vec2, Vec2)], step: Step) {
        if step.reset || self.arrows.len() != now.len() {
            self.arrows = now.iter().map(|(_, e)| e.as_dvec2()).collect();
        } else {
            for (a, (_, e)) in self.arrows.iter_mut().zip(now.iter()) {
                *a += (e.as_dvec2() - *a) * step.w;
            }
        }
        for (a, (_, e)) in self.arrows.iter().zip(now.iter_mut()) {
            *e = a.as_vec2();
        }
    }

    /// The electromagnetic field's snapshot averaged with time constant `tau`.
    #[allow(clippy::cast_possible_truncation)]
    pub fn snapshot(&mut self, snap: &EmSnapshot, tau: f64) -> EmSnapshot {
        let restart = self.em_revision != Some(snap.revision)
            || snap.t < self.em_t
            || self.em.len() != snap.samples.len();
        if restart {
            self.em_revision = Some(snap.revision);
            self.em = snap
                .samples
                .iter()
                .map(|s| [f64::from(s[0]), f64::from(s[1]), f64::from(s[2])])
                .collect();
            self.em_t = snap.t;
        } else if snap.t > self.em_t {
            let w = 1.0 - libm_exp(-(snap.t - self.em_t) / tau.max(1e-9));
            for (a, s) in self.em.iter_mut().zip(&snap.samples) {
                for (v, n) in a.iter_mut().zip(s) {
                    *v += w * (f64::from(*n) - *v);
                }
            }
            self.em_t = snap.t;
        }
        EmSnapshot {
            samples: self
                .em
                .iter()
                .map(|a| [a[0] as f32, a[1] as f32, a[2] as f32])
                .collect(),
            ..snap.clone()
        }
    }
}

/// `e^x` for the display (the game's own arithmetic; not the authoritative path).
fn libm_exp(x: f64) -> f64 {
    x.exp()
}

#[cfg(test)]
mod tests {
    use super::*;

    fn frame(t: f64, v: f32) -> TubeFrame {
        TubeFrame {
            t,
            potentials: vec![v],
            ..TubeFrame::default()
        }
    }

    /// The steps: a restart on a new run, a new map or time going back; between, the weight
    /// `1 − e^{−Δt/τ}` (none for a picture at the same time), the potentials averaged by it.
    #[test]
    fn steps_follow_the_recursion() {
        let mut m = MapAverage::default();
        let mode = Some(MapMode::Potential);
        let (_, s) = m.frame(1, mode, &frame(0.0, 2.0), 0.5);
        assert!(s.reset);
        let (f, s) = m.frame(1, mode, &frame(0.25, 4.0), 0.5);
        let w = 1.0 - libm_exp(-0.5);
        assert!(!s.reset && (s.w - w).abs() < 1e-15);
        assert!((f64::from(f.potentials[0]) - (2.0 + 2.0 * w)).abs() < 1e-6);
        let (_, s) = m.frame(1, mode, &frame(0.25, 4.0), 0.5);
        assert_eq!(
            s,
            Step {
                w: 0.0,
                reset: false
            }
        );
        assert!(m.frame(1, mode, &frame(0.1, 4.0), 0.5).1.reset);
        assert!(m.frame(2, mode, &frame(0.2, 4.0), 0.5).1.reset);
        assert!(
            m.frame(2, Some(MapMode::Electric), &frame(0.3, 4.0), 0.5)
                .1
                .reset
        );
    }

    /// The arrows' average: copied at a restart, then blended by each step's weight.
    #[test]
    fn arrows_average_by_the_steps() {
        let mut m = MapAverage::default();
        let mut a = vec![(Vec2::ZERO, Vec2::new(1.0, 0.0))];
        m.arrows(
            &mut a,
            Step {
                w: 1.0,
                reset: true,
            },
        );
        let mut b = vec![(Vec2::ZERO, Vec2::new(0.0, 1.0))];
        m.arrows(
            &mut b,
            Step {
                w: 0.25,
                reset: false,
            },
        );
        assert!((b[0].1 - Vec2::new(0.75, 0.25)).length() < 1e-6);
    }
}
