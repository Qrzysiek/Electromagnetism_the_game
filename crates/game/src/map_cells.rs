//! The tube maps' charges by cells (DEC-57): a frame's particles and its metals' background
//! (their ions' uniform charge) in cells of side `CELL`, each cell's multipoles about its
//! centre kept beside its charges. At a point beyond `NEAR` cells from a cell's centre (along
//! either axis) the cell acts by its multipoles to order `ORDER`; nearer, by its charges one
//! by one. Every particle counts, as in the run's own field (`TubeRun::field_at`, which the
//! probe shows), and a point costs the cells plus the charges near it: the shader sums them
//! so (`potential.wgsl`: `tube_potential`, `tube_field`, the glow), the field arrows and the
//! electric map's scale here, in f64 (`e_at`).
//!
//! With `z = x + iy`, a line charge λ at `z′` has the potential `−λ ln|z − z′|²`; beyond a
//! cell of centre `c` its charges' sum is `−Q ln|d|² + 2 Re Σ_k (a_k / k) d^{−k}`, with
//! `d = z − c` and the moments `a_k = Σ λ (z′ − c)^k` (a background rectangle's
//! `σ ∫∫ (z′ − c)^k dA`, in closed form), and the field `E_x − i E_y = 2Q/d + 2 Σ_k a_k
//! d^{−k−1}`. A cell's charges lie within `CELL/√2` of its centre, so beyond `NEAR` cells
//! the terms fall at least as `(1/(2√2))^k`. Until 2026-11-30 the map merged the particles
//! above 1500 into one charge per bin (a quarter cell, doubled until under 1500) at the
//! bin's centroid: the bins' quadrupoles lost, it stood up to 739 times what shows off the
//! probe's field a cell outside a metal (Self-inductance; test `tube_maps_agree_with_the_run`).

use std::collections::BTreeMap;

use level::tube::{TubeFrame, TubeRun};
use physics::DVec3;

/// The cells' side (board cells).
pub const CELL: f64 = 1.0;

/// The applied fields' strengths on a frame's map, each a fixed shape times one number: the
/// board's uniform field's waveform value (`UniformWave`: `E = f ê`, its potential
/// `−f ê·(x − origin)`) and an AC solenoid's half rate (`SolenoidWave::induced`: half of
/// `dB/dt`). At the frame's time, or averaged with it (the meter, `average.rs`: both enter
/// the map linearly, so their average is the average map's; until 2026-11-30 the meter took
/// them at the time shown, the applied field's instant over the average of the rest, up to
/// 8700 times what shows on Plasma resonance).
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Applied {
    pub uniform: f64,
    pub half_slope: f64,
}

impl Applied {
    /// Their strengths at time `t`.
    #[must_use]
    pub fn at(run: &TubeRun, t: f64) -> Self {
        Self {
            uniform: run.e_wave.as_ref().map_or(0.0, |w| w.waveform.value(t)),
            half_slope: run
                .b_wave
                .as_ref()
                .map_or(0.0, |w| 0.5 * w.waveform.slope(t)),
        }
    }

    /// Their field at `x` (as `UniformWave::field` and `SolenoidWave::induced`).
    #[must_use]
    pub fn field(&self, run: &TubeRun, x: DVec3) -> DVec3 {
        let mut e = DVec3::ZERO;
        if let Some(w) = &run.b_wave {
            let half = self.half_slope;
            e += DVec3::new(half * (x.y - w.axis.y), -half * (x.x - w.axis.x), 0.0);
        }
        if let Some(w) = &run.e_wave {
            e += w.direction * self.uniform;
        }
        e
    }
}
/// A cell acts by its multipoles at a point farther than this from its centre along either
/// axis (in cells): its charges are then at least `NEAR − 1/2` cells away, beyond the rods'
/// radius (`PREVIEW_SEGMENT`) and the glow's reach (`potential::GLOW_WIDTH`).
pub const NEAR: f64 = 2.0;
/// The multipoles' order. Measured on every tube level's frame at t = 1 (DEC-57), the
/// potential map off every particle's at most 0.006 of what shows to order 8 beyond 2 cells
/// (0.2 to order 6, 7 to order 4, 300 to order 2: a cell's carriers and its background
/// cancel in its charge, not in its moments).
pub const ORDER: usize = 8;

/// One cell's charges.
#[derive(Clone, Debug)]
pub struct Cell {
    pub centre: [f64; 2],
    /// Its net charge per length: its particles' and its background's.
    pub charge: f64,
    /// Its moments `a_k` about its centre, k = 1 to `ORDER`, as (re, im).
    pub moments: [[f64; 2]; ORDER],
    /// Its particles, position and charge per length, as the frame stores them.
    pub particles: Vec<([f32; 2], f32)>,
    /// Its background: rectangles (lower and upper corners) and their charge per area.
    pub rects: Vec<([f64; 2], [f64; 2], f64)>,
}

/// A group of cells: the shader sums each group's cells against the group's centre.
#[derive(Clone, Debug, Default)]
pub struct Group {
    pub cells: Vec<Cell>,
    /// Its net charge.
    pub charge: f64,
    /// The centre of its cells' bounding box.
    pub centre: [f64; 2],
}

/// A frame's charges by cells.
#[derive(Clone, Debug, Default)]
pub struct MapCells {
    /// The particles outside the metals (they glow).
    pub free: Group,
    /// The metals' carriers and backgrounds.
    pub metal: Group,
}

fn mul(a: [f64; 2], b: [f64; 2]) -> [f64; 2] {
    [a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0]]
}

/// `w^n`.
fn power(w: [f64; 2], n: usize) -> [f64; 2] {
    let mut out = [1.0, 0.0];
    for _ in 0..n {
        out = mul(out, w);
    }
    out
}

/// `∫∫ (z − c)^k dA` over the rectangle `lo`..`hi`, `c` = (0, 0) after the shift: the corner
/// sum of `w^{k+2} / ((k + 1)(k + 2) i)` (its mixed derivative is `w^k`).
#[allow(clippy::cast_precision_loss)]
fn rect_moment(lo: [f64; 2], hi: [f64; 2], k: usize) -> [f64; 2] {
    let mut sum = [0.0, 0.0];
    for (w, sign) in [
        ([hi[0], hi[1]], 1.0),
        ([lo[0], hi[1]], -1.0),
        ([hi[0], lo[1]], -1.0),
        ([lo[0], lo[1]], 1.0),
    ] {
        let p = power(w, k + 2);
        sum[0] += sign * p[0];
        sum[1] += sign * p[1];
    }
    let d = ((k + 1) * (k + 2)) as f64;
    // sum / i = (sum.im, −sum.re).
    [sum[1] / d, -sum[0] / d]
}

impl Cell {
    #[allow(clippy::cast_precision_loss)]
    fn new(key: (i64, i64)) -> Self {
        Self {
            centre: [(key.0 as f64 + 0.5) * CELL, (key.1 as f64 + 0.5) * CELL],
            charge: 0.0,
            moments: [[0.0; 2]; ORDER],
            particles: Vec::new(),
            rects: Vec::new(),
        }
    }

    /// Its charge and moments from its particles and rectangles.
    fn sum(&mut self) {
        let c = self.centre;
        let (mut q, mut a) = (0.0, [[0.0; 2]; ORDER]);
        for (x, l) in &self.particles {
            let (l, z) = (
                f64::from(*l),
                [f64::from(x[0]) - c[0], f64::from(x[1]) - c[1]],
            );
            q += l;
            let mut zk = z;
            for ak in &mut a {
                ak[0] += l * zk[0];
                ak[1] += l * zk[1];
                zk = mul(zk, z);
            }
        }
        for (lo, hi, sigma) in &self.rects {
            let (lo, hi) = ([lo[0] - c[0], lo[1] - c[1]], [hi[0] - c[0], hi[1] - c[1]]);
            q += sigma * (hi[0] - lo[0]) * (hi[1] - lo[1]);
            for (k, ak) in a.iter_mut().enumerate() {
                let m = rect_moment(lo, hi, k + 1);
                ak[0] += sigma * m[0];
                ak[1] += sigma * m[1];
            }
        }
        self.charge = q;
        self.moments = a;
    }

    /// Whether a point at `x` takes the cell's multipoles.
    #[must_use]
    pub fn far(&self, x: [f64; 2]) -> bool {
        (x[0] - self.centre[0])
            .abs()
            .max((x[1] - self.centre[1]).abs())
            > NEAR * CELL
    }

    /// Its potential and field at `x` by its multipoles.
    #[allow(clippy::cast_precision_loss)]
    fn multipoles(&self, x: [f64; 2]) -> (f64, [f64; 2]) {
        let d = [x[0] - self.centre[0], x[1] - self.centre[1]];
        let r2 = d[0] * d[0] + d[1] * d[1];
        let inv = [d[0] / r2, -d[1] / r2];
        let mut phi = -self.charge * libm::log(r2);
        // E_x − i E_y.
        let mut e = [2.0 * self.charge * inv[0], 2.0 * self.charge * inv[1]];
        let mut dk = inv;
        for (k, a) in self.moments.iter().enumerate() {
            let t = mul(*a, dk);
            phi += 2.0 * t[0] / (k + 1) as f64;
            let t = mul(t, inv);
            e[0] += 2.0 * t[0];
            e[1] += 2.0 * t[1];
            dk = mul(dk, inv);
        }
        (phi, [e[0], -e[1]])
    }

    /// Its potential and field at `x` charge by charge: the particles as uniformly charged
    /// rods of radius `PREVIEW_SEGMENT` (as `TubeRun::field_at`), the background exactly.
    fn direct(&self, x: [f64; 2]) -> (f64, [f64; 2]) {
        let h2 = level::tube::PREVIEW_SEGMENT * level::tube::PREVIEW_SEGMENT;
        let (mut phi, mut e) = (0.0, [0.0; 2]);
        for (p, l) in &self.particles {
            let (dx, dy) = (x[0] - f64::from(p[0]), x[1] - f64::from(p[1]));
            let (r2, l) = (dx * dx + dy * dy, f64::from(*l));
            let w = if r2 >= h2 {
                phi -= l * libm::log(r2);
                2.0 * l / r2
            } else {
                phi -= l * (libm::log(h2) - 1.0 + r2 / h2);
                2.0 * l / h2
            };
            e[0] += w * dx;
            e[1] += w * dy;
        }
        let at = DVec3::new(x[0], x[1], 0.0);
        for (lo, hi, sigma) in &self.rects {
            let (f, g) = physics::zinv::rect_integrals(
                DVec3::new(lo[0], lo[1], 0.0),
                DVec3::new(hi[0], hi[1], 0.0),
                at,
            );
            phi += sigma * f;
            e[0] += sigma * g.x;
            e[1] += sigma * g.y;
        }
        (phi, e)
    }
}

impl Group {
    #[allow(clippy::cast_precision_loss)]
    fn new(cells: BTreeMap<(i64, i64), Cell>) -> Self {
        let mut cells: Vec<Cell> = cells.into_values().collect();
        let (mut lo, mut hi) = ([f64::INFINITY; 2], [f64::NEG_INFINITY; 2]);
        let mut charge = 0.0;
        for c in &mut cells {
            c.sum();
            charge += c.charge;
            for a in 0..2 {
                lo[a] = lo[a].min(c.centre[a]);
                hi[a] = hi[a].max(c.centre[a]);
            }
        }
        let centre = if cells.is_empty() {
            [0.0; 2]
        } else {
            [0.5 * (lo[0] + hi[0]), 0.5 * (lo[1] + hi[1])]
        };
        Self {
            cells,
            charge,
            centre,
        }
    }
}

impl MapCells {
    /// The charges of `frame` (its particles) and of `run`'s metals (their backgrounds).
    #[allow(clippy::cast_possible_truncation)]
    #[must_use]
    pub fn new(run: &TubeRun, frame: &TubeFrame) -> Self {
        let key = |x: f64, y: f64| ((x / CELL).floor() as i64, (y / CELL).floor() as i64);
        let (mut free, mut metal) = (BTreeMap::new(), BTreeMap::new());
        for (x, q) in frame.x.iter().zip(&frame.q) {
            let p = [f64::from(x[0]), f64::from(x[1])];
            let k = key(p[0], p[1]);
            let cells = if run.metals.iter().any(|m| m.holds(p)) {
                &mut metal
            } else {
                &mut free
            };
            cells
                .entry(k)
                .or_insert_with(|| Cell::new(k))
                .particles
                .push((*x, *q));
        }
        for m in &run.metals {
            for (lo, hi) in m.pieces() {
                let (i0, i1) = ((lo.x / CELL).floor() as i64, (hi.x / CELL).ceil() as i64);
                let (j0, j1) = ((lo.y / CELL).floor() as i64, (hi.y / CELL).ceil() as i64);
                for j in j0..j1 {
                    for i in i0..i1 {
                        #[allow(clippy::cast_precision_loss)]
                        let (x0, y0) = (i as f64 * CELL, j as f64 * CELL);
                        let (ax, bx) = (x0.max(lo.x), (x0 + CELL).min(hi.x));
                        let (ay, by) = (y0.max(lo.y), (y0 + CELL).min(hi.y));
                        if bx > ax && by > ay {
                            metal
                                .entry((i, j))
                                .or_insert_with(|| Cell::new((i, j)))
                                .rects
                                .push(([ax, ay], [bx, by], m.background));
                        }
                    }
                }
            }
        }
        Self {
            free: Group::new(free),
            metal: Group::new(metal),
        }
    }

    /// The cells' potential and field at `x`, in f64.
    #[must_use]
    pub fn field(&self, x: [f64; 2]) -> (f64, [f64; 2]) {
        let (mut phi, mut e) = (0.0, [0.0; 2]);
        for c in self.free.cells.iter().chain(&self.metal.cells) {
            let (f, g) = if c.far(x) {
                c.multipoles(x)
            } else {
                c.direct(x)
            };
            phi += f;
            e[0] += g[0];
            e[1] += g[1];
        }
        (phi, e)
    }

    /// The centres of every cell, for the sources' bounding box.
    pub fn centres(&self) -> impl Iterator<Item = [f64; 2]> + '_ {
        self.free
            .cells
            .iter()
            .chain(&self.metal.cells)
            .map(|c| c.centre)
    }

    /// Pushes the cells for the shader (`tube_potential`, `tube_field`, the glow), the free
    /// group first; the number of items of each group. A group: a header (its centre and
    /// net charge, w = −1e30), then its cells; a cell: a header (its centre and net charge,
    /// w = −(1 + n), n the number of its charges' items below), its moments in four items
    /// `(a₁, a₂)`, `(a₃, a₄)`, `(a₅, a₆)`, `(a₇, a₈)`, then its particles `(x, y, λ, ε²)`
    /// and its background's rectangles, two items each, `(lo, σ, 0)` and `(hi, 0, 0)`. The
    /// headers carry the charges in f64, rounded once.
    pub fn push_items(&self, items: &mut Vec<[f32; 4]>, eps2: f64) -> (usize, usize) {
        let free = push_group(items, &self.free, eps2);
        let metal = push_group(items, &self.metal, eps2);
        (free, metal)
    }
}

/// The items of a cell's header and moments (`MapCells::push_items`).
#[cfg(test)]
pub const CELL_HEADER: usize = 1 + ORDER / 2;

#[allow(clippy::cast_possible_truncation, clippy::cast_precision_loss)]
fn push_group(items: &mut Vec<[f32; 4]>, group: &Group, eps2: f64) -> usize {
    if group.cells.is_empty() {
        return 0;
    }
    let before = items.len();
    let v4 = |a: f64, b: f64, c: f64, d: f64| [a as f32, b as f32, c as f32, d as f32];
    items.push(v4(group.centre[0], group.centre[1], group.charge, -1e30));
    for c in &group.cells {
        let n = c.particles.len() + 2 * c.rects.len();
        items.push(v4(c.centre[0], c.centre[1], c.charge, -1.0 - n as f64));
        for pair in c.moments.chunks(2) {
            items.push(v4(pair[0][0], pair[0][1], pair[1][0], pair[1][1]));
        }
        for (x, l) in &c.particles {
            items.push([x[0], x[1], *l, eps2 as f32]);
        }
        for (lo, hi, sigma) in &c.rects {
            items.push(v4(lo[0], lo[1], *sigma, 0.0));
            items.push(v4(hi[0], hi[1], 0.0, 0.0));
        }
    }
    items.len() - before
}

/// The field the arrows and the electric map's scale show at `x`: as `TubeRun::e_at` (the
/// segments by their fast form), its charges from `cells`, the applied fields' strengths
/// `applied`.
#[must_use]
pub fn e_at(
    run: &TubeRun,
    frame: &TubeFrame,
    cells: &MapCells,
    applied: Applied,
    x: DVec3,
) -> DVec3 {
    let mut e = DVec3::ZERO;
    for ((a, b), s) in run.segments.iter().zip(&frame.sigma) {
        e += physics::zinv::segment_field_fast(*a, *b, x) * f64::from(*s);
    }
    let (_, g) = cells.field([x.x, x.y]);
    e += DVec3::new(g[0], g[1], 0.0);
    e + applied.field(run, x)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A few hundred charges spread over cells, some cells with a background rectangle
    /// (part of a cell, as at a metal's edge), deterministic.
    fn sample() -> Vec<Cell> {
        let mut seed = 12_345_u64;
        let mut next = || {
            seed = seed
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1_442_695_040_888_963_407);
            #[allow(clippy::cast_precision_loss)]
            let u = (seed >> 11) as f64 / (1_u64 << 53) as f64;
            u
        };
        let mut cells = Vec::new();
        for (k, key) in [(0, 0), (1, 0), (3, 2), (-2, 1)].into_iter().enumerate() {
            let mut c = Cell::new(key);
            // On a grid of 2^-12 cells: exact in f32 after a shift by whole cells.
            let snap = |u: f64| libm::round(u * 4096.0) / 4096.0;
            for _ in 0..40 {
                #[allow(clippy::cast_possible_truncation)]
                let x = [
                    snap(c.centre[0] + (next() - 0.5) * CELL) as f32,
                    snap(c.centre[1] + (next() - 0.5) * CELL) as f32,
                ];
                #[allow(clippy::cast_possible_truncation)]
                c.particles.push((x, (-0.1 - 0.05 * next()) as f32));
            }
            if k % 2 == 0 {
                let lo = [c.centre[0] - 0.5 * CELL, c.centre[1] - 0.2 * CELL];
                let hi = [c.centre[0] + 0.3 * CELL, c.centre[1] + 0.5 * CELL];
                c.rects.push((lo, hi, 3.5));
            }
            c.sum();
            cells.push(c);
        }
        cells
    }

    /// The multipoles against the cells' direct sums (the independent result): at `NEAR`
    /// cells, within the series' tail for charges anywhere in the cell (`|a_k| ≤ Σ|λ| x^k`
    /// with `x = (CELL/√2)/d`): the potential's `Σ_{k>8} 2x^k/k ≤ 3e-5`, the field's
    /// `Σ_{k>8} 2x^k/d ≤ 1.2e-4` of `Σ|λ|`; and the error falling with the distance as
    /// `d^{−(ORDER+1)}` (from 3 to 6 cells, by more than 2^7 of the 2^9).
    #[test]
    fn multipoles_agree_with_the_direct_sums() {
        let mut edge = (0.0_f64, 0.0_f64);
        for c in sample() {
            let scale: f64 = c
                .particles
                .iter()
                .map(|(_, l)| f64::from(l.abs()))
                .sum::<f64>()
                + c.rects
                    .iter()
                    .map(|(lo, hi, s)| s.abs() * (hi[0] - lo[0]) * (hi[1] - lo[1]))
                    .sum::<f64>();
            let off_at = |r: f64| {
                let (mut phi, mut field) = (0.0_f64, 0.0_f64);
                for k in 0..32 {
                    let t = f64::from(k) * std::f64::consts::TAU / 32.0;
                    let x = [
                        c.centre[0] + r * libm::cos(t),
                        c.centre[1] + r * libm::sin(t),
                    ];
                    let (f0, g0) = c.direct(x);
                    let (f1, g1) = c.multipoles(x);
                    phi = phi.max((f1 - f0).abs() / scale);
                    field = field.max((g1[0] - g0[0]).hypot(g1[1] - g0[1]) / scale);
                }
                (phi, field)
            };
            let (near, mid, far) = (off_at(NEAR * CELL), off_at(3.0), off_at(6.0));
            assert!(
                near.0 < 3e-5,
                "the potential at the far zone's edge {:.2e}",
                near.0
            );
            assert!(
                near.1 < 1.2e-4,
                "the field at the far zone's edge {:.2e}",
                near.1
            );
            for (m, f) in [(mid.0, far.0), (mid.1, far.1)] {
                assert!(m > 2.0_f64.powi(7) * f, "3 cells {m:.2e}, 6 cells {f:.2e}");
            }
            edge = (edge.0.max(near.0), edge.1.max(near.1));
        }
        println!(
            "at the far zone's edge: the potential {:.1e}, the field {:.1e}",
            edge.0, edge.1
        );
        crate::potential::tests::measured("map_cells.edge_potential", edge.0, 2);
        crate::potential::tests::measured("map_cells.edge_field", edge.1, 2);
    }

    /// A rectangle's moments against a fine midpoint sum over it.
    #[test]
    fn rect_moments_agree_with_a_sum() {
        let (lo, hi) = ([-0.5, -0.2], [0.3, 0.5]);
        let n = 400;
        for k in 1..=ORDER {
            let mut sum = [0.0, 0.0];
            for i in 0..n {
                for j in 0..n {
                    let w = [
                        lo[0] + (hi[0] - lo[0]) * (f64::from(i) + 0.5) / f64::from(n),
                        lo[1] + (hi[1] - lo[1]) * (f64::from(j) + 0.5) / f64::from(n),
                    ];
                    let p = power(w, k);
                    sum[0] += p[0];
                    sum[1] += p[1];
                }
            }
            let da = (hi[0] - lo[0]) * (hi[1] - lo[1]) / f64::from(n * n);
            let m = rect_moment(lo, hi, k);
            let off = (m[0] - sum[0] * da).hypot(m[1] - sum[1] * da);
            assert!(
                off < 1e-6,
                "k = {k}: {m:?} against {:?}",
                [sum[0] * da, sum[1] * da]
            );
        }
    }

    /// The scheme's symmetries, against the exact transformed result: charge conjugation
    /// (every charge negated: the potential and field negated, bit for bit), translation by
    /// whole cells (the same values to rounding), and the mirror x → −x about a cell
    /// boundary (the potential even, E_x odd, to rounding), the cells' near and far zones
    /// mapping onto each other.
    #[test]
    fn cells_keep_the_symmetries() {
        let cells = sample();
        let eval = |cells: &[Cell], x: [f64; 2]| {
            let (mut phi, mut e) = (0.0, [0.0; 2]);
            for c in cells {
                let (f, g) = if c.far(x) {
                    c.multipoles(x)
                } else {
                    c.direct(x)
                };
                phi += f;
                e[0] += g[0];
                e[1] += g[1];
            }
            (phi, e)
        };
        let remake = |f: &dyn Fn(&Cell) -> Cell| cells.iter().map(f).collect::<Vec<_>>();
        let negated = remake(&|c| {
            let mut n = c.clone();
            for p in &mut n.particles {
                p.1 = -p.1;
            }
            for r in &mut n.rects {
                r.2 = -r.2;
            }
            n.sum();
            n
        });
        let shift = 7.0 * CELL;
        #[allow(clippy::cast_possible_truncation)]
        let moved = remake(&|c| {
            let mut n = c.clone();
            n.centre[0] += shift;
            for p in &mut n.particles {
                p.0[0] = (f64::from(p.0[0]) + shift) as f32;
            }
            for r in &mut n.rects {
                r.0[0] += shift;
                r.1[0] += shift;
            }
            n.sum();
            n
        });
        #[allow(clippy::cast_possible_truncation)]
        let mirrored = remake(&|c| {
            let mut n = c.clone();
            n.centre[0] = -c.centre[0];
            for p in &mut n.particles {
                p.0[0] = -p.0[0];
            }
            for r in &mut n.rects {
                (r.0[0], r.1[0]) = (-r.1[0], -r.0[0]);
            }
            n.sum();
            n
        });
        // The largest deviations, relative to the values' size there.
        let (mut moved_off, mut mirror_off) = (0.0_f64, 0.0_f64);
        for x in [[0.3, 0.4], [5.2, -1.0], [-3.7, 2.2], [1.5, 0.5], [9.0, 9.0]] {
            let (f, g) = eval(&cells, x);
            let (fn_, gn) = eval(&negated, x);
            assert_eq!((fn_, gn), (-f, [-g[0], -g[1]]), "conjugation at {x:?}");
            let size = 1.0 + f.abs() + g[0].hypot(g[1]);
            let (fm, gm) = eval(&moved, [x[0] + shift, x[1]]);
            moved_off = moved_off
                .max((fm - f).abs() / size)
                .max((gm[0] - g[0]).hypot(gm[1] - g[1]) / size);
            let (fr, gr) = eval(&mirrored, [-x[0], x[1]]);
            mirror_off = mirror_off
                .max((fr - f).abs() / size)
                .max((gr[0] + g[0]).hypot(gr[1] - g[1]) / size);
        }
        println!("translation {moved_off:.1e}, mirror {mirror_off:.1e}");
        crate::potential::tests::measured("Y34.translation", moved_off, 2);
        crate::potential::tests::measured("Y34.mirror", mirror_off, 2);
        assert!(moved_off < 1e-9, "translation {moved_off:.2e}");
        assert!(mirror_off < 1e-9, "mirror {mirror_off:.2e}");
    }
}
