//! The z-invariant world (docs/TUBES.md, decision 1; PHYSICS.md §2.11): every source
//! is translation-invariant along z, so the plane z = 0 is a cross-section of the whole
//! and the fields are those of line charges. This is exact 3D electrostatics restricted
//! by a symmetry, the one the textbook diode laws assume (Child–Langmuir, Langmuir–
//! Blodgett), not a 2D model of the 3D slice the rest of the game uses.
//!
//! Units as everywhere (k = 1): a line charge λ (charge per unit length along z) has
//! `φ = −2λ ln r` and `E = 2λ r̂/r`. Electrodes are prisms along z; their cross-sections
//! are polygons cut into segments carrying a constant surface charge density σ (charge
//! per unit area), collocated at the segments' midpoints (the potential there equals the
//! electrode's), with exact segment integrals.
//!
//! **Reference.** A net line charge's potential grows like `−2Q ln r` without bound, so
//! potentials are defined relative to the circle of unit radius about each source (the
//! logarithm's zero). Results that do not depend on that choice (and the validation
//! uses only such) come from enclosed setups: a grounded or driven outer electrode, or
//! zero net charge.

use glam::DVec3;

use rayon::prelude::*;

use crate::bem::{Bias, Lu};

/// Smallest number of segments or particles per parallel task: each one's sum is
/// computed whole by one thread in a fixed order and collected in order, so the results
/// are bit-identical to a serial loop; tasks smaller than this cost more to schedule than
/// they save.
pub const PAR_CHUNK: usize = 16;

/// Potential and field at `x` of the segment from `a` to `b` (in the plane) carrying a
/// unit surface charge density, exactly: with `u` along the segment from `a`, `v` across
/// it (to the left), `φ = −[G(u) − G(u − L)]`, `G(w) = w ln(w² + v²) − 2w + 2v atan(w/v)`,
/// `E_u = ln(r_a² / r_b²)`, `E_v = 2 [atan((L − u)/v) + atan(u/v)]` (twice the angle the
/// segment subtends; on the segment itself its average, 0).
pub fn segment_integrals(a: DVec3, b: DVec3, x: DVec3) -> (f64, DVec3) {
    let (t, n, l, u, v) = segment_frame(a, b, x);
    let g = |w: f64| {
        let s = w * w + v * v;
        let log = if s > 0.0 { w * libm::log(s) } else { 0.0 };
        let arc = if v == 0.0 {
            0.0
        } else {
            2.0 * v * libm::atan(w / v)
        };
        log - 2.0 * w + arc
    };
    let phi = -(g(u) - g(u - l));
    (phi, field_in_frame(t, n, l, u, v))
}

/// The field alone of `segment_integrals` (the same operations: bit-identical), for the
/// particles' push, which needs no potential (half the logarithms and arctangents).
pub fn segment_field(a: DVec3, b: DVec3, x: DVec3) -> DVec3 {
    let (t, n, l, u, v) = segment_frame(a, b, x);
    field_in_frame(t, n, l, u, v)
}

/// Beyond this many segment lengths from a segment's midpoint, `segment_field_fast`
/// replaces the exact integrals by their multipole series (PHYSICS.md §2.11, test V14).
pub const FAR_SEGMENTS: f64 = 4.0;

/// The field of `segment_field`, from its multipole series where `x` is farther than
/// `FAR_SEGMENTS` lengths from the midpoint: no logarithm or arctangent there, which made
/// the particles' push 4–5 times faster with a tube's envelope. With ζ = x − midpoint as a
/// complex number, d = b − a and q = |d| (unit density), the complex potential
/// `−2∫ln(ζ − s e^{iθ}) ds` expands (odd moments vanish) to
/// `E_x − i E_y = 2q/ζ + q d²/(6ζ³) + q d⁴/(40 L² ζ⁵) + …`; the first two terms are kept,
/// and the first omitted one is `(L/|ζ|)⁴/80` of the monopole: at most 4.9e-5 there.
pub fn segment_field_fast(a: DVec3, b: DVec3, x: DVec3) -> DVec3 {
    let d = b - a;
    let l2 = d.x * d.x + d.y * d.y;
    let (zx, zy) = (x.x - 0.5 * (a.x + b.x), x.y - 0.5 * (a.y + b.y));
    let r2 = zx * zx + zy * zy;
    if r2 < FAR_SEGMENTS * FAR_SEGMENTS * l2 {
        return segment_field(a, b, x);
    }
    let l = libm::sqrt(l2);
    // 1/ζ, 1/ζ² and 1/ζ³ as (re, im).
    let (ix, iy) = (zx / r2, -zy / r2);
    let (i2x, i2y) = (ix * ix - iy * iy, 2.0 * ix * iy);
    let (i3x, i3y) = (i2x * ix - i2y * iy, i2x * iy + i2y * ix);
    // d² as a complex number: L² e^{2iθ}.
    let (dx2, dy2) = (d.x * d.x - d.y * d.y, 2.0 * d.x * d.y);
    let k = l / 6.0;
    let wx = 2.0 * l * ix + k * (dx2 * i3x - dy2 * i3y);
    let wy = 2.0 * l * iy + k * (dx2 * i3y + dy2 * i3x);
    DVec3::new(wx, -wy, 0.0)
}

/// The segment's direction `t`, normal `n`, length, and `x`'s coordinates `u` along it
/// from `a` and `v` across it.
fn segment_frame(a: DVec3, b: DVec3, x: DVec3) -> (DVec3, DVec3, f64, f64, f64) {
    let d = b - a;
    let l = libm::sqrt(d.x * d.x + d.y * d.y);
    let t = DVec3::new(d.x / l, d.y / l, 0.0);
    let n = DVec3::new(-t.y, t.x, 0.0);
    let r = x - a;
    let (u, mut v) = (r.x * t.x + r.y * t.y, r.x * n.x + r.y * n.y);
    // On the segment's line within rounding (a collocation point computed as the
    // midpoint): exactly on it, where the normal field's average is 0.
    if v.abs() <= 1e-12 * l {
        v = 0.0;
    }
    (t, n, l, u, v)
}

fn field_in_frame(t: DVec3, n: DVec3, l: f64, u: f64, v: f64) -> DVec3 {
    let ra2 = u * u + v * v;
    let rb2 = (u - l) * (u - l) + v * v;
    let e_u = libm::log(ra2 / rb2);
    let e_v = if v == 0.0 {
        0.0
    } else {
        2.0 * (libm::atan((l - u) / v) + libm::atan(u / v))
    };
    t * e_u + n * e_v
}

/// Potential and field at `x` of the rectangle `lo`..`hi` (axis-aligned, in the plane)
/// carrying a unit charge per area (a conductor's ions as a uniform background), exactly:
/// with `u = x − x′`, `v = y − y′` over the rectangle, `φ = −Σ± F(u, v)`, the corner sum of
/// `F = u v ln(u² + v²) − 3uv + u² atan(v/u) + v² atan(u/v)` (`∂²F/∂u∂v = ln(u² + v²)`, so
/// `φ = −∫∫ ln r² dA`), and `E = Σ± (∂F/∂u, ∂F/∂v)`,
/// `∂F/∂u = v ln(u² + v²) − 2v + 2u atan(v/u)` (test `rect_field_*`).
pub fn rect_integrals(lo: DVec3, hi: DVec3, x: DVec3) -> (f64, DVec3) {
    let ln2 = |u: f64, v: f64| {
        let r2 = u * u + v * v;
        if r2 > 0.0 { libm::log(r2) } else { 0.0 }
    };
    // w·atan(z/w), 0 at w = 0 (its limit).
    let wat = |w: f64, z: f64| if w == 0.0 { 0.0 } else { w * libm::atan(z / w) };
    let f = |u: f64, v: f64| u * v * ln2(u, v) - 3.0 * u * v + u * wat(u, v) + v * wat(v, u);
    let fu = |u: f64, v: f64| v * ln2(u, v) - 2.0 * v + 2.0 * wat(u, v);
    let fv = |u: f64, v: f64| u * ln2(u, v) - 2.0 * u + 2.0 * wat(v, u);
    let (ua, ub) = (x.x - hi.x, x.x - lo.x);
    let (va, vb) = (x.y - hi.y, x.y - lo.y);
    let sum = |g: &dyn Fn(f64, f64) -> f64| g(ub, vb) - g(ua, vb) - g(ub, va) + g(ua, va);
    (-sum(&f), DVec3::new(sum(&fu), sum(&fv), 0.0))
}

/// A line charge's potential and field at `x`.
pub fn line_charge(p: DVec3, lambda: f64, x: DVec3) -> (f64, DVec3) {
    let r = DVec3::new(x.x - p.x, x.y - p.y, 0.0);
    let r2 = r.x * r.x + r.y * r.y;
    (-lambda * libm::log(r2), r * (2.0 * lambda / r2))
}

/// The cross-section of an electrode prism.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Section {
    /// A rectangle: centre, in-plane angle, half-extents along and across it.
    Rect {
        center: DVec3,
        angle: f64,
        half_length: f64,
        half_thickness: f64,
    },
    /// A circle (a wire, a solid cylinder seen end-on), as a regular polygon.
    Circle { center: DVec3, radius: f64 },
    /// A tube's wall seen end-on: the annulus between `radius ∓ thickness/2` (both
    /// faces meshed). Unlike a `Circle`, its inside is open: particles fly there, and it
    /// emits from its inner face into it (a coaxial anode; V6).
    Ring {
        center: DVec3,
        radius: f64,
        thickness: f64,
    },
    /// An envelope seen end-on: the material outside the axis-aligned rectangle of
    /// half-extents `half_width` (x) and `half_height` (y) about `center`, meshed on its
    /// inner face only. Inside a closed contour the potential is fixed by its values on
    /// the contour (uniqueness), whatever lies outside, so the inner face alone is exact
    /// there. A tube's shield at the board's edge: inside it the fields depend only on
    /// potential differences, not on the logarithm's reference (PHYSICS.md §2.11).
    /// Meshed in segments of at most its own `segment` length, not the electrodes' size:
    /// it lies away from the flow, and coarse it is still accurate (V13).
    Frame {
        center: DVec3,
        half_width: f64,
        half_height: f64,
        segment: f64,
    },
}

impl Section {
    /// The boundary as segments `(start, end)`, counter-clockwise, of about `size` (a
    /// frame: its own `segment`); a rectangle's sides in `⌈side/size⌉` segments graded
    /// towards the corners (Chebyshev), where the density is singular, so the middle ones
    /// are up to π/2 times longer.
    pub fn mesh(&self, size: f64) -> Vec<(DVec3, DVec3)> {
        match *self {
            Section::Rect {
                center,
                angle,
                half_length,
                half_thickness,
            } => {
                let (s, c) = libm::sincos(angle);
                let (u, v) = (DVec3::new(c, s, 0.0), DVec3::new(-s, c, 0.0));
                rectangle(center, u * half_length, v * half_thickness, size)
            }
            Section::Frame {
                center,
                half_width,
                half_height,
                segment,
            } => rectangle(
                center,
                DVec3::new(half_width, 0.0, 0.0),
                DVec3::new(0.0, half_height, 0.0),
                segment,
            ),
            Section::Circle { center, radius } => circle(center, radius, size),
            Section::Ring {
                center,
                radius,
                thickness,
            } => {
                let mut out = circle(center, radius + 0.5 * thickness, size);
                out.extend(circle(center, radius - 0.5 * thickness, size));
                out
            }
        }
    }
}

/// A rectangle's boundary, centre `center` and half-axes `u`, `v`, counter-clockwise in
/// sides of at most `size` (at least 2), graded towards the corners (Chebyshev).
fn rectangle(center: DVec3, u: DVec3, v: DVec3, size: f64) -> Vec<(DVec3, DVec3)> {
    let corners = [
        center - u - v,
        center + u - v,
        center + u + v,
        center - u + v,
    ];
    let mut out = Vec::new();
    for k in 0..4 {
        let (p, q) = (corners[k], corners[(k + 1) % 4]);
        #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
        let n = (((q - p).length() / size).ceil() as usize).max(2);
        #[allow(clippy::cast_precision_loss)]
        let at = |i: usize| {
            let f = 0.5 * (1.0 - libm::cos(std::f64::consts::PI * i as f64 / n as f64));
            p + (q - p) * f
        };
        for i in 0..n {
            out.push((at(i), at(i + 1)));
        }
    }
    out
}

/// A circle as a regular polygon of sides no longer than `size` (at least 8).
fn circle(center: DVec3, radius: f64, size: f64) -> Vec<(DVec3, DVec3)> {
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    let n = ((std::f64::consts::TAU * radius / size).ceil() as usize).max(8);
    #[allow(clippy::cast_precision_loss)]
    let at = |i: usize| {
        let a = std::f64::consts::TAU * i as f64 / n as f64;
        center + DVec3::new(libm::cos(a), libm::sin(a), 0.0) * radius
    };
    (0..n).map(|i| (at(i), at(i + 1))).collect()
}

/// An electrode prism along z: its cross-section and how it is held.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Electrode {
    pub section: Section,
    pub bias: Bias,
}

/// The electrodes of a z-invariant level with their surface charge for given line
/// charges: the source system (all electrodes at 0) plus unit systems combined through
/// the capacitance matrix per unit length, as for the 3D electrodes (`bem.rs`).
#[derive(Debug)]
pub struct Electrodes {
    pub electrodes: Vec<Electrode>,
    /// Segments `(start, end)` and the electrode each belongs to.
    pub segments: Vec<(DVec3, DVec3)>,
    owner: Vec<usize>,
    /// The collocation matrix's inverse (row-major), for the particles' induced charge
    /// each step (`induced_by`): a matrix–vector product in parallel by rows, each row
    /// summed in order, instead of the LU's two triangular solves, which are serial and
    /// took most of a tube's step once its other loops ran in parallel.
    inverse: Vec<f64>,
    /// The segments' tree (`tree2d`), for their field at many points (the tube's many
    /// particles).
    pub tree: crate::tree2d::Tree,
    unit: Vec<Vec<f64>>,
    /// Capacitance matrix per unit length: `capacitance[i][j]` the charge per unit
    /// length on `i` with `j` at unit potential and the others at 0.
    pub capacitance: Vec<Vec<f64>>,
    /// Surface charge density of each segment.
    pub sigma: Vec<f64>,
    /// Each electrode's potential.
    pub potentials: Vec<f64>,
}

impl Electrodes {
    /// Solves the electrodes for the line charges `sources` `(position, λ)`, with segments
    /// no longer than `size`.
    pub fn new(electrodes: Vec<Electrode>, sources: &[(DVec3, f64)], size: f64) -> Self {
        let sizes = vec![size; electrodes.len()];
        Self::with_sizes(electrodes, sources, &sizes)
    }

    /// As `new`, each electrode meshed with its own segment size (an emitter finer than
    /// the rest: its particles are released half of its segment out).
    ///
    /// # Panics
    /// If `sizes` has fewer entries than `electrodes`.
    pub fn with_sizes(electrodes: Vec<Electrode>, sources: &[(DVec3, f64)], sizes: &[f64]) -> Self {
        let mut segments = Vec::new();
        let mut owner = Vec::new();
        for (i, e) in electrodes.iter().enumerate() {
            let m = e.section.mesh(sizes[i]);
            owner.extend(std::iter::repeat_n(i, m.len()));
            segments.extend(m);
        }
        let n = segments.len();
        let mid: Vec<DVec3> = segments.iter().map(|(a, b)| (*a + *b) * 0.5).collect();
        let mut a = vec![0.0; n * n];
        for (i, x) in mid.iter().enumerate() {
            crate::cancel::checkpoint();
            for (j, (p, q)) in segments.iter().enumerate() {
                a[i * n + j] = segment_integrals(*p, *q, *x).0;
            }
        }
        let lu = Lu::new(a, n);
        let m = electrodes.len();
        let unit: Vec<Vec<f64>> = (0..m)
            .map(|e| {
                let b: Vec<f64> = owner
                    .iter()
                    .map(|&o| if o == e { 1.0 } else { 0.0 })
                    .collect();
                lu.solve(&b)
            })
            .collect();
        let charge_on = |sigma: &[f64], e: usize| -> f64 {
            segments
                .iter()
                .zip(sigma)
                .zip(&owner)
                .filter(|(_, o)| **o == e)
                .map(|(((p, q), s), _)| s * (*q - *p).length())
                .sum()
        };
        let capacitance: Vec<Vec<f64>> = (0..m)
            .map(|i| (0..m).map(|j| charge_on(&unit[j], i)).collect())
            .collect();
        // The source system: the electrodes at 0 against the line charges.
        let b: Vec<f64> = mid
            .iter()
            .map(|x| {
                -sources
                    .iter()
                    .map(|&(p, l)| line_charge(p, l, *x).0)
                    .sum::<f64>()
            })
            .collect();
        let mut sigma = lu.solve(&b);
        let g: Vec<f64> = (0..m).map(|e| charge_on(&sigma, e)).collect();
        let mut alpha: Vec<f64> = electrodes
            .iter()
            .map(|e| match e.bias {
                Bias::Potential(v) => v,
                _ => 0.0,
            })
            .collect();
        let floating: Vec<usize> = (0..m)
            .filter(|&i| matches!(electrodes[i].bias, Bias::Charge(_)))
            .collect();
        if !floating.is_empty() {
            let k = floating.len();
            let mut mat = vec![0.0; k * k];
            let mut rhs = vec![0.0; k];
            for (r, &i) in floating.iter().enumerate() {
                for (c, &j) in floating.iter().enumerate() {
                    mat[r * k + c] = capacitance[i][j];
                }
                let Bias::Charge(q) = electrodes[i].bias else {
                    unreachable!()
                };
                let known: f64 = (0..m)
                    .filter(|j| !floating.contains(j))
                    .map(|j| capacitance[i][j] * alpha[j])
                    .sum();
                rhs[r] = q - g[i] - known;
            }
            let x = Lu::new(mat, k).solve(&rhs);
            for (r, &i) in floating.iter().enumerate() {
                alpha[i] = x[r];
            }
        }
        for (j, &v) in alpha.iter().enumerate() {
            if v != 0.0 {
                for (s, u) in sigma.iter_mut().zip(&unit[j]) {
                    *s += v * u;
                }
            }
        }
        // The inverse's columns, solved in parallel (each whole by one thread).
        crate::cancel::checkpoint();
        let columns: Vec<Vec<f64>> = (0..n)
            .into_par_iter()
            .map(|j| {
                let mut e = vec![0.0; n];
                e[j] = 1.0;
                lu.solve(&e)
            })
            .collect();
        let mut inverse = vec![0.0; n * n];
        for (j, column) in columns.iter().enumerate() {
            for (i, v) in column.iter().enumerate() {
                inverse[i * n + j] = *v;
            }
        }
        let tree = crate::tree2d::Tree::new(
            segments
                .iter()
                .map(|(a, b)| crate::tree2d::Source::segment(*a, *b))
                .collect(),
            0.0,
        );
        Self {
            electrodes,
            segments,
            owner,
            inverse,
            tree,
            unit,
            capacitance,
            sigma,
            potentials: alpha,
        }
    }

    /// The electrodes' potential and field at `x` (exact segment integrals).
    pub fn sample(&self, x: DVec3) -> (f64, DVec3) {
        let mut phi = 0.0;
        let mut e = DVec3::ZERO;
        for ((p, q), s) in self.segments.iter().zip(&self.sigma) {
            let (f, g) = segment_integrals(*p, *q, x);
            phi += s * f;
            e += g * *s;
        }
        (phi, e)
    }

    /// Net charge per unit length on electrode `i`.
    pub fn charge(&self, i: usize) -> f64 {
        self.charges_of(&self.sigma)[i]
    }

    /// Each electrode's charge per unit length for the surface density `sigma` (e.g. the
    /// induced one; its rate of change is the electrode's Ramo current).
    pub fn charges_of(&self, sigma: &[f64]) -> Vec<f64> {
        let mut q = vec![0.0; self.electrodes.len()];
        for (((p, r), s), &o) in self.segments.iter().zip(sigma).zip(&self.owner) {
            q[o] += s * (*r - *p).length();
        }
        q
    }

    /// The surface charge that cancels the potential `phi_at(midpoint)` of other sources
    /// on the electrodes (all held at 0): the induced charge, e.g. of the particles.
    pub fn induced_by(&self, phi_at: impl Fn(DVec3) -> f64 + Sync) -> Vec<f64> {
        self.induced_by_segments(|_, y| phi_at(y))
    }

    /// As `induced_by`, the potential to cancel given per segment (its index and midpoint):
    /// 0 on a segment leaves its electrode's surface at the outside sources' potential.
    pub fn induced_by_segments(&self, phi_at: impl Fn(usize, DVec3) -> f64 + Sync) -> Vec<f64> {
        let b: Vec<f64> = self
            .segments
            .par_iter()
            .enumerate()
            .with_min_len(PAR_CHUNK)
            .map(|(j, (a, c))| -phi_at(j, (*a + *c) * 0.5))
            .collect();
        let n = b.len();
        (0..n)
            .into_par_iter()
            .with_min_len(PAR_CHUNK)
            .map(|i| {
                let mut s = 0.0;
                for (a, x) in self.inverse[i * n..(i + 1) * n].iter().zip(&b) {
                    s += a * x;
                }
                s
            })
            .collect()
    }

    /// The electrode segment `j` belongs to.
    pub fn owner_of(&self, j: usize) -> usize {
        self.owner[j]
    }

    /// The unit system of electrode `j` (its density with `j` at 1, the others at 0).
    pub fn unit(&self, j: usize) -> &[f64] {
        &self.unit[j]
    }
}

#[cfg(test)]
mod rect_tests {
    use super::*;

    /// The rectangle's field obeys Gauss's law: its flux through a square around it is
    /// 4π times its charge, and through one beside it 0 (to 1e-6 of 4πQ: the contour's
    /// quadrature); far away it is a line charge's (2Q r̂/r, to 1e-4 at 50 sizes); E = −∇φ
    /// (centred differences, 1e-6).
    #[test]
    fn rect_field_gauss_and_far_field() {
        let (lo, hi) = (DVec3::new(1.0, 2.0, 0.0), DVec3::new(4.0, 3.5, 0.0));
        let q = (hi.x - lo.x) * (hi.y - lo.y);
        let flux = |c: DVec3, half: f64| {
            let n = 4000;
            let mut s = 0.0;
            for k in 0..n {
                #[allow(clippy::cast_precision_loss)]
                let t = -half + 2.0 * half * (k as f64 + 0.5) / n as f64;
                let w = 2.0 * half / f64::from(n);
                s += rect_integrals(lo, hi, c + DVec3::new(half, t, 0.0)).1.x * w;
                s -= rect_integrals(lo, hi, c + DVec3::new(-half, t, 0.0)).1.x * w;
                s += rect_integrals(lo, hi, c + DVec3::new(t, half, 0.0)).1.y * w;
                s -= rect_integrals(lo, hi, c + DVec3::new(t, -half, 0.0)).1.y * w;
            }
            s
        };
        let around = flux(DVec3::new(2.5, 2.75, 0.0), 3.0);
        let beside = flux(DVec3::new(12.0, 2.75, 0.0), 3.0);
        let four_pi_q = 4.0 * std::f64::consts::PI * q;
        assert!(
            (around - four_pi_q).abs() < 1e-6 * four_pi_q,
            "{around} vs {four_pi_q}"
        );
        assert!(beside.abs() < 1e-6 * four_pi_q, "{beside}");
        let far = DVec3::new(2.5 + 150.0, 2.75 + 80.0, 0.0);
        let r = far - DVec3::new(2.5, 2.75, 0.0);
        let exact = r * (2.0 * q / r.length_squared());
        let e = rect_integrals(lo, hi, far).1;
        assert!(
            (e - exact).length() < 1e-4 * exact.length(),
            "{e} vs {exact}"
        );
        for x in [
            DVec3::new(2.0, 2.5, 0.0),
            DVec3::new(0.3, 5.0, 0.0),
            DVec3::new(5.0, 1.0, 0.0),
        ] {
            let h = 1e-5;
            let gx = -(rect_integrals(lo, hi, x + DVec3::X * h).0
                - rect_integrals(lo, hi, x - DVec3::X * h).0)
                / (2.0 * h);
            let gy = -(rect_integrals(lo, hi, x + DVec3::Y * h).0
                - rect_integrals(lo, hi, x - DVec3::Y * h).0)
                / (2.0 * h);
            let e = rect_integrals(lo, hi, x).1;
            assert!(
                (e.x - gx).abs() < 1e-6 * (1.0 + e.length()),
                "{x}: {e} vs {gx} {gy}"
            );
            assert!(
                (e.y - gy).abs() < 1e-6 * (1.0 + e.length()),
                "{x}: {e} vs {gx} {gy}"
            );
        }
    }
}
