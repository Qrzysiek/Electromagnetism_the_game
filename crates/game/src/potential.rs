//! GPU field maps (potential or magnetic field): a quad covering the world bounds with a
//! fragment shader that evaluates the field per pixel (visual only).

use bevy::asset::{AssetPath, embedded_asset, embedded_path};
use bevy::prelude::*;
use bevy::render::render_resource::{AsBindGroup, ShaderType};
use bevy::render::storage::ShaderBuffer;
use bevy::shader::ShaderRef;
use bevy::sprite_render::{Material2d, Material2dPlugin};
use level::beam::Launch;
use physics::external::External;
use physics::field::{FieldSolver, LevelField};
use physics::trajectory::Scenario;

/// Most groups of particles with a dark region; must match `potential.wgsl`.
pub const MAX_LIMITS: usize = 64;

/// Which field the map shows.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum MapMode {
    Potential,
    Magnetic,
    /// Fields of antennas and plane waves at the animation time (`radiation.rs`).
    Waves,
    /// The particle's own Liénard–Wiechert field at the animation time (`radiation.rs`).
    ParticleField,
    /// Everything at once: static sources, antennas, waves, disturbances and the
    /// particle's own field, at the animation time (`radiation.rs`).
    Total,
    /// Tube levels: |E| of the preview's final state, with arrows.
    Electric,
    /// Tube levels: the energy flow (Poynting vector) of the run's electromagnetic field,
    /// with arrows (`em.rs`; `Magnetic` shows its B_z).
    EnergyFlow,
    /// Tube levels with metals: the current density inside them, |j| with arrows, over a
    /// span of time (`level::tube::TubeRun::metal_rates`).
    Current,
    /// Tube levels with metals: the power per area the field gives their carriers (the heat
    /// goal's), signed.
    Heat,
}

/// Uniform parameters of the maps. The sources themselves are in the storage buffer
/// `PotentialMaterial::items`, one category after the other (`Items`).
#[derive(ShaderType, Debug, Clone, Copy)]
pub struct PotentialParams {
    /// Energy limits, one per group of particles (see `params`).
    pub limits: [Vec4; MAX_LIMITS],
    /// Numbers of solid charges, charge clouds, induced charges and magnets.
    pub counts: UVec4,
    /// Numbers of circular coils, straight coil segments, static antennas and electrode
    /// panels.
    pub counts2: UVec4,
    /// The uniform stray fields: `E_x`, `E_y` (potential `−E·(x − origin)`),
    /// `B_z / b_ref`, 0.
    pub uniform: Vec4,
    /// `origin` of the uniform field's potential (x, y), antenna body radius, coil wire
    /// radius.
    pub origin: Vec4,
    pub limit_count: u32,
    pub phi_weight: f32,
    pub u_a: f32,
    pub mode: u32,
    pub moment_weight: f32,
    /// Tube levels: numbers of charged segments and of line charges.
    pub line_segments: u32,
    pub line_charges: u32,
    /// Electric field map: |E| at the top of its colour scale, and the decades below it
    /// still coloured.
    pub e_ref: f32,
    pub e_decades: f32,
    /// Electrode and ferrite panels farther than this from a pixel are summed as point
    /// sources at their centroids (`PANEL_FAR` of the meshes' largest panel sizes).
    pub panel_far: f32,
    /// Ferrite panels, after the electrode panels.
    pub ferrite_panels: u32,
    /// Tube levels: the particles drawn as the density of their charge, a glow (z > 0):
    /// x = 1/(2 s²) for a Gaussian of width s, y and w = 1/(|q| at full glow) of each
    /// species, z = 1 + the number of line charges that glow (the particles outside
    /// metals: the metals' carriers and backgrounds after them do not).
    pub glow: Vec4,
    /// Tube levels' field maps (mode 3): the display grid's origin (x, y), its spacing
    /// and the colour scale's unit.
    pub grid: Vec4,
    /// Its samples across and up, the quantity (0: B_z, 1: |S|) and the decades coloured
    /// below the unit (as bits).
    pub grid_n: UVec4,
    /// Tube levels with an AC solenoid: its axis (x, y) and half its dB/dt at the time
    /// shown; the electric map adds the field it induces, `s (y − a_y, −(x − a_x))`.
    pub induced: Vec4,
    /// Tube levels: the reference point of the potential's groups (the board's centre)
    /// and the total charge of the segments and line charges (`tube_potential`).
    pub reference: Vec4,
    /// Tube levels, the meter (`average.rs`): x 1 to show the average per pixel, y the
    /// step's weight, z 1 to restart it from the instant. w: the map audit (`audit.rs`), 2
    /// its probe pass, 1 the raw values written per pixel.
    pub average: Vec4,
}

impl Default for PotentialParams {
    fn default() -> Self {
        Self {
            limits: [Vec4::ZERO; MAX_LIMITS],
            counts: UVec4::ZERO,
            counts2: UVec4::ZERO,
            uniform: Vec4::ZERO,
            origin: Vec4::new(0.0, 0.0, 0.3, 0.1),
            limit_count: 0,
            phi_weight: 0.0,
            u_a: 0.0,
            mode: 0,
            moment_weight: 0.0,
            line_segments: 0,
            line_charges: 0,
            e_ref: 1.0,
            e_decades: 1.5,
            panel_far: f32::INFINITY,
            ferrite_panels: 0,
            glow: Vec4::ZERO,
            grid: Vec4::ZERO,
            grid_n: UVec4::ZERO,
            induced: Vec4::ZERO,
            reference: Vec4::ZERO,
            average: Vec4::ZERO,
        }
    }
}

/// Width of the particles' density glow (cells): a beam of macroparticles a fraction of a
/// cell apart reads as one stream.
const GLOW_WIDTH: f32 = 0.3;
/// Overlapping macroparticles at full glow, at least: a species whose crowded places hold
/// more glows fully only there (its 99th percentile of the charge per glow-sized cell), so
/// that each species shows its own gradients and a thin, fast stream beside a dense, slow
/// cloud of the other species still shows.
const GLOW_FULL: f32 = 4.0;
/// A far cell's particles are beyond the glow's reach (`potential.wgsl`: a particle's glow
/// is cut at 3 of its `√2 GLOW_WIDTH`, and a far cell's are `NEAR − 1/2` cells away).
const _: () = assert!(
    18.0 * (GLOW_WIDTH as f64) * (GLOW_WIDTH as f64)
        < (crate::map_cells::NEAR - 0.5)
            * (crate::map_cells::NEAR - 0.5)
            * crate::map_cells::CELL
            * crate::map_cells::CELL
);

/// Each species' charge at full glow (negative, positive): see `GLOW_FULL`.
#[allow(clippy::cast_possible_truncation, clippy::cast_precision_loss)]
fn glow_full(frame: &level::tube::TubeFrame) -> (f32, f32) {
    let mut out = [0.0_f32; 2];
    for (s, kind) in [level::tube::KIND_NEGATIVE, level::tube::KIND_POSITIVE]
        .iter()
        .enumerate()
    {
        let qs: Vec<f32> = frame
            .q
            .iter()
            .zip(&frame.kind)
            .filter(|(_, k)| *k == kind)
            .map(|(q, _)| q.abs())
            .collect();
        if qs.is_empty() {
            continue;
        }
        let mean = qs.iter().sum::<f32>() / qs.len() as f32;
        let mut cells: std::collections::BTreeMap<(i64, i64), f32> =
            std::collections::BTreeMap::new();
        let w = f64::from(GLOW_WIDTH);
        for ((x, q), k) in frame.x.iter().zip(&frame.q).zip(&frame.kind) {
            if k == kind {
                let key = (
                    (f64::from(x[0]) / w).floor() as i64,
                    (f64::from(x[1]) / w).floor() as i64,
                );
                *cells.entry(key).or_insert(0.0) += q.abs();
            }
        }
        let mut per: Vec<f32> = cells.into_values().collect();
        per.sort_by(f32::total_cmp);
        let p99 = per[(per.len() * 99 / 100).min(per.len() - 1)];
        out[s] = p99.max(mean * GLOW_FULL);
    }
    (out[0], out[1])
}

#[derive(Asset, TypePath, AsBindGroup, Debug, Clone)]
pub struct PotentialMaterial {
    #[uniform(0)]
    pub params: PotentialParams,
    /// The sources (`Items`), as `vec4<f32>`.
    #[storage(1, read_only)]
    pub items: Handle<ShaderBuffer>,
    /// The meter's averages per pixel (`average::MeterImages`, f32): the potential and field
    /// `(φ, E_x, E_y, 0)` read and written, the glow `(neg, pos, 0, 0)` read and written
    /// (1 × 1 while the meter is off).
    #[texture(2, sample_type = "float", filterable = false)]
    pub average_in: Handle<Image>,
    #[storage_texture(3, image_format = Rgba32Float, access = WriteOnly, visibility(fragment))]
    pub average_out: Handle<Image>,
    #[texture(4, sample_type = "float", filterable = false)]
    pub glow_in: Handle<Image>,
    #[storage_texture(5, image_format = Rgba32Float, access = WriteOnly, visibility(fragment))]
    pub glow_out: Handle<Image>,
}

impl Material2d for PotentialMaterial {
    fn fragment_shader() -> ShaderRef {
        ShaderRef::Path(
            AssetPath::from_path_buf(embedded_path!("potential.wgsl")).with_source("embedded"),
        )
    }
}

pub struct PotentialPlugin;

impl Plugin for PotentialPlugin {
    fn build(&self, app: &mut App) {
        embedded_asset!(app, "potential.wgsl");
        app.add_plugins(Material2dPlugin::<PotentialMaterial>::default());
    }
}

/// A storage buffer must not be empty.
pub fn buffer(v: Vec<[f32; 4]>) -> ShaderBuffer {
    ShaderBuffer::from(if v.is_empty() { vec![[0.0f32; 4]] } else { v })
}

fn count(n: usize) -> u32 {
    u32::try_from(n).expect("fits")
}

/// Electrode panels farther from a pixel than this many of the mesh's largest panel sizes
/// are summed as point charges at their centroids (one load each; the three-point rule
/// nearer). From the map test (`particle_maps_agree_with_the_physics`): beyond 8 panel
/// sizes the potential map stays within 0.31 of what shows on every electrode level (12:
/// 0.13, 6: 0.54); it costs the GPU about the display mesh's map with 2.5 times the panels.
pub(crate) const PANEL_FAR: f64 = 8.0;

/// Field for which the shot's particle circles with this gyroradius (cells): the unit of
/// the magnetic map.
pub const GYRO_REFERENCE: f64 = 5.0;

/// The static part of a level field, which the maps show: without the oscillating
/// antennas and plane waves (a static antenna, ω = 0, is an electrostatic dipole; a
/// static wave term a uniform field). Ramped coils stay, at t = 0.
pub fn static_part(field: &LevelField) -> LevelField {
    let mut f = field.clone();
    f.antennas.retain(|a| a.omega == 0.0);
    f.external.retain(External::is_static);
    f
}

/// The sources of the map, in the order of the storage buffer:
/// - solid charges `(x, y, Q, radius)`, in the plane;
/// - charge clouds `(x, y, Q, R)` (the uniform sphere's potential inside);
/// - charges induced on metal spheres `(x, y, Q, z)` (images and equivalent charges);
/// - magnets `(x, y, μ / b_ref, radius)`;
/// - circular coils `(x, y, radius, κ / b_ref)`;
/// - straight coil segments, two each: `(a_x, a_y, b_x, b_y)`, `(κ / b_ref, 0, 0, 0)`;
/// - static antennas `(x, y, p_x, p_y)` (potential `n·p / r²`);
/// - electrode panels (upper halves, the mesh of the field shown: the flight's preview
///   mesh once it is built), four each: `(centroid, σ·area)`, `(a, σ)`, `(b, size)`,
///   `(c, area)` with the vertices' (x, y, z): the shader integrates the panels near a
///   pixel exactly, by the three-point rule as `Electrodes::sample` does for pictures
///   (test E6) to `panel_far`, and as a point charge at the centroid beyond;
/// - ferrite panels (upper halves), four each as the electrodes', σ their magnetic surface
///   charge over `b_ref` (the mirror carries −σ): B_z in the plane is −2σ ∂I/∂z.
struct Items {
    out: Vec<[f32; 4]>,
}

/// Consecutive segments summed against one reference on the tube map (`tube_params`).
const SEGMENT_GROUP: usize = 16;

/// Softening of the particles' line charges on the tube map (cells): the preview's
/// segment length, the resolution of its space charge.
const TUBE_MAP_SOFTENING: f64 = level::tube::PREVIEW_SEGMENT;

/// Shader parameters and sources for a tube level's map (z-invariant): the potential of
/// the frame shown (the electrodes' surface charge, applied and induced, and the
/// particles' space charge), as the carriers' energy relative to the cathode's potential
/// then, in units of `|q|` times the largest potential difference to it over the run
/// (`TubeRun::potential_range`: the electrodes' own potentials and their sources' over a
/// period), divided by `gain` (contours every quarter). The electric map colours `decades`
/// below `e_ref`. `frame` is the frame drawn: the run's, every particle, or the meter's
/// average; `applied` the applied fields' strengths with it.
#[allow(clippy::cast_possible_truncation, clippy::too_many_arguments)]
pub fn tube_params(
    run: &level::tube::TubeRun,
    frame: &level::tube::TubeFrame,
    applied: crate::map_cells::Applied,
    cathode: usize,
    sign: f64,
    electric: bool,
    e_ref: f64,
    gain: f64,
    decades: f64,
    glow: bool,
) -> (PotentialParams, Vec<[f32; 4]>) {
    let (weight, u_a) = tube_units(run, frame, cathode, sign, gain);
    let mut items = Vec::new();
    // The segments by groups of `SEGMENT_GROUP` consecutive ones (along an electrode's
    // outline: close together), each after a header with the group's centre (its
    // midpoints' mean) and charge, `(c, c)` and `(Q, −1, 0, 0)`: the shader sums each
    // segment against its group's reference (`tube_potential`).
    let segments: Vec<_> = run.segments.iter().zip(&frame.sigma).collect();
    let mut line_segments = 0;
    for group in segments.chunks(SEGMENT_GROUP) {
        #[allow(clippy::cast_precision_loss)]
        let n = group.len() as f64;
        let (mut cx, mut cy, mut q) = (0.0, 0.0, 0.0);
        for ((a, b), s) in group {
            cx += 0.5 * (a.x + b.x) / n;
            cy += 0.5 * (a.y + b.y) / n;
            q += f64::from(**s) * (*b - *a).length();
        }
        items.push(v4(cx, cy, cx, cy));
        items.push(v4(q, -1.0, 0.0, 0.0));
        for ((a, b), s) in group {
            items.push(v4(a.x, a.y, b.x, b.y));
            items.push(v4(f64::from(**s), 0.0, 0.0, 0.0));
        }
        line_segments += 1 + group.len();
    }
    let eps2 = TUBE_MAP_SOFTENING * TUBE_MAP_SOFTENING;
    // Every particle and the metals' backgrounds by cells (`map_cells`, DEC-57): the
    // particles outside metals first (they glow: the first items, `glow.z`), then the metals'
    // carriers, each cell's beside the background under it. The shader sums a near cell's
    // charges against the cell's reference and the cells against their group's, so that the
    // f32 running sums stay near the cells' small net charges (DEC-54: a metal's carriers
    // sent before its background made the sum climb to ~1e4 and speckled the electric map);
    // a far cell by its multipoles.
    let cells = crate::map_cells::MapCells::new(run, frame);
    let (glowing, metal) = cells.push_items(&mut items, eps2);
    let charges = glowing + metal;
    // The glow's scale per species (see `GLOW_FULL`), from the particles one by one.
    let (full_neg, full_pos) = glow_full(frame);
    let inv = |f: f32| if f > 0.0 { 1.0 / f } else { 0.0 };
    let glow = if glow && (full_neg > 0.0 || full_pos > 0.0) {
        #[allow(clippy::cast_precision_loss)]
        Vec4::new(
            1.0 / (2.0 * GLOW_WIDTH * GLOW_WIDTH),
            inv(full_neg),
            1.0 + glowing as f32,
            inv(full_pos),
        )
    } else {
        Vec4::ZERO
    };
    let mut out = PotentialParams {
        glow,
        phi_weight: weight as f32,
        u_a: u_a as f32,
        line_segments: count(line_segments),
        line_charges: count(charges),
        mode: u32::from(electric) * 2,
        e_ref: e_ref as f32,
        e_decades: decades as f32,
        ..PotentialParams::default()
    };
    // The applied fields the run adds to its charges' (as `TubeRun::field_at` and `e_at`
    // do, which the probe and the arrows show): the board's uniform field (DEC-52), its
    // potential zero at its origin, and an AC solenoid's induced field. Until 2026-11-30 the
    // maps left them out.
    if let Some(w) = &run.e_wave {
        let e = w.direction * applied.uniform;
        out.uniform = Vec4::new(e.x as f32, e.y as f32, 0.0, 0.0);
        out.origin.x = w.origin.x as f32;
        out.origin.y = w.origin.y as f32;
    }
    // The groups' common reference: the centre of all the sources' bounding box (the
    // segments' ends and the line charges: the board's content; the electrodes' alone put
    // it on Eddy silicon's one small electrode), and the total charge.
    let centre = {
        let (mut lo, mut hi) = ([f64::INFINITY; 2], [f64::NEG_INFINITY; 2]);
        let mut take = |x: f64, y: f64| {
            lo = [lo[0].min(x), lo[1].min(y)];
            hi = [hi[0].max(x), hi[1].max(y)];
        };
        for (a, b) in &run.segments {
            take(a.x, a.y);
            take(b.x, b.y);
        }
        for c in cells.centres() {
            take(c[0], c[1]);
        }
        if lo[0].is_finite() {
            physics::DVec3::new(0.5 * (lo[0] + hi[0]), 0.5 * (lo[1] + hi[1]), 0.0)
        } else {
            physics::DVec3::ZERO
        }
    };
    let total: f64 = items
        .chunks(2)
        .take(line_segments)
        .filter(|s| s[1][1] < 0.0)
        .map(|s| f64::from(s[1][0]))
        .sum::<f64>()
        + items[2 * line_segments..]
            .iter()
            .filter(|c| c[3] < -1e29)
            .map(|c| f64::from(c[2]))
            .sum::<f64>();
    // w: the distance (along either axis) beyond which a cell acts by its multipoles.
    out.reference = Vec4::new(
        centre.x as f32,
        centre.y as f32,
        total as f32,
        (crate::map_cells::NEAR * crate::map_cells::CELL) as f32,
    );
    if let Some(w) = &run.b_wave {
        out.induced = Vec4::new(
            w.axis.x as f32,
            w.axis.y as f32,
            applied.half_slope as f32,
            0.0,
        );
    }
    (out, items)
}

/// A tube level's potential map's units (`tube_params`): the weight of the potential and
/// the value at the cathode, `U = weight Φ − u_a`, in units of `|q|` times the largest
/// potential difference to the cathode's over the run, divided by `gain`.
#[must_use]
pub fn tube_units(
    run: &level::tube::TubeRun,
    frame: &level::tube::TubeFrame,
    cathode: usize,
    sign: f64,
    gain: f64,
) -> (f64, f64) {
    let vc = frame
        .potentials
        .get(cathode)
        .map(|v| f64::from(*v))
        .or_else(|| run.potentials.get(cathode).copied())
        .unwrap_or(0.0);
    // Until the scale was measured at the AC sources' extremes it came from the potentials
    // at t = 0, all 0 with AC anodes: an infinite gain, every colour saturated, a sharp
    // wall between blue and red.
    let (lo, hi) = run.potential_range;
    let scale = (hi - vc).abs().max((lo - vc).abs()).max(1e-9) / gain.max(1e-9);
    (sign / scale, sign * vc / scale)
}

/// What a tube level's map drew, in f64 (the map audit's reference, `audit.rs`): the
/// picture shown (`Game::tube_display_frame`, every particle), the map and its units. The
/// potential and electric maps' field is the run's own at that picture, as the probe shows
/// it (`TubeRun::field_at`, a direct sum over every segment and particle); a grid map's
/// (mode 3: the electromagnetic field's B_z and energy flow, the metals' current and heat)
/// the grid's samples interpolated bilinearly, as the shader does (the grid is the
/// physics' own: `em.rs`, `TubeRun::metal_maps`).
#[derive(Clone, Debug)]
pub struct TubeMapShown {
    /// The run's revision (`TubeView::revision`).
    pub revision: u64,
    pub mode: MapMode,
    pub frame: level::tube::TubeFrame,
    /// The potential map's `U = weight Φ − u_a` (`tube_units`).
    pub weight: f64,
    pub u_a: f64,
    /// The electric map's unit and the decades it colours below it.
    pub e_ref: f64,
    pub decades: f64,
    /// A grid map's samples (`(B_z, S_x, S_y)` or the metal maps'), its unit, and whether it
    /// shows the first sample signed (else the length of the other two).
    pub grid: Option<(crate::em::EmSnapshot, f64, bool)>,
}

impl TubeMapShown {
    /// The shader's raw values at `x` (`potential.wgsl`, the audit's pass): the potential,
    /// `B_z / b_ref` (0: a tube level has no magnetic sources on the map) and the field
    /// `E`; on a grid map its sample. `run` is the run the frame belongs to.
    #[must_use]
    pub fn values(&self, run: &level::tube::TubeRun, x: physics::DVec3) -> [f64; 4] {
        if let Some((g, _, _)) = &self.grid {
            let s = grid_sample(g, x.x, x.y);
            return [s[0], s[1], s[2], 0.0];
        }
        let (phi, e) = run.field_at(&self.frame, x);
        [phi, 0.0, e.x, e.y]
    }
}

/// A grid's sample at `(x, y)` (`potential.wgsl`, `grid_sample`): bilinear between the
/// sample centres, clamped to the grid as the shader is, in f64.
#[must_use]
#[allow(
    clippy::cast_possible_truncation,
    clippy::cast_sign_loss,
    clippy::cast_precision_loss
)]
pub fn grid_sample(g: &crate::em::EmSnapshot, x: f64, y: f64) -> [f64; 3] {
    if g.nx < 2 || g.ny < 2 {
        return [0.0; 3];
    }
    let u = ((x - g.origin.0) / g.spacing - 0.5).clamp(0.0, (g.nx - 1) as f64 - 1e-3);
    let v = ((y - g.origin.1) / g.spacing - 0.5).clamp(0.0, (g.ny - 1) as f64 - 1e-3);
    let (i, j) = (u.floor() as usize, v.floor() as usize);
    let (fu, fv) = (u - i as f64, v - j as f64);
    let at = |i: usize, j: usize| g.samples[i + g.nx * j].map(f64::from);
    let (a00, a10, a01, a11) = (at(i, j), at(i + 1, j), at(i, j + 1), at(i + 1, j + 1));
    std::array::from_fn(|c| {
        let lo = a00[c] + (a10[c] - a00[c]) * fu;
        let hi = a01[c] + (a11[c] - a01[c]) * fu;
        lo + (hi - lo) * fv
    })
}

#[allow(clippy::cast_possible_truncation)]
fn v4(a: f64, b: f64, c: f64, d: f64) -> [f32; 4] {
    [a as f32, b as f32, c as f32, d as f32]
}

/// What a particle level's potential and magnetic maps show, in f64 (`params` takes its
/// units from it; the map audit, `audit.rs`, its field): the static part of the flight's
/// field at the flight time `t` shown, the shot's energy unit `t0` and the magnetic map's
/// `b_ref`, the particle's charge and moment, and the shift of the CPU's potential to the
/// shader's zero of a uniform field (the launch point).
#[derive(Clone, Debug)]
pub struct MapShown {
    pub field: LevelField,
    pub t: f64,
    /// The launch point: the potential map's zero.
    pub x0: physics::DVec3,
    pub t0: f64,
    pub b_ref: f64,
    pub q: f64,
    pub m: f64,
    pub shift: f64,
}

impl MapShown {
    /// The shader's potential `Φ` and `B_z / b_ref` at `x` (`potential`, `magnetic_field`).
    #[must_use]
    pub fn values(&self, x: physics::DVec3) -> (f64, f64) {
        let s = self.field.sample(x, self.t);
        (s.phi + self.shift, s.b.z / self.b_ref)
    }
}

/// The units of a shot's maps at flight time `t` (`MapShown`).
#[must_use]
pub fn map_shown(scn: &Scenario<LevelField>, energy_unit: f64, t: f64) -> MapShown {
    let kin = physics::dynamics::Kinematics::new(scn.particle.mass, scn.c);
    // Colours in units of the shot's energy unit (its T₀, or for a particle launched at
    // rest the kinetic energy it reaches, `Game::energy_unit`).
    let t0 = kin.kinetic_energy(scn.p0).max(energy_unit).max(1e-300);
    let (q, m) = (scn.particle.charge, scn.particle.moment);
    // The momentum of the energy unit (a particle launched at rest: of the largest
    // kinetic energy it reaches; with |p₀| it once gave b_ref = 1e-300 and an infinite map).
    let p_unit = kin
        .momentum_from_kinetic_energy(t0, physics::DVec3::X)
        .length();
    let b_ref = if q != 0.0 {
        (p_unit / (q.abs() * GYRO_REFERENCE)).max(1e-300)
    } else if m != 0.0 {
        t0 / m.abs()
    } else {
        1.0
    };
    let field = static_part(&scn.field);
    // The uniform stray fields (static disturbance terms); their potential is −E·x on the
    // CPU, −E·(x − origin) in the shader: CPU potentials are shifted by E·origin to match.
    let e_u: physics::DVec3 = field
        .external
        .iter()
        .map(|ext| ext.sample(physics::DVec3::ZERO, 0.0).e)
        .sum();
    let shift = e_u.dot(scn.x0);
    MapShown {
        field,
        t,
        x0: scn.x0,
        t0,
        b_ref,
        q,
        m,
        shift,
    }
}

/// How far the GPU may sample a pixel from its centre, in pixels: it snaps the vertices to
/// a sub-pixel grid (`subPixelPrecisionBits`, 8 on the owner's Radeon RX 9070 XT under
/// Vulkan: 1/256 of a pixel; D3D12 requires 8, Vulkan only 4), so an interpolated position
/// is off by up to half a grid step. Measured: Jackson's cross section's potential map
/// matched the f64 field 0.0014 pixels along its gradient from the pixel's centre, three
/// neighbouring pixels alike (the map audit, `audit.rs`, 2026-12-01).
pub const RASTER_SNAP: f64 = 1.0 / 512.0;

/// How far a map's f32 value is from the physics' f64 one at a pixel, in units of what
/// would show (> 1: it shows); `k32` and `k64` are the map's contour variable (contours at
/// the integers; with `only_zero` a line at 0 alone, the turning line) at the pixel and at
/// its neighbours one pixel along x and along y. What shows: a contour or the line
/// displaced by a pixel, a speckle of half the pixel-to-pixel change, the colour
/// `tanh(k/6)` by 2e-3 (a quarter of an 8-bit step of its 0.55 range). A displacement or a
/// speckle shows only where a contour lies within its reach (the difference and two
/// pixels' change of the nearest level): elsewhere both values colour the pixel alike.
/// Where the contours crowd closer than 4 pixels the shader fades them out, and only the
/// colour counts. `allow_px`: how far from the centre the f32 value may have been
/// sampled (0 when both are evaluated at the same point; `RASTER_SNAP` for the GPU's own
/// values): the f64 reference is then the nearest within that distance, by the
/// pixel-to-pixel change (where the colour crosses its band within a fraction of a pixel,
/// 1/512 of a pixel is several colour steps).
#[must_use]
pub fn shows_at(k32: [f64; 3], k64: [f64; 3], only_zero: bool, allow_px: f64) -> f64 {
    shows_shaded(k32, k64, only_zero, allow_px, Shade::Tanh)
}

/// How a map with contours colours its contour variable `k` (contours at the integers).
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Shade {
    /// The potential and magnetic maps: `tanh(k/6)` (`potential_colour_of`,
    /// `magnetic_colour_of`), a quarter of an 8-bit step of its 0.55 range ~2e-3.
    Tanh,
    /// The electric map (`electric_colour_of`): `k = 4 log₁₀(|E|/e_ref)`, the colour linear
    /// in it over `range` decades below the unit (red 0.70 over them), its contours only
    /// above them; `|E|/e_ref` taken at least 1e-6 (the shader's floor).
    Log { range: f64 },
}

impl Shade {
    /// The colour at `k`, in units of what shows (a quarter of an 8-bit step).
    fn quarter_steps(self, k: f64) -> f64 {
        match self {
            Self::Tanh => libm::tanh(k / 6.0) / 2e-3,
            Self::Log { range } => {
                ((k.max(-24.0) / 4.0 + range) / range).clamp(0.0, 1.0) * 0.70 * 1020.0
            }
        }
    }

    /// The lowest contour drawn.
    fn lowest(self) -> f64 {
        match self {
            Self::Tanh => f64::NEG_INFINITY,
            Self::Log { range } => -4.0 * range,
        }
    }
}

/// `shows_at` for a map shaded by `shade`.
#[must_use]
pub fn shows_shaded(
    k32: [f64; 3],
    k64: [f64; 3],
    only_zero: bool,
    allow_px: f64,
    shade: Shade,
) -> f64 {
    // The electric map's floor (`max(e, 1e-6)`): below it the values show alike.
    let floor = |k: [f64; 3]| match shade {
        Shade::Tanh => k,
        Shade::Log { .. } => k.map(|v| if v.is_nan() { v } else { v.max(-24.0) }),
    };
    let (k32, k64) = (floor(k32), floor(k64));
    let (a32, a64) = (k32[0], k64[0]);
    let (dx32, dx64) = (k32[1] - a32, k64[1] - a64);
    let (dy32, dy64) = (k32[2] - a32, k64[2] - a64);
    let fw = dx64.abs() + dy64.abs();
    let allow = if fw.is_finite() { allow_px * fw } else { 0.0 };
    let near = if a32.is_nan() {
        a32
    } else {
        a32.clamp(a64 - allow, a64 + allow)
    };
    let colour = if only_zero {
        0.0
    } else {
        (shade.quarter_steps(a32) - shade.quarter_steps(near)).abs()
    };
    // Crowded contours fade out; the turning line is always drawn.
    if (!only_zero && fw > 0.25) || !fw.is_finite() {
        return colour;
    }
    let noise = (dx32 - dx64).abs() + (dy32 - dy64).abs();
    let reach = (a32 - a64).abs() + noise + 2.0 * fw;
    let level = if only_zero { 0.0 } else { libm::round(a64) };
    if (a64 - level).abs() > reach || level < shade.lowest() {
        return colour;
    }
    let shift = (a32 - near).abs() / (fw + 1e-3);
    let speckle = noise / (0.5 * fw + 1e-3);
    colour.max(shift).max(speckle)
}

/// A grid map's colour (`potential.wgsl`, `grid_colour`) at `v`, the value in units of the
/// colour's unit: signed (`magnetic`: orange out of the plane, teal into it) or a
/// magnitude, on a logarithmic scale over `range` decades below the unit.
#[must_use]
pub fn grid_colour(v: f64, magnetic: bool, range: f64) -> [f64; 3] {
    let range = range.max(0.1);
    let l = libm::log10(v.abs().max(1e-12));
    let k = ((l + range) / range).clamp(0.0, 1.0);
    let tint = if !magnetic {
        [0.75, 0.55, 0.15]
    } else if v > 0.0 {
        [0.85, 0.45, 0.10]
    } else {
        [0.05, 0.60, 0.65]
    };
    tint.map(|t| k * t)
}

/// How far a grid map's f32 value is from its f64 one, in units of what shows (a quarter of
/// an 8-bit step of the colour, the largest channel's): `v32`, `v64` at the pixel and its
/// neighbours along x and y, as `shows_at` takes them (the reference the nearest f64 value
/// within `allow_px` pixels). The map has no contours: only its colour shows.
#[must_use]
pub fn grid_shows(v32: [f64; 3], v64: [f64; 3], magnetic: bool, range: f64, allow_px: f64) -> f64 {
    let (a32, a64) = (v32[0], v64[0]);
    if a32.is_nan() {
        return f64::INFINITY;
    }
    let fw = (v64[1] - a64).abs() + (v64[2] - a64).abs();
    let allow = if fw.is_finite() { allow_px * fw } else { 0.0 };
    let near = a32.clamp(a64 - allow, a64 + allow);
    let (c32, c64) = (
        grid_colour(a32, magnetic, range),
        grid_colour(near, magnetic, range),
    );
    (0..3)
        .map(|c| (c32[c] - c64[c]).abs() * 1020.0)
        .fold(0.0, f64::max)
}

/// Shader parameters and sources for one shot. The shader sums the potential `Φ` of the
/// static sources and the field `B_z / b_ref` of the magnetic ones (pre-scaled by
/// `1/b_ref`, with `b_ref = p / (|q| r_ref)` for the momentum `p` of the energy unit `T₀`,
/// or for a neutral particle with a magnetic moment `m`, `b_ref = T₀ / |m|`); the colours
/// show the shot's
/// `U/T₀ = (q Φ − m B_z)/T₀`. `Φ` is the potential of the flight's own field (its static
/// part): point charges, charge clouds, metal, electrodes, static antennas, and the
/// uniform stray field of the active disturbance, `−E·x` up to a constant (the shader's
/// zero is the launch point, which keeps its f32 values small).
///
/// The dark region is where every particle in `limits` is forbidden by energy
/// conservation: each group (one shot, or one beam) contributes the highest total energy
/// `E = T + U(x₀)` of its particles, and a point is dark only when `U > E` there for
/// every group. More than `MAX_LIMITS` groups: no dark region (never too large).
///
/// `t` is the flight time shown: a circuit's electrodes and coils and a ramped coil are
/// drawn as they are then (lab time `t` + the shot's launch time), as `LevelField::sample`
/// has them; until 2026-11-29 the map showed them at their bias for the whole flight (a
/// charging plate's potential never appeared).
#[allow(clippy::cast_possible_truncation, clippy::too_many_lines)]
pub fn params(
    scn: &Scenario<LevelField>,
    limits: &[Vec<Launch>],
    radii: (f64, f64, f64),
    mode: MapMode,
    energy_unit: f64,
    t: f64,
) -> (PotentialParams, Vec<[f32; 4]>) {
    let (charge_radius, magnet_radius, antenna_radius) = radii;
    let MapShown {
        field: f,
        t0,
        b_ref,
        q,
        m,
        shift,
        ..
    } = map_shown(scn, energy_unit, t);
    let (mut e_u, mut b_u) = (physics::DVec3::ZERO, 0.0);
    for ext in &f.external {
        let s = ext.sample(physics::DVec3::ZERO, 0.0);
        e_u += s.e;
        b_u += s.b.z;
    }
    let origin = scn.x0;
    let energy_at = |x: physics::DVec3, qx: f64, mx: f64| {
        let s = f.sample(x, t);
        qx * (s.phi + shift) - mx * s.b.z
    };
    // The circuit's and the ramps' state at the time shown.
    let t_lab = t + f.time_offset;
    let shifts = f
        .drives
        .as_ref()
        .map(|d| d.electrode_shifts(t_lab))
        .unwrap_or_default();
    let loop_kappa = |i: usize, l: &physics::magnetic::CircularLoop| {
        f.drives
            .as_ref()
            .and_then(|d| d.loop_strength(i, t_lab))
            .map_or_else(|| l.kappa_at(t_lab), |(k, _)| k)
    };
    let polygon_kappa = |i: usize, p: &physics::magnetic::PolygonCoil| {
        f.drives
            .as_ref()
            .and_then(|d| d.polygon_strength(i, t_lab))
            .map_or_else(|| p.kappa_at(t_lab), |(k, _)| k)
    };
    let mut out = PotentialParams {
        u_a: (energy_at(scn.x0, q, m) / t0) as f32,
        phi_weight: (q / t0) as f32,
        moment_weight: (-m * b_ref / t0) as f32,
        mode: match mode {
            MapMode::Potential => 0,
            MapMode::Magnetic | MapMode::Waves | MapMode::ParticleField | MapMode::Total => 1,
            MapMode::Electric | MapMode::EnergyFlow | MapMode::Current | MapMode::Heat => 2,
        },
        uniform: Vec4::new(e_u.x as f32, e_u.y as f32, (b_u / b_ref) as f32, 0.0),
        origin: Vec4::new(
            origin.x as f32,
            origin.y as f32,
            antenna_radius as f32,
            f.loops
                .first()
                .map(|l| l.wire_radius)
                .or_else(|| f.polygons.first().map(|p| p.wire_radius))
                .unwrap_or(0.1) as f32,
        ),
        ..PotentialParams::default()
    };
    let mut items = Items { out: Vec::new() };
    let mut push = |v: [f32; 4]| items.out.push(v);
    // Point charges (solid), then clouds.
    let (mut solid, mut clouds) = (0, 0);
    for (pos, qc, radius) in f.coulomb.sources() {
        if radius == 0.0 {
            push(v4(pos.x, pos.y, qc, charge_radius));
            solid += 1;
        }
    }
    for (pos, qc, radius) in f.coulomb.sources() {
        if radius > 0.0 {
            push(v4(pos.x, pos.y, qc, radius));
            clouds += 1;
        }
    }
    // Charges induced on metal spheres (display resolution), with their z.
    let mut induced = 0;
    for (pos, qc) in f.conductors.induced.charges() {
        push(v4(pos.x, pos.y, qc, pos.z));
        induced += 1;
    }
    for d in &f.dipoles {
        push(v4(
            d.position.x,
            d.position.y,
            d.moment.z / b_ref,
            magnet_radius,
        ));
    }
    for (i, l) in f.loops.iter().enumerate() {
        push(v4(
            l.center.x,
            l.center.y,
            l.radius,
            loop_kappa(i, l) / b_ref,
        ));
    }
    let mut segments = 0;
    for (k, poly) in f.polygons.iter().enumerate() {
        let kappa = polygon_kappa(k, poly);
        let v = &poly.vertices;
        for i in 0..v.len() {
            let (a, b) = (v[i], v[(i + 1) % v.len()]);
            push(v4(a.x, a.y, b.x, b.y));
            push(v4(kappa / b_ref, 0.0, 0.0, 0.0));
            segments += 1;
        }
    }
    for a in &f.antennas {
        let (p, _, _) = a.moment(0.0);
        push(v4(a.position.x, a.position.y, p.x, p.y));
    }
    let (mut panels, mut largest) = (0, 0.0_f64);
    for (t, s) in f.electrodes.panels_shifted(&shifts) {
        let c = t.centroid();
        push(v4(c.x, c.y, c.z, s * t.area()));
        push(v4(t.a.x, t.a.y, t.a.z, s));
        push(v4(t.b.x, t.b.y, t.b.z, t.size()));
        push(v4(t.c.x, t.c.y, t.c.z, t.area()));
        largest = largest.max(t.size());
        panels += 1;
    }
    let mut ferrite_panels = 0;
    for (t, s) in f.ferrites.panels() {
        let c = t.centroid();
        let s = s / b_ref;
        push(v4(c.x, c.y, c.z, s * t.area()));
        push(v4(t.a.x, t.a.y, t.a.z, s));
        push(v4(t.b.x, t.b.y, t.b.z, t.size()));
        push(v4(t.c.x, t.c.y, t.c.z, t.area()));
        largest = largest.max(t.size());
        ferrite_panels += 1;
    }
    if panels + ferrite_panels > 0 {
        out.panel_far = (PANEL_FAR * largest) as f32;
    }
    out.ferrite_panels = count(ferrite_panels);
    out.counts = UVec4::new(
        count(solid),
        count(clouds),
        count(induced),
        count(f.dipoles.len()),
    );
    out.counts2 = UVec4::new(
        count(f.loops.len()),
        count(segments),
        count(f.antennas.len()),
        count(panels),
    );
    if limits.len() <= MAX_LIMITS {
        for (i, group) in limits.iter().enumerate() {
            // Highest total energy of the group, in units of its highest kinetic energy.
            let (mut e, mut t) = (f64::NEG_INFINITY, 1e-300_f64);
            let (mut qg, mut mg) = (0.0, 0.0);
            for l in group {
                let kin = physics::dynamics::Kinematics::new(l.particle.mass, scn.c);
                let tk = kin.kinetic_energy(l.p0);
                (qg, mg) = (l.particle.charge, l.particle.moment);
                e = e.max(tk + energy_at(l.x0, qg, mg));
                t = t.max(tk);
            }
            out.limits[i] = Vec4::new(
                (qg / t) as f32,
                (-mg * b_ref / t) as f32,
                (e / t) as f32,
                0.0,
            );
        }
        out.limit_count = count(limits.len());
    }
    (out, items.out)
}

/// Shader parameters and sources for a tube level's field map (mode 3): the snapshot of
/// its electromagnetic field (`em.rs`), B_z (`magnetic`) or the Poynting vector's
/// magnitude, coloured on a log scale over `decades` below `scale`; the particles' glow
/// over it as on the potential map (`tube_params`).
#[allow(clippy::cast_possible_truncation, clippy::too_many_arguments)]
pub fn tube_field_params(
    run: &level::tube::TubeRun,
    frame: &level::tube::TubeFrame,
    applied: crate::map_cells::Applied,
    cathode: usize,
    snapshot: &crate::em::EmSnapshot,
    magnetic: bool,
    scale: f64,
    decades: f64,
    glow: bool,
) -> (PotentialParams, Vec<[f32; 4]>) {
    let (mut params, mut items) = tube_params(
        run, frame, applied, cathode, -1.0, false, 1.0, 1.0, decades, glow,
    );
    items.extend(snapshot.samples.iter().map(|s| [s[0], s[1], s[2], 0.0]));
    params.mode = 3;
    params.grid = Vec4::new(
        snapshot.origin.0 as f32,
        snapshot.origin.1 as f32,
        snapshot.spacing as f32,
        scale as f32,
    );
    params.grid_n = UVec4::new(
        u32::try_from(snapshot.nx).unwrap_or(0),
        u32::try_from(snapshot.ny).unwrap_or(0),
        u32::from(!magnetic),
        (decades as f32).to_bits(),
    );
    (params, items)
}

#[cfg(test)]
pub(crate) mod tests {
    use super::*;

    /// The tube map's rounding (CLAUDE.md, agreement with what is known independently: far
    /// from its sources a field is the coarse-grained source's, smooth): Plasma resonance's
    /// frame, its 6400 heavy carriers and their background summed as the shader sums the line
    /// charges (the cells' walk, `map_cells`), in f32, against the same cells in f64
    /// (`MapCells::field`), at points in vacuum and in the plate and their neighbouring
    /// pixels (0.003 apart). Required (set before measuring, from what shows): the potential
    /// within 2e-3 (~1e-4 of its colour range, unseen at 1.5 decades of gain), the electric
    /// map's field within 10 % of the f64 field (a few per cent of its log scale). The
    /// carriers sent before their background (the order until 2026-11-28) put the potential
    /// ~0.02 off and the field in vacuum, differenced over 0.04 as the shader then did, off
    /// by about its size (`prototypes/map_rounding/f32_map.py`); interleaved, the difference
    /// was still 11 % off a weak far field, so the shader sums the field term by term
    /// (`tube_field`), as here.
    #[test]
    fn tube_map_rounding_stays_below_what_shows() {
        let path = concat!(
            env!("CARGO_MANIFEST_DIR"),
            "/../../levels/128_plasma_resonance.json"
        );
        let level = level::Level::from_json(&std::fs::read_to_string(path).unwrap()).unwrap();
        let run = level.tube_run(&level.reference_solution, 1, 0.1);
        let raw = run.frames.last().unwrap();
        let spec = level.tube.as_ref().unwrap();
        let applied = crate::map_cells::Applied::at(&run, raw.t);
        let (params, items) = tube_params(
            &run,
            raw,
            applied,
            spec.cathode,
            -1.0,
            false,
            1.0,
            1.0,
            1.5,
            true,
        );
        let first = 2 * params.line_segments as usize;
        let charges = &items[first..first + params.line_charges as usize];
        let far = params.reference.w;
        let cells = crate::map_cells::MapCells::new(&run, raw);
        let (mut worst_phi, mut worst_e) = (0.0_f64, 0.0_f64);
        // In vacuum around the plate (8..24 by 7..23) and inside it.
        for (x0, y0) in [
            (2.0, 15.0),
            (4.0, 3.0),
            (30.0, 28.0),
            (16.0, 27.0),
            (16.0, 15.0),
            (12.0, 10.0),
        ] {
            for k in 0..4 {
                let x = x0 + 0.003 * f64::from(k);
                #[allow(clippy::cast_possible_truncation)]
                let (xf, yf) = (x as f32, y0 as f32);
                let phi32 = tube_charges_potential_f32(charges, [xf, yf], 1.0, far);
                let a = tube_charges_field_f32(charges, [xf, yf], far, (0.0, 0.0));
                let (phi64, b) = cells.field([x, y0]);
                worst_phi = worst_phi.max((f64::from(phi32) - phi64).abs());
                let off = (f64::from(a.0) - b[0]).hypot(f64::from(a.1) - b[1]);
                worst_e = worst_e.max(off / b[0].hypot(b[1]).max(0.05));
            }
        }
        println!(
            "the map's f32 potential off by at most {worst_phi:.2e}, its field by {:.2} %",
            100.0 * worst_e
        );
        assert!(worst_phi < 2e-3, "the potential's rounding {worst_phi:.2e}");
        assert!(
            worst_e < 0.1,
            "the field's rounding {:.1} %",
            100.0 * worst_e
        );
    }

    fn cmul32(a: [f32; 2], b: [f32; 2]) -> [f32; 2] {
        [a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0]]
    }

    /// `ln_r2`, `w_atan` and `rect_f`, `rect_fu` of potential.wgsl.
    fn ln_r2_f32(u: f32, v: f32) -> f32 {
        let r2 = u * u + v * v;
        if r2 > 0.0 { libm::logf(r2) } else { 0.0 }
    }
    fn w_atan_f32(w: f32, z: f32) -> f32 {
        if w == 0.0 {
            0.0
        } else {
            w * libm::atanf(z / w)
        }
    }
    fn rect_f_f32(u: f32, v: f32) -> f32 {
        u * v * ln_r2_f32(u, v) - 3.0 * u * v + u * w_atan_f32(u, v) + v * w_atan_f32(v, u)
    }
    /// `rect_closed_rel`, `rect_series_rel` and `rect_potential_rel` of potential.wgsl.
    fn rect_closed_rel_f32(p: [f32; 2], lo: [f32; 2], hi: [f32; 2], rc2: f32) -> f32 {
        let (ua, ub) = (p[0] - hi[0], p[0] - lo[0]);
        let (va, vb) = (p[1] - hi[1], p[1] - lo[1]);
        let sum = rect_f_f32(ub, vb) - rect_f_f32(ua, vb) - rect_f_f32(ub, va) + rect_f_f32(ua, va);
        (hi[0] - lo[0]) * (hi[1] - lo[1]) * libm::logf(rc2) - sum
    }
    fn rect_series_rel_f32(z: [f32; 2], h: [f32; 2], rc2: f32) -> f32 {
        let z2 = z[0] * z[0] + z[1] * z[1];
        let zi = [z[0] / z2, -z[1] / z2];
        let w = cmul32(zi, zi);
        let c = cmul32(h, h);
        let (mut cp, mut wp, mut s) = (c, [1.0_f32, 0.0], 0.0_f32);
        for j in 1..=8_u16 {
            cp = cmul32(cp, c);
            wp = cmul32(wp, w);
            let k = f32::from(2 * j);
            s += cp[1] * wp[0] / (k * (k + 1.0) * (k + 2.0));
        }
        4.0 * h[0] * h[1] * libm::logf(rc2 / z2) + 8.0 * s
    }
    fn rect_potential_rel_f32(p: [f32; 2], lo: [f32; 2], hi: [f32; 2], rc2: f32) -> f32 {
        let h = [0.5 * (hi[0] - lo[0]), 0.5 * (hi[1] - lo[1])];
        let c = [lo[0] + h[0], lo[1] + h[1]];
        let z = [p[0] - c[0], p[1] - c[1]];
        if z[0] * z[0] + z[1] * z[1] >= 4.0 * (h[0] * h[0] + h[1] * h[1]) {
            return rect_series_rel_f32(z, h, rc2);
        }
        let q = [0.5 * h[0], 0.5 * h[1]];
        let mut s = 0.0_f32;
        for k in 0..4_u32 {
            let cq = [
                c[0] + if k & 1 == 1 { q[0] } else { -q[0] },
                c[1] + if k & 2 == 2 { q[1] } else { -q[1] },
            ];
            let zq = [p[0] - cq[0], p[1] - cq[1]];
            if zq[0] * zq[0] + zq[1] * zq[1] >= 4.0 * (q[0] * q[0] + q[1] * q[1]) {
                s += rect_series_rel_f32(zq, q, rc2);
            } else {
                s += rect_closed_rel_f32(
                    p,
                    [cq[0] - q[0], cq[1] - q[1]],
                    [cq[0] + q[0], cq[1] + q[1]],
                    rc2,
                );
            }
        }
        s
    }
    fn rect_fu_f32(u: f32, v: f32) -> f32 {
        v * ln_r2_f32(u, v) - 2.0 * v + 2.0 * w_atan_f32(u, v)
    }

    /// The line charges' part of `tube_potential` (potential.wgsl) in f32 as the shader sums
    /// it, by the cells' walk: groups and cells against their headers' references, a near
    /// cell's charges (rods of radius ε, background rectangles) against its own, a far cell
    /// by its multipoles.
    fn tube_charges_potential_f32(charges: &[[f32; 4]], p: [f32; 2], r02: f32, far: f32) -> f32 {
        let cm = crate::map_cells::CELL_HEADER - 1;
        let mut rm2 = 1.0_f32;
        let (mut groups, mut cells, mut members) = (0.0_f32, 0.0_f32, 0.0_f32);
        let mut i = 0;
        while i < charges.len() {
            let c = charges[i];
            let d = [p[0] - c[0], p[1] - c[1]];
            let r2 = d[0] * d[0] + d[1] * d[1];
            if c[3] < -1e29 {
                rm2 = r2.max(1e-6);
                groups -= c[2] * libm::logf(rm2 / r02);
                i += 1;
                continue;
            }
            #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
            let n = (-c[3]) as usize - 1;
            let rc2 = r2.max(0.0625);
            cells -= c[2] * libm::logf(rc2 / rm2);
            if d[0].abs().max(d[1].abs()) > far {
                let inv = [d[0] / r2, -d[1] / r2];
                let mut dk = inv;
                let mut s = 0.0_f32;
                for m in 0..cm {
                    let a = charges[i + 1 + m];
                    #[allow(clippy::cast_precision_loss)]
                    let k = (2 * m + 1) as f32;
                    s += cmul32([a[0], a[1]], dk)[0] / k;
                    dk = cmul32(dk, inv);
                    s += cmul32([a[2], a[3]], dk)[0] / (k + 1.0);
                    dk = cmul32(dk, inv);
                }
                members += 2.0 * s;
            } else {
                let start = i + 1 + cm;
                let mut s = 0.0_f32;
                let mut j = 0;
                while j < n {
                    let q = charges[start + j];
                    if q[3] > 0.0 {
                        let (dx, dy) = (p[0] - q[0], p[1] - q[1]);
                        let r2 = dx * dx + dy * dy;
                        if r2 >= q[3] {
                            s -= q[2] * libm::logf(r2 / rc2);
                        } else {
                            s -= q[2] * (libm::logf(q[3] / rc2) - 1.0 + r2 / q[3]);
                        }
                        j += 1;
                    } else {
                        let hi = charges[start + j + 1];
                        s += q[2] * rect_potential_rel_f32(p, [q[0], q[1]], [hi[0], hi[1]], rc2);
                        j += 2;
                    }
                }
                members += s;
            }
            i += 1 + cm + n;
        }
        members + cells + groups
    }

    /// The line charges' part of `tube_field` (potential.wgsl) in f32, added to `e` (the
    /// segments' field before them).
    fn tube_charges_field_f32(
        charges: &[[f32; 4]],
        p: [f32; 2],
        far: f32,
        e: (f32, f32),
    ) -> (f32, f32) {
        let cm = crate::map_cells::CELL_HEADER - 1;
        let (mut ex, mut ey) = e;
        let mut i = 0;
        while i < charges.len() {
            let c = charges[i];
            if c[3] < -1e29 {
                i += 1;
                continue;
            }
            #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
            let n = (-c[3]) as usize - 1;
            let d = [p[0] - c[0], p[1] - c[1]];
            if d[0].abs().max(d[1].abs()) > far {
                let r2 = d[0] * d[0] + d[1] * d[1];
                let inv = [d[0] / r2, -d[1] / r2];
                let mut s = [2.0 * c[2] * inv[0], 2.0 * c[2] * inv[1]];
                let mut dk = cmul32(inv, inv);
                for m in 0..cm {
                    let a = charges[i + 1 + m];
                    let t = cmul32([a[0], a[1]], dk);
                    s = [s[0] + 2.0 * t[0], s[1] + 2.0 * t[1]];
                    dk = cmul32(dk, inv);
                    let t = cmul32([a[2], a[3]], dk);
                    s = [s[0] + 2.0 * t[0], s[1] + 2.0 * t[1]];
                    dk = cmul32(dk, inv);
                }
                ex += s[0];
                ey += -s[1];
            } else {
                let start = i + 1 + cm;
                let (mut sx, mut sy) = (0.0_f32, 0.0_f32);
                let mut j = 0;
                while j < n {
                    let q = charges[start + j];
                    if q[3] > 0.0 {
                        let (dx, dy) = (p[0] - q[0], p[1] - q[1]);
                        let w = q[2] * 2.0;
                        let m = (dx * dx + dy * dy).max(q[3]);
                        sx += w * dx / m;
                        sy += w * dy / m;
                        j += 1;
                    } else {
                        let hi = charges[start + j + 1];
                        let (ua, ub) = (p[0] - hi[0], p[0] - q[0]);
                        let (va, vb) = (p[1] - hi[1], p[1] - q[1]);
                        let fx = rect_fu_f32(ub, vb) - rect_fu_f32(ua, vb) - rect_fu_f32(ub, va)
                            + rect_fu_f32(ua, va);
                        let fy = rect_fu_f32(vb, ub) - rect_fu_f32(vb, ua) - rect_fu_f32(va, ub)
                            + rect_fu_f32(va, ua);
                        sx += q[2] * fx;
                        sy += q[2] * fy;
                        j += 2;
                    }
                }
                ex += sx;
                ey += sy;
            }
            i += 1 + cm + n;
        }
        (ex, ey)
    }

    /// `potential_3d` of potential.wgsl, in f32 as the shader sums it (sqrt, log and atan
    /// correctly rounded or nearly: the GPU's are within a few ulp, atan within 4096).
    #[allow(clippy::many_single_char_names)]
    fn potential_3d_f32(params: &PotentialParams, items: &[[f32; 4]], p: [f32; 2]) -> f32 {
        let dist =
            |a: [f32; 2], b: [f32; 2]| ((a[0] - b[0]).powi(2) + (a[1] - b[1]).powi(2)).sqrt();
        let (solid, clouds, induced) = (
            params.counts.x as usize,
            params.counts.y as usize,
            params.counts.z as usize,
        );
        let first_magnet = solid + clouds + induced;
        let first_loop = first_magnet + params.counts.w as usize;
        let first_segment = first_loop + params.counts2.x as usize;
        let first_antenna = first_segment + 2 * params.counts2.y as usize;
        let first_panel = first_antenna + params.counts2.z as usize;
        let mut phi = 0.0_f32;
        for c in &items[..solid] {
            phi += c[2] / dist(p, [c[0], c[1]]).max(1e-4);
        }
        for c in &items[solid..solid + clouds] {
            let r = dist(p, [c[0], c[1]]);
            if r < c[3] {
                phi += c[2] * (3.0 * c[3] * c[3] - r * r) / (2.0 * c[3] * c[3] * c[3]);
            } else {
                phi += c[2] / r;
            }
        }
        for c in &items[solid + clouds..first_magnet] {
            let (dx, dy) = (p[0] - c[0], p[1] - c[1]);
            phi += c[2] / (dx * dx + dy * dy + c[3] * c[3]).sqrt().max(1e-4);
        }
        for a in &items[first_antenna..first_panel] {
            let (dx, dy) = (p[0] - a[0], p[1] - a[1]);
            let r = (dx * dx + dy * dy).sqrt().max(1e-4);
            phi += (dx * a[2] + dy * a[3]) / (r * r * r);
        }
        let v3 = |v: [f32; 4]| [v[0], v[1], v[2]];
        let sub = |a: [f32; 3], b: [f32; 3]| [a[0] - b[0], a[1] - b[1], a[2] - b[2]];
        let dot = |a: [f32; 3], b: [f32; 3]| a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
        let len = |a: [f32; 3]| dot(a, a).sqrt();
        let r3 = [p[0], p[1], 0.0];
        for i in 0..params.counts2.w as usize {
            let k = first_panel + 4 * i;
            let cq = items[k];
            let dc = len(sub(r3, v3(cq)));
            if dc > params.panel_far {
                phi += 2.0 * cq[3] / dc;
                continue;
            }
            let (ta, tb, tc) = (items[k + 1], items[k + 2], items[k + 3]);
            let (a, b, c) = (v3(ta), v3(tb), v3(tc));
            if dc < 2.0 * tb[3] {
                phi += 2.0 * ta[3] * panel_potential_f32(r3, a, b, c);
            } else {
                let w = |x: f32, y: f32, z: f32| {
                    [
                        (x * a[0] + y * b[0] + z * c[0]) / 6.0,
                        (x * a[1] + y * b[1] + z * c[1]) / 6.0,
                        (x * a[2] + y * b[2] + z * c[2]) / 6.0,
                    ]
                };
                let (y1, y2, y3) = (w(4.0, 1.0, 1.0), w(1.0, 4.0, 1.0), w(1.0, 1.0, 4.0));
                let s = 1.0 / len(sub(r3, y1)) + 1.0 / len(sub(r3, y2)) + 1.0 / len(sub(r3, y3));
                phi += 2.0 * ta[3] * tc[3] * s / 3.0;
            }
        }
        phi - params.uniform.x * (p[0] - params.origin.x)
            - params.uniform.y * (p[1] - params.origin.y)
    }

    /// `panel_potential` of potential.wgsl in f32.
    fn panel_potential_f32(r: [f32; 3], a: [f32; 3], b: [f32; 3], c: [f32; 3]) -> f32 {
        let sub = |a: [f32; 3], b: [f32; 3]| [a[0] - b[0], a[1] - b[1], a[2] - b[2]];
        let dot = |a: [f32; 3], b: [f32; 3]| a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
        let cross = |a: [f32; 3], b: [f32; 3]| {
            [
                a[1] * b[2] - a[2] * b[1],
                a[2] * b[0] - a[0] * b[2],
                a[0] * b[1] - a[1] * b[0],
            ]
        };
        let len = |a: [f32; 3]| dot(a, a).sqrt();
        let norm = |a: [f32; 3]| {
            let l = len(a);
            [a[0] / l, a[1] / l, a[2] / l]
        };
        let n = norm(cross(sub(b, a), sub(c, a)));
        let h = dot(n, sub(r, a));
        let abs_h = h.abs();
        let rho = [r[0] - n[0] * h, r[1] - n[1] * h, r[2] - n[2] * h];
        let (mut pot, mut beta) = (0.0_f32, 0.0_f32);
        for (p, q) in [(a, b), (b, c), (c, a)] {
            let l = norm(sub(q, p));
            let m = cross(l, n);
            let p0 = dot(sub(p, rho), m);
            let l_minus = dot(sub(p, rho), l);
            let l_plus = dot(sub(q, rho), l);
            let r_minus = len(sub(r, p));
            let r_plus = len(sub(r, q));
            let r0_sq = p0 * p0 + h * h;
            if r0_sq > 1e-12 * (r_minus * r_minus + r_plus * r_plus) {
                let f = if l_minus >= 0.0 {
                    libm::logf((r_plus + l_plus) / (r_minus + l_minus))
                } else if l_plus <= 0.0 {
                    libm::logf((r_minus - l_minus) / (r_plus - l_plus))
                } else {
                    libm::logf((r_plus + l_plus) * (r_minus - l_minus) / r0_sq)
                };
                pot += p0 * f;
                let ap = p0 * l_plus / (r0_sq + abs_h * r_plus);
                let am = p0 * l_minus / (r0_sq + abs_h * r_minus);
                beta += libm::atan2f(ap - am, 1.0 + ap * am);
            }
        }
        pot - abs_h * beta
    }

    /// `magnetic_field` of potential.wgsl in f32 (B_z / b_ref).
    fn magnetic_field_f32(params: &PotentialParams, items: &[[f32; 4]], p: [f32; 2]) -> f32 {
        let first_magnet = (params.counts.x + params.counts.y + params.counts.z) as usize;
        let first_loop = first_magnet + params.counts.w as usize;
        let first_segment = first_loop + params.counts2.x as usize;
        let dist =
            |a: [f32; 2], b: [f32; 2]| ((a[0] - b[0]).powi(2) + (a[1] - b[1]).powi(2)).sqrt();
        let mut b = params.uniform.z;
        for m in &items[first_magnet..first_loop] {
            let r = dist(p, [m[0], m[1]]).max(1e-3);
            b -= m[2] / (r * r * r);
        }
        for l in &items[first_loop..first_segment] {
            let a = l[2];
            let rho = dist(p, [l[0], l[1]]);
            let alpha2 = ((a - rho) * (a - rho)).max(1e-8);
            let beta2 = (a + rho) * (a + rho);
            let (k, e) = elliptic_ke_f32(4.0 * a * rho / beta2, alpha2 / beta2);
            b += 2.0 * l[3] / (alpha2 * beta2.sqrt()) * ((a * a - rho * rho) * e + alpha2 * k);
        }
        for i in 0..params.counts2.y as usize {
            let s = items[first_segment + 2 * i];
            let kappa = items[first_segment + 2 * i + 1][0];
            let (ra, rb) = ([s[0] - p[0], s[1] - p[1]], [s[2] - p[0], s[3] - p[1]]);
            let (la, lb) = (
                (ra[0] * ra[0] + ra[1] * ra[1]).sqrt(),
                (rb[0] * rb[0] + rb[1] * rb[1]).sqrt(),
            );
            let cross_z = ra[0] * rb[1] - ra[1] * rb[0];
            let denom = (la * lb * (la * lb + ra[0] * rb[0] + ra[1] * rb[1])).max(1e-12);
            b += kappa * cross_z * (la + lb) / denom;
        }
        let first_antenna = first_segment + 2 * params.counts2.y as usize;
        let first_ferrite =
            first_antenna + params.counts2.z as usize + 4 * params.counts2.w as usize;
        let r3 = [p[0], p[1], 0.0_f32];
        let len = |a: [f32; 3]| (a[0] * a[0] + a[1] * a[1] + a[2] * a[2]).sqrt();
        let sub = |a: [f32; 3], b: [f32; 3]| [a[0] - b[0], a[1] - b[1], a[2] - b[2]];
        let v3 = |v: [f32; 4]| [v[0], v[1], v[2]];
        for i in 0..params.ferrite_panels as usize {
            let k = first_ferrite + 4 * i;
            let cq = items[k];
            let dc = len(sub(r3, v3(cq)));
            if dc > params.panel_far {
                b -= 2.0 * cq[3] * cq[2] / (dc * dc * dc);
                continue;
            }
            let (ta, tb, tc) = (items[k + 1], items[k + 2], items[k + 3]);
            let (pa, pb, pc) = (v3(ta), v3(tb), v3(tc));
            if dc < 2.0 * tb[3] {
                b -= 2.0 * ta[3] * panel_grad_z_f32(r3, pa, pb, pc);
            } else {
                let w = |x: f32, y: f32, z: f32| {
                    [
                        (x * pa[0] + y * pb[0] + z * pc[0]) / 6.0,
                        (x * pa[1] + y * pb[1] + z * pc[1]) / 6.0,
                        (x * pa[2] + y * pb[2] + z * pc[2]) / 6.0,
                    ]
                };
                let mut s = 0.0_f32;
                for y in [w(4.0, 1.0, 1.0), w(1.0, 4.0, 1.0), w(1.0, 1.0, 4.0)] {
                    let d = len(sub(r3, y));
                    s += y[2] / (d * d * d);
                }
                b -= 2.0 * ta[3] * tc[3] * s / 3.0;
            }
        }
        b
    }

    /// `panel_grad_z` of potential.wgsl in f32.
    fn panel_grad_z_f32(r: [f32; 3], a: [f32; 3], b: [f32; 3], c: [f32; 3]) -> f32 {
        let sub = |a: [f32; 3], b: [f32; 3]| [a[0] - b[0], a[1] - b[1], a[2] - b[2]];
        let dot = |a: [f32; 3], b: [f32; 3]| a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
        let cross = |a: [f32; 3], b: [f32; 3]| {
            [
                a[1] * b[2] - a[2] * b[1],
                a[2] * b[0] - a[0] * b[2],
                a[0] * b[1] - a[1] * b[0],
            ]
        };
        let len = |a: [f32; 3]| dot(a, a).sqrt();
        let norm = |a: [f32; 3]| {
            let l = len(a);
            [a[0] / l, a[1] / l, a[2] / l]
        };
        let n = norm(cross(sub(b, a), sub(c, a)));
        let h = dot(n, sub(r, a));
        let abs_h = h.abs();
        let rho = [r[0] - n[0] * h, r[1] - n[1] * h, r[2] - n[2] * h];
        let (mut gz, mut beta) = (0.0_f32, 0.0_f32);
        for (p, q) in [(a, b), (b, c), (c, a)] {
            let l = norm(sub(q, p));
            let m = cross(l, n);
            let p0 = dot(sub(p, rho), m);
            let l_minus = dot(sub(p, rho), l);
            let l_plus = dot(sub(q, rho), l);
            let r_minus = len(sub(r, p));
            let r_plus = len(sub(r, q));
            let r0_sq = p0 * p0 + h * h;
            if r0_sq > 1e-12 * (r_minus * r_minus + r_plus * r_plus) {
                let f = if l_minus >= 0.0 {
                    libm::logf((r_plus + l_plus) / (r_minus + l_minus))
                } else if l_plus <= 0.0 {
                    libm::logf((r_minus - l_minus) / (r_plus - l_plus))
                } else {
                    libm::logf((r_plus + l_plus) * (r_minus - l_minus) / r0_sq)
                };
                gz -= m[2] * f;
                let ap = p0 * l_plus / (r0_sq + abs_h * r_plus);
                let am = p0 * l_minus / (r0_sq + abs_h * r_minus);
                beta += libm::atan2f(ap - am, 1.0 + ap * am);
            }
        }
        let sign = if h > 0.0 {
            1.0
        } else if h < 0.0 {
            -1.0
        } else {
            0.0
        };
        gz - n[2] * sign * beta
    }

    /// `elliptic_ke` of potential.wgsl in f32.
    fn elliptic_ke_f32(m: f32, m1: f32) -> (f32, f32) {
        let (mut a, mut b, mut c) = (1.0_f32, m1.sqrt(), m.sqrt());
        let mut sum = 0.5 * c * c;
        let mut p = 0.5_f32;
        for _ in 0..12 {
            let an = 0.5 * (a + b);
            let bn = (a * b).sqrt();
            c = 0.5 * (a - b);
            a = an;
            b = bn;
            p *= 2.0;
            sum += p * c * c;
        }
        let k = std::f32::consts::PI / (2.0 * a);
        (k, k * (1.0 - sum))
    }

    /// A measured value PHYSICS.md quotes (DEC-22, as the physics tests' `common::measured`):
    /// written to `target/measured/<id>` to `digits` significant digits, from where
    /// `python scripts/measured.py update` puts it between the document's markers.
    pub(crate) fn measured(id: &str, value: f64, digits: usize) {
        let dir = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../../target/measured");
        let sci = format!("{:.*e}", digits.saturating_sub(1), value);
        let exp: i32 = sci
            .split('e')
            .nth(1)
            .and_then(|e| e.parse().ok())
            .unwrap_or(0);
        let text = if (-3..4).contains(&exp) {
            #[allow(
                clippy::cast_possible_truncation,
                clippy::cast_possible_wrap,
                clippy::cast_sign_loss
            )]
            let decimals = (digits as i32 - 1 - exp).max(0) as usize;
            format!("{value:.decimals$}")
        } else {
            sci
        };
        if std::fs::create_dir_all(&dir).is_ok() {
            let _ = std::fs::write(dir.join(id), text);
        }
    }

    /// The particle levels' maps against the physics (CLAUDE.md: every shown result agrees
    /// with what is known independently, here the f64 field the flight flies in,
    /// `LevelField::sample`): for every shipped particle level and flight, the potential map
    /// (U/T₀ with its contours every quarter and the turning line) and the magnetic map
    /// (B_z/b_ref, contours every quarter), the shader's sums emulated in f32
    /// (`potential_3d_f32`, `magnetic_field_f32`) from `params`' items at the preview
    /// resolution the map uses once the flight is in, at points on a 50 × 50 grid over the
    /// board outside the solids. A level whose field changes in time (a circuit, a ramp) is
    /// checked at the launch and at a quarter and a half of `t_max`. Required (set from what
    /// shows, before measuring): `shows` below 1 everywhere: no contour or turning line a
    /// pixel (0.01 cells, a zoomed view) off, no speckle, no colour off by a quarter of an
    /// 8-bit step. It found (2026-11-29): the display mesh's electrodes up to 14 pixels off
    /// the flight's next to them, the ferrites missing from the magnetic map (680), a
    /// circuit's electrodes shown at their bias all flight long (3000), NaN on an
    /// electrode's edge (the physics' `Panel::integrals`).
    #[test]
    #[allow(clippy::cast_precision_loss)]
    fn particle_maps_agree_with_the_physics() {
        let dir = std::path::PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../levels");
        let mut paths: Vec<_> = std::fs::read_dir(&dir)
            .unwrap()
            .map(|e| e.unwrap().path())
            .filter(|p| level::is_level_file(p))
            .collect();
        paths.sort();
        let (mut worst, mut failures, mut checked) = ((0.0_f64, String::new()), Vec::new(), 0);
        for path in paths {
            let name = path.file_stem().unwrap().to_string_lossy().to_string();
            let level = level::Level::from_json(&std::fs::read_to_string(&path).unwrap()).unwrap();
            if level.is_tube() {
                continue;
            }
            for flight in 0..level.flight_count() {
                let (shot, d) = level.flight_of(flight);
                let scn = level.scenario_at(
                    shot,
                    d,
                    &level.reference_solution,
                    physics::conductor::Resolution::Preview,
                );
                let times: &[f64] = if scn.field.drives.is_some() || scn.field.has_ramps() {
                    &[0.0, 0.25, 0.5]
                } else {
                    &[0.0]
                };
                for &frac in times {
                    let t = frac * level.physics.t_max;
                    let (u, b, at) = particle_map_check(&level, &scn, t);
                    checked += 1;
                    let label = format!("{name} flight {flight} t {t}: {at}");
                    for v in [u, b] {
                        if v.is_nan() || v >= 1.0 {
                            failures.push(label.clone());
                        }
                        if v > worst.0 {
                            worst = (v, label.clone());
                        }
                    }
                }
            }
        }
        println!(
            "{checked} maps; the worst {:.3} of what shows ({})",
            worst.0, worst.1
        );
        measured("particle_maps_worst", worst.0, 2);
        assert!(checked > 100, "{checked} maps checked");
        assert!(failures.is_empty(), "maps off: {failures:#?}");
    }

    /// How far a map's f32 value `k32` (its contour variable: contours at the integers)
    /// is from the physics' `k64` at (x, y), in units of what would show (> 1: it shows):
    /// a contour or the turning line displaced by a pixel (`PIXEL` cells), a speckle of
    /// half the pixel-to-pixel change, the colour `tanh(k/6)` by 2e-3 (a quarter of an
    /// 8-bit step of its 0.55 range). A displacement or a speckle shows only where a
    /// contour lies within its reach (the difference and two pixels' change of the
    /// nearest level): elsewhere both values colour the pixel alike. Where the contours
    /// crowd closer than 4 pixels the shader fades them out, and only the colour counts.
    fn shows(k32: &dyn Fn(f64, f64) -> f64, k64: &dyn Fn(f64, f64) -> f64, x: f64, y: f64) -> f64 {
        shows_shaded(k32, k64, x, y, super::Shade::Tanh)
    }

    /// `shows` for a map shaded by `shade` (the electric map's colour is linear in its
    /// variable over its decades, `Shade::Log`).
    fn shows_shaded(
        k32: &dyn Fn(f64, f64) -> f64,
        k64: &dyn Fn(f64, f64) -> f64,
        x: f64,
        y: f64,
        shade: super::Shade,
    ) -> f64 {
        const PIXEL: f64 = 0.01;
        let at = |k: &dyn Fn(f64, f64) -> f64| [k(x, y), k(x + PIXEL, y), k(x, y + PIXEL)];
        super::shows_shaded(at(k32), at(k64), false, 0.0, shade)
    }

    /// One flight's potential and magnetic maps at flight time `t` against its f64 field,
    /// on a grid over the board outside the solids: the worst of `shows` for each and where.
    #[allow(clippy::cast_possible_truncation, clippy::too_many_lines)]
    fn particle_map_check(
        level: &level::Level,
        scn: &Scenario<LevelField>,
        t: f64,
    ) -> (f64, f64, String) {
        let kin = physics::dynamics::Kinematics::new(scn.particle.mass, scn.c);
        let t_launch = kin.kinetic_energy(scn.p0);
        let radii = (
            level.physics.charge_radius,
            level.physics.magnet_radius,
            level.physics.antenna_radius,
        );
        let f = static_part(&scn.field);
        let bounds = level.bounds();
        let n = 50;
        let grid = |i: u32, j: u32| {
            (
                bounds.min.x + (bounds.max.x - bounds.min.x) * (f64::from(i) + 0.5) / f64::from(n),
                bounds.min.y + (bounds.max.y - bounds.min.y) * (f64::from(j) + 0.5) / f64::from(n),
            )
        };
        let at = |x: f64, y: f64| physics::DVec3::new(x, y, 0.0);
        // Launched at rest, the game's energy unit is the flight's peak kinetic energy: at
        // most the largest drop of q φ on the board, used here.
        let unit = if t_launch <= 0.0 {
            let u0 = f.sample(scn.x0, t).phi;
            let mut drop = 0.0_f64;
            for j in 0..n {
                for i in 0..n {
                    let (x, y) = grid(i, j);
                    drop = drop.max(scn.particle.charge * (u0 - f.sample(at(x, y), t).phi));
                }
            }
            drop
        } else {
            t_launch
        };
        let (params, items) = super::params(scn, &[], radii, MapMode::Potential, unit, t);
        let t0 = t_launch.max(unit).max(1e-300);
        let (q, m) = (scn.particle.charge, scn.particle.moment);
        let p_unit = kin
            .momentum_from_kinetic_energy(t0, physics::DVec3::X)
            .length();
        let b_ref = if q != 0.0 {
            (p_unit / (q.abs() * GYRO_REFERENCE)).max(1e-300)
        } else if m != 0.0 {
            t0 / m.abs()
        } else {
            1.0
        };
        // The shader's zero of a uniform field's potential is the launch point.
        let e_shift = f
            .external
            .iter()
            .map(|ext| ext.sample(physics::DVec3::ZERO, 0.0).e)
            .sum::<physics::DVec3>()
            .dot(scn.x0);
        let u_a = {
            let s = f.sample(scn.x0, t);
            (q * (s.phi + e_shift) - m * s.b.z) / t0
        };
        let k64 = |x: f64, y: f64| {
            let s = f.sample(at(x, y), t);
            4.0 * ((q * (s.phi + e_shift) - m * s.b.z) / t0 - u_a)
        };
        let k32 = |x: f64, y: f64| {
            let p = [x as f32, y as f32];
            let phi = potential_3d_f32(&params, &items, p);
            let mut u = params.phi_weight * phi - params.u_a;
            if params.moment_weight != 0.0 {
                u += params.moment_weight * magnetic_field_f32(&params, &items, p);
            }
            f64::from(4.0 * u)
        };
        let b64 = |x: f64, y: f64| 4.0 * f.sample(at(x, y), t).b.z / b_ref;
        let b32 = |x: f64, y: f64| {
            f64::from(4.0 * magnetic_field_f32(&params, &items, [x as f32, y as f32]))
        };
        // The solids the shader blacks out, and a margin of a pixel or two.
        let mut solids: Vec<([f64; 2], f64)> = Vec::new();
        for c in &items[..params.counts.x as usize] {
            solids.push(([f64::from(c[0]), f64::from(c[1])], f64::from(c[3]) + 0.05));
        }
        for d in &f.dipoles {
            solids.push(([d.position.x, d.position.y], radii.1 + 0.05));
        }
        for a in &f.antennas {
            solids.push(([a.position.x, a.position.y], radii.2 + 0.05));
        }
        let wire = f64::from(params.origin.w) + 0.05;
        let in_solid = |x: f64, y: f64| {
            solids.iter().any(|(c, r)| (c[0] - x).hypot(c[1] - y) < *r)
                || f.loops
                    .iter()
                    .any(|l| ((l.center.x - x).hypot(l.center.y - y) - l.radius).abs() < wire)
                || f.polygons.iter().any(|poly| {
                    let v = &poly.vertices;
                    (0..v.len()).any(|i| {
                        let (a, b) = (v[i], v[(i + 1) % v.len()]);
                        let (abx, aby) = (b.x - a.x, b.y - a.y);
                        let s = (((x - a.x) * abx + (y - a.y) * aby) / (abx * abx + aby * aby))
                            .clamp(0.0, 1.0);
                        (a.x + s * abx - x).hypot(a.y + s * aby - y) < wire
                    })
                })
        };
        let (mut worst_u, mut worst_b) = ((0.0_f64, (0.0, 0.0)), (0.0_f64, (0.0, 0.0)));
        for j in 0..n {
            for i in 0..n {
                let (x, y) = grid(i, j);
                if in_solid(x, y) {
                    continue;
                }
                if params.phi_weight != 0.0 || params.moment_weight != 0.0 {
                    let r = shows(&k32, &k64, x, y);
                    if r.is_nan() || r > worst_u.0 {
                        worst_u = (r, (x, y));
                    }
                }
                let r = shows(&b32, &b64, x, y);
                if r.is_nan() || r > worst_b.0 {
                    worst_b = (r, (x, y));
                }
            }
        }
        (
            worst_u.0,
            worst_b.0,
            format!(
                "potential {:.2e} at ({:.1}, {:.1}), magnetic {:.2e} at ({:.1}, {:.1})",
                worst_u.0, worst_u.1.0, worst_u.1.1, worst_b.0, worst_b.1.0, worst_b.1.1
            ),
        )
    }

    /// How far a field arrow drawn from `e` is from one drawn from the reference `e0`, in
    /// units of what shows (`draw.rs`: an arrow 0.8 cells long along the field, its alpha
    /// `0.7 a` with `a = (log10(|E|/scale) + 1.5)/1.5` clamped to 0..1, none at `a ≤ 0.05`):
    /// its tip displaced by a pixel (0.01 cells), its alpha by a quarter of an 8-bit step.
    fn arrow_shows(e: physics::DVec3, e0: physics::DVec3, scale: f64) -> f64 {
        let fade = |m: f64| {
            if m > 0.0 {
                ((libm::log10(m / scale) + 1.5) / 1.5).clamp(0.0, 1.0)
            } else {
                0.0
            }
        };
        let (a, a0) = (fade(e.length()), fade(e0.length()));
        if a.max(a0) <= 0.05 {
            return 0.0;
        }
        let alpha = 0.7 * (a - a0).abs() / (0.25 / 255.0);
        let angle = libm::atan2(e.cross(e0).z, e.dot(e0)).abs();
        alpha.max(0.4 * angle / 0.01)
    }

    /// The tube levels' maps and field arrows against the run's own field (CLAUDE.md: a shown
    /// result is judged against what it is shown beside; here the probe's `field_at`, every
    /// particle of the frame drawn): for every shipped tube level, a run to t = 1 at the
    /// preview's resolution, the potential map (the carriers' energy, contours every quarter
    /// of its unit) and the electric map (|E| over its unit, the arrows' 99th percentile,
    /// contours every quarter decade, nothing below 1.5 decades) emulated in f32 from
    /// `tube_params`' items, and the arrows (`map_cells::e_at`, `arrow_shows`), at points on a
    /// 30 × 30 grid over the drawn area, the metals included. Required (from what shows, as
    /// `particle_maps_agree_with_the_physics`): `shows` and `arrow_shows` below 1. It found
    /// (2026-11-30): the particles softened as `log(r² + ε²)`, never Coulomb's, where the run
    /// takes rods (4 to 1350 times what shows on every vacuum tube); the board's uniform
    /// field and an AC solenoid's induced field missing; the f32 sums of large cancelling
    /// terms (the segments' closed form far away, the line charges' logarithms, a metal's net
    /// charge against its screening) speckling the contours of levels whose potential's unit
    /// is small, and the background lumps' f32 charges, all rounded alike, off by 1e-5 in
    /// total (Eddy currents 29, Field-tuned damping 14, Eddy silicon 3.2); then the frame the
    /// map and the arrows drew merged above 1500 particles, one charge per bin at its
    /// centroid, the bins' quadrupoles lost: a cell outside a metal up to 739 times what
    /// shows (Self-inductance; Eddy currents 366, Field-tuned damping 284, 16 metal levels
    /// above 1), and inside the metals another realisation of the carriers' noise than the
    /// probe's. Now every particle by cells (`map_cells`, DEC-57).
    #[test]
    #[allow(
        clippy::cast_possible_truncation,
        clippy::cast_precision_loss,
        clippy::too_many_lines
    )]
    fn tube_maps_agree_with_the_run() {
        let dir = std::path::PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../levels");
        let mut paths: Vec<_> = std::fs::read_dir(&dir)
            .unwrap()
            .map(|e| e.unwrap().path())
            .filter(|p| level::is_level_file(p))
            .collect();
        paths.sort();
        let (mut worst, mut failures, mut checked) = ((0.0_f64, String::new()), Vec::new(), 0);
        let mut worst_arrow = (0.0_f64, String::new());
        for path in paths {
            let name = path.file_stem().unwrap().to_string_lossy().to_string();
            let level = level::Level::from_json(&std::fs::read_to_string(&path).unwrap()).unwrap();
            let Some(spec) = level.tube.as_ref() else {
                continue;
            };
            let run = level.tube_run(&level.reference_solution, 1, 1.0);
            let raw = run.frames.last().unwrap();
            let applied = crate::map_cells::Applied::at(&run, raw.t);
            let (params, items) = tube_params(
                &run,
                raw,
                applied,
                spec.cathode,
                spec.charge_per_mass.signum(),
                false,
                1.0,
                1.0,
                1.5,
                false,
            );
            let segs = &items[..2 * params.line_segments as usize];
            let charges =
                &items[2 * params.line_segments as usize..][..params.line_charges as usize];
            let at = |x: f64, y: f64| physics::DVec3::new(x, y, 0.0);
            let phi32 = |x: f64, y: f64| {
                let p = [x as f32, y as f32];
                tube_potential_f32(&params, segs, charges, p)
                    - params.uniform.x * (p[0] - params.origin.x)
                    - params.uniform.y * (p[1] - params.origin.y)
            };
            let e32 = |x: f64, y: f64| tube_field_f32(&params, segs, charges, [x as f32, y as f32]);
            let (pw, ua) = (f64::from(params.phi_weight), f64::from(params.u_a));
            let k32 =
                |x: f64, y: f64| f64::from(4.0 * (params.phi_weight * phi32(x, y) - params.u_a));
            let probe = |x: f64, y: f64| run.field_at(raw, at(x, y));
            let k64 = |x: f64, y: f64| 4.0 * (pw * probe(x, y).0 - ua);
            let cells = crate::map_cells::MapCells::new(&run, raw);
            let arrow =
                |x: f64, y: f64| crate::map_cells::e_at(&run, raw, &cells, applied, at(x, y));
            let bounds = level.bounds();
            let n = 30;
            let grid = |i: u32, j: u32| {
                (
                    bounds.min.x
                        + (bounds.max.x - bounds.min.x) * (f64::from(i) + 0.5) / f64::from(n),
                    bounds.min.y
                        + (bounds.max.y - bounds.min.y) * (f64::from(j) + 0.5) / f64::from(n),
                )
            };
            // The colour scale as the game takes it (`tube_views::tube_field`): the arrows'.
            let mut mags: Vec<f64> = (0..n * n)
                .map(|k| {
                    let (x, y) = grid(k % n, k / n);
                    arrow(x, y).length()
                })
                .collect();
            mags.sort_by(f64::total_cmp);
            let e_ref = mags[(0.99 * f64::from(n * n)) as usize].max(1e-30);
            // The electric map's variable, on its own colour scale (`Shade::Log`; until
            // 2026-12-01 the potential map's tanh, 1.4 to 2.4 times too lenient here).
            let ke = |e: f64| 4.0 * libm::log10((e / e_ref).max(1e-30));
            let ke32 = |x: f64, y: f64| {
                let (ex, ey) = e32(x, y);
                ke(f64::from(ex).hypot(f64::from(ey)))
            };
            let ke64 = |x: f64, y: f64| ke(probe(x, y).1.length());
            let (mut u, mut e, mut a) = (0.0_f64, 0.0_f64, 0.0_f64);
            for j in 0..n {
                for i in 0..n {
                    let (x, y) = grid(i, j);
                    for (w, v) in [
                        (&mut u, shows(&k32, &k64, x, y)),
                        (
                            &mut e,
                            shows_shaded(&ke32, &ke64, x, y, super::Shade::Log { range: 1.5 }),
                        ),
                        (&mut a, arrow_shows(arrow(x, y), probe(x, y).1, e_ref)),
                    ] {
                        if v.is_nan() || v > *w {
                            *w = v;
                        }
                    }
                }
            }
            checked += 1;
            let label = format!("{name}: potential {u:.2e}, electric {e:.2e}, arrows {a:.2e}");
            if u.is_nan() || e.is_nan() || a.is_nan() || u >= 1.0 || e >= 1.0 || a >= 1.0 {
                failures.push(label.clone());
            }
            if u.max(e) > worst.0 {
                worst = (u.max(e), label);
            }
            if a > worst_arrow.0 {
                worst_arrow = (a, name.clone());
            }
        }
        println!(
            "{checked} tube levels; the maps' worst {:.3} of what shows ({}); the arrows' {:.3} \
             ({})",
            worst.0, worst.1, worst_arrow.0, worst_arrow.1
        );
        measured("tube_maps_worst", worst.0, 2);
        measured("tube_maps_arrows", worst_arrow.0, 2);
        assert!(checked >= 30, "{checked} tube levels checked");
        assert!(failures.is_empty(), "maps off: {failures:#?}");
    }

    /// `tube_field` of potential.wgsl in f32, with the uniform and induced fields
    /// (`electric_colour`).
    fn tube_field_f32(
        params: &PotentialParams,
        segs: &[[f32; 4]],
        charges: &[[f32; 4]],
        p: [f32; 2],
    ) -> (f32, f32) {
        let (mut ex, mut ey) = (0.0_f32, 0.0_f32);
        for k in 0..segs.len() / 2 {
            let (s, q) = (segs[2 * k], segs[2 * k + 1]);
            if q[1] < 0.0 {
                continue;
            }
            let (dx, dy) = (s[2] - s[0], s[3] - s[1]);
            let l = (dx * dx + dy * dy).sqrt();
            let t = [dx / l, dy / l];
            let n = [-t[1], t[0]];
            let r = [p[0] - s[0], p[1] - s[1]];
            let u = r[0] * t[0] + r[1] * t[1];
            let v = r[0] * n[0] + r[1] * n[1];
            let w1 = u - l;
            let s0 = (u * u + v * v).max(1e-12);
            let s1 = (w1 * w1 + v * v).max(1e-12);
            let ev = if v.abs() > 1e-9 {
                2.0 * libm::atan2f(v * l, v * v + u * w1)
            } else {
                0.0
            };
            let eu = libm::logf(s0) - libm::logf(s1);
            ex += q[0] * (eu * t[0] + ev * n[0]);
            ey += q[0] * (eu * t[1] + ev * n[1]);
        }
        let (mut ex, mut ey) = tube_charges_field_f32(charges, p, params.reference.w, (ex, ey));
        let ind = params.induced;
        ex += params.uniform.x + ind.z * (p[1] - ind.y);
        ey += params.uniform.y + ind.z * (ind.x - p[0]);
        (ex, ey)
    }

    /// `tube_potential` of potential.wgsl in f32: the segments and the line charges by
    /// groups against the reference, its total charge's term added last.
    fn tube_potential_f32(
        params: &PotentialParams,
        segs: &[[f32; 4]],
        charges: &[[f32; 4]],
        p: [f32; 2],
    ) -> f32 {
        let (dx, dy) = (p[0] - params.reference.x, p[1] - params.reference.y);
        let r02 = (dx * dx + dy * dy).max(1e-6);
        let phi = tube_segments_potential_f32(segs, p, r02);
        phi + tube_charges_potential_f32(charges, p, r02, params.reference.w)
            - params.reference.z * libm::logf(r02)
    }

    /// The segments' part of `tube_potential` (potential.wgsl) in f32: by groups, each
    /// segment against its group's reference (`segment_potential_rel`), the sums apart.
    fn tube_segments_potential_f32(segs: &[[f32; 4]], p: [f32; 2], r02: f32) -> f32 {
        let (mut re2, mut groups, mut members) = (1.0_f32, 0.0_f32, 0.0_f32);
        for k in 0..segs.len() / 2 {
            let (s, q) = (segs[2 * k], segs[2 * k + 1]);
            if q[1] < 0.0 {
                let (dx, dy) = (p[0] - s[0], p[1] - s[1]);
                re2 = (dx * dx + dy * dy).max(1e-6);
                groups -= q[0] * libm::logf(re2 / r02);
                continue;
            }
            let (a, b) = ([s[0], s[1]], [s[2], s[3]]);
            let (dx, dy) = (b[0] - a[0], b[1] - a[1]);
            let l = (dx * dx + dy * dy).sqrt();
            let m = [p[0] - 0.5 * (a[0] + b[0]), p[1] - 0.5 * (a[1] + b[1])];
            let r2 = m[0] * m[0] + m[1] * m[1];
            let term = if r2 <= 16.0 * l * l {
                line_segment_potential_f32(p, a, b) + l * libm::logf(re2)
            } else {
                let um = (m[0] * dx + m[1] * dy) / l;
                let c2 = (2.0 * um * um - r2) / r2;
                let c4 = 2.0 * c2 * c2 - 1.0;
                let x2 = 0.25 * l * l / r2;
                -l * (libm::logf(r2 / re2) - x2 * c2 / 3.0 - 0.1 * x2 * x2 * c4)
            };
            members += q[0] * term;
        }
        members + groups
    }

    /// `line_segment_potential` of potential.wgsl in f32.
    fn line_segment_potential_f32(p: [f32; 2], a: [f32; 2], b: [f32; 2]) -> f32 {
        let d = [b[0] - a[0], b[1] - a[1]];
        let l = (d[0] * d[0] + d[1] * d[1]).sqrt();
        let t = [d[0] / l, d[1] / l];
        let r = [p[0] - a[0], p[1] - a[1]];
        let u = r[0] * t[0] + r[1] * t[1];
        let v = r[0] * -t[1] + r[1] * t[0];
        let (w0, w1) = (u, u - l);
        let s0 = (w0 * w0 + v * v).max(1e-12);
        let s1 = (w1 * w1 + v * v).max(1e-12);
        let mut g0 = w0 * libm::logf(s0) - 2.0 * w0;
        let mut g1 = w1 * libm::logf(s1) - 2.0 * w1;
        if v.abs() > 1e-9 {
            g0 += 2.0 * v * libm::atanf(w0 / v);
            g1 += 2.0 * v * libm::atanf(w1 / v);
        }
        -(g0 - g1)
    }

    /// The segments' field in `tube_field` (potential.wgsl): the derivatives of
    /// `line_segment_potential`'s closed form, `E_u = ln(s0/s1)` along the segment and
    /// `E_v = 2[atan(w0/v) - atan(w1/v)]` across it, against the potential's central
    /// differences (in f64), at points around a slanted segment.
    #[test]
    fn segment_field_is_the_potentials_gradient() {
        let (a, b) = ((1.0_f64, 2.0_f64), (4.0_f64, 3.5_f64));
        let frame = |p: (f64, f64)| {
            let (dx, dy) = (b.0 - a.0, b.1 - a.1);
            let l = dx.hypot(dy);
            let t = (dx / l, dy / l);
            let n = (-t.1, t.0);
            let r = (p.0 - a.0, p.1 - a.1);
            (r.0 * t.0 + r.1 * t.1, r.0 * n.0 + r.1 * n.1, l, t, n)
        };
        let g =
            |w: f64, v: f64| w * libm::log(w * w + v * v) - 2.0 * w + 2.0 * v * libm::atan(w / v);
        let phi = |p: (f64, f64)| {
            let (u, v, l, _, _) = frame(p);
            -(g(u, v) - g(u - l, v))
        };
        let field = |p: (f64, f64)| {
            let (u, v, l, t, n) = frame(p);
            let w1 = u - l;
            let eu = libm::log(u * u + v * v) - libm::log(w1 * w1 + v * v);
            let ev = 2.0 * (libm::atan(u / v) - libm::atan(w1 / v));
            (eu * t.0 + ev * n.0, eu * t.1 + ev * n.1)
        };
        let h = 1e-5;
        for p in [(0.0, 0.0), (2.5, 4.0), (6.0, 1.0), (2.0, 2.2), (-3.0, 5.0)] {
            let numeric = (
                -(phi((p.0 + h, p.1)) - phi((p.0 - h, p.1))) / (2.0 * h),
                -(phi((p.0, p.1 + h)) - phi((p.0, p.1 - h))) / (2.0 * h),
            );
            let e = field(p);
            let off = (e.0 - numeric.0).hypot(e.1 - numeric.1);
            assert!(
                off < 1e-6 * (1.0 + e.0.hypot(e.1)),
                "at {p:?}: {e:?} against {numeric:?}"
            );
        }
    }

    /// `atan_acc` and `atan2_acc` of potential.wgsl (and radiation.wgsl) in f32.
    fn atan_acc_f32(x0: f32) -> f32 {
        let (mut x, mut base, mut sign) = (x0.abs(), 0.0_f32, 1.0_f32);
        if x > 1.0 {
            x = 1.0 / x;
            base = std::f32::consts::FRAC_PI_2;
            sign = -1.0;
        }
        let y1 = x / (1.0 + (1.0 + x * x).sqrt());
        let y = y1 / (1.0 + (1.0 + y1 * y1).sqrt());
        let y2 = y * y;
        let mut q = -1.0_f32 / 15.0;
        for c in [13.0_f32, -11.0, 9.0, -7.0, 5.0, -3.0, 1.0] {
            q = q * y2 + 1.0 / c;
        }
        let a = base + sign * 4.0 * y * q;
        if x0 < 0.0 { -a } else { a }
    }
    fn atan2_acc_f32(y: f32, x: f32) -> f32 {
        if x > 0.0 {
            return atan_acc_f32(y / x);
        }
        let half = if y < 0.0 {
            -std::f32::consts::FRAC_PI_2
        } else {
            std::f32::consts::FRAC_PI_2
        };
        if x == 0.0 {
            return half;
        }
        atan_acc_f32(y / x) + 2.0 * half
    }

    /// The shaders' accurate atan (WGSL allows its own 4096 ULP, which speckled
    /// Self-inductance's potential map: DEC-58's history) within a few f32 ULP of the f64
    /// atan over 1e-6 to 1e6 and both signs, and its atan2 in every quadrant within the same
    /// of the angle's size (π).
    #[test]
    fn the_shaders_atan_is_accurate_to_f32() {
        let mut worst = 0.0_f64;
        for k in -6000..=6000 {
            let x = 10f64.powf(f64::from(k) / 1000.0);
            for x in [x, -x] {
                #[allow(clippy::cast_possible_truncation)]
                let x32 = x as f32;
                let exact = libm::atan(f64::from(x32));
                let ulp = f64::from(f32::EPSILON) * exact.abs();
                worst = worst.max((f64::from(atan_acc_f32(x32)) - exact).abs() / ulp);
            }
        }
        measured("atan_acc_ulp", worst, 2);
        assert!(worst < 4.0, "atan_acc off by {worst:.2} ULP");
        for k in 0..720 {
            let th = f64::from(k) * std::f64::consts::PI / 360.0 - std::f64::consts::PI + 1e-3;
            let (y, x) = (libm::sin(th), libm::cos(th));
            #[allow(clippy::cast_possible_truncation)]
            let (y32, x32) = (y as f32, x as f32);
            let exact = libm::atan2(f64::from(y32), f64::from(x32));
            let got = f64::from(atan2_acc_f32(y32, x32));
            assert!(
                (got - exact).abs() < 4.0 * f64::from(f32::EPSILON) * std::f64::consts::PI,
                "atan2_acc({y32}, {x32}) = {got} against {exact}"
            );
        }
    }

    /// A rectangle's potential as the map sums it (`rect_potential_rel`: by its multipoles
    /// from two half-diagonals out, nearer by its quarters, the nearest by the closed form),
    /// in f64, against the closed form (`physics::zinv::rect_integrals`), around a unit
    /// square and a 3 x 0.5 strip, inside them to five half-diagonals out: within 1e-8 of
    /// its charge (the series' truncation, at most ~5e-9 |h|^2: well below f32's 6e-8, the
    /// most the map's sum keeps); and as the shader computes it
    /// in f32, within 1e-6 of its charge (the closed form alone, its corner terms growing as
    /// the squared distance, carried their rounding into the sum: DEC-58's history).
    #[test]
    fn rectangles_sum_by_their_multipoles() {
        let series = |z: [f64; 2], h: [f64; 2], rc2: f64| {
            let z2 = z[0] * z[0] + z[1] * z[1];
            let zi = [z[0] / z2, -z[1] / z2];
            let mul =
                |a: [f64; 2], b: [f64; 2]| [a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0]];
            let (w, c) = (mul(zi, zi), mul(h, h));
            let (mut cp, mut wp, mut s) = (c, [1.0, 0.0], 0.0);
            for j in 1..=8_u16 {
                cp = mul(cp, c);
                wp = mul(wp, w);
                let k = f64::from(2 * j);
                s += cp[1] * wp[0] / (k * (k + 1.0) * (k + 2.0));
            }
            4.0 * h[0] * h[1] * libm::log(rc2 / z2) + 8.0 * s
        };
        let exact = |p: [f64; 2], lo: [f64; 2], hi: [f64; 2], rc2: f64| {
            let (f, _) = physics::zinv::rect_integrals(
                physics::DVec3::new(lo[0], lo[1], 0.0),
                physics::DVec3::new(hi[0], hi[1], 0.0),
                physics::DVec3::new(p[0], p[1], 0.0),
            );
            (hi[0] - lo[0]) * (hi[1] - lo[1]) * libm::log(rc2) + f
        };
        let (mut worst64, mut worst32, mut closed32) = (0.0_f64, 0.0_f64, 0.0_f64);
        for (lo, hi) in [([2.0_f64, 3.0], [3.0, 4.0]), ([-1.0, 0.25], [2.0, 0.75])] {
            let h = [0.5 * (hi[0] - lo[0]), 0.5 * (hi[1] - lo[1])];
            let c = [lo[0] + h[0], lo[1] + h[1]];
            let rho = h[0].hypot(h[1]);
            let area = 4.0 * h[0] * h[1];
            for i in 0..=40 {
                for j in 0..=40 {
                    let p = [
                        c[0] + 5.0 * rho * (f64::from(i) / 20.0 - 1.0) + 1e-3,
                        c[1] + 5.0 * rho * (f64::from(j) / 20.0 - 1.0) + 2e-3,
                    ];
                    let z = [p[0] - c[0], p[1] - c[1]];
                    let rc2 = (z[0] * z[0] + z[1] * z[1]).max(0.0625);
                    let want = exact(p, lo, hi, rc2);
                    // f64: the same split as the shader.
                    let got = if z[0] * z[0] + z[1] * z[1] >= 4.0 * rho * rho {
                        series(z, h, rc2)
                    } else {
                        let q = [0.5 * h[0], 0.5 * h[1]];
                        (0..4_u32)
                            .map(|k| {
                                let cq = [
                                    c[0] + if k & 1 == 1 { q[0] } else { -q[0] },
                                    c[1] + if k & 2 == 2 { q[1] } else { -q[1] },
                                ];
                                let zq = [p[0] - cq[0], p[1] - cq[1]];
                                let (ql, qh) =
                                    ([cq[0] - q[0], cq[1] - q[1]], [cq[0] + q[0], cq[1] + q[1]]);
                                if zq[0] * zq[0] + zq[1] * zq[1]
                                    >= 4.0 * (q[0] * q[0] + q[1] * q[1])
                                {
                                    series(zq, q, rc2)
                                } else {
                                    exact(p, ql, qh, rc2)
                                }
                            })
                            .sum()
                    };
                    worst64 = worst64.max((got - want).abs() / area);
                    #[allow(clippy::cast_possible_truncation)]
                    let f = |a: [f64; 2]| [a[0] as f32, a[1] as f32];
                    #[allow(clippy::cast_possible_truncation)]
                    let rc32 = rc2 as f32;
                    let got32 = rect_potential_rel_f32(f(p), f(lo), f(hi), rc32);
                    worst32 = worst32.max((f64::from(got32) - want).abs() / area);
                    let alone = rect_closed_rel_f32(f(p), f(lo), f(hi), rc32);
                    closed32 = closed32.max((f64::from(alone) - want).abs() / area);
                }
            }
        }
        measured("rect_multipoles_f32", worst32, 2);
        measured("rect_closed_f32", closed32, 2);
        assert!(
            worst64 < 1e-8,
            "the split in f64 off by {worst64:e} of the charge"
        );
        assert!(
            worst32 < 1e-6,
            "in f32 off by {worst32:e} of the charge (closed form {closed32:e})"
        );
    }

    /// A difference of two atans taken as the one angle it is (`atan2_acc` in the shaders:
    /// a segment's field across it, the electrode panels' β terms): atan(a) − atan(b) =
    /// atan2(a − b, 1 + ab) for all a, b (both cosines are positive), across the signs,
    /// through 1 + ab = 0 and at large a, b; and the segment's 2 atan2(v l, v² + u w1) =
    /// 2[atan(u/v) − atan(w1/v)] around a segment of length 3.
    #[test]
    fn a_difference_of_atans_is_one_angle() {
        let xs = [
            -1e6, -30.0, -2.0, -1.0, -0.5, -1e-3, 0.0, 1e-3, 0.5, 1.0, 2.0, 30.0, 1e6,
        ];
        for a in xs {
            for b in xs {
                let two = libm::atan(a) - libm::atan(b);
                let one = libm::atan2(a - b, 1.0 + a * b);
                assert!(
                    (two - one).abs() < 1e-12,
                    "atan({a}) - atan({b}): {two} against {one}"
                );
            }
        }
        let l = 3.0;
        for (u, v) in [
            (1.0, 0.5),
            (-2.0, 0.1),
            (5.0, -0.2),
            (1.5, -4.0),
            (100.0, 0.01),
            (-0.3, 2.0),
        ] {
            let w1 = u - l;
            let two = libm::atan(u / v) - libm::atan(w1 / v);
            let one = libm::atan2(v * l, v * v + u * w1);
            assert!(
                (two - one).abs() < 1e-12,
                "at ({u}, {v}): {two} against {one}"
            );
        }
    }
}
