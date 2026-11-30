//! Time-dependent field views (visual only): the fields of antennas and plane waves
//! ("Waves"), the Liénard–Wiechert field of the particle itself, or of every particle of
//! a beam ("Particle field"), and everything at once ("Total": static sources, antennas,
//! waves, disturbances and the particles), at the animation time. For a beam at finite c
//! with the quasi-static interaction, the view can show only what that model leaves out
//! of the dynamics: the full retarded field minus the quasi-static fields of the
//! particles' present states (PHYSICS.md §3.3).
//!
//! The map is drawn on the GPU (`radiation.wgsl`), every pixel at every frame: the
//! analytic antenna and wave fields, and the retarded fields of the charges from their
//! world-line samples. The static part of the total field (charges, magnets, coils,
//! metal, uniform stray fields) does not change in time: it is computed once per setup on
//! the CPU in f64 with the tested physics code and handed to the shader on a grid. The
//! colour scales and the E arrows are computed on the CPU (`sample`, `charges`).

use bevy::asset::{AssetPath, embedded_asset, embedded_path};
use bevy::prelude::*;
use bevy::render::render_resource::{AsBindGroup, ShaderType};
use bevy::render::storage::ShaderBuffer;
use bevy::shader::ShaderRef;
use bevy::sprite_render::{AlphaMode2d, Material2d, Material2dPlugin};
use level::Level;
use std::sync::{Arc, RwLock};

use physics::DVec3;
use physics::beam::{Continuation, PassMember};
use physics::dynamics::Kinematics;
use physics::external::External;
use physics::field::{FieldSolver, LevelField};
use physics::geometry::Shape;
use physics::lienard::{self, SampledWorldline};
use rayon::prelude::*;

use crate::Game;
use crate::potential::MapMode;
use crate::worker::Preview;

/// Grid points per cell of the static part of the total field.
const STATIC_PER_CELL: f64 = 6.0;
/// Spacing of the E arrows, in cells.
const ARROW_SPACING: f64 = 1.5;
/// Quantity used for the colour of the field views.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum FieldQuantity {
    /// B perpendicular to the plane (all of B in the plane), signed.
    Bz,
    /// Magnitude of E.
    E,
    /// The flow of field energy, the Poynting vector `S = (c²/4π) E × B` (Jackson §6.7):
    /// in the plane `(c²/4π) B_z (E_y, −E_x)`. Its magnitude colours the map; arrows and
    /// tracers show its direction. Finite c only.
    S,
}

/// Which part of the energy flow the map shows. The view's field is split into the moving
/// charges' field and the rest (static sources, antennas, waves: what the view shows
/// besides the charges); the flow into each part's own terms and the exchange terms
/// (`physics::poynting`).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Default)]
pub enum FlowPart {
    #[default]
    Total,
    /// The charges' field alone.
    Own,
    /// The cross terms of the charges' field with the rest: they carry the work the rest
    /// does on the charges.
    Exchange,
    /// The rest alone.
    External,
}

impl FlowPart {
    pub const ALL: [FlowPart; 4] = [
        FlowPart::Total,
        FlowPart::Own,
        FlowPart::Exchange,
        FlowPart::External,
    ];

    fn index(self) -> usize {
        match self {
            FlowPart::Total => 0,
            FlowPart::Own => 1,
            FlowPart::Exchange => 2,
            FlowPart::External => 3,
        }
    }
}

/// An energy tracer: a dot drifting with the energy's velocity `S/u`.
#[derive(Clone, Copy, Debug)]
struct Tracer {
    x: DVec3,
    /// Seconds (real time) since it appeared.
    age: f32,
}

/// Number of energy tracers, and how long each lives (s, real time).
const TRACERS: usize = 400;
const TRACER_LIFE: f32 = 4.0;

/// A moving charge of the field views: its world line, its charge, and when and where it
/// was absorbed (as in the beam dynamics: its field then disappears where the light cone
/// of that moment passes, or, in a screening cup, fades as it flies on).
struct Source {
    line: SampledWorldline,
    /// The samples `(t, x, v, a)` of the world line (for the GPU).
    samples: Vec<(f64, DVec3, DVec3, DVec3)>,
    charge: f64,
    mass: f64,
    /// Magnetic moment along z (its dipole field B_z = −m/r³ in the plane).
    moment: f64,
    end: Option<(f64, DVec3)>,
    /// Whether its charge stays where it was absorbed (a body; `Fate::Stop`) rather than
    /// being drained (the detector).
    stays: bool,
    /// Its fade in a screening cup (`Fate::Cup`): the world line goes on uniformly into
    /// the cup and the charge seen from outside fades, at the retarded time.
    fade: Option<physics::beam::Fade>,
}

#[derive(ShaderType, Debug, Clone, Copy, Default)]
pub struct FieldParams {
    /// min.x, min.y, size.x, size.y of the arena.
    pub area: Vec4,
    /// c (0 for infinite), B saturation, E saturation, dynamic range.
    pub scales: Vec4,
    /// Static grid width, height, 1 if present; number of charges.
    pub grid: UVec4,
    /// Antennas, waves, flags (1 radiation only, 2 left out by the model, 4 colour |E|,
    /// 8 linear, 16 colour |S|, 32 colour of the charges' field alone; the display audit's
    /// 64 opaque probe colour, 128 nothing drawn), energy flow: part
    /// (bits 0–1: total, own, exchange, external), 4 averaged over a period, number of
    /// frequency groups (bits 8–15).
    pub counts: UVec4,
    /// Energy flow: saturation of the part shown (in the units of E and B_z next), the
    /// units of E and of B_z, 0.
    pub flow: Vec4,
    /// The bodies the view leaves undrawn (after the waves in `items`, `body_items`), and
    /// the total view's coils after them (`coil_items`): the bodies' number, the loops',
    /// the segments', 0.
    pub bodies: UVec4,
    /// The total view's point sources after the coils (`point_items`): the charges' number,
    /// the magnets', then its electrode panels' and its ferrite panels' (`panel_items`).
    pub points: UVec4,
    /// The distance beyond which an electrode or ferrite panel is summed as a point source
    /// at its centroid (`panel_items`), 0, 0, 0.
    pub panels: Vec4,
    /// The total view's charges induced on conducting spheres after the panels
    /// (`induced_items`): their number, 0, 0, 0.
    pub induced: UVec4,
}

#[derive(Asset, TypePath, AsBindGroup, Debug, Clone)]
pub struct FieldMaterial {
    #[uniform(0)]
    pub params: FieldParams,
    #[storage(1, read_only)]
    pub samples: Handle<ShaderBuffer>,
    #[storage(2, read_only)]
    pub items: Handle<ShaderBuffer>,
    #[storage(3, read_only)]
    pub statics: Handle<ShaderBuffer>,
}

impl Material2d for FieldMaterial {
    fn fragment_shader() -> ShaderRef {
        ShaderRef::Path(
            AssetPath::from_path_buf(embedded_path!("radiation.wgsl")).with_source("embedded"),
        )
    }

    fn alpha_mode(&self) -> AlphaMode2d {
        AlphaMode2d::Blend
    }
}

pub struct FieldViewPlugin;

impl Plugin for FieldViewPlugin {
    fn build(&self, app: &mut App) {
        embedded_asset!(app, "radiation.wgsl");
        app.add_plugins(Material2dPlugin::<FieldMaterial>::default());
    }
}

/// (revision, flight, mode, flight time of the preview, radiation only, neglected only,
/// the verdict's own flight shown, energy flow shown, flow averaged): what the view's
/// scales and world lines were computed for.
type ViewKey = (u64, usize, MapMode, u64, bool, bool, bool, bool, bool);

#[derive(Resource)]
pub struct RadiationView {
    material: Handle<FieldMaterial>,
    entity: Entity,
    key: Option<ViewKey>,
    radiation_only: bool,
    /// Show only the part of the beam's field the quasi-static interaction leaves out.
    neglected_only: bool,
    /// The moving charges shown: one particle, or every particle of a beam.
    sources: Vec<Source>,
    b_sat: f64,
    e_sat: f64,
    /// Saturation (99th percentile) of each part of the energy flow |S| (`FlowPart`
    /// order), for the averaging chosen.
    s_sat: [f64; 4],
    /// Largest (99th percentile) B_z and |E| of the part shown (radiation part, or left
    /// out by the model) relative to the full field's scale; 1 for the full field.
    pub part_b: f64,
    pub part_e: f64,
    /// The static part of the view's field, and its oscillating sources by frequency
    /// (antennas and plane waves of the same ω together): for the energy flow averaged
    /// over a period.
    still: LevelField,
    groups: Vec<(f64, LevelField)>,
    /// The energy flow averaged over a period of the oscillating sources.
    average: bool,
    /// Time and style (quantity, range, arrows, flow part) of the current arrows.
    time: f64,
    style: (FieldQuantity, u64, bool, FlowPart),
    tracers: Vec<Tracer>,
    /// State of the tracers' random placement (SplitMix64).
    tracer_seed: u64,
    /// The level's speed of light (for the tracers of the exchange flow).
    c: f64,
    /// Obstacles of the shown flight (the field is not drawn inside sources).
    obstacles: Vec<Shape>,
    /// The flight's whole field (what the particles feel: for the quasi-static
    /// interaction's continued pasts, `first_pass_at`).
    source_field: LevelField,
    /// Whether the particles feel their radiation reaction (the quasi-static
    /// interaction's continued pasts include it).
    reacts: bool,
    /// The quasi-static interaction's continued pasts of the sources at recent times
    /// (`pasts_at`; shared by the parallel samplers).
    #[allow(clippy::type_complexity)]
    pasts: RwLock<Vec<(u64, Arc<Vec<Option<Continuation>>>)>>,
    pub arrows: Vec<(Vec2, Vec2)>,
    /// The static part's grid split by what changes it in time (a circuit's electrodes and
    /// coils, a ramped coil), each part with the grid it gives at unit coefficient; the
    /// grid shown is their sum with the coefficients at the time shown (`static_grid`).
    /// One `Fixed` part when nothing changes.
    static_parts: Vec<(StaticPart, Vec<[f32; 4]>)>,
    /// The time (flight time) the uploaded static grid is for.
    static_time: f64,
    /// The total view's static part (the coils' strengths at the time shown, `coil_items`).
    static_field: LevelField,
    /// The shown flight's scenario, built once per (revision, flight, resolution): at the
    /// preview's resolution once the flight is in (the field it flew in; its systems are
    /// cached by then), at the display mesh's until then. It was rebuilt every frame.
    scenario: Option<(ScenarioKey, Box<physics::trajectory::Scenario<LevelField>>)>,
    /// The display audit's passes (`audit.rs`; the shader's flags 64 and 128): the quad
    /// drawn opaque in a probe colour, or nothing drawn; 0 as the view is.
    pub audit_flags: u32,
    /// What the view drew at its last frame: the display audit's reference (`shown_colour`).
    shown: Option<Shown>,
}

/// What the view drew at a frame: the field and time sampled and the colour's style.
struct Shown {
    field: LevelField,
    mode: MapMode,
    t: f64,
    c: f64,
    quantity: FieldQuantity,
    linear: bool,
    range: f64,
    part: FlowPart,
    flow: bool,
}

/// What the Total view's cached scenario is for: the revision, the flight, and whether
/// it is the flight's own (preview) field.
type ScenarioKey = (u64, usize, bool);

impl RadiationView {
    /// Value of full colour for B_z (the full field's 99th percentile).
    pub fn b_sat(&self) -> f64 {
        self.b_sat
    }

    /// Value of full colour for |E|.
    pub fn e_sat(&self) -> f64 {
        self.e_sat
    }

    /// Value of full colour for |S| of a part of the energy flow.
    pub fn s_sat(&self, part: FlowPart) -> f64 {
        self.s_sat[part.index()]
    }

    /// Whether the view's field has oscillating sources (antennas, plane waves), whose
    /// energy flow can be averaged over a period.
    pub fn oscillates(&self) -> bool {
        !self.groups.is_empty()
    }
}

/// A storage buffer must not be empty.
fn buffer(v: Vec<[f32; 4]>) -> ShaderBuffer {
    ShaderBuffer::from(if v.is_empty() { vec![[0.0f32; 4]] } else { v })
}

pub fn setup(
    mut commands: Commands,
    mut meshes: ResMut<Assets<Mesh>>,
    mut materials: ResMut<Assets<FieldMaterial>>,
    mut buffers: ResMut<Assets<ShaderBuffer>>,
) {
    let material = materials.add(FieldMaterial {
        params: FieldParams::default(),
        samples: buffers.add(buffer(Vec::new())),
        items: buffers.add(buffer(Vec::new())),
        statics: buffers.add(buffer(Vec::new())),
    });
    let entity = commands
        .spawn((
            Mesh2d(meshes.add(Rectangle::new(1.0, 1.0))),
            MeshMaterial2d(material.clone()),
            Transform::from_xyz(0.0, 0.0, -9.0),
            Visibility::Hidden,
        ))
        .id();
    commands.insert_resource(RadiationView {
        material,
        entity,
        key: None,
        radiation_only: false,
        neglected_only: false,
        sources: Vec::new(),
        b_sat: 1.0,
        e_sat: 1.0,
        s_sat: [1.0; 4],
        part_b: 1.0,
        part_e: 1.0,
        still: LevelField::default(),
        groups: Vec::new(),
        average: true,
        time: f64::NAN,
        style: (FieldQuantity::Bz, 0, false, FlowPart::Total),
        tracers: Vec::new(),
        tracer_seed: 0x5EED,
        c: f64::INFINITY,
        obstacles: Vec::new(),
        source_field: LevelField::default(),
        reacts: false,
        pasts: RwLock::new(Vec::new()),
        arrows: Vec::new(),
        scenario: None,
        static_parts: Vec::new(),
        static_time: f64::NAN,
        static_field: LevelField::default(),
        audit_flags: 0,
        shown: None,
    });
}

/// Whether the level has time-dependent sources to show.
pub fn waves_available(level: &Level) -> bool {
    level.c().is_finite()
        && (level.physics.rf_omega != 0.0
            || level
                .disturbances
                .iter()
                .any(|d| d.waves.iter().any(|w| w.omega != 0.0)))
}

/// The particle's own field needs a finite speed of light (retardation).
pub fn particle_field_available(level: &Level) -> bool {
    // Retarded for finite c, instantaneous (exact) for c = ∞; charges and moments.
    level
        .shots
        .iter()
        .any(|s| s.particle.charge != 0.0 || s.particle.moment != 0.0)
}

/// Only the time-dependent sources of a level field: antennas and waves.
fn time_dependent(field: &LevelField) -> LevelField {
    LevelField {
        antennas: field.antennas.clone(),
        external: field
            .external
            .iter()
            .copied()
            .filter(|e| matches!(e, External::Wave(w) if w.omega != 0.0))
            .collect(),
        time_offset: 0.0,
        ..LevelField::default()
    }
}

/// World line of a computed flight: positions, velocities and accelerations (from the
/// Lorentz force) at the preview's path points.
#[allow(clippy::type_complexity)]
fn worldline(
    preview: &Preview,
    mass: f64,
    c: f64,
) -> Option<(SampledWorldline, Vec<(f64, DVec3, DVec3, DVec3)>)> {
    let kin = Kinematics::new(mass, c);
    let mut samples: Vec<(f64, DVec3, DVec3, DVec3)> = Vec::new();
    for p in &preview.path {
        if samples.last().is_some_and(|s| p.t <= s.0) {
            continue;
        }
        let gamma = kin.gamma(p.p);
        let v = kin.velocity(p.p);
        let a = (p.force - v * (v.dot(p.force) / (c * c))) / (gamma * mass);
        samples.push((p.t, p.x, v, a));
    }
    (!samples.is_empty()).then(|| (SampledWorldline::new(&samples), samples))
}

/// The drift of a motion in uniform fields (`physics::field_motion`, its `(U₀, ΛU₀, Λ²U₀)`
/// as `(ct, x, y)` components) from its uniform motion at `s = 0`, as the shader takes it
/// (`radiation.wgsl` `fm_at`): `(n₁, n₂)` with `n_k = ((Λᵏ U₀)_xy U₀⁰ − U₀,xy (Λᵏ U₀)⁰)/U₀⁰`,
/// so that `x(s) − x₀ − v₀ t(s) = C₁ n₁ + S₂ n₂` and `v(s) − v₀ = c (S₁ n₁ + C₁ n₂)/U⁰(s)`:
/// the uniform parts cancelled in closed form, here in f64 (test
/// `motion_drift_is_the_motion_less_its_uniform_part`).
fn motion_drift(u0: [f64; 3], v1: [f64; 3], v2: [f64; 3]) -> [f64; 4] {
    let n = |w: [f64; 3], k: usize| (w[k] * u0[0] - u0[k] * w[0]) / u0[0];
    [n(v1, 1), n(v1, 2), n(v2, 1), n(v2, 2)]
}

/// A beam particle's world line with its motion before launch prepended: its launch
/// acceleration continued back as the beam dynamics does (`physics::beam::tapered`:
/// constant, then fading so that the velocity changes by at most 0.1c; PHYSICS.md §3.3)
/// over the light time across the arena, so that no switch-on shell appears.
fn with_past(
    line: &[(f64, DVec3, DVec3, DVec3)],
    bounds: &physics::geometry::Aabb,
    c: f64,
) -> Vec<(f64, DVec3, DVec3, DVec3)> {
    let Some(&(t0, x0, v0, a0)) = line.first() else {
        return Vec::new();
    };
    let span = (bounds.max - bounds.min).length() / c * 1.2;
    // Beyond 3.7 of the taper's time scale the acceleration has faded (sech² < 1e-8):
    // uniform motion, the world line's own continuation before its first sample.
    let span = span.min(3.7 * 0.1 * c / a0.length().max(1e-300));
    if !(span > 0.0 && span.is_finite()) {
        return line.to_vec();
    }
    let mut out: Vec<_> = (1..=64)
        .rev()
        .map(|k| {
            let dt = -span * f64::from(k) / 64.0;
            let (x, v, a) = physics::beam::tapered(x0, v0, a0, dt, c);
            (t0 + dt, x, v, a)
        })
        .collect();
    out.extend_from_slice(line);
    out
}

/// 99th percentile of a list of magnitudes (ignoring non-finite values).
/// 0 when the quantity vanishes everywhere (e.g. no magnetic field at all): nothing to
/// colour. (It was 1e-300: in the shader's f32 that is 0, and 0/0 painted the whole map.)
/// Where the field is confined to a small area the 99th percentile is 0: then the largest
/// value is used.
fn percentile99(mut v: Vec<f64>) -> f64 {
    v.retain(|x| x.is_finite());
    if v.is_empty() {
        return 0.0;
    }
    v.sort_by(f64::total_cmp);
    let i = (v.len() - 1) * 99 / 100;
    let p = if v[i] > 0.0 { v[i] } else { v[v.len() - 1] };
    if p > 1e-30 { p } else { 0.0 }
}

/// Signed compression into [−1, 1] on an asinh scale: values from `sat / range` to `sat`
/// are distinguishable (`range` = 10^decades).
fn compress(v: f64, sat: f64, range: f64) -> f64 {
    let r = sat / range;
    ((v / r).asinh() / (sat / r).asinh()).clamp(-1.0, 1.0)
}

/// The colour scale: logarithmic over a range, or linear with a gain (`scale` is the
/// range or the gain). Signed, in [−1, 1].
pub fn colour_value(v: f64, sat: f64, linear: bool, scale: f64) -> f64 {
    if sat <= 0.0 {
        // The quantity vanishes everywhere.
        return 0.0;
    }
    if linear {
        (v * scale / sat).clamp(-1.0, 1.0)
    } else {
        compress(v, sat, scale)
    }
}

#[allow(
    clippy::too_many_lines,
    clippy::cast_possible_truncation,
    clippy::cast_sign_loss,
    clippy::cast_precision_loss
)]
pub fn update(
    game: Res<Game>,
    time: Res<Time>,
    mut view: ResMut<RadiationView>,
    mut materials: ResMut<Assets<FieldMaterial>>,
    mut buffers: ResMut<Assets<ShaderBuffer>>,
    mut quads: Query<(&mut Visibility, &mut Transform)>,
) {
    let level = &game.editor.level;
    // Nothing to show: another map, a level without shots (a tube level: its own maps), or
    // waves without a finite speed of light. The view is hidden then: one left as it was
    // stayed over the next level (its picture and arrows) after a level switch.
    let mode = match game.map {
        Some(m @ (MapMode::Waves | MapMode::ParticleField | MapMode::Total))
            if !level.shots.is_empty() && (level.c().is_finite() || m != MapMode::Waves) =>
        {
            m
        }
        _ => {
            if let Ok((mut v, _)) = quads.get_mut(view.entity) {
                *v = Visibility::Hidden;
            }
            view.arrows.clear();
            view.tracers.clear();
            view.shown = None;
            return;
        }
    };
    let c = level.c();
    let flight = game.active_flight();
    let (shot, _) = level.flight_of(flight);
    let preview = game.flights.get(flight).and_then(|f| f.preview.as_ref());
    // A beam: every particle's world line, from the active disturbance's flight (the
    // verdict's own flight once it has arrived: exact at finite c).
    let d_beam = game
        .active_disturbance
        .min(game.beams.len().saturating_sub(1));
    let beam = level
        .has_beams()
        .then(|| game.beams.get(d_beam).and_then(crate::BeamView::shown));
    let verdict_shown = game
        .beams
        .get(d_beam)
        .is_some_and(|b| b.verdict_flight.is_some());
    let t_final = match beam {
        Some(b) => b.map_or(0.0, |b| {
            b.worldlines
                .iter()
                .filter_map(|l| l.last().map(|s| s.0))
                .fold(0.0, f64::max)
        }),
        None => preview.map_or(0.0, |p| p.flight_time),
    };
    let neglected_only = game.neglected_only && beam.is_some();
    let key = (
        game.sent_revision,
        flight,
        mode,
        t_final.to_bits(),
        game.radiation_only,
        neglected_only,
        verdict_shown,
        game.field_quantity == FieldQuantity::S,
        game.flow_average,
    );
    let bounds = level.bounds();
    let size = bounds.max - bounds.min;
    let field = {
        // The flight's own field once it is in (display mesh's electrodes were up to a
        // dozen pixels off next to them, 2026-11-29).
        let ready = t_final > 0.0;
        let scenario_key = (game.sent_revision, flight, ready);
        if view
            .scenario
            .as_ref()
            .is_none_or(|(k, _)| *k != scenario_key)
        {
            let (shot, d) = level.flight_of(flight);
            let resolution = if ready {
                physics::conductor::Resolution::Preview
            } else {
                physics::conductor::Resolution::Display
            };
            let scn = level.scenario_at(shot, d, &game.editor.placement, resolution);
            view.scenario = Some((scenario_key, Box::new(scn)));
        }
        let scn = view
            .scenario
            .as_ref()
            .map(|(_, s)| (**s).clone())
            .expect("built");
        view.obstacles = scn.obstacles;
        view.source_field = scn.field.clone();
        match mode {
            // The full field; its time offset is the shot's launch time, so it is
            // sampled at the flight time.
            MapMode::Total => scn.field,
            _ => time_dependent(&scn.field),
        }
    };
    let launch_time = level.shots[shot].launch.time;
    let Some((samples_h, items_h, statics_h)) = materials
        .get(&view.material)
        .map(|m| (m.samples.clone(), m.items.clone(), m.statics.clone()))
    else {
        return;
    };

    // Once per setup, flight and mode: world lines, colour scales, the static field.
    if view.key != Some(key) {
        view.key = Some(key);
        view.time = f64::NAN;
        view.radiation_only = game.radiation_only;
        view.reacts = level.physics.radiation_reaction;
        view.pasts.write().expect("not poisoned").clear();
        view.sources = match beam {
            Some(b) => {
                // Species by position in the flight (dynamic particles follow the shots).
                let species = level.beam_species(&game.editor.placement);
                b.map_or_else(Vec::new, |b| {
                    b.worldlines
                        .iter()
                        .zip(&b.ends)
                        .zip(&species)
                        .zip(&b.outcomes)
                        .zip(&b.fades)
                        .filter(|((((l, _), _), _), _)| !l.is_empty())
                        .map(|((((l, &end), sp), &o), &fade)| {
                            let samples = with_past(l, &bounds, c);
                            Source {
                                line: SampledWorldline::new(&samples),
                                samples,
                                charge: sp.charge,
                                mass: sp.mass,
                                moment: sp.moment,
                                end,
                                stays: matches!(o, physics::trajectory::Outcome::Collided(_)),
                                fade,
                            }
                        })
                        .collect()
                })
            }
            None => preview
                .and_then(|p| {
                    use physics::trajectory::Outcome;
                    let (line, samples) = worldline(p, level.shots[shot].particle.mass, c)?;
                    let last = p.path.last()?;
                    // Absorbed by a body (the charge stays) or by the detector (drained);
                    // otherwise it flies on.
                    let (end, stays) = match p.outcome {
                        Outcome::Collided(_) => (Some((last.t, last.x)), true),
                        Outcome::Arrived | Outcome::Rejected | Outcome::SkippedGate(_) => {
                            (Some((last.t, last.x)), false)
                        }
                        _ => (None, false),
                    };
                    Some(Source {
                        line,
                        samples,
                        charge: level.shots[shot].particle.charge,
                        mass: level.shots[shot].particle.mass,
                        moment: level.shots[shot].particle.moment,
                        end,
                        stays,
                        fade: None,
                    })
                })
                .into_iter()
                .collect(),
        };
        // Scales from the full field (the baseline): the parts (radiation, left out by the
        // model) are shown on the same colour scale, so that their true size is seen.
        view.neglected_only = false;
        view.radiation_only = false;
        let (t0, t1) = match mode {
            MapMode::Waves => {
                let w = field
                    .antennas
                    .iter()
                    .map(|a| a.omega)
                    .chain(field.external.iter().filter_map(|e| match e {
                        External::Wave(w) => Some(w.omega),
                        External::Uniform { .. } => None,
                    }))
                    .fold(0.0, f64::max);
                let period = if w > 0.0 {
                    2.0 * std::f64::consts::PI / w
                } else {
                    1.0
                };
                (launch_time, launch_time + period)
            }
            _ => (0.0, if t_final > 0.0 { t_final } else { 1.0 }),
        };
        // Sampled over 8 times on the cell grid, in parallel.
        let points: Vec<(f64, DVec3)> = (0..8)
            .flat_map(|k| {
                let t = t0 + (t1 - t0) * (f64::from(k) + 0.5) / 8.0;
                let (nx, ny) = (size.x.floor() as u32, size.y.floor() as u32);
                (0..=ny).flat_map(move |j| {
                    (0..=nx).map(move |i| {
                        (
                            t,
                            DVec3::new(
                                bounds.min.x + f64::from(i),
                                bounds.min.y + f64::from(j),
                                0.0,
                            ),
                        )
                    })
                })
            })
            .collect();
        let v = &*view;
        let fr = &field;
        let (bs, es): (Vec<f64>, Vec<f64>) = points
            .par_iter()
            .filter_map(|&(t, x)| sample(v, fr, mode, x, t, c).map(|(e, b)| (b.abs(), e.length())))
            .unzip();
        view.b_sat = percentile99(bs);
        view.e_sat = percentile99(es);
        view.neglected_only = neglected_only;
        view.radiation_only = game.radiation_only;
        // The size of the part shown, relative to the baseline.
        if view.neglected_only || view.radiation_only {
            let v = &*view;
            let (bs, es): (Vec<f64>, Vec<f64>) = points
                .par_iter()
                .filter_map(|&(t, x)| {
                    sample(v, fr, mode, x, t, c).map(|(e, b)| (b.abs(), e.length()))
                })
                .unzip();
            let ratio = |p: f64, sat: f64| if sat > 0.0 { p / sat } else { 0.0 };
            view.part_b = ratio(percentile99(bs), view.b_sat);
            view.part_e = ratio(percentile99(es), view.e_sat);
        } else {
            view.part_b = 1.0;
            view.part_e = 1.0;
        }
        // The energy flow: the static part of the rest (with antennas that do not
        // oscillate) and its oscillating sources by frequency, for the average over a
        // period; the scale of each part, for the flow shown (finite c only).
        view.still = static_part(&field);
        view.still.antennas = field
            .antennas
            .iter()
            .filter(|a| a.omega == 0.0)
            .copied()
            .collect();
        view.groups = frequency_groups(&field);
        view.average = game.flow_average;
        view.c = c;
        view.tracers.clear();
        if game.field_quantity == FieldQuantity::S && c.is_finite() {
            let v = &*view;
            let per_point: Vec<[f64; 4]> = points
                .par_iter()
                .filter_map(|&(t, x)| {
                    flows_at(v, fr, mode, x, t, c).map(|f| f.map(|(s, _)| s.length()))
                })
                .collect();
            for part in FlowPart::ALL {
                view.s_sat[part.index()] =
                    percentile99(per_point.iter().map(|p| p[part.index()]).collect());
            }
        }
        // The static part of the total field on a grid, once per setup, split into the
        // parts that a circuit or a ramp scales in time (summed at the time shown, below).
        // Nothing is drawn inside the bodies (the shader's exact mask, `body_items`); a
        // texel there holds the field just outside the body's surface, so that the
        // interpolation near it does not fall towards a value of the inside.
        view.static_parts.clear();
        view.static_time = f64::NAN;
        let grid = if mode == MapMode::Total {
            let (w, h) = (
                (size.x * STATIC_PER_CELL).ceil().max(2.0) as u32,
                (size.y * STATIC_PER_CELL).ceil().max(2.0) as u32,
            );
            let mut still = static_part(&field);
            // The picture evaluation of the flight's panels (test E6).
            still.electrodes.picture = true;
            view.static_field = still.clone();
            let parts = grid_parts(&still);
            let obstacles = &view.obstacles;
            let still = &still;
            let mut grids = Vec::new();
            for (part, f) in parts {
                let data: Vec<[f32; 4]> = (0..h)
                    .into_par_iter()
                    .flat_map_iter(|j| {
                        let y = bounds.min.y + (f64::from(j) + 0.5) / f64::from(h) * size.y;
                        let f = &f;
                        (0..w).map(move |i| {
                            let x = bounds.min.x + (f64::from(i) + 0.5) / f64::from(w) * size.x;
                            let x = outside(obstacles, DVec3::new(x, y, 0.0));
                            let s = part_sample(part, f, still, x);
                            [s[0] as f32, s[1] as f32, s[2] as f32, 0.0]
                        })
                    })
                    .collect();
                grids.push((part, data));
            }
            view.static_parts = grids;
            UVec4::new(w, h, 1, 0)
        } else {
            UVec4::ZERO
        };
        if let Some(mut m) = materials.get_mut(&view.material) {
            m.params.grid = grid;
        }
        if std::env::var("EM_CAPTURE").is_ok() {
            eprintln!(
                "radiation scales: B {:.3e}, E {:.3e}; {} electrode panels",
                view.b_sat,
                view.e_sat,
                view.static_field.electrodes.panels().count()
            );
        }
    }

    // Time shown: lab time for waves, flight time for the particles' own fields.
    let t_anim = if game.animate {
        game.anim_time
    } else {
        t_final
    };
    // The static grid at the time shown (once if nothing in it changes in time).
    if !view.static_parts.is_empty() {
        let moving = view.static_parts.len() > 1;
        if view.static_time.is_nan() || (moving && view.static_time.to_bits() != t_anim.to_bits()) {
            let data = static_grid(&view.static_parts, &view.still, t_anim);
            if let Some(mut b) = buffers.get_mut(&statics_h) {
                *b = buffer(data);
            }
            view.static_time = t_anim;
        }
    }
    let t = match mode {
        MapMode::Waves => launch_time + t_anim,
        _ => t_anim,
    };
    let linear = game.field_linear;
    let range = if linear {
        10f64.powf(game.field_gain_decades)
    } else {
        10f64.powf(game.field_range_decades)
    };
    let quantity = game.field_quantity;

    // GPU inputs for this frame: times relative to t, phases at t.
    let started = std::time::Instant::now();
    let mut samples: Vec<[f32; 4]> = Vec::new();
    let mut items: Vec<[f32; 4]> = Vec::new();
    let pasts = (view.neglected_only && c.is_finite()).then(|| pasts_at(&view, t, c));
    // The waves view shows the antennas and waves alone, as its arrows and scales (`sample`);
    // the shader added the moving charges' field there until 2026-11-30 (DEC-58).
    let shown_sources = if mode == MapMode::Waves {
        &view.sources[..0]
    } else {
        &view.sources[..]
    };
    for (i, s) in shown_sources.iter().enumerate() {
        items.push([
            (samples.len() / 2) as f32,
            s.samples.len() as f32,
            s.charge as f32,
            if s.end.is_some() { 1.0 } else { 0.0 },
        ]);
        let (te, xe) = s.end.unwrap_or((f64::INFINITY, DVec3::ZERO));
        items.push([
            (te - t).min(1e30) as f32,
            xe.x as f32,
            xe.y as f32,
            if s.stays { 1.0 } else { 0.0 },
        ]);
        // The world line's origin: its position now (where it last was, once its samples
        // end), rounded to f32. The shader takes positions relative to it, so that near the
        // charge they carry f32's relative precision of the distance, not of the arena's
        // coordinates (~1e-6 cells: the continued past's Newton test failed on that noise
        // within about a cell of a charge and fell back to the tapered acceleration pixel by
        // pixel, the left-out view's speckle; DEC-58). The samples hold the drift from the
        // uniform motion now (`radiation.wgsl` `Line`): the difference of the world line and
        // its continued past near the present is formed from the two drifts.
        let t_last = s.samples.last().map_or(t, |l| l.0);
        let (here, v_now, _) = physics::lienard::Worldline::state(&s.line, t.min(t_last));
        let origin = [here.x as f32, here.y as f32];
        let (ox, oy) = (f64::from(origin[0]), f64::from(origin[1]));
        items.push([
            s.moment as f32,
            s.fade.map_or(0.0, |f| f.rate as f32),
            origin[0],
            origin[1],
        ]);
        // The quasi-static interaction's continued past (`physics::beam::first_pass`): its
        // motion in the fields it feels now, `(U₀, ω²)`, `(Λ U₀, valid)`, `(Λ² U₀, 0)`,
        // and the jerk of their change along its path, `(Δȧ, T, 0)`.
        let motion = pasts.as_ref().and_then(|p| match p[i] {
            Some(Continuation::Fields(m, corr)) => Some((m.parameters(), corr)),
            _ => None,
        });
        // Then its position now (relative to the origin) and velocity now, and the motion's
        // drift from that uniform motion: `n_k = ((Λᵏ U₀)_xy U₀⁰ − U₀,xy (Λᵏ U₀)⁰) / U₀⁰`,
        // so that `x − x_now − v_now τ = C₁ n₁ + S₂ n₂` and `v − v_now = c (S₁ n₁ + C₁ n₂)/U⁰`
        // (the uniform parts cancelled here in f64).
        let now = [
            (here.x - ox) as f32,
            (here.y - oy) as f32,
            v_now.x as f32,
            v_now.y as f32,
        ];
        match motion {
            Some(((u0, v1, v2, w2), corr)) => {
                items.push([u0[0] as f32, u0[1] as f32, u0[2] as f32, w2 as f32]);
                items.push([v1[0] as f32, v1[1] as f32, v1[2] as f32, 1.0]);
                items.push([v2[0] as f32, v2[1] as f32, v2[2] as f32, 0.0]);
                items.push([
                    corr.jerk.x as f32,
                    corr.jerk.y as f32,
                    corr.scale as f32,
                    0.0,
                ]);
                items.push(now);
                items.push(motion_drift(u0, v1, v2).map(|d| d as f32));
            }
            None => {
                items.extend([[0.0; 4]; 4]);
                items.push(now);
                items.push([0.0; 4]);
            }
        }
        for &(ts, x, v, a) in &s.samples {
            let tau = ts - t;
            let drift = x - here - v_now * tau;
            let dv = v - v_now;
            samples.push([tau as f32, drift.x as f32, drift.y as f32, dv.x as f32]);
            samples.push([dv.y as f32, a.x as f32, a.y as f32, 0.0]);
        }
    }
    // Phases reduced in f64 (f32 would lose them over long times).
    let tau = std::f64::consts::TAU;
    let t_field = t + field.time_offset;
    for a in &field.antennas {
        let ph = (a.omega * t_field + a.phase).rem_euclid(tau);
        items.push([
            a.position.x as f32,
            a.position.y as f32,
            a.amplitude.x as f32,
            a.amplitude.y as f32,
        ]);
        // Its frequency group, for the flow averaged over a period (static: 255).
        let group = if a.omega == 0.0 {
            STATIC_GROUP
        } else {
            group_index(&view.groups, a.omega)
        };
        items.push([a.omega as f32, ph as f32, a.radius as f32, group as f32]);
    }
    let mut n_waves = 0u32;
    for e in &field.external {
        if let External::Wave(w) = e
            && w.omega != 0.0
        {
            let ph = (w.omega * t_field + w.phase).rem_euclid(tau);
            items.push([
                w.direction.x as f32,
                w.direction.y as f32,
                w.polarization.x as f32,
                w.polarization.y as f32,
            ]);
            items.push([
                w.amplitude as f32,
                w.omega as f32,
                ph as f32,
                group_index(&view.groups, w.omega) as f32,
            ]);
            n_waves += 1;
        }
    }
    // The bodies, their exact shapes (the total and particle-field views draw nothing inside;
    // the waves view draws everywhere, as `sample`).
    let n_bodies = if mode == MapMode::Waves {
        0
    } else {
        let bodies = body_items(&view.obstacles);
        let n = bodies.len() / 3;
        items.extend(bodies);
        n as u32
    };
    // The total view's coils, charges, magnets, electrode and ferrite panels, exact
    // (`coil_items`, `point_items`, `panel_items`; the grid leaves them out).
    let (n_loops, n_segments, n_charges, n_magnets, (n_panels, n_ferrites), panel_far) =
        if mode == MapMode::Total {
            let (coils, loops, segments) = coil_items(&view.static_field, t);
            items.extend(coils);
            let (points, charges, magnets) = point_items(&view.static_field);
            items.extend(points);
            let (panels, n, far) = panel_items(&view.static_field, t);
            items.extend(panels);
            (loops, segments, charges, magnets, n, far)
        } else {
            (0, 0, 0, 0, (0, 0), 0.0)
        };
    let n_induced = if mode == MapMode::Total {
        let induced = induced_items(&view.static_field);
        let n = induced.len() as u32;
        items.extend(induced);
        n
    } else {
        0
    };
    if let Some(mut b) = buffers.get_mut(&samples_h) {
        *b = buffer(samples);
    }
    if let Some(mut b) = buffers.get_mut(&items_h) {
        *b = buffer(items);
    }
    let flow = quantity == FieldQuantity::S && c.is_finite();
    // In the particle-field view the colour (B_z or |E|) is the moving charges' field
    // alone, as its arrows and scale are; the antennas and waves are uploaded only as the
    // rest of the energy flow's exchange and external parts. (Until 2026-10 they were
    // added to the colour too, so a level's light wave filled the view, saturated on the
    // particle's far smaller scale: level 84.)
    let charges_only = mode == MapMode::ParticleField;
    let flags = u32::from(view.radiation_only)
        | (u32::from(view.neglected_only) << 1)
        | (u32::from(quantity == FieldQuantity::E) << 2)
        | (u32::from(linear) << 3)
        | (u32::from(flow) << 4)
        | (u32::from(charges_only) << 5)
        | view.audit_flags;
    let part = game.flow_part;
    let averaged = view.average && !view.groups.is_empty();
    let flow_bits = part.index() as u32
        | (u32::from(averaged) << 2)
        | ((view.groups.len().min(254) as u32) << 8);
    if let Some(mut m) = materials.get_mut(&view.material) {
        m.params.area = Vec4::new(
            bounds.min.x as f32,
            bounds.min.y as f32,
            size.x as f32,
            size.y as f32,
        );
        m.params.scales = Vec4::new(
            if c.is_finite() { c as f32 } else { 0.0 },
            view.b_sat as f32,
            view.e_sat as f32,
            range as f32,
        );
        m.params.grid.w = shown_sources.len() as u32;
        m.params.counts = UVec4::new(field.antennas.len() as u32, n_waves, flags, flow_bits);
        m.params.bodies = UVec4::new(n_bodies, n_loops, n_segments, 0);
        m.params.points = UVec4::new(n_charges, n_magnets, n_panels, n_ferrites);
        m.params.panels = Vec4::new(panel_far, 0.0, 0.0, 0.0);
        m.params.induced = UVec4::new(n_induced, 0, 0, 0);
        // The flow's saturation, with the constant c²/4π (the GPU forms E × B_z), its factors
        // E and B_z in units of their scales (f32 would underflow in the game's units).
        let unit = |s: f64| if s > 0.0 { s } else { 1.0 };
        let (e_unit, b_unit) = (unit(view.e_sat), unit(view.b_sat));
        m.params.flow = Vec4::new(
            (view.s_sat[part.index()] * 4.0 * std::f64::consts::PI / (c * c) / (e_unit * b_unit))
                as f32,
            e_unit as f32,
            b_unit as f32,
            0.0,
        );
    }
    if let Ok((mut vis, mut tr)) = quads.get_mut(view.entity) {
        *vis = Visibility::Visible;
        let center = (bounds.max + bounds.min) * 0.5;
        tr.translation = Vec3::new(center.x as f32, center.y as f32, -9.0);
        tr.scale = Vec3::new(size.x as f32, size.y as f32, 1.0);
    }
    if std::env::var_os("EM_AUDIT").is_some() {
        view.shown = Some(Shown {
            field: field.clone(),
            mode,
            t,
            c,
            quantity,
            linear,
            range,
            part,
            flow,
        });
    }

    // Energy tracers: every frame, with the field at the time shown, at the animation's
    // pace (4 time units per second at speed 1, as `animate`).
    let real_dt = time.delta_secs();
    advance_tracers(
        &mut view,
        &field,
        mode,
        &bounds,
        t,
        part,
        flow && game.flow_tracers,
        f64::from(real_dt) * 4.0 * game.playback_speed,
        real_dt,
        linear,
        range,
    );

    // E arrows, or S arrows for the energy flow (CPU): only when the time or the style
    // changed.
    let style = (
        game.field_quantity,
        game.field_range_decades.to_bits()
            ^ game.field_gain_decades.to_bits().rotate_left(1)
            ^ u64::from(linear),
        game.show_field_arrows,
        part,
    );
    if t.to_bits() == view.time.to_bits() && style == view.style {
        return;
    }
    view.time = t;
    view.style = style;
    let mut arrows = Vec::new();
    if game.show_field_arrows {
        let mut points = Vec::new();
        let mut y = bounds.min.y + 0.5 * ARROW_SPACING;
        while y < bounds.max.y {
            let mut x = bounds.min.x + 0.5 * ARROW_SPACING;
            while x < bounds.max.x {
                points.push(DVec3::new(x, y, 0.0));
                x += ARROW_SPACING;
            }
            y += ARROW_SPACING;
        }
        let v = &*view;
        let fr = &field;
        arrows = points
            .par_iter()
            .filter_map(|&x| {
                let (a, sat) = if flow {
                    (
                        flow_at(v, fr, mode, x, t, c, part)?.0,
                        v.s_sat[part.index()],
                    )
                } else {
                    (sample(v, fr, mode, x, t, c)?.0, v.e_sat)
                };
                let len =
                    (colour_value(a.length(), sat, linear, range) * 0.9 * ARROW_SPACING) as f32;
                let d = Vec2::new(a.x as f32, a.y as f32).normalize_or_zero();
                (len > 0.05).then_some((Vec2::new(x.x as f32, x.y as f32), d * len))
            })
            .collect();
    }
    view.arrows = arrows;
    if std::env::var("EM_CAPTURE").is_ok() {
        eprintln!(
            "radiation view: {:.2} ms",
            started.elapsed().as_secs_f64() * 1e3
        );
    }
}

/// The point just outside the bodies nearest to `x` (`x` itself when it lies in none): moved
/// along each containing body's distance gradient to a thousandth of a cell beyond its
/// surface, a few times for bodies that overlap.
fn outside(obstacles: &[Shape], mut x: DVec3) -> DVec3 {
    const BEYOND: f64 = 1e-3;
    const STEP: f64 = 1e-6;
    for _ in 0..4 {
        let Some(o) = obstacles.iter().find(|o| o.signed_distance(x) < 0.0) else {
            return x;
        };
        let d = |dx: f64, dy: f64| o.signed_distance(x + DVec3::new(dx, dy, 0.0));
        let g = DVec3::new(
            d(STEP, 0.0) - d(-STEP, 0.0),
            d(0.0, STEP) - d(0.0, -STEP),
            0.0,
        );
        // On a wire's axis the gradient vanishes: out along x.
        let n = g.try_normalize().unwrap_or(DVec3::X);
        x += n * (BEYOND - o.signed_distance(x));
    }
    x
}

/// The bodies for the shader's mask (`radiation.wgsl` `body_distance`), three vec4 each:
/// a sphere `(0, centre)`, `(radius, 0, 0, 0)`; a torus `(1, centre)`, `(normal, major)`,
/// `(minor, 0, 0, 0)`; a capsule `(2, a)`, `(b, radius)`; a box `(3, centre)`, `(axis.x,
/// axis.y, margin, 0)`, `(half)`. Their signed distances are the physics' (`Shape`), exact:
/// the static grid's bilinear mask put a body's edge up to half a texel (a twelfth of a cell,
/// 3 pixels) off and wavy (the display audit, 2026-11-30: a coil's wire).
#[allow(clippy::cast_possible_truncation)]
fn body_items(obstacles: &[Shape]) -> Vec<[f32; 4]> {
    let v = |x: DVec3, w: f64| [x.x as f32, x.y as f32, x.z as f32, w as f32];
    let mut out = Vec::with_capacity(3 * obstacles.len());
    for o in obstacles {
        let [a, b, c] = match o {
            Shape::Sphere(s) => [
                [0.0, s.center.x as f32, s.center.y as f32, s.center.z as f32],
                [s.radius as f32, 0.0, 0.0, 0.0],
                [0.0; 4],
            ],
            Shape::Torus(t) => [
                [1.0, t.center.x as f32, t.center.y as f32, t.center.z as f32],
                v(t.normal, t.major),
                [t.minor as f32, 0.0, 0.0, 0.0],
            ],
            Shape::Capsule(c) => [
                [2.0, c.a.x as f32, c.a.y as f32, c.a.z as f32],
                v(c.b, c.radius),
                [0.0; 4],
            ],
            Shape::Box(b) => [
                [3.0, b.center.x as f32, b.center.y as f32, b.center.z as f32],
                [b.axis.x as f32, b.axis.y as f32, b.margin as f32, 0.0],
                v(b.half, 0.0),
            ],
        };
        out.extend([a, b, c]);
    }
    out
}

/// A part of the static field on the Total view's grid and what scales it.
#[derive(Clone, Copy, Debug, PartialEq)]
enum StaticPart {
    /// Everything that does not change in time (coefficient 1).
    Fixed,
    /// Electrode `e`'s unit system, scaled by the circuit's shift of its potential.
    Electrode(usize),
    /// Loop or polygonal coil `i`'s field per unit strength κ, and its induced field
    /// `−A` per unit rate dκ/dt.
    LoopKappa(usize),
    LoopRate(usize),
    PolygonKappa(usize),
    PolygonRate(usize),
}

/// The parts of `still`'s field (the Total view's static part) for the grid: a circuit's
/// electrodes and coils and the ramped coils apart, each a field that the part's
/// coefficient scales (the field is linear in them), the rest `Fixed`. Recomputing the
/// grid at every frame would cost ~1e8 panel evaluations; the parts are summed instead.
fn static_parts(still: &LevelField) -> Vec<(StaticPart, LevelField)> {
    let in_time = |i: usize, rate: f64, circle: bool| {
        rate != 0.0
            || still.drives.as_ref().is_some_and(|d| {
                if circle {
                    d.loops.iter().any(|&(l, _)| l == i)
                } else {
                    d.polygons.iter().any(|&(p, _)| p == i)
                }
            })
    };
    let mut fixed = still.clone();
    fixed.drives = None;
    fixed.loops = Vec::new();
    fixed.polygons = Vec::new();
    let mut parts = Vec::new();
    let empty = LevelField {
        time_offset: still.time_offset,
        ..LevelField::default()
    };
    for (i, l) in still.loops.iter().enumerate() {
        if in_time(i, l.rate, true) {
            let mut unit = empty.clone();
            unit.loops.push(physics::magnetic::CircularLoop {
                kappa: 1.0,
                rate: 0.0,
                ..*l
            });
            parts.push((StaticPart::LoopKappa(i), unit));
            parts.push((StaticPart::LoopRate(i), empty.clone()));
        } else {
            fixed.loops.push(*l);
        }
    }
    for (i, p) in still.polygons.iter().enumerate() {
        if in_time(i, p.rate, false) {
            let mut unit = empty.clone();
            unit.polygons.push(physics::magnetic::PolygonCoil {
                kappa: 1.0,
                rate: 0.0,
                ..p.clone()
            });
            parts.push((StaticPart::PolygonKappa(i), unit));
            parts.push((StaticPart::PolygonRate(i), empty.clone()));
        } else {
            fixed.polygons.push(p.clone());
        }
    }
    if let Some(d) = &still.drives {
        for &(e, _) in &d.electrodes {
            let mut unit = empty.clone();
            unit.electrodes = still.electrodes.unit_system(e);
            parts.push((StaticPart::Electrode(e), unit));
        }
    }
    parts.insert(0, (StaticPart::Fixed, fixed));
    parts
}

/// The parts the total view's grid holds: `static_parts` without the coils' magnetic field,
/// the fixed charges, the magnets, the electrodes, the ferrites and the conducting spheres'
/// induced charges, which the shader sums exactly (`coil_items`, `point_items`,
/// `panel_items`, `induced_items`): they vary on the scale of a wire's
/// radius (0.1 cells), as 1/r² and 1/r³, or as a panel's edge singularity, below the grid's
/// spacing near them, and the interpolation put the energy flow next to a coil's wire up to
/// 6 colour steps off, two cells from a magnet 5, beside a plate's ends and corners 2.1,
/// and B_z along a ferrite's faces up to 80 (where the magnetic charge of the panels above
/// the plane meets its mirror's, opposite, a logarithmic singularity; the display audit,
/// 2026-11-30); a sphere's field is smooth outside it, but the grid's small error showed
/// beside a null of |E| on the logarithmic scale (Image charge, 1.1 steps). The coils' induced fields (−A per unit rate) stay on the
/// grid: smooth (logarithmic) at the wire.
fn grid_parts(still: &LevelField) -> Vec<(StaticPart, LevelField)> {
    static_parts(still)
        .into_iter()
        .filter(|(p, _)| {
            !matches!(
                p,
                StaticPart::LoopKappa(_) | StaticPart::PolygonKappa(_) | StaticPart::Electrode(_)
            )
        })
        .map(|(p, mut f)| {
            if p == StaticPart::Fixed {
                f.loops.clear();
                f.polygons.clear();
                f.coulomb = physics::field::Coulomb::default();
                f.dipoles.clear();
                f.electrodes = physics::bem::Electrodes::default();
                f.ferrites = physics::bem::Ferrites::default();
                f.conductors = physics::conductor::Conductors::default();
            }
            (p, f)
        })
        .collect()
}

/// The electrodes' potential shifts at flight time `t`: a circuit's electrodes at their
/// potentials then (as `LevelField::sample` and `part_coefficient` take them).
fn electrode_shifts(still: &LevelField, t: f64) -> Vec<(usize, f64)> {
    still
        .drives
        .as_ref()
        .map(|d| d.electrode_shifts(t + still.time_offset))
        .unwrap_or_default()
}

/// The total view's electrode panels (upper halves) at flight time `t`, then its ferrite
/// panels (upper halves), for the shader (`radiation.wgsl` `panels_field`, `ferrites_bz`,
/// as potential.wgsl's), each with its surface charge (an electrode's then,
/// `Electrodes::panels_shifted`; a ferrite's magnetic one, fixed): `(centroid, σ area)`,
/// `(a, σ)`, `(b, size)`, `(c, area)`; with their numbers and the distance beyond which the
/// shader sums a panel as a point source at its centroid (`PANEL_FAR` of the largest panel
/// size). Within `PICTURE_NEAR` of a panel's size it integrates the panel exactly, between
/// the two by the three-point rule, as the CPU's field it is shown beside
/// (`Electrodes::picture_sample`; `Ferrites::field` integrates every panel exactly).
#[allow(clippy::cast_possible_truncation)]
fn panel_items(still: &LevelField, t: f64) -> (Vec<[f32; 4]>, (u32, u32), f32) {
    let v = |x: DVec3, w: f64| [x.x as f32, x.y as f32, x.z as f32, w as f32];
    let shifts = electrode_shifts(still, t);
    let mut out = Vec::new();
    let mut largest = 0.0_f64;
    for (p, s) in still
        .electrodes
        .panels_shifted(&shifts)
        .chain(still.ferrites.panels())
    {
        out.push(v(p.centroid(), s * p.area()));
        out.push(v(p.a, s));
        out.push(v(p.b, p.size()));
        out.push(v(p.c, p.area()));
        largest = largest.max(p.size());
    }
    let n = (out.len() / 4) as u32;
    let n_ferrites = still.ferrites.panels().count() as u32;
    (
        out,
        (n - n_ferrites, n_ferrites),
        (crate::potential::PANEL_FAR * largest) as f32,
    )
}

/// The total view's charges induced on conducting spheres for the shader (`radiation.wgsl`
/// `induced_field`): each `(x, y, q, z)`, Kelvin images and the remainder's equivalent
/// charges (`Conductors::induced`), point charges inside the spheres, some off the plane.
#[allow(clippy::cast_possible_truncation)]
fn induced_items(still: &LevelField) -> Vec<[f32; 4]> {
    still
        .conductors
        .induced
        .charges()
        .map(|(p, q)| [p.x as f32, p.y as f32, q as f32, p.z as f32])
        .collect()
}

/// The total view's fixed charges and magnets for the shader (`radiation.wgsl`
/// `points_field`): each charge `(position, q, cloud radius)` (0 for a point charge), each
/// magnet `(position, m_z, 0)` (in the plane its B_z is `−m_z/r³`); with their numbers.
#[allow(clippy::cast_possible_truncation)]
fn point_items(still: &LevelField) -> (Vec<[f32; 4]>, u32, u32) {
    let mut out = Vec::new();
    for (p, q, r) in still.coulomb.sources() {
        out.push([p.x as f32, p.y as f32, q as f32, r as f32]);
    }
    let charges = out.len() as u32;
    for d in &still.dipoles {
        out.push([
            d.position.x as f32,
            d.position.y as f32,
            d.moment.z as f32,
            0.0,
        ]);
    }
    (out, charges, still.dipoles.len() as u32)
}

/// The total view's coils at flight time `t` for the shader (`radiation.wgsl` `coils_bz`):
/// each loop `(centre, radius, κ)`, then each polygon's segments `(a, b)`, `(κ, 0, 0, 0)`,
/// their strengths as the circuit or the ramp has them then (`part_coefficient`); with the
/// numbers of loops and of segments. The coils lie in the board's plane (the level
/// format's), as the potential map's shader takes them.
#[allow(clippy::cast_possible_truncation)]
fn coil_items(still: &LevelField, t: f64) -> (Vec<[f32; 4]>, u32, u32) {
    let mut out = Vec::new();
    for (i, l) in still.loops.iter().enumerate() {
        let kappa = part_coefficient(StaticPart::LoopKappa(i), still, t);
        out.push([
            l.center.x as f32,
            l.center.y as f32,
            l.radius as f32,
            kappa as f32,
        ]);
    }
    let mut segments = 0;
    for (k, poly) in still.polygons.iter().enumerate() {
        let kappa = part_coefficient(StaticPart::PolygonKappa(k), still, t);
        let v = &poly.vertices;
        for i in 0..v.len() {
            let (a, b) = (v[i], v[(i + 1) % v.len()]);
            out.push([a.x as f32, a.y as f32, b.x as f32, b.y as f32]);
            out.push([kappa as f32, 0.0, 0.0, 0.0]);
            segments += 1;
        }
    }
    (out, still.loops.len() as u32, segments)
}

/// A part's (E_x, E_y, B_z) at `x` at unit coefficient: the induced field per unit rate,
/// −A, or the part's field (nothing in it changes in time).
fn part_sample(part: StaticPart, f: &LevelField, still: &LevelField, x: DVec3) -> [f64; 3] {
    let e = match part {
        StaticPart::LoopRate(k) => -still.loops[k].unit_vector_potential(x),
        StaticPart::PolygonRate(k) => -still.polygons[k].unit_vector_potential(x),
        _ => {
            let s = f.sample(x, 0.0);
            return [s.e.x, s.e.y, s.b.z];
        }
    };
    [e.x, e.y, 0.0]
}

/// A part's coefficient at flight time `t` (lab time `t` + the field's time offset).
fn part_coefficient(part: StaticPart, still: &LevelField, t: f64) -> f64 {
    let t_lab = t + still.time_offset;
    let drives = still.drives.as_ref();
    match part {
        StaticPart::Fixed => 1.0,
        StaticPart::Electrode(e) => drives
            .map(|d| d.electrode_shifts(t_lab))
            .and_then(|s| s.iter().find(|(k, _)| *k == e).map(|(_, v)| *v))
            .unwrap_or(0.0),
        StaticPart::LoopKappa(i) => drives
            .and_then(|d| d.loop_strength(i, t_lab))
            .map_or_else(|| still.loops[i].kappa_at(t_lab), |(k, _)| k),
        StaticPart::LoopRate(i) => drives
            .and_then(|d| d.loop_strength(i, t_lab))
            .map_or(still.loops[i].rate, |(_, r)| r),
        StaticPart::PolygonKappa(i) => drives
            .and_then(|d| d.polygon_strength(i, t_lab))
            .map_or_else(|| still.polygons[i].kappa_at(t_lab), |(k, _)| k),
        StaticPart::PolygonRate(i) => drives
            .and_then(|d| d.polygon_strength(i, t_lab))
            .map_or(still.polygons[i].rate, |(_, r)| r),
    }
}

/// The static grid at flight time `t`: the parts' grids summed with their coefficients.
#[allow(clippy::cast_possible_truncation)]
fn static_grid(parts: &[(StaticPart, Vec<[f32; 4]>)], still: &LevelField, t: f64) -> Vec<[f32; 4]> {
    let Some((_, first)) = parts.first() else {
        return Vec::new();
    };
    let mut out = first.clone();
    for (part, grid) in &parts[1..] {
        let c = part_coefficient(*part, still, t) as f32;
        for (o, g) in out.iter_mut().zip(grid) {
            o[0] += c * g[0];
            o[1] += c * g[1];
            o[2] += c * g[2];
        }
    }
    out
}

/// The static part of a level field: without antennas and oscillating waves.
fn static_part(field: &LevelField) -> LevelField {
    let mut f = field.clone();
    f.antennas.clear();
    f.external
        .retain(|e| !matches!(e, External::Wave(w) if w.omega != 0.0));
    f
}

/// Frequency group index of the GPU's antennas that do not oscillate (ω = 0): static.
const STATIC_GROUP: u32 = 255;

/// The oscillating sources of a level field by frequency: antennas and plane waves of the
/// same ω together, each group a field of its own (for the flow averaged over a period:
/// the cross terms of different frequencies and of the static part average out).
fn frequency_groups(field: &LevelField) -> Vec<(f64, LevelField)> {
    let mut groups: Vec<(f64, LevelField)> = Vec::new();
    let group = |groups: &mut Vec<(f64, LevelField)>, w: f64| -> usize {
        if let Some(k) = groups.iter().position(|g| g.0.to_bits() == w.to_bits()) {
            k
        } else {
            groups.push((
                w,
                LevelField {
                    time_offset: field.time_offset,
                    ..LevelField::default()
                },
            ));
            groups.len() - 1
        }
    };
    for a in field.antennas.iter().filter(|a| a.omega != 0.0) {
        let k = group(&mut groups, a.omega);
        groups[k].1.antennas.push(*a);
    }
    for e in &field.external {
        if let External::Wave(w) = e
            && w.omega != 0.0
        {
            let k = group(&mut groups, w.omega);
            groups[k].1.external.push(*e);
        }
    }
    groups
}

/// The index of an oscillating source's frequency group (as `frequency_groups` orders
/// them), for the GPU.
fn group_index(groups: &[(f64, LevelField)], omega: f64) -> u32 {
    #[allow(clippy::cast_possible_truncation)]
    let k = groups
        .iter()
        .position(|g| g.0.to_bits() == omega.to_bits())
        .unwrap_or(0) as u32;
    k
}

/// The view's field at a point, split into the moving charges' field and the rest (what
/// the view shows besides them: static sources in the total view, antennas and waves).
#[derive(Clone, Copy, Debug)]
struct Split {
    e_rest: DVec3,
    b_rest: DVec3,
    e_charges: DVec3,
    b_charges: DVec3,
}

/// `Split` at `x`, time `t`; `None` inside a source (as `sample`).
fn sample_split(
    view: &RadiationView,
    field: &LevelField,
    mode: MapMode,
    x: DVec3,
    t: f64,
    c: f64,
) -> Option<Split> {
    if field
        .antennas
        .iter()
        .any(|a| (x - a.position).length() < a.radius)
    {
        return None;
    }
    let f = field.sample(x, t);
    let (e, bz) = match mode {
        MapMode::Waves => (DVec3::ZERO, 0.0),
        _ => {
            // Inside bodies nothing is drawn (the GPU's mask of the static grid).
            if view.obstacles.iter().any(|o| o.signed_distance(x) < 0.0) {
                return None;
            }
            charges(view, x, t, c)?
        }
    };
    Some(Split {
        e_rest: f.e,
        b_rest: DVec3::Z * f.b.z,
        e_charges: e,
        b_charges: DVec3::Z * bz,
    })
}

/// The energy flow `S` and energy density `u` of every part (`physics::poynting`, in
/// `FlowPart` order), at `x` and time `t`: all, the charges' own terms, the exchange terms,
/// the rest's own terms. Averaged over a period of the oscillating sources (the charges
/// held at time `t`): the rest's flow and energy are its static part's plus, for each
/// frequency, `½ (S(t) + S(t + T/4))` (exact for one frequency); the cross terms of
/// different frequencies, of the oscillating and the static fields, and of the charges
/// with the oscillating fields average out.
fn flows_at(
    view: &RadiationView,
    field: &LevelField,
    mode: MapMode,
    x: DVec3,
    t: f64,
    c: f64,
) -> Option<[(DVec3, f64); 4]> {
    use physics::poynting::{energy_density, exchange, poynting};
    let s = sample_split(view, field, mode, x, t, c)?;
    let own = (
        poynting(s.e_charges, s.b_charges, c),
        energy_density(s.e_charges, s.b_charges, c),
    );
    let (rest, (ux, sx)) = if view.average && !view.groups.is_empty() {
        let st = view.still.sample(x, t);
        let (es, bs) = (st.e, DVec3::Z * st.b.z);
        let mut rest = (poynting(es, bs, c), energy_density(es, bs, c));
        for (w, g) in &view.groups {
            for dt in [0.0, std::f64::consts::FRAC_PI_2 / w] {
                let f = g.sample(x, t + dt);
                let (e, b) = (f.e, DVec3::Z * f.b.z);
                rest.0 += poynting(e, b, c) * 0.5;
                rest.1 += energy_density(e, b, c) * 0.5;
            }
        }
        (rest, exchange(s.e_charges, s.b_charges, es, bs, c))
    } else {
        (
            (
                poynting(s.e_rest, s.b_rest, c),
                energy_density(s.e_rest, s.b_rest, c),
            ),
            exchange(s.e_charges, s.b_charges, s.e_rest, s.b_rest, c),
        )
    };
    Some([
        (own.0 + sx + rest.0, own.1 + ux + rest.1),
        own,
        (sx, ux),
        rest,
    ])
}

/// `flows_at` for one part.
fn flow_at(
    view: &RadiationView,
    field: &LevelField,
    mode: MapMode,
    x: DVec3,
    t: f64,
    c: f64,
    part: FlowPart,
) -> Option<(DVec3, f64)> {
    flows_at(view, field, mode, x, t, c).map(|f| f[part.index()])
}

/// `(E, B_z)` of the shown sources at `x`, time `t`; `None` inside a source.
fn sample(
    view: &RadiationView,
    field: &LevelField,
    mode: MapMode,
    x: DVec3,
    t: f64,
    c: f64,
) -> Option<(DVec3, f64)> {
    match mode {
        MapMode::Waves => {
            if field
                .antennas
                .iter()
                .any(|a| (x - a.position).length() < a.radius)
            {
                return None;
            }
            let f = field.sample(x, t);
            Some((f.e, f.b.z))
        }
        MapMode::Total => {
            if view.obstacles.iter().any(|o| o.signed_distance(x) < 0.0) {
                return None;
            }
            let f = field.sample(x, t);
            let (e, bz) = charges(view, x, t, c)?;
            Some((f.e + e, f.b.z + bz))
        }
        _ => charges(view, x, t, c),
    }
}

/// The colour a view shows at a point by the CPU's f64 field (`shown_colour`).
pub(crate) struct ShownColour {
    /// Linear RGB.
    pub rgb: [f64; 3],
    pub alpha: f64,
    /// The signed colour value (−1 to 1).
    pub value: f64,
    /// For a magnitude (|E|, the energy flow) the vector whose length it shows, in the
    /// plane (its nulls are the magnitude's zeros); none for B_z (signed: `value`).
    pub vector: Option<[f64; 2]>,
}

/// The colour the view shows at `x` by the CPU's f64 field (the display audit's reference,
/// `audit.rs`): the fragment shader's last lines (`radiation.wgsl`); `None` where nothing is
/// drawn (inside a body or an antenna, at a charge). The field is what the view's arrows
/// and scales take (`sample`, `flow_at`) at the time drawn.
pub(crate) fn shown_colour(view: &RadiationView, x: DVec3) -> Option<ShownColour> {
    let s = view.shown.as_ref()?;
    let (mode, field, t, c) = (s.mode, &s.field, s.t, s.c);
    // The particle-field view masks the bodies as the total view does (the static grid's
    // mask); `charges` alone does not.
    if mode == MapMode::ParticleField && view.obstacles.iter().any(|o| o.signed_distance(x) < 0.0) {
        return None;
    }
    let (v, col, vector) = if s.flow {
        let (flow, _) = flow_at(view, field, mode, x, t, c, s.part)?;
        (
            colour_value(flow.length(), view.s_sat[s.part.index()], s.linear, s.range),
            [0.55, 1.0, 0.62],
            Some([flow.x, flow.y]),
        )
    } else {
        let (e, bz) = sample(view, field, mode, x, t, c)?;
        if s.quantity == FieldQuantity::E {
            (
                colour_value(e.length(), view.e_sat, s.linear, s.range),
                [1.0, 0.92, 0.55],
                Some([e.x, e.y]),
            )
        } else {
            let v = colour_value(bz, view.b_sat, s.linear, s.range);
            (
                v,
                if v >= 0.0 {
                    [1.0, 0.59, 0.16]
                } else {
                    [0.16, 0.75, 1.0]
                },
                None,
            )
        }
    };
    Some(ShownColour {
        rgb: col.map(|k: f64| k.powf(2.2)),
        alpha: v.abs().powf(0.8) * 0.9,
        value: v,
        vector,
    })
}

/// What the view drew at its last frame, in words (the display audit's report).
pub(crate) fn shown_summary(view: &RadiationView) -> Option<String> {
    let s = view.shown.as_ref()?;
    Some(format!(
        "{:?} {} t {:.4} c {} {} {} {}{}{}",
        s.mode,
        if s.flow {
            format!("S {:?}", s.part)
        } else {
            format!("{:?}", s.quantity)
        },
        s.t,
        s.c,
        if s.linear { "linear gain" } else { "range" },
        s.range,
        if view.radiation_only {
            " radiation only"
        } else {
            ""
        },
        if view.neglected_only {
            " left out by the model"
        } else {
            ""
        },
        if s.flow && view.average && !view.groups.is_empty() {
            " averaged"
        } else {
            ""
        },
    ))
}

/// `(E, B_z)` of the moving charges at `x`, time `t` (`None` right at one): retarded
/// (Liénard–Wiechert) for finite c, Coulomb for c = ∞. Options: only the radiation
/// (acceleration) part; or only what the quasi-static beam interaction leaves out (the
/// retarded field minus the quasi-static fields of the present states).
fn charges(view: &RadiationView, x: DVec3, t: f64, c: f64) -> Option<(DVec3, f64)> {
    use physics::lienard::Worldline;
    let (mut e, mut bz) = (DVec3::ZERO, 0.0);
    for (i, s) in view.sources.iter().enumerate() {
        let w = &s.line;
        // A magnetic moment's dipole field, B_z = −m/r³ in the plane: from the position
        // now for c = ∞ (exact), from the retarded position otherwise (the moving
        // dipole's velocity and radiation terms, O(v/c), are left out); where it
        // stopped once absorbed there, none once drained. Not a radiation field.
        if s.moment != 0.0 && !view.radiation_only {
            let at = if !c.is_finite() {
                match s.end {
                    Some((te, xe)) if t >= te => s.stays.then_some(xe),
                    _ => Some(w.state(t).0),
                }
            } else {
                match s.end {
                    Some((te, xe)) if c * (t - te) >= (x - xe).length() => s.stays.then_some(xe),
                    _ => Some(w.state(lienard::retarded_time(w, c, x, t)).0),
                }
            };
            if let Some(r0) = at {
                let r = (x - r0).length();
                if r <= 0.15 {
                    return None;
                }
                bz -= s.moment / (r * r * r);
            }
        }
        if s.charge == 0.0 {
            continue;
        }
        if !c.is_finite() {
            if let Some((te, xe)) = s.end
                && t >= te
            {
                // Absorbed: its charge at rest where it stopped, fading as it flies on
                // into a screening cup, or drained.
                if s.stays {
                    let d = x - xe;
                    if d.length() <= 0.15 {
                        return None;
                    }
                    e += d * (s.charge / d.length().powi(3));
                } else if let Some(fd) = s.fade {
                    // Screened inside the cup: not masked like a free charge.
                    let d = x - fd.position(t);
                    e += d * (s.charge * fd.factor(t) / d.length().max(1e-6).powi(3));
                }
                continue;
            }
            let d = x - w.state(t).0;
            if d.length() <= 0.15 {
                return None;
            }
            e += d * (s.charge / d.length().powi(3));
            continue;
        }
        // Once the light cone of its absorption has passed (as in the dynamics): a charge
        // at rest where it stopped, or nothing if it was drained. One flying on into a
        // screening cup keeps its world line, its charge fading at the retarded time.
        let absorbed = s
            .end
            .filter(|&(te, xe)| s.fade.is_none() && c * (t - te) >= (x - xe).length());
        if let Some((_, xe)) = absorbed {
            if s.stays && !view.radiation_only {
                let d = x - xe;
                if d.length() <= 0.15 {
                    return None;
                }
                e += d * (s.charge / d.length().powi(3));
            }
        } else {
            let f = lienard::fields(w, s.charge, c, x, t);
            let r = x - w.state(f.retarded_time).0;
            // Seen inside the cup (screened): not masked like a free charge.
            let in_cup = s.fade.is_some_and(|fd| f.retarded_time > fd.t_off);
            if r.length() <= 0.15 && !in_cup {
                return None;
            }
            let k = s.fade.map_or(1.0, |fd| fd.factor(f.retarded_time));
            if view.radiation_only {
                // B = n × E / c holds for each part separately.
                e += f.e_radiation * k;
                bz += r.normalize().cross(f.e_radiation).z / c * k;
            } else {
                e += f.e() * k;
                bz += f.b.z * k;
            }
        }
        // What the quasi-static interaction uses instead: the fields of the present
        // state continued back with constant acceleration, while the particle flies.
        if view.neglected_only
            && let Some((te, xe)) = s.end
            && t >= te
        {
            // The dynamics has the absorbed charge at rest at once, fading in its cup as
            // it moves on uniformly, or drained.
            if s.stays {
                let d = x - xe;
                e -= d * (s.charge / d.length().powi(3));
            } else if let Some(fd) = s.fade {
                let (eq, bq) = fd.quasi_static_fields(s.charge, c, x, t);
                e -= eq;
                bz -= bq.z;
            }
        } else if view.neglected_only {
            let (r, v, a) = w.state(t);
            if (x - r).length() <= 0.15 {
                return None;
            }
            let (eq, bq) = match pasts_at(view, t, c)[i] {
                Some(cont) => {
                    let (e, b, _) = cont.fields(s.charge, c, x, 0.0, r, v);
                    (e, b)
                }
                None => physics::beam::accelerated_fields(s.charge, c, x, 0.0, r, v, a),
            };
            e -= eq;
            bz -= bq.z;
        }
    }
    Some((e, bz))
}

/// The quasi-static interaction's continued pasts of the sources at time `t`
/// (`first_pass_at`), from the view's cache of recent times.
fn pasts_at(view: &RadiationView, t: f64, c: f64) -> Arc<Vec<Option<Continuation>>> {
    let key = t.to_bits();
    if let Some((_, p)) = view
        .pasts
        .read()
        .expect("not poisoned")
        .iter()
        .find(|(k, _)| *k == key)
    {
        return p.clone();
    }
    let p = Arc::new(first_pass_at(view, t, c));
    let mut cache = view.pasts.write().expect("not poisoned");
    if cache.len() >= 64 {
        cache.remove(0);
    }
    cache.push((key, p.clone()));
    p
}

/// The quasi-static interaction's continued pasts of the sources flying at `t`, as the
/// dynamics continued them (`physics::beam::first_pass` on their recorded states), indexed
/// like `view.sources` (None for those absorbed). The fields they feel: the flight's own
/// field (and their images) and the other particles' (those flying by their uniform motion
/// from `t`, those stopped by a body at rest where they stopped, those in a screening cup
/// fading).
fn first_pass_at(view: &RadiationView, t: f64, c: f64) -> Vec<Option<Continuation>> {
    use physics::lienard::Worldline;
    let flying: Vec<usize> = (0..view.sources.len())
        .filter(|&i| view.sources[i].end.is_none_or(|(te, _)| t < te))
        .collect();
    let states: Vec<(DVec3, DVec3, DVec3)> = flying
        .iter()
        .map(|&i| view.sources[i].line.state(t))
        .collect();
    let members: Vec<PassMember> = flying
        .iter()
        .zip(&states)
        .map(|(&i, &(r, v, _))| {
            let s = &view.sources[i];
            let gamma = Kinematics::new(s.mass, c).gamma_of_velocity(v);
            PassMember {
                charge: s.charge,
                mass: s.mass,
                moment: s.moment,
                x: r,
                v,
                p: v * (gamma * s.mass),
                source: s.charge != 0.0,
                reacts: view.reacts && s.charge != 0.0,
            }
        })
        .collect();
    let felt = |j: usize, x: DVec3, tt: f64| {
        let i = flying[j];
        let f = view.source_field.sample(x, tt);
        let mut e = f.e + view.source_field.self_field(x, view.sources[i].charge).0;
        let mut b = f.b;
        for (o, other) in view.sources.iter().enumerate() {
            if o == i || other.charge == 0.0 {
                continue;
            }
            match other.end {
                Some((te, xe)) if t >= te => {
                    if other.stays {
                        let d = x - xe;
                        e += d * (other.charge / d.length().max(1e-6).powi(3));
                    } else if let Some(fd) = other.fade {
                        let (ef, bf) = fd.quasi_static_fields(other.charge, c, x, tt);
                        e += ef;
                        b += bf;
                    }
                }
                _ => {
                    let (ro, vo, _) = other.line.state(t);
                    let at = ro + vo * (tt - t);
                    let (eh, bh) = physics::beam::heaviside_fields(other.charge, c, x, at, vo);
                    e += eh;
                    b += bh;
                }
            }
        }
        (e, b)
    };
    let pass = physics::beam::first_pass(c, t, &members, felt, |j| states[j].2);
    let mut out = vec![None; view.sources.len()];
    for (j, (how, _)) in pass.into_iter().enumerate() {
        out[flying[j]] = Some(how);
    }
    out
}

/// The velocity a tracer moves with: the energy's velocity `S/u` of the part shown (at most
/// c; exactly c in a radiation field). The exchange terms have no energy velocity of their
/// own (their density can vanish or be negative): there, along S at a display speed, c at
/// full colour. `None` inside a body or where the flow is below the colour scale.
#[allow(clippy::too_many_arguments)]
fn tracer_velocity(
    view: &RadiationView,
    field: &LevelField,
    mode: MapMode,
    x: DVec3,
    t: f64,
    part: FlowPart,
    linear: bool,
    range: f64,
) -> Option<DVec3> {
    let c = view.c;
    let (s, u) = flow_at(view, field, mode, x, t, c, part)?;
    let shown = colour_value(s.length(), view.s_sat[part.index()], linear, range);
    if shown < 0.05 {
        return None;
    }
    Some(match part {
        FlowPart::Exchange => s.normalize_or_zero() * (c * shown),
        _ if u > 0.0 => s / u,
        _ => DVec3::ZERO,
    })
}

/// Moves the energy tracers (midpoint rule) with `tracer_velocity` over `dt` (time units)
/// at time `t`. A tracer is placed anew, at random where the flow shows, when it has lived
/// `TRACER_LIFE` seconds, left the arena, met a body or reached a place where the flow is
/// below the colour scale. `on`: tracers shown (else removed).
#[allow(clippy::too_many_arguments)]
fn advance_tracers(
    view: &mut RadiationView,
    field: &LevelField,
    mode: MapMode,
    bounds: &physics::geometry::Aabb,
    t: f64,
    part: FlowPart,
    on: bool,
    dt: f64,
    real_dt: f32,
    linear: bool,
    range: f64,
) {
    if !on || !view.c.is_finite() {
        view.tracers.clear();
        return;
    }
    let mut tracers = std::mem::take(&mut view.tracers);
    let mut seed = view.tracer_seed;
    let mut random = || {
        // SplitMix64.
        seed = seed.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = seed;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^= z >> 31;
        #[allow(clippy::cast_precision_loss)]
        let r = (z >> 11) as f64 / (1u64 << 53) as f64;
        r
    };
    let size = bounds.max - bounds.min;
    let place = |random: &mut dyn FnMut() -> f64| {
        bounds.min + DVec3::new(random() * size.x, random() * size.y, 0.0)
    };
    // New tracers start at random ages, so that they do not all renew at once.
    while tracers.len() < TRACERS {
        #[allow(clippy::cast_possible_truncation)]
        let age = (random() * f64::from(TRACER_LIFE)) as f32;
        tracers.push(Tracer {
            x: place(&mut random),
            age,
        });
    }
    let v = &*view;
    let inside = |x: DVec3| {
        x.x >= bounds.min.x && x.x <= bounds.max.x && x.y >= bounds.min.y && x.y <= bounds.max.y
    };
    // Move every tracer (in parallel); those to renew come back as `None`.
    let moved: Vec<Option<Tracer>> = tracers
        .par_iter()
        .map(|tr| {
            if tr.age + real_dt > TRACER_LIFE {
                return None;
            }
            let v0 = tracer_velocity(v, field, mode, tr.x, t, part, linear, range)?;
            let mid = tr.x + v0 * (0.5 * dt);
            let v1 = tracer_velocity(v, field, mode, mid, t + 0.5 * dt, part, linear, range)?;
            let x = tr.x + v1 * dt;
            inside(x).then_some(Tracer {
                x,
                age: tr.age + real_dt,
            })
        })
        .collect();
    let mut out = Vec::with_capacity(TRACERS);
    for m in moved {
        match m {
            Some(tr) => out.push(tr),
            None => {
                // Anew where the flow shows (a few tries), else anywhere.
                let mut x = place(&mut random);
                for _ in 0..8 {
                    if tracer_velocity(v, field, mode, x, t, part, linear, range).is_some() {
                        break;
                    }
                    x = place(&mut random);
                }
                out.push(Tracer { x, age: 0.0 });
            }
        }
    }
    view.tracers = out;
    view.tracer_seed = seed;
}

/// Draws the energy tracers (called from `draw::draw`): dots fading in and out.
pub fn draw_tracers(gizmos: &mut Gizmos, view: &RadiationView) {
    for tr in &view.tracers {
        let a = (tr.age / 0.5)
            .min((TRACER_LIFE - tr.age) / 0.5)
            .clamp(0.0, 1.0)
            * 0.85;
        #[allow(clippy::cast_possible_truncation)]
        let p = Vec2::new(tr.x.x as f32, tr.x.y as f32);
        gizmos.circle_2d(p, 0.07, Color::srgba(0.85, 1.0, 0.85, a));
    }
}

/// Draws the E arrows (called from `draw::draw`).
pub fn draw_arrows(gizmos: &mut Gizmos, view: &RadiationView) {
    let color = Color::srgba(1.0, 1.0, 1.0, 0.7);
    for &(p, d) in &view.arrows {
        let tip = p + d * 0.5;
        let tail = p - d * 0.5;
        gizmos.line_2d(tail, tip, color);
        let back = -d.normalize_or_zero() * (d.length() * 0.35).min(0.3);
        gizmos.line_2d(tip, tip + Vec2::from_angle(0.5).rotate(back), color);
        gizmos.line_2d(tip, tip + Vec2::from_angle(-0.5).rotate(back), color);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The Total view's static grid, split by what changes it in time (`static_parts`, the
    /// coils' magnetic field, the charges, the magnets, the electrodes, the ferrites and
    /// the conducting spheres taken out, `grid_parts`) and summed with the coefficients at the time shown
    /// (`part_coefficient`), plus the coils at their strengths then, the charges, the
    /// magnets, the electrode panels at their densities then, the ferrites' and the
    /// spheres' induced charges (`coil_items`, `point_items`, `panel_items`,
    /// `induced_items`, here in f64 and exact), is the field the flight flies in
    /// (`LevelField::sample` at that time, f64): on every shipped particle level with a
    /// coil, a charge, a magnet, an electrode, a ferrite, a conducting sphere, a circuit or
    /// a ramped coil, at the launch, a
    /// quarter and half of `t_max`, at points over the board. Required: within 1e-9
    /// of the field's size there (the sum is exact but for rounding; the parts' grid is f32
    /// on the GPU, 1e-7).
    #[test]
    fn static_parts_sum_to_the_field() {
        let dir = std::path::PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../levels");
        let mut checked = 0;
        for entry in std::fs::read_dir(&dir).unwrap() {
            let path = entry.unwrap().path();
            if !level::is_level_file(&path) {
                continue;
            }
            let level = Level::from_json(&std::fs::read_to_string(&path).unwrap()).unwrap();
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
                let still = static_part(&scn.field);
                let split = still.drives.is_some() || still.has_ramps();
                if !split
                    && still.loops.is_empty()
                    && still.polygons.is_empty()
                    && still.dipoles.is_empty()
                    && still.coulomb.sources().next().is_none()
                    && still.electrodes.panels().next().is_none()
                    && still.ferrites.is_empty()
                    && still.conductors.induced.charges().next().is_none()
                {
                    continue;
                }
                if split {
                    assert!(
                        static_parts(&still).len() > 1,
                        "{}: nothing split",
                        path.display()
                    );
                }
                let parts = grid_parts(&still);
                // The coils' B_z at their strengths at time t (the shader's `coils_bz`).
                let coils = |x: DVec3, t: f64| {
                    let mut b = 0.0;
                    for (i, l) in still.loops.iter().enumerate() {
                        let kappa = part_coefficient(StaticPart::LoopKappa(i), &still, t);
                        b += physics::magnetic::CircularLoop {
                            kappa,
                            rate: 0.0,
                            ..*l
                        }
                        .field(x)
                        .z;
                    }
                    for (k, p) in still.polygons.iter().enumerate() {
                        let kappa = part_coefficient(StaticPart::PolygonKappa(k), &still, t);
                        b += physics::magnetic::PolygonCoil {
                            kappa,
                            rate: 0.0,
                            ..p.clone()
                        }
                        .field(x)
                        .z;
                    }
                    b
                };
                let bounds = level.bounds();
                for frac in [0.0, 0.25, 0.5] {
                    let t = frac * level.physics.t_max;
                    for j in 0..9 {
                        for i in 0..9 {
                            let x = DVec3::new(
                                bounds.min.x
                                    + (bounds.max.x - bounds.min.x) * (f64::from(i) + 0.37) / 9.0,
                                bounds.min.y
                                    + (bounds.max.y - bounds.min.y) * (f64::from(j) + 0.61) / 9.0,
                                0.0,
                            );
                            if scn.obstacles.iter().any(|o| o.signed_distance(x) < 0.0) {
                                continue;
                            }
                            let points = still.coulomb.sample(x, t).e;
                            let magnets: f64 = still.dipoles.iter().map(|d| d.field(x).z).sum();
                            let ferrites = still.ferrites.field(x).z;
                            let induced = still.conductors.induced.sample(x, t).e;
                            let mut sum = [
                                points.x + induced.x,
                                points.y + induced.y,
                                coils(x, t) + magnets + ferrites,
                            ];
                            // The panels at their densities then (`panel_items`) and their
                            // mirror images: in the plane, twice the panel's in-plane field.
                            let shifts = electrode_shifts(&still, t);
                            for (p, s) in still.electrodes.panels_shifted(&shifts) {
                                let (_, g) = p.integrals(x);
                                sum[0] -= 2.0 * s * g.x;
                                sum[1] -= 2.0 * s * g.y;
                            }
                            for (part, f) in &parts {
                                let c = part_coefficient(*part, &still, t);
                                let s = part_sample(*part, f, &still, x);
                                for k in 0..3 {
                                    sum[k] += c * s[k];
                                }
                            }
                            let s = still.sample(x, t);
                            let want = [s.e.x, s.e.y, s.b.z];
                            let size = want.iter().map(|v| v.abs()).fold(1e-300, f64::max);
                            for k in 0..3 {
                                assert!(
                                    (sum[k] - want[k]).abs() <= 1e-9 * size,
                                    "{} flight {flight} t {t} at {x}: {sum:?} against {want:?}",
                                    path.display()
                                );
                            }
                            checked += 1;
                        }
                    }
                }
            }
        }
        assert!(checked > 100, "{checked} points checked");
    }

    /// The drift the shader forms of a continued past (`motion_drift`, `radiation.wgsl`
    /// `fm_at`) is the motion less its uniform motion at `s = 0`: `C₁ n₁ + S₂ n₂` against
    /// `x(s) − x₀ − v₀ (t(s) − t₀)` and `c (S₁ n₁ + C₁ n₂)/U⁰(s)` against `v(s) − v₀`
    /// (`physics::field_motion::FieldMotion::state`, f64), for a magnetic (ω² > 0), an
    /// electric (ω² < 0) and a nearly balanced motion, at proper times from 1e-3 to a turn
    /// back and forth. Required: within 1e-10 of the larger of the drift and |v₀ τ| (a drift
    /// that missed the uniform part, or a sign, is off by its own size; f64's rounding of
    /// the difference ~1e-15 of |v₀ τ|).
    #[test]
    fn motion_drift_is_the_motion_less_its_uniform_part() {
        use physics::field_motion::FieldMotion;
        let c = 5.0;
        let cases = [
            (DVec3::new(0.3, -0.2, 0.0), DVec3::new(0.0, 0.0, 0.8)),
            (DVec3::new(2.0, 1.0, 0.0), DVec3::new(0.0, 0.0, 0.1)),
            (DVec3::new(1.0, 0.0, 0.0), DVec3::new(0.0, 0.0, 0.199)),
        ];
        let mut checked = 0;
        for (e, b) in cases {
            let x0 = DVec3::new(3.0, -1.0, 0.0);
            let v0 = DVec3::new(2.4, 1.1, 0.0);
            let m = FieldMotion::new(1.5, 2.0, c, 0.7, x0, v0, e, b).expect("in the plane");
            let (u0, v1, v2, w2) = m.parameters();
            let n = motion_drift(u0, v1, v2);
            let (n1, n2) = (DVec3::new(n[0], n[1], 0.0), DVec3::new(n[2], n[3], 0.0));
            // (S₁, C₁, S₂) at s (field_motion.rs `functions`, closed forms).
            let functions = |s: f64| {
                if w2 > 0.0 {
                    let w = w2.sqrt();
                    let h = libm::sin(0.5 * w * s);
                    (
                        libm::sin(w * s) / w,
                        2.0 * h * h / w2,
                        (s - libm::sin(w * s) / w) / w2,
                    )
                } else {
                    let k = (-w2).sqrt();
                    let h = libm::sinh(0.5 * k * s);
                    (
                        libm::sinh(k * s) / k,
                        2.0 * h * h / -w2,
                        (libm::sinh(k * s) / k - s) / -w2,
                    )
                }
            };
            let turn = 2.0 * std::f64::consts::PI / w2.abs().sqrt();
            for s in [1e-3, 0.05, 0.3, 1.0, turn.min(20.0)]
                .into_iter()
                .flat_map(|s| [s, -s])
            {
                let (t, x, v, _) = m.state(s);
                let (s1, c1, s2) = functions(s);
                let uniform = v0 * (t - 0.7);
                let want_x = x - x0 - uniform;
                let got_x = n1 * c1 + n2 * s2;
                let gamma = 1.0 / (1.0 - v.length_squared() / (c * c)).sqrt();
                let want_v = v - v0;
                let got_v = (n1 * s1 + n2 * c1) * (c / (gamma * c));
                let scale_x = want_x.length().max(uniform.length());
                let scale_v = want_v.length().max(v0.length() * 1e-3);
                assert!(
                    (got_x - want_x).length() <= 1e-10 * scale_x,
                    "E {e} B {b} s {s}: drift {got_x} against {want_x}"
                );
                assert!(
                    (got_v - want_v).length() <= 1e-10 * scale_v,
                    "E {e} B {b} s {s}: velocity drift {got_v} against {want_v}"
                );
                checked += 1;
            }
        }
        assert_eq!(checked, 30);
    }
}
