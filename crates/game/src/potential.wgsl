// Field maps, computed per pixel (visual only, f32).
//
// Mode 0, potential: colour shows the particle's potential energy relative to the launch
// point, U / T0 = [q (phi - phi_A) - m (B_z - B_z,A)] / T0 (m: its magnetic moment), in
// the static part of the flight's field: red uphill, blue downhill, contours every T0/4.
// Dark: forbidden by energy conservation for every particle shown (each group, a shot or
// a beam, forbids U > E with E its highest total energy); its boundary, the turning line,
// is bright.
//
// Mode 1, magnetic field: B_z in units of b_ref: for a charged particle the field in which
// it circles with a 5-cell gyroradius (so the value is 5 / r_gyro); for a neutral one with
// a moment m, the field with |m B_z| = T0. Orange: B out of the plane, teal: into the
// plane; contours every 0.25.
//
// Lines are antialiased with screen-space derivatives, so the maps are sharp at any zoom.

#import bevy_sprite::mesh2d_vertex_output::VertexOutput

struct Params {
    // Energy limits, one per group of particles: x: q / T, y: -m b_ref / T, z: E / T.
    // Forbidden for the group where x Phi + y B_z / b_ref > z.
    limits: array<vec4<f32>, 64>,
    // Numbers of solid charges, charge clouds, induced charges, magnets.
    counts: vec4<u32>,
    // Numbers of circular coils, straight segments, static antennas, electrode panels.
    counts2: vec4<u32>,
    // Uniform stray field: E_x, E_y (potential -E.(x - origin)), B_z / b_ref.
    uniform_field: vec4<f32>,
    // xy: origin of the uniform field's potential, z: antenna body radius, w: coil wire
    // radius.
    origin: vec4<f32>,
    // Number of energy limits (0: no dark region).
    limit_count: u32,
    // q / T0 of the shot the colours show: weight of Phi in U / T0.
    phi_weight: f32,
    // U / T0 at the launch point.
    u_a: f32,
    // 0: potential, 1: magnetic field.
    mode: u32,
    // -m b_ref / T0: weight of B_z / b_ref in U / T0 (0 without a magnetic moment).
    moment_weight: f32,
    // Tube levels (z-invariant): numbers of charged segments (prism cross-sections) and
    // of line charges, after the electrode panels.
    line_segments: u32,
    line_charges: u32,
    // Mode 2 (electric field): the |E| of the colour scale's top, and the decades below
    // it still coloured.
    e_ref: f32,
    e_decades: f32,
    // Electrode and ferrite panels farther than this from a pixel are summed as point
    // sources at their centroids (eight of the meshes' largest panel sizes).
    panel_far: f32,
    // Ferrite panels (magnetic surface charge), after the electrode panels.
    ferrite_panels: u32,
    // Tube levels: the particles as a glow of their charge's density (z > 0): x = 1/(2 s^2)
    // of a Gaussian of width s, y and w = 1/(|q| at full glow) of the negative and the
    // positive particles, z = 1 + the number of line charges that glow (the first ones;
    // the metals' carriers and backgrounds after them do not).
    glow: vec4<f32>,
    // Mode 3 (a tube's electromagnetic field on a grid, after the line charges): origin
    // (x, y), spacing, the colour unit; samples across, up, quantity (0: B_z, 1: |S|),
    // decades coloured (f32 bits).
    grid: vec4<f32>,
    grid_n: vec4<u32>,
    // Tube levels with an AC solenoid: the field its changing B induces, circulating about
    // its axis (x, y): E = s (y - a_y, -(x - a_x)) with s = z (half of dB/dt); no potential.
    induced: vec4<f32>,
    // Tube levels: the reference of the potential's groups (`tube_potential`): a point
    // (x, y), the board's centre, and the total charge z of the segments and line charges;
    // w, the distance along either axis beyond which a cell of line charges acts by its
    // multipoles (`map_cells.rs`).
    reference: vec4<f32>,
    // Tube levels, the meter (average.rs): x 1 to show the average per pixel, y the step's
    // weight 1 - exp(-dt/tau), z 1 to restart it from the instant.
    average: vec4<f32>,
};

@group(#{MATERIAL_BIND_GROUP}) @binding(0) var<uniform> params: Params;
// The sources, one category after the other (potential.rs, `Items`): solid charges
// (x, y, Q, radius), clouds (x, y, Q, R), induced charges (x, y, Q, z), magnets
// (x, y, mu / b_ref, radius), coils (x, y, radius, kappa / b_ref), segments (two each:
// (ax, ay, bx, by), (kappa / b_ref, 0, 0, 0)), static antennas (x, y, px, py), electrode
// panels (four each: (centroid, sigma area), (a, sigma), (b, size), (c, area): a far
// panel reads only the first), ferrite panels (the same, sigma their magnetic surface
// charge / b_ref, the mirror's opposite), charged segments of a
// z-invariant level (two each: (ax, ay, bx, by), (sigma, 0, 0, 0)), line charges by
// groups and cells (the cells' walk, below `tube_field`).
@group(#{MATERIAL_BIND_GROUP}) @binding(1) var<storage, read> items: array<vec4<f32>>;
// The meter's averages per pixel (f32, the window's pixels): (phi, E_x, E_y, 0) and the glow
// (neg, pos, 0, 0), each read from the last step's texture and written to the other.
@group(#{MATERIAL_BIND_GROUP}) @binding(2) var average_in: texture_2d<f32>;
@group(#{MATERIAL_BIND_GROUP}) @binding(3) var average_out: texture_storage_2d<rgba32float, write>;
@group(#{MATERIAL_BIND_GROUP}) @binding(4) var glow_in: texture_2d<f32>;
@group(#{MATERIAL_BIND_GROUP}) @binding(5) var glow_out: texture_storage_2d<rgba32float, write>;

fn first_cloud() -> u32 {
    return params.counts.x;
}
fn first_induced() -> u32 {
    return first_cloud() + params.counts.y;
}
fn first_magnet() -> u32 {
    return first_induced() + params.counts.z;
}
fn first_loop() -> u32 {
    return first_magnet() + params.counts.w;
}
fn first_segment() -> u32 {
    return first_loop() + params.counts2.x;
}
fn first_antenna() -> u32 {
    return first_segment() + 2u * params.counts2.y;
}
fn first_panel() -> u32 {
    return first_antenna() + params.counts2.z;
}
fn first_ferrite() -> u32 {
    return first_panel() + 4u * params.counts2.w;
}
fn first_line_segment() -> u32 {
    return first_ferrite() + 4u * params.ferrite_panels;
}
fn first_line_charge() -> u32 {
    return first_line_segment() + 2u * params.line_segments;
}
fn first_grid() -> u32 {
    return first_line_charge() + params.line_charges;
}

// Mode 3: the grid's sample (B_z, S_x, S_y) at p, bilinear between the sample centres.
fn grid_sample(p: vec2<f32>) -> vec3<f32> {
    let nx = params.grid_n.x;
    let ny = params.grid_n.y;
    if (nx < 2u || ny < 2u) {
        return vec3<f32>(0.0);
    }
    let u = clamp((p.x - params.grid.x) / params.grid.z - 0.5, 0.0, f32(nx - 1u) - 1e-3);
    let v = clamp((p.y - params.grid.y) / params.grid.z - 0.5, 0.0, f32(ny - 1u) - 1e-3);
    let i = u32(floor(u));
    let j = u32(floor(v));
    let fu = u - f32(i);
    let fv = v - f32(j);
    let b = first_grid();
    let a00 = items[b + i + nx * j].xyz;
    let a10 = items[b + i + 1u + nx * j].xyz;
    let a01 = items[b + i + nx * (j + 1u)].xyz;
    let a11 = items[b + i + 1u + nx * (j + 1u)].xyz;
    return mix(mix(a00, a10, fu), mix(a01, a11, fu), fv);
}

// Mode 3's colour: B_z signed (orange out of the plane, teal into it) or |S| (amber), each
// on a log scale over the decades below the unit.
fn grid_colour(p: vec2<f32>) -> vec3<f32> {
    let s = grid_sample(p);
    let unit = max(params.grid.w, 1e-30);
    let range = max(bitcast<f32>(params.grid_n.w), 0.1);
    let base = vec3<f32>(0.10, 0.11, 0.14);
    if (params.grid_n.z == 0u) {
        let v = s.x / unit;
        let l = log(max(abs(v), 1e-12)) / log(10.0);
        let k = clamp((l + range) / range, 0.0, 1.0);
        if (v > 0.0) {
            return base + k * vec3<f32>(0.85, 0.45, 0.10);
        }
        return base + k * vec3<f32>(0.05, 0.60, 0.65);
    }
    // Divided before the square (`length`): its square must stay in f32's normal range,
    // which the GPU flushes below (the radiation view's flow, DEC-58).
    let m = length(s.yz / unit);
    let l = log(max(m, 1e-12)) / log(10.0);
    let k = clamp((l + range) / range, 0.0, 1.0);
    return base + k * vec3<f32>(0.75, 0.55, 0.15);
}

// Potential of a segment of unit surface density in the z-invariant world (as
// physics::zinv::segment_integrals): -[G(u) - G(u - L)], G(w) = w ln(w^2 + v^2) - 2w
// + 2v atan(w / v).
fn line_segment_potential(p: vec2<f32>, a: vec2<f32>, b: vec2<f32>) -> f32 {
    let d = b - a;
    let l = length(d);
    let t = d / l;
    let r = p - a;
    let u = dot(r, t);
    let v = r.x * -t.y + r.y * t.x;
    let w0 = u;
    let w1 = u - l;
    let s0 = max(w0 * w0 + v * v, 1e-12);
    let s1 = max(w1 * w1 + v * v, 1e-12);
    var g0 = w0 * log(s0) - 2.0 * w0;
    var g1 = w1 * log(s1) - 2.0 * w1;
    if (abs(v) > 1e-9) {
        g0 = g0 + 2.0 * v * atan_acc(w0 / v);
        g1 = g1 + 2.0 * v * atan_acc(w1 / v);
    }
    return -(g0 - g1);
}

fn srgb_to_linear(c: vec3<f32>) -> vec3<f32> {
    return pow(c, vec3<f32>(2.2));
}

// Coverage of a line of `width_px` pixels at distance `d` (in the units of `fw`).
fn line_cover(d: f32, fw: f32, width_px: f32) -> f32 {
    // A field that does not vary crosses no level: no line. (Exactly on a level, as a
    // field that vanishes everywhere is, smoothstep(0, 0, 0) drew one over the whole
    // board: a level without magnets showed its magnetic map grey.)
    if (fw <= 0.0) {
        return 0.0;
    }
    return 1.0 - smoothstep(0.5 * width_px * fw, (0.5 * width_px + 1.0) * fw, d);
}

// Complete elliptic integrals K(m), E(m) by the arithmetic-geometric mean.
fn elliptic_ke(m: f32, m1: f32) -> vec2<f32> {
    var a = 1.0;
    var b = sqrt(m1);
    var c = sqrt(m);
    var sum = 0.5 * c * c;
    var p = 0.5;
    for (var i = 0; i < 12; i = i + 1) {
        let an = 0.5 * (a + b);
        let bn = sqrt(a * b);
        c = 0.5 * (a - b);
        a = an;
        b = bn;
        p = p * 2.0;
        sum = sum + p * c * c;
    }
    let k = 3.14159265 / (2.0 * a);
    return vec2<f32>(k, k * (1.0 - sum));
}

// Signed distance to the nearest solid (charge, magnet, static antenna, coil wire).
fn solid_distance(p: vec2<f32>) -> f32 {
    var d = 1e9;
    for (var i = 0u; i < params.counts.x; i = i + 1u) {
        let c = items[i];
        d = min(d, distance(p, c.xy) - c.w);
    }
    for (var i = 0u; i < params.counts.w; i = i + 1u) {
        let m = items[first_magnet() + i];
        d = min(d, distance(p, m.xy) - m.w);
    }
    for (var i = 0u; i < params.counts2.z; i = i + 1u) {
        let a = items[first_antenna() + i];
        d = min(d, distance(p, a.xy) - params.origin.z);
    }
    for (var i = 0u; i < params.counts2.x; i = i + 1u) {
        let l = items[first_loop() + i];
        d = min(d, abs(distance(p, l.xy) - l.z) - params.origin.w);
    }
    for (var i = 0u; i < params.counts2.y; i = i + 1u) {
        let s = items[first_segment() + 2u * i];
        let ab = s.zw - s.xy;
        let t = clamp(dot(p - s.xy, ab) / dot(ab, ab), 0.0, 1.0);
        d = min(d, distance(p, s.xy + ab * t) - params.origin.w);
    }
    return d;
}

// Potential of a uniformly charged triangle (unit density) at r (Wilton et al. 1984,
// as physics::panel): sum over the edges of P0 f - |h| beta, with f written without
// cancellation for f32 (from the identity (R+ + l+)(R+ - l+) = R0^2 = (R- + l-)(R- - l-)),
// and each edge's beta, atan(a+) - atan(a-), as the one angle atan2_acc(a+ - a-, 1 + a+ a-).
fn panel_potential(r: vec3<f32>, a: vec3<f32>, b: vec3<f32>, c: vec3<f32>) -> f32 {
    let n = normalize(cross(b - a, c - a));
    let h = dot(n, r - a);
    let abs_h = abs(h);
    let rho = r - n * h;
    var pot = 0.0;
    var beta_sum = 0.0;
    for (var e = 0; e < 3; e = e + 1) {
        var p = a;
        var q = b;
        if (e == 1) {
            p = b;
            q = c;
        } else if (e == 2) {
            p = c;
            q = a;
        }
        let l = normalize(q - p);
        let m = cross(l, n);
        let p0 = dot(p - rho, m);
        let l_minus = dot(p - rho, l);
        let l_plus = dot(q - rho, l);
        let r_minus = length(r - p);
        let r_plus = length(r - q);
        let r0_sq = p0 * p0 + h * h;
        // On the edge's line (R0 = 0) the term P0 f vanishes.
        if (r0_sq > 1e-12 * (r_minus * r_minus + r_plus * r_plus)) {
            var f = 0.0;
            if (l_minus >= 0.0) {
                f = log((r_plus + l_plus) / (r_minus + l_minus));
            } else if (l_plus <= 0.0) {
                f = log((r_minus - l_minus) / (r_plus - l_plus));
            } else {
                f = log((r_plus + l_plus) * (r_minus - l_minus) / r0_sq);
            }
            pot = pot + p0 * f;
            let ap = p0 * l_plus / (r0_sq + abs_h * r_plus);
            let am = p0 * l_minus / (r0_sq + abs_h * r_minus);
            beta_sum = beta_sum + atan2_acc(ap - am, 1.0 + ap * am);
        }
    }
    return pot - abs_h * beta_sum;
}

// d/dz of the potential of a uniformly charged triangle (unit density) at r (the z part
// of physics::panel's gradient, -sum m f - n sign(h) beta, with f as in panel_potential;
// 0 on an edge's line, where f diverges).
fn panel_grad_z(r: vec3<f32>, a: vec3<f32>, b: vec3<f32>, c: vec3<f32>) -> f32 {
    let n = normalize(cross(b - a, c - a));
    let h = dot(n, r - a);
    let abs_h = abs(h);
    let rho = r - n * h;
    var gz = 0.0;
    var beta_sum = 0.0;
    for (var e = 0; e < 3; e = e + 1) {
        var p = a;
        var q = b;
        if (e == 1) {
            p = b;
            q = c;
        } else if (e == 2) {
            p = c;
            q = a;
        }
        let l = normalize(q - p);
        let m = cross(l, n);
        let p0 = dot(p - rho, m);
        let l_minus = dot(p - rho, l);
        let l_plus = dot(q - rho, l);
        let r_minus = length(r - p);
        let r_plus = length(r - q);
        let r0_sq = p0 * p0 + h * h;
        if (r0_sq > 1e-12 * (r_minus * r_minus + r_plus * r_plus)) {
            var f = 0.0;
            if (l_minus >= 0.0) {
                f = log((r_plus + l_plus) / (r_minus + l_minus));
            } else if (l_plus <= 0.0) {
                f = log((r_minus - l_minus) / (r_plus - l_plus));
            } else {
                f = log((r_plus + l_plus) * (r_minus - l_minus) / r0_sq);
            }
            gz = gz - m.z * f;
            let ap = p0 * l_plus / (r0_sq + abs_h * r_plus);
            let am = p0 * l_minus / (r0_sq + abs_h * r_minus);
            beta_sum = beta_sum + atan2_acc(ap - am, 1.0 + ap * am);
        }
    }
    return gz - n.z * sign(h) * beta_sum;
}

// The ferrites' B_z / b_ref at p (z = 0): each panel with magnetic surface charge sigma and
// its mirror with -sigma give B = -sigma grad(I - I_mirror), in the plane (0, 0,
// -2 sigma dI/dz) (physics::bem::Ferrites::field); exactly within two panel sizes, by the
// three-point rule to `panel_far`, as a point source at the centroid beyond.
fn ferrite_field(p: vec2<f32>) -> f32 {
    let r3 = vec3<f32>(p, 0.0);
    var bz = 0.0;
    for (var i = 0u; i < params.ferrite_panels; i = i + 1u) {
        let k = first_ferrite() + 4u * i;
        let cq = items[k];
        let d = r3 - cq.xyz;
        let dc = length(d);
        // d/dz (1/R) at z = 0: y_z / R^3.
        if (dc > params.panel_far) {
            bz = bz - 2.0 * cq.w * cq.z / (dc * dc * dc);
            continue;
        }
        let ta = items[k + 1u];
        let tb = items[k + 2u];
        let tc = items[k + 3u];
        if (dc < 2.0 * tb.w) {
            bz = bz - 2.0 * ta.w * panel_grad_z(r3, ta.xyz, tb.xyz, tc.xyz);
        } else {
            let y1 = (4.0 * ta.xyz + tb.xyz + tc.xyz) / 6.0;
            let y2 = (ta.xyz + 4.0 * tb.xyz + tc.xyz) / 6.0;
            let y3 = (ta.xyz + tb.xyz + 4.0 * tc.xyz) / 6.0;
            let d1 = distance(r3, y1);
            let d2 = distance(r3, y2);
            let d3 = distance(r3, y3);
            let s = y1.z / (d1 * d1 * d1) + y2.z / (d2 * d2 * d2) + y3.z / (d3 * d3 * d3);
            bz = bz - 2.0 * ta.w * tc.w * s / 3.0;
        }
    }
    return bz;
}

// The electric potential of the static sources at p (z = 0).
// The potential of every static source: the 3D ones, a tube level's segments and line
// charges, the uniform stray field.
fn potential(p: vec2<f32>) -> f32 {
    return potential_3d(p) + tube_potential(p)
        - dot(params.uniform_field.xy, p - params.origin.xy);
}

// The tube terms' field, summed term by term (the electric map's; differencing their
// potential over 0.04 magnified its f32 rounding: 2026-11-28): a charged segment's, the
// derivatives of `line_segment_potential` (along it ln(s0/s1), across it
// 2[atan(w0/v) - atan(w1/v)], twice the angle it subtends, taken as one: atan2_acc(v l,
// v^2 + w0 w1)), and a line charge's as a uniformly charged rod of radius
// epsilon, 2 lambda d / max(d^2, epsilon^2): Coulomb's beyond it, as `TubeRun::field_at`
// and `e_at` (the probe, the arrows) have it. Softened as d/(d^2 + epsilon^2), which never
// becomes Coulomb's, the map stood 4 to 1350 times what shows off them (2026-11-30).
fn tube_field(p: vec2<f32>) -> vec2<f32> {
    var e = vec2<f32>(0.0);
    for (var i = 0u; i < params.line_segments; i = i + 1u) {
        let k = first_line_segment() + 2u * i;
        let s = items[k];
        // A group's header carries no field.
        if (items[k + 1u].y < 0.0) {
            continue;
        }
        let d = s.zw - s.xy;
        let l = length(d);
        let t = d / l;
        let n = vec2<f32>(-t.y, t.x);
        let r = p - s.xy;
        let u = dot(r, t);
        let v = dot(r, n);
        let w1 = u - l;
        let s0 = max(u * u + v * v, 1e-12);
        let s1 = max(w1 * w1 + v * v, 1e-12);
        var ev = 0.0;
        if (abs(v) > 1e-9) {
            ev = 2.0 * atan2_acc(v * l, v * v + u * w1);
        }
        e = e + items[k + 1u].x * ((log(s0) - log(s1)) * t + ev * n);
    }
    let first = first_line_charge();
    var i = 0u;
    loop {
        if (i >= params.line_charges) {
            break;
        }
        let c = items[first + i];
        // A group's header adds no field.
        if (c.w < -1e29) {
            i = i + 1u;
        } else {
            let n = u32(-c.w) - 1u;
            let d = p - c.xy;
            if (max(abs(d.x), abs(d.y)) > params.reference.w) {
                e = e + cell_multipole_field(first + i, c.z, d);
            } else {
                e = e + cell_near_field(first + i + 1u + CELL_MOMENTS, n, p);
            }
            i = i + 1u + CELL_MOMENTS + n;
        }
    }
    return e;
}

// The cells' walk: the tube map's line charges (`map_cells.rs`, DEC-57), as
// `tube_potential`, `tube_field` and the glow read them. Two groups (the particles outside
// metals, which glow; the metals' carriers and backgrounds), each a header (x, y, Q_g,
// -1e30: its centre and net charge) and its cells; a cell a header (x, y, Q_c, -(1 + n): its
// centre and net charge), its moments a_1..a_8 about its centre in CELL_MOMENTS items
// ((a_1, a_2), (a_3, a_4), ..., complex), and n items of charges: particles (x, y, lambda,
// epsilon^2 > 0: rods of radius epsilon) and background rectangles, two items each
// ((lo, sigma, 0), (hi, 0, 0)). A cell farther from the pixel than params.reference.w
// along either axis acts by its multipoles (z = x + iy, d = z - c): its charges' potential
// -Q ln|d|^2 + 2 Re sum_k (a_k/k) d^-k, their field E_x - i E_y = 2Q/d + 2 sum_k a_k
// d^-(k+1); a nearer one by its charges one by one.
const CELL_MOMENTS: u32 = 4u;

fn cmul(a: vec2<f32>, b: vec2<f32>) -> vec2<f32> {
    return vec2<f32>(a.x * b.x - a.y * b.y, a.x * b.y + a.y * b.x);
}

// A far cell's potential less its charge's, 2 Re sum_k (a_k/k) d^-k (`base`: its header).
fn cell_multipole_potential(base: u32, d: vec2<f32>) -> f32 {
    let inv = vec2<f32>(d.x, -d.y) / dot(d, d);
    var dk = inv;
    var s = 0.0;
    for (var m = 0u; m < CELL_MOMENTS; m = m + 1u) {
        let a = items[base + 1u + m];
        let k = f32(2u * m + 1u);
        s = s + cmul(a.xy, dk).x / k;
        dk = cmul(dk, inv);
        s = s + cmul(a.zw, dk).x / (k + 1.0);
        dk = cmul(dk, inv);
    }
    return 2.0 * s;
}

// A far cell's field, with its charge q's.
fn cell_multipole_field(base: u32, q: f32, d: vec2<f32>) -> vec2<f32> {
    let inv = vec2<f32>(d.x, -d.y) / dot(d, d);
    var c = 2.0 * q * inv;
    var dk = cmul(inv, inv);
    for (var m = 0u; m < CELL_MOMENTS; m = m + 1u) {
        let a = items[base + 1u + m];
        c = c + 2.0 * cmul(a.xy, dk);
        dk = cmul(dk, inv);
        c = c + 2.0 * cmul(a.zw, dk);
        dk = cmul(dk, inv);
    }
    return vec2<f32>(c.x, -c.y);
}

// ln(u^2 + v^2), 0 at the corner itself; w atan(z/w), 0 at w = 0 (its limit).
fn ln_r2(u: f32, v: f32) -> f32 {
    let r2 = u * u + v * v;
    return select(0.0, log(r2), r2 > 0.0);
}
fn w_atan(w: f32, z: f32) -> f32 {
    return select(w * atan_acc(z / w), 0.0, w == 0.0);
}

// A rectangle of unit charge per area (a metal's background in a cell), as
// `physics::zinv::rect_integrals`: phi = -(the corner sum of F), F = u v ln(u^2 + v^2) - 3uv
// + u^2 atan(v/u) + v^2 atan(u/v); here relative to the reference rc2 (+ area ln rc2).
fn rect_f(u: f32, v: f32) -> f32 {
    return u * v * ln_r2(u, v) - 3.0 * u * v + u * w_atan(u, v) + v * w_atan(v, u);
}
fn rect_closed_rel(p: vec2<f32>, lo: vec2<f32>, hi: vec2<f32>, rc2: f32) -> f32 {
    let ua = p.x - hi.x;
    let ub = p.x - lo.x;
    let va = p.y - hi.y;
    let vb = p.y - lo.y;
    let sum = rect_f(ub, vb) - rect_f(ua, vb) - rect_f(ub, va) + rect_f(ua, va);
    return (hi.x - lo.x) * (hi.y - lo.y) * log(rc2) - sum;
}
// The same by its multipoles about its centre, z the point from it and h its half-sizes,
// at |z| >= 2|h|: from ln|z - w|^2 = ln|z|^2 - 2 Re sum_k (w/z)^k / k, its potential less
// A ln rc2 is A ln(rc2/|z|^2) + 2 sum_k (m_k/k) Re z^-k, the moments m_k = int (x + iy)^k dA
// = 4 Im[(h.x + i h.y)^(k+2)] / ((k + 1)(k + 2)), real and 0 for odd k; to k = 16 (the next
// term at most ~5e-9 |h|^2, 2e-9 of a 6:1 strip's charge: test
// `rectangles_sum_by_their_multipoles`).
fn rect_series_rel(z: vec2<f32>, h: vec2<f32>, rc2: f32) -> f32 {
    let z2 = dot(z, z);
    let zi = vec2<f32>(z.x, -z.y) / z2;
    let w = cmul(zi, zi);
    let c = cmul(h, h);
    var cp = c;
    var wp = vec2<f32>(1.0, 0.0);
    var s = 0.0;
    for (var j = 1u; j <= 8u; j = j + 1u) {
        cp = cmul(cp, c);
        wp = cmul(wp, w);
        let k = f32(2u * j);
        s = s + cp.y * wp.x / (k * (k + 1.0) * (k + 2.0));
    }
    return 4.0 * h.x * h.y * log(rc2 / z2) + 8.0 * s;
}
// A rectangle of unit charge per area relative to rc2: by its multipoles from two of its
// half-diagonals out; nearer, by its quarters, each by its multipoles or, nearer still, its
// closed form. The closed form's corner terms grow as the square of their distance while
// the rectangle's potential relative to its cell's reference stays small: two cells out
// they reached ~15 against a sum of ~0.01, and a metal's background density (41 on
// Self-inductance) carried their f32 rounding into a ~2e-4 noise on its potential map,
// its contours ragged in a flat region (DEC-58's history).
fn rect_potential_rel(p: vec2<f32>, lo: vec2<f32>, hi: vec2<f32>, rc2: f32) -> f32 {
    let h = 0.5 * (hi - lo);
    let c = lo + h;
    let z = p - c;
    if (dot(z, z) >= 4.0 * dot(h, h)) {
        return rect_series_rel(z, h, rc2);
    }
    let q = 0.5 * h;
    var s = 0.0;
    for (var k = 0u; k < 4u; k = k + 1u) {
        let cq = c + vec2<f32>(select(-q.x, q.x, (k & 1u) == 1u), select(-q.y, q.y, (k & 2u) == 2u));
        let zq = p - cq;
        if (dot(zq, zq) >= 4.0 * dot(q, q)) {
            s = s + rect_series_rel(zq, q, rc2);
        } else {
            s = s + rect_closed_rel(p, cq - q, cq + q, rc2);
        }
    }
    return s;
}
// Its field: the corner sums of dF/du = v ln(u^2 + v^2) - 2v + 2u atan(v/u) and of dF/dv
// (the same with u and v exchanged).
fn rect_fu(u: f32, v: f32) -> f32 {
    return v * ln_r2(u, v) - 2.0 * v + 2.0 * w_atan(u, v);
}
fn rect_field(p: vec2<f32>, lo: vec2<f32>, hi: vec2<f32>) -> vec2<f32> {
    let ua = p.x - hi.x;
    let ub = p.x - lo.x;
    let va = p.y - hi.y;
    let vb = p.y - lo.y;
    let ex = rect_fu(ub, vb) - rect_fu(ua, vb) - rect_fu(ub, va) + rect_fu(ua, va);
    let ey = rect_fu(vb, ub) - rect_fu(vb, ua) - rect_fu(va, ub) + rect_fu(va, ua);
    return vec2<f32>(ex, ey);
}

// A near cell's charges' potential relative to rc2 (`start`: its first charge; n items).
fn cell_near_potential(start: u32, n: u32, p: vec2<f32>, rc2: f32) -> f32 {
    var s = 0.0;
    var j = 0u;
    loop {
        if (j >= n) {
            break;
        }
        let c = items[start + j];
        if (c.w > 0.0) {
            // A uniformly charged rod of radius epsilon (as `TubeRun::field_at`).
            let d = p - c.xy;
            let r2 = dot(d, d);
            if (r2 >= c.w) {
                s = s - c.z * log(r2 / rc2);
            } else {
                s = s - c.z * (log(c.w / rc2) - 1.0 + r2 / c.w);
            }
            j = j + 1u;
        } else {
            s = s + c.z * rect_potential_rel(p, c.xy, items[start + j + 1u].xy, rc2);
            j = j + 2u;
        }
    }
    return s;
}

// A near cell's charges' field.
fn cell_near_field(start: u32, n: u32, p: vec2<f32>) -> vec2<f32> {
    var e = vec2<f32>(0.0);
    var j = 0u;
    loop {
        if (j >= n) {
            break;
        }
        let c = items[start + j];
        if (c.w > 0.0) {
            let d = p - c.xy;
            e = e + c.z * 2.0 * d / max(dot(d, d), c.w);
            j = j + 1u;
        } else {
            e = e + c.z * rect_field(p, c.xy, items[start + j + 1u].xy);
            j = j + 2u;
        }
    }
    return e;
}

// A segment's potential (unit density) relative to the reference distance^2 `re2`: near
// (its midpoint within 4 lengths) the closed form plus L ln re2; far, its multipole series
// about the midpoint, -L [ln(r^2/re2) - (1/3)(a/r)^2 cos 2t - (1/10)(a/r)^4 cos 4t] (a = L/2,
// t the angle from the segment's direction; from ln|r - s e|^2 = ln r^2 - sum (2/n)(s/r)^n
// cos nt integrated over s in [-a, a]; the next term (a/r)^6/21, below 2e-7 there). The
// closed form's two terms, ~w ln w^2 each, cancelled to ~1e-5 in f32 for far segments: a
// speckle on levels whose potential's unit is small (Field-tuned damping, 2026-11-30).
fn segment_potential_rel(p: vec2<f32>, a: vec2<f32>, b: vec2<f32>, re2: f32) -> f32 {
    let d = b - a;
    let l = length(d);
    let m = p - 0.5 * (a + b);
    let r2 = dot(m, m);
    if (r2 <= 16.0 * l * l) {
        return line_segment_potential(p, a, b) + l * log(re2);
    }
    let t = d / l;
    let um = dot(m, t);
    let c2 = (2.0 * um * um - r2) / r2;
    let c4 = 2.0 * c2 * c2 - 1.0;
    let x2 = 0.25 * l * l / r2;
    return -l * (log(r2 / re2) - x2 * c2 / 3.0 - 0.1 * x2 * x2 * c4);
}

// atan to f32's relative accuracy, for the tube sums' closed forms (a segment's potential,
// a metal's background rectangles): WGSL allows atan 4096 ULP, and this GPU's speckled
// Self-inductance's potential map by ~1e-3 at its board's corner (t = 17.98: 11 pixels up to
// 1.7 of what shows; the CPU's f32 emulation, with libm's atanf, erred by 6e-5 there; with
// this, none over, at most 0.69: DEC-58's history). |x| > 1 by pi/2 - atan(1/x), then two
// half-angle reductions y -> y / (1 + sqrt(1 + y^2)) to |y| <= tan(pi/16) ~ 0.2, its series to
// y^15 (the next term below 2e-12), times 4.
fn atan_acc(x0: f32) -> f32 {
    var x = abs(x0);
    var base = 0.0;
    var sign = 1.0;
    if (x > 1.0) {
        x = 1.0 / x;
        base = 1.5707963267948966;
        sign = -1.0;
    }
    let y1 = x / (1.0 + sqrt(1.0 + x * x));
    let y = y1 / (1.0 + sqrt(1.0 + y1 * y1));
    let y2 = y * y;
    var q = -1.0 / 15.0;
    q = q * y2 + 1.0 / 13.0;
    q = q * y2 - 1.0 / 11.0;
    q = q * y2 + 1.0 / 9.0;
    q = q * y2 - 1.0 / 7.0;
    q = q * y2 + 1.0 / 5.0;
    q = q * y2 - 1.0 / 3.0;
    q = q * y2 + 1.0;
    let a = base + sign * 4.0 * y * q;
    return select(a, -a, x0 < 0.0);
}

// atan2(y, x) by atan_acc, for a difference of two atans taken as the one angle it is,
// atan(a) - atan(b) = atan2(a - b, 1 + ab) (exactly: both cosines are positive), which
// cancels nothing where the two atans did (each kept its own error; far from a segment
// the angle it subtends is small and its two atans are not). y = x = 0 gives pi/2.
fn atan2_acc(y: f32, x: f32) -> f32 {
    if (x > 0.0) {
        return atan_acc(y / x);
    }
    let half = select(1.5707963267948966, -1.5707963267948966, y < 0.0);
    if (x == 0.0) {
        return half;
    }
    return atan_acc(y / x) + 2.0 * half;
}


// Tube levels: charged segments and line charges (potential -2 lambda ln r). Each group's
// term is taken against the board's centre, -Q_g ln(R_g^2 / R_0^2), and the total charge's
// -Q ln R_0^2 added once: a metal's net charge and the contacts' charge screening it made
// two group sums of ~11 that cancel (Field-tuned damping, 2026-11-30).
fn tube_potential(p: vec2<f32>) -> f32 {
    let d0 = p - params.reference.xy;
    let r02 = max(dot(d0, d0), 1e-6);
    var phi = 0.0;
    // The segments by groups (a header, its second item's y = -1: the group's centre and
    // its charge Q = sum sigma L, its term -Q ln R^2), each segment against its group's
    // reference, the groups' terms in a sum of their own (as the line charges below).
    var re2 = 1.0;
    var seg_groups = 0.0;
    var seg_members = 0.0;
    for (var i = 0u; i < params.line_segments; i = i + 1u) {
        let k = first_line_segment() + 2u * i;
        let s = items[k];
        let q = items[k + 1u];
        if (q.y < 0.0) {
            let d = p - s.xy;
            re2 = max(dot(d, d), 1e-6);
            seg_groups = seg_groups - q.x * log(re2 / r02);
            continue;
        }
        seg_members = seg_members + q.x * segment_potential_rel(p, s.xy, s.zw, re2);
    }
    phi = seg_members + seg_groups;
    // Each charge relative to a reference distance, so that the terms and the running sum
    // stay small (2026-11-30: a level whose potential's unit is small, Eddy currents', had
    // its contours speckled by the f32 sum of terms -lambda ln r^2 of ~0.6 each), by the
    // cells' walk: each group's header (its centre and net charge Q_g, its term
    // -Q_g ln(R_g^2 / R_0^2)), each cell's (its centre and net charge Q_c, the term
    // -Q_c ln(R_c^2 / R_g^2)), a near cell's charges then -lambda ln(r^2 / R_c^2), ratios near
    // 1, a far cell's its multipoles. The identity holds for any references > 0. The three
    // kinds of terms go to their own sums, added at the end: a group's net charge (a metal
    // on a circuit) made its term ~10 and the running sum's rounding with it.
    var rm2 = 1.0;
    var groups = 0.0;
    var cells = 0.0;
    var members = 0.0;
    let first = first_line_charge();
    var i = 0u;
    loop {
        if (i >= params.line_charges) {
            break;
        }
        let c = items[first + i];
        let d = p - c.xy;
        let r2 = dot(d, d);
        if (c.w < -1e29) {
            rm2 = max(r2, 1e-6);
            groups = groups - c.z * log(rm2 / r02);
            i = i + 1u;
        } else {
            let n = u32(-c.w) - 1u;
            let rc2 = max(r2, 0.0625);
            cells = cells - c.z * log(rc2 / rm2);
            if (max(abs(d.x), abs(d.y)) > params.reference.w) {
                members = members + cell_multipole_potential(first + i, d);
            } else {
                members = members + cell_near_potential(first + i + 1u + CELL_MOMENTS, n, p, rc2);
            }
            i = i + 1u + CELL_MOMENTS + n;
        }
    }
    return phi + (members + cells + groups) - params.reference.z * log(r02);
}

// The 3D sources' potential (the particle levels').
fn potential_3d(p: vec2<f32>) -> f32 {
    var phi = 0.0;
    // Solid charges (in the plane), clouds, induced charges (off the plane).
    for (var i = 0u; i < params.counts.x; i = i + 1u) {
        let c = items[i];
        phi = phi + c.z / max(distance(p, c.xy), 1e-4);
    }
    for (var i = 0u; i < params.counts.y; i = i + 1u) {
        let c = items[first_cloud() + i];
        let r = distance(p, c.xy);
        if (r < c.w) {
            // Inside the uniform sphere.
            phi = phi + c.z * (3.0 * c.w * c.w - r * r) / (2.0 * c.w * c.w * c.w);
        } else {
            phi = phi + c.z / r;
        }
    }
    for (var i = 0u; i < params.counts.z; i = i + 1u) {
        let c = items[first_induced() + i];
        let d = p - c.xy;
        phi = phi + c.z / max(sqrt(dot(d, d) + c.w * c.w), 1e-4);
    }
    // Static antennas: n.p / r^2.
    for (var i = 0u; i < params.counts2.z; i = i + 1u) {
        let a = items[first_antenna() + i];
        let d = p - a.xy;
        let r = max(length(d), 1e-4);
        phi = phi + dot(d, a.zw) / (r * r * r);
    }
    // Electrode panels and their mirror images (equal in the plane): exactly within two
    // panel sizes, by the three-point rule to `panel_far`, as a point charge at the
    // centroid beyond (the flight's preview mesh has 2.5 times the display mesh's panels:
    // the centroid, one load, keeps the map's cost; `potential::tests`).
    let r3 = vec3<f32>(p, 0.0);
    for (var i = 0u; i < params.counts2.w; i = i + 1u) {
        let k = first_panel() + 4u * i;
        let cq = items[k];
        let dc = distance(r3, cq.xyz);
        if (dc > params.panel_far) {
            phi = phi + 2.0 * cq.w / dc;
            continue;
        }
        let ta = items[k + 1u];
        let tb = items[k + 2u];
        let tc = items[k + 3u];
        if (dc < 2.0 * tb.w) {
            phi = phi + 2.0 * ta.w * panel_potential(r3, ta.xyz, tb.xyz, tc.xyz);
        } else {
            let y1 = (4.0 * ta.xyz + tb.xyz + tc.xyz) / 6.0;
            let y2 = (ta.xyz + 4.0 * tb.xyz + tc.xyz) / 6.0;
            let y3 = (ta.xyz + tb.xyz + 4.0 * tc.xyz) / 6.0;
            let s = 1.0 / distance(r3, y1) + 1.0 / distance(r3, y2) + 1.0 / distance(r3, y3);
            phi = phi + 2.0 * ta.w * tc.w * s / 3.0;
        }
    }
    return phi;
}

fn potential_colour(p: vec2<f32>) -> vec3<f32> {
    var b = 0.0;
    if (params.moment_weight != 0.0 || params.limit_count > 0u) {
        b = magnetic_field(p);
    }
    return potential_colour_of(potential(p), b);
}

// The potential map's colour from the potential phi and B_z / b_ref at the pixel.
fn potential_colour_of(phi: f32, b: f32) -> vec3<f32> {
    // (Zero weights are skipped: 0 times a huge field would be NaN.)
    var u = params.phi_weight * phi - params.u_a;
    if (params.moment_weight != 0.0) {
        u = u + params.moment_weight * b;
    }
    // Excess of U over the allowed energy, the least over the groups: > 0 forbidden.
    var g = 0.0;
    if (params.limit_count > 0u) {
        g = 1e30;
        for (var i = 0u; i < params.limit_count; i = i + 1u) {
            let l = params.limits[i];
            var excess = l.x * phi - l.z;
            if (l.y != 0.0) {
                excess = excess + l.y * b;
            }
            g = min(g, excess);
        }
    } else {
        g = -1e30;
    }

    let s = tanh(u / 1.5);
    let base = vec3<f32>(0.10, 0.11, 0.14);
    var col: vec3<f32>;
    if (s >= 0.0) {
        col = base + s * vec3<f32>(0.55, 0.10, 0.02);
    } else {
        col = base - s * vec3<f32>(0.02, 0.18, 0.55);
    }
    // Forbidden region, antialiased edge.
    let fw_g = max(fwidth(g), 1e-6);
    let forbidden = smoothstep(-0.5 * fw_g, 0.5 * fw_g, g);
    col = mix(col, col * 0.3, forbidden);
    // Contours every T0/4, faded out smoothly where they crowd closer than a few pixels
    // (a hard cut-off would leave a visible edge, and dense lines alias into moiré).
    let k = u * 4.0;
    let fw_k = fwidth(k);
    let fade = 1.0 - smoothstep(0.06, 0.25, fw_k);
    if (fade > 0.0) {
        let f = fract(k);
        let d = min(f, 1.0 - f);
        let cover = line_cover(d, fw_k, 1.0) * (1.0 - forbidden) * fade;
        col = mix(col, col + vec3<f32>(0.10), cover);
    }
    // Turning line (g = 0).
    let turning = line_cover(abs(g), fw_g, 2.0);
    return mix(col, vec3<f32>(0.95, 0.95, 0.85), turning);
}

fn magnetic_field(p: vec2<f32>) -> f32 {
    // The uniform stray field.
    var b = params.uniform_field.z;
    // Dipoles with moment along z: B_z = -mu / r^3 in the plane.
    for (var i = 0u; i < params.counts.w; i = i + 1u) {
        let m = items[first_magnet() + i];
        let r = max(distance(p, m.xy), 1e-3);
        b = b - m.z / (r * r * r);
    }
    // Circular coils in the plane (z = 0): B_z = 2k / (alpha^2 beta) [(a^2 - rho^2) E + alpha^2 K].
    for (var i = 0u; i < params.counts2.x; i = i + 1u) {
        let l = items[first_loop() + i];
        let a = l.z;
        let rho = distance(p, l.xy);
        let alpha2 = max((a - rho) * (a - rho), 1e-8);
        let beta2 = (a + rho) * (a + rho);
        let ke = elliptic_ke(4.0 * a * rho / beta2, alpha2 / beta2);
        b = b + 2.0 * l.w / (alpha2 * sqrt(beta2)) * ((a * a - rho * rho) * ke.y + alpha2 * ke.x);
    }
    // Straight segments.
    for (var i = 0u; i < params.counts2.y; i = i + 1u) {
        let s = items[first_segment() + 2u * i];
        let kappa = items[first_segment() + 2u * i + 1u].x;
        let ra = s.xy - p;
        let rb = s.zw - p;
        let la = length(ra);
        let lb = length(rb);
        let cross_z = ra.x * rb.y - ra.y * rb.x;
        let denom = max(la * lb * (la * lb + dot(ra, rb)), 1e-12);
        b = b + kappa * cross_z * (la + lb) / denom;
    }
    // Ferrite bodies, magnetized by the magnets and coils.
    if (params.ferrite_panels > 0u) {
        b = b + ferrite_field(p);
    }
    return b;
}

// Colour of the magnetic map for field value b; `fw_k` is the screen-space derivative
// of the contour variable 4b, computed by the caller (no derivatives in here, so it can
// be used for supersampling in non-uniform control flow).
fn magnetic_colour_of(b: f32, fw_k: f32) -> vec3<f32> {
    let s = tanh(b / 1.5);
    let base = vec3<f32>(0.10, 0.11, 0.14);
    var col: vec3<f32>;
    if (s >= 0.0) {
        col = base + s * vec3<f32>(0.60, 0.35, 0.02);
    } else {
        col = base - s * vec3<f32>(0.02, 0.45, 0.42);
    }
    let k = b * 4.0;
    let fade = 1.0 - smoothstep(0.06, 0.25, fw_k);
    if (fade > 0.0) {
        let f = fract(k);
        let d = min(f, 1.0 - f);
        col = mix(col, col + vec3<f32>(0.10), line_cover(d, fw_k, 1.0) * fade);
    }
    return col;
}

// Magnetic map with adaptive supersampling: where the colour changes quickly between
// neighbouring pixels (sign changes next to wires and magnets), the field is evaluated
// at 4 × 4 points inside the pixel and the colours are averaged.
fn magnetic_colour(p: vec2<f32>) -> vec3<f32> {
    let b = magnetic_field(p);
    let fw_k = fwidth(b * 4.0);
    let fw_s = fwidth(tanh(b / 1.5));
    let dx = dpdx(p);
    let dy = dpdy(p);
    if (fw_s < 0.05) {
        return magnetic_colour_of(b, fw_k);
    }
    var acc = vec3<f32>(0.0);
    for (var i = 0; i < 4; i = i + 1) {
        for (var j = 0; j < 4; j = j + 1) {
            let o = (f32(i) + 0.5) / 4.0 - 0.5;
            let q = (f32(j) + 0.5) / 4.0 - 0.5;
            acc = acc + magnetic_colour_of(magnetic_field(p + o * dx + q * dy), fw_k);
        }
    }
    return acc / 16.0;
}

// Mode 2, electric field: |E| of the static sources (the 3D ones by central differences of
// their potential, h = 0.02 cells; a tube level's segments and line charges summed term by
// term, `tube_field`, and the uniform stray field as it is: differenced, the tube terms'
// f32 rounding, the large sums of a metal's carriers and background, speckled the map as
// much as the field, 2026-11-28),
// on a log scale over 1.5 decades below e_ref (2D fields fall off only as 1/r: over 2.5
// decades the board was one colour), contours every quarter decade.
fn electric_colour(p: vec2<f32>) -> vec3<f32> {
    return electric_colour_of(electric_field(p));
}

// The field the electric map shows at p.
fn electric_field(p: vec2<f32>) -> vec2<f32> {
    let h = 0.02;
    let ex = -(potential_3d(p + vec2<f32>(h, 0.0)) - potential_3d(p - vec2<f32>(h, 0.0)))
        / (2.0 * h);
    let ey = -(potential_3d(p + vec2<f32>(0.0, h)) - potential_3d(p - vec2<f32>(0.0, h)))
        / (2.0 * h);
    let ind = params.induced;
    return vec2<f32>(ex, ey) + tube_field(p) + params.uniform_field.xy
        + ind.z * vec2<f32>(p.y - ind.y, ind.x - p.x);
}

// The electric map's colour from the field at the pixel.
fn electric_colour_of(field: vec2<f32>) -> vec3<f32> {
    let e = length(field / max(params.e_ref, 1e-30));
    let l = log(max(e, 1e-6)) / log(10.0);
    let range = max(params.e_decades, 0.1);
    let s = clamp((l + range) / range, 0.0, 1.0);
    let base = vec3<f32>(0.10, 0.11, 0.14);
    var col = base + s * vec3<f32>(0.70, 0.50, 0.12);
    let k = l * 4.0;
    let fw_k = fwidth(k);
    let fade = 1.0 - smoothstep(0.06, 0.25, fw_k);
    if (fade > 0.0 && l > -range) {
        let f = fract(k);
        let d = min(f, 1.0 - f);
        col = mix(col, col + vec3<f32>(0.08), line_cover(d, fw_k, 1.0) * fade);
    }
    return col;
}

// Tube levels: the particles' glow sums at p, (negative, positive): the first group's
// cells (the cells' walk, below `tube_field`; a far cell's particles lie beyond the glow's
// reach, potential.rs `GLOW_WIDTH`).
fn glow_sums(p: vec2<f32>) -> vec2<f32> {
    var neg = 0.0;
    var pos = 0.0;
    let glowing = min(u32(params.glow.z) - 1u, params.line_charges);
    let first = first_line_charge();
    var i = 0u;
    loop {
        if (i >= glowing) {
            break;
        }
        let c = items[first + i];
        if (c.w < -1e29) {
            i = i + 1u;
        } else {
            let n = u32(-c.w) - 1u;
            let dc = p - c.xy;
            if (max(abs(dc.x), abs(dc.y)) <= params.reference.w) {
                let start = first + i + 1u + CELL_MOMENTS;
                // The first group holds particles only.
                for (var j = 0u; j < n; j = j + 1u) {
                    let q = items[start + j];
                    let d = p - q.xy;
                    let r2 = dot(d, d) * params.glow.x;
                    if (r2 < 9.0) {
                        let w = abs(q.z) * exp(-r2);
                        if (q.z < 0.0) {
                            neg = neg + w;
                        } else {
                            pos = pos + w;
                        }
                    }
                }
            }
            i = i + 1u + CELL_MOMENTS + n;
        }
    }
    return vec2<f32>(neg, pos);
}

@fragment
fn fragment(in: VertexOutput) -> @location(0) vec4<f32> {
    let p = in.world_position.xy;
    // The meter (tube levels): the potential, the field and the glow averaged per pixel,
    // each pixel blending the instant into the last step's average and writing the new one
    // (average.rs); the colours from the averages.
    let averaged = params.average.x > 0.5;
    let px = vec2<i32>(floor(in.position.xy));
    // The map audit (audit.rs): w 2, the probe pass (the pixels nothing else covers, in an
    // opaque probe colour); w 1, the raw values the colours come from, in the shader's own
    // f32 at every pixel the map covers (the potential, B_z / b_ref and E; a grid map's
    // sample), and a mark with the glow's sums.
    if (params.average.w > 1.5) {
        return vec4<f32>(1.0, 0.0, 1.0, 1.0);
    }
    if (params.average.w > 0.5) {
        if (params.mode == 3u) {
            textureStore(average_out, px, vec4<f32>(grid_sample(p), 0.0));
        } else {
            textureStore(average_out, px, vec4<f32>(potential(p), magnetic_field(p), electric_field(p)));
        }
        var sums = vec2<f32>(0.0);
        if (params.glow.z > 0.5) {
            sums = glow_sums(p);
        }
        textureStore(glow_out, px, vec4<f32>(1.0, sums, 0.0));
    }
    var col: vec3<f32>;
    if (params.mode == 1u) {
        col = magnetic_colour(p);
    } else if (params.mode == 3u) {
        col = grid_colour(p);
    } else if (averaged) {
        var a = vec4<f32>(0.0);
        if (params.mode == 2u) {
            a = vec4<f32>(0.0, electric_field(p), 0.0);
        } else {
            a = vec4<f32>(potential(p), 0.0, 0.0, 0.0);
        }
        if (params.average.z < 0.5) {
            a = mix(textureLoad(average_in, px, 0), a, params.average.y);
        }
        textureStore(average_out, px, a);
        if (params.mode == 2u) {
            col = electric_colour_of(a.yz);
        } else {
            col = potential_colour_of(a.x, 0.0);
        }
    } else if (params.mode == 2u) {
        col = electric_colour(p);
    } else {
        col = potential_colour(p);
    }
    // Tube levels: the particles as the density of their charge (electrons light blue,
    // ions orange), a glow rather than a snow of dots.
    if (params.glow.z > 0.5) {
        var g = vec4<f32>(glow_sums(p), 0.0, 0.0);
        if (averaged) {
            if (params.average.z < 0.5) {
                g = mix(textureLoad(glow_in, px, 0), g, params.average.y);
            }
            textureStore(glow_out, px, g);
        }
        let neg = g.x;
        let pos = g.y;
        let gn = 1.0 - exp(-neg * params.glow.y);
        let gp = 1.0 - exp(-pos * params.glow.w);
        // Both species where both are: their colours weighted by their glows, so that
        // neither hides the other.
        let any = 1.0 - (1.0 - gn) * (1.0 - gp);
        if (any > 0.0) {
            let tint = (gn * vec3<f32>(0.6, 0.85, 1.0) + gp * vec3<f32>(1.0, 0.7, 0.4))
                / max(gn + gp, 1e-6);
            col = mix(col, tint, 0.85 * any);
        }
    }
    // Inside a solid.
    let inside = solid_distance(p);
    let fw_p = max(fwidth(inside), 1e-6);
    let solid = 1.0 - smoothstep(-0.5 * fw_p, 0.5 * fw_p, inside);
    col = mix(col, vec3<f32>(0.08, 0.08, 0.09), solid);
    return vec4<f32>(srgb_to_linear(clamp(col, vec3<f32>(0.0), vec3<f32>(1.0))), 1.0);
}
