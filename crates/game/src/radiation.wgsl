// Time-dependent field views on the GPU (visual only, f32): antennas, plane waves and the
// retarded (Liénard–Wiechert) fields of moving charges, plus for the total view a static
// field computed on the CPU (f64, exact, including metal) and stored on a grid. Every
// pixel is evaluated at the animation time; all times are relative to it (τ = t − t_now),
// so f32 keeps full precision over long flights. Mirrors the CPU code in radiation.rs
// (`sample`, `charges`), which is still used for the colour scales and the E arrows.

#import bevy_sprite::mesh2d_vertex_output::VertexOutput

struct Params {
    // min.x, min.y, size.x, size.y of the arena.
    area: vec4<f32>,
    // c (0: infinite), B saturation, E saturation, dynamic range (10^decades) of the
    // logarithmic scale or gain of the linear one.
    scales: vec4<f32>,
    // Static grid width, height, 1 if present; number of moving charges.
    grid: vec4<u32>,
    // Number of antennas, of waves; flags: 1 radiation part only, 2 only what the
    // quasi-static beam interaction leaves out, 4 colour |E| (else B_z), 8 linear
    // colour scale, 16 colour |S| (the energy flow), 32 colour of the charges' field alone
    // (the particle-field view), the display audit's 64 opaque probe colour and 128 nothing
    // drawn (audit.rs); energy flow: part (bits 0-1: total,
    // the charges' own, exchange, the rest's own), 4 averaged over a period, number of
    // frequency groups (bits 8-15).
    counts: vec4<u32>,
    // Energy flow: saturation of |E x B_z| in the units below (the flow without its
    // constant c^2/4 pi), the units of E and of B_z its factors are taken in, 0.
    flow: vec4<f32>,
    // The bodies (after the waves in `items`), and the total view's coils after them: the
    // bodies' number, the loops', the segments', 0.
    bodies: vec4<u32>,
    // The total view's charges and magnets after the coils, then its electrode panels and
    // its ferrite panels: their numbers.
    points: vec4<u32>,
    // The distance beyond which an electrode or ferrite panel is summed as a point source
    // at its centroid, 0, 0, 0.
    panels: vec4<f32>,
    // The total view's charges induced on conducting spheres after the panels: their
    // number, 0, 0, 0.
    induced: vec4<u32>,
};

@group(#{MATERIAL_BIND_GROUP}) @binding(0) var<uniform> params: Params;
// World-line samples, two per sample: (τ, x', y', v'x), (v'y, ax, ay, 0), the position and
// velocity as their drift from the charge's uniform motion now (radiation.rs: x' = x − x_now
// − v_now (t_i − t), v' = v − v_now; `Line`).
@group(#{MATERIAL_BIND_GROUP}) @binding(1) var<storage, read> samples: array<vec4<f32>>;
// Items: charges, nine vec4 each (`CHARGE_ITEMS`): (offset, count, q, has_end), (τ_end,
// x_end, y_end, 1 if its charge stays where it was absorbed, 0 if drained), (magnetic moment,
// fade rate in a screening cup (0: none), origin x, y), and the quasi-static interaction's
// continued past (its motion in the fields it feels now, field_motion.rs): (U₀, ω²), (Λ U₀,
// 1 if valid), (Λ² U₀, 0), and the jerk of their change along its path (Δȧ, T, 0); then its
// position now relative to the origin and its velocity now, (x_now − origin, v_now); then
// the continued past's drift from that uniform motion, (n₁, n₂) (`fm_drift`);
// then antennas, two vec4 each: (x, y, p0x, p0y), (ω, phase now, radius, frequency group
// (255: static)); then waves, two vec4 each: (k̂x, k̂y, êx, êy), (E0, ω, phase now at x = 0,
// frequency group); then the bodies, three vec4 each (radiation.rs `body_items`); then the
// total view's coils: loops (cx, cy, radius, κ), segments (ax, ay, bx, by), (κ, 0, 0, 0)
// (radiation.rs `coil_items`); then its charges (x, y, q, cloud radius) and magnets (x, y,
// m_z, 0) (radiation.rs `point_items`); then its electrode panels and its ferrite panels,
// four vec4 each: (centroid, σ area), (a, σ), (b, size), (c, area) (radiation.rs
// `panel_items`); then the charges induced on its conducting spheres (x, y, q, z)
// (radiation.rs `induced_items`).
@group(#{MATERIAL_BIND_GROUP}) @binding(2) var<storage, read> items: array<vec4<f32>>;
// Static field on a grid of texel centres: (Ex, Ey, Bz, 0); inside a body the field at its
// surface (radiation.rs `outside`); the coils' B_z, the charges, the magnets, the
// electrodes, the ferrites and the spheres' induced charges are left out (summed exactly,
// `coils_bz`, `points_field`, `panels_field`, `ferrites_bz`, `induced_field`).
@group(#{MATERIAL_BIND_GROUP}) @binding(3) var<storage, read> statics: array<vec4<f32>>;

// The vec4 items each moving charge takes.
const CHARGE_ITEMS: u32 = 9u;

struct State {
    x: vec2<f32>,
    v: vec2<f32>,
    a: vec2<f32>,
};

// A charge's world line: its samples (offset, count) and its uniform motion now (position
// relative to its origin, velocity). Positions are relative to the origin, the pixel's too
// (`charges`): near the charge f32 keeps the distance's relative precision (in the arena's
// coordinates, ~1e-6 cells, the continued past's Newton test failed on that noise within
// about a cell of a charge and the pixel fell back to the tapered acceleration: the
// left-out view's speckle, the display audit of 2026-11-30). The samples hold the drift
// from the uniform motion, which the difference of two world lines near the present needs
// (`left_out`); the Hermite interpolation reproduces the uniform part exactly, so the
// world line is the same either way.
struct Line {
    o: u32,
    n: u32,
    x_now: vec2<f32>,
    v_now: vec2<f32>,
};

fn line_of(k: u32) -> Line {
    let head = items[CHARGE_ITEMS * k];
    let now = items[CHARGE_ITEMS * k + 7u];
    return Line(u32(head.x), u32(head.y), now.xy, now.zw);
}

fn sample_t(l: Line, i: u32) -> f32 {
    return samples[2u * (l.o + i)].x;
}

// The drift (x', v', a) at sample i.
fn sample_drift(l: Line, i: u32) -> State {
    let p = samples[2u * (l.o + i)];
    let q = samples[2u * (l.o + i) + 1u];
    return State(p.yz, vec2<f32>(p.w, q.x), q.yz);
}

// The state at τ from its drift there.
fn lift(l: Line, tau: f32, d: State) -> State {
    return State(l.x_now + l.v_now * tau + d.x, l.v_now + d.v, d.a);
}

fn sample_state(l: Line, i: u32) -> State {
    return lift(l, sample_t(l, i), sample_drift(l, i));
}

// The drift at τ in interval i (τ_i ≤ τ ≤ τ_{i+1}): cubic Hermite position, linear velocity
// and acceleration between samples (as the CPU's SampledWorldline).
fn drift_in(l: Line, i: u32, tau: f32) -> State {
    let s0 = sample_drift(l, i);
    let s1 = sample_drift(l, i + 1u);
    let t0 = sample_t(l, i);
    let h = sample_t(l, i + 1u) - t0;
    let s = clamp((tau - t0) / h, 0.0, 1.0);
    let h00 = (1.0 + 2.0 * s) * (1.0 - s) * (1.0 - s);
    let h10 = s * (1.0 - s) * (1.0 - s);
    let h01 = s * s * (3.0 - 2.0 * s);
    let h11 = s * s * (s - 1.0);
    let x = s0.x * h00 + s0.v * (h10 * h) + s1.x * h01 + s1.v * (h11 * h);
    return State(x, mix(s0.v, s1.v, s), mix(s0.a, s1.a, s));
}

fn state_in(l: Line, i: u32, tau: f32) -> State {
    return lift(l, tau, drift_in(l, i, tau));
}

// Uniform motion from sample i's drift (before the first sample and after the last).
fn drift_uniform(l: Line, i: u32, tau: f32) -> State {
    let d = sample_drift(l, i);
    return State(d.x + d.v * (tau - sample_t(l, i)), d.v, vec2<f32>(0.0));
}

fn uniform_from(l: Line, i: u32, tau: f32) -> State {
    return lift(l, tau, drift_uniform(l, i, tau));
}

// The drift at τ anywhere on the world line.
fn drift_at(l: Line, tau: f32) -> State {
    return drift_and_rate(l, tau).d;
}

// The drift at τ and its rates there, d/dτ of its position, velocity and acceleration (the
// Hermite position's derivative, the slopes of the velocity and acceleration between their
// samples; in the uniform motion before the first sample and after the last, v' and 0).
struct DriftRate {
    d: State,
    rate: State,
};

fn drift_and_rate(l: Line, tau: f32) -> DriftRate {
    let t_first = sample_t(l, 0u);
    if (l.n == 1u || tau <= t_first) {
        let d = drift_uniform(l, 0u, tau);
        return DriftRate(d, State(d.v, vec2<f32>(0.0), vec2<f32>(0.0)));
    }
    let t_last = sample_t(l, l.n - 1u);
    if (tau >= t_last) {
        let d = drift_uniform(l, l.n - 1u, tau);
        return DriftRate(d, State(d.v, vec2<f32>(0.0), vec2<f32>(0.0)));
    }
    var lo = 0u;
    var hi = l.n - 1u;
    loop {
        if (hi - lo <= 1u) {
            break;
        }
        let mid = (lo + hi) / 2u;
        if (sample_t(l, mid) <= tau) {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    let s0 = sample_drift(l, lo);
    let s1 = sample_drift(l, lo + 1u);
    let t0 = sample_t(l, lo);
    let h = sample_t(l, lo + 1u) - t0;
    let s = clamp((tau - t0) / h, 0.0, 1.0);
    // The Hermite basis's derivatives in s.
    let g00 = 6.0 * s * (s - 1.0);
    let g10 = (3.0 * s - 1.0) * (s - 1.0);
    let g11 = s * (3.0 * s - 2.0);
    let rate = State(
        ((s0.x - s1.x) * g00 + s0.v * (g10 * h) + s1.v * (g11 * h)) / h,
        (s1.v - s0.v) / h,
        (s1.a - s0.a) / h,
    );
    return DriftRate(drift_in(l, lo, tau), rate);
}

// Retarded time of the charge for the point `p` (now, τ = 0): the root of
// g(τ) = −c τ − |p − x(τ)|, which decreases strictly. Returns the state there.
fn retarded(l: Line, p: vec2<f32>, c: f32) -> State {
    let n = l.n;
    let first = sample_state(l, 0u);
    let t_first = sample_t(l, 0u);
    let g_first = -c * t_first - length(p - first.x);
    if (n == 1u || g_first < 0.0) {
        // Before the first sample: uniform motion, Newton from there.
        var tau = min(t_first, 0.0);
        for (var k = 0; k < 12; k = k + 1) {
            let s = uniform_from(l, 0u, tau);
            let d = p - s.x;
            let dist = max(length(d), 1e-6);
            let g = -c * tau - dist;
            let slope = -c + dot(d, s.v) / dist;
            tau = tau - g / slope;
        }
        return uniform_from(l, 0u, tau);
    }
    let last = sample_state(l, n - 1u);
    let t_last = sample_t(l, n - 1u);
    let g_last = -c * t_last - length(p - last.x);
    if (g_last >= 0.0) {
        // After the last sample: uniform motion.
        var tau = t_last;
        for (var k = 0; k < 12; k = k + 1) {
            let s = uniform_from(l, n - 1u, tau);
            let d = p - s.x;
            let dist = max(length(d), 1e-6);
            let g = -c * tau - dist;
            let slope = -c + dot(d, s.v) / dist;
            tau = tau - g / slope;
        }
        return uniform_from(l, n - 1u, tau);
    }
    // Binary search over the samples: g(τ_lo) ≥ 0 > g(τ_hi).
    var lo = 0u;
    var hi = n - 1u;
    loop {
        if (hi - lo <= 1u) {
            break;
        }
        let mid = (lo + hi) / 2u;
        let s = sample_state(l, mid);
        if (-c * sample_t(l, mid) - length(p - s.x) >= 0.0) {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    // Inside the interval: bisection, then Newton.
    var a = sample_t(l, lo);
    var b = sample_t(l, hi);
    for (var k = 0; k < 14; k = k + 1) {
        let m = 0.5 * (a + b);
        let s = state_in(l, lo, m);
        if (-c * m - length(p - s.x) >= 0.0) {
            a = m;
        } else {
            b = m;
        }
    }
    var tau = 0.5 * (a + b);
    for (var k = 0; k < 2; k = k + 1) {
        let s = state_in(l, lo, tau);
        let d = p - s.x;
        let dist = max(length(d), 1e-6);
        let g = -c * tau - dist;
        let slope = -c + dot(d, s.v) / dist;
        tau = clamp(tau - g / slope, sample_t(l, lo), sample_t(l, hi));
    }
    return state_in(l, lo, tau);
}

// State now (τ = 0).
fn present(l: Line) -> State {
    return lift(l, 0.0, drift_at(l, 0.0));
}

struct Field {
    e: vec2<f32>,
    bz: f32,
};

fn cross_z(a: vec2<f32>, b: vec2<f32>) -> f32 {
    return a.x * b.y - a.y * b.x;
}

// Liénard–Wiechert fields at `p` of charge q whose retarded state is `s` (Jackson §14.1):
// E = q (n − β)(1 − β²)/(κ³R²) + (q/c) n × ((n − β) × β̇)/(κ³R), B = n × E / c.
fn lienard(q: f32, c: f32, p: vec2<f32>, s: State, radiation_only: bool) -> Field {
    let d = p - s.x;
    let dist = max(length(d), 1e-6);
    let n = d / dist;
    let beta = s.v / c;
    let beta_dot = s.a / c;
    let kappa = 1.0 - dot(n, beta);
    let k3 = kappa * kappa * kappa;
    let nb = n - beta;
    // n × (nb × β̇) in the plane: nb × β̇ is along z with value w; n × (w ẑ) = w (n.y, −n.x).
    let w = cross_z(nb, beta_dot);
    let k_rad = q / (c * k3 * dist);
    let e_rad = vec2<f32>(n.y * w, -n.x * w) * k_rad;
    // B = n × E / c term by term, without forming n × n: the velocity part's E lies along
    // n − β, and n × (n − β) = −n × β; formed from E, its n × n parts cancelled in f32 and
    // left a relative error of ~1e-7/β (Betatron, c = 10⁴: ±12 % where B_z changes sign;
    // the display audit, 2026-11-30). n × e_rad = −w |n|² k_rad.
    var e = e_rad;
    var bz = -w * dot(n, n) * k_rad / c;
    if (!radiation_only) {
        let k_vel = q * (1.0 - dot(beta, beta)) / (k3 * dist * dist);
        e = e + nb * k_vel;
        bz = bz - cross_z(n, beta) * k_vel / c;
    }
    return Field(e, bz);
}

// The change of `lienard`'s full field (velocity and radiation parts) at `p` when the
// retarded state `s` moves by (dx, dv, da): its derivative along that direction, by the
// chain rule through each of its factors (d = p − x, so d moves by −dx; |n| = 1).
fn lienard_change(q: f32, c: f32, p: vec2<f32>, s: State, dx: vec2<f32>, dv: vec2<f32>, da: vec2<f32>) -> Field {
    let d = p - s.x;
    let dist = max(length(d), 1e-6);
    let n = d / dist;
    let beta = s.v / c;
    let beta_dot = s.a / c;
    let kappa = 1.0 - dot(n, beta);
    let k3 = kappa * kappa * kappa;
    let nb = n - beta;
    let w = cross_z(nb, beta_dot);
    let k_rad = q / (c * k3 * dist);
    let b2 = 1.0 - dot(beta, beta);
    let k_vel = q * b2 / (k3 * dist * dist);
    // The tangents.
    let t_d = -dx;
    let t_dist = dot(n, t_d);
    let t_n = (t_d - n * t_dist) / dist;
    let t_beta = dv / c;
    let t_beta_dot = da / c;
    let t_kappa = -(dot(t_n, beta) + dot(n, t_beta));
    // d(k3)/k3 and d(dist)/dist.
    let r_k3 = 3.0 * t_kappa / kappa;
    let r_dist = t_dist / dist;
    let t_nb = t_n - t_beta;
    let t_w = cross_z(t_nb, beta_dot) + cross_z(nb, t_beta_dot);
    let t_k_rad = -k_rad * (r_k3 + r_dist);
    let t_k_vel = -k_vel * (r_k3 + 2.0 * r_dist) - q * 2.0 * dot(beta, t_beta) / (k3 * dist * dist);
    let e_rad_dir = vec2<f32>(n.y * w, -n.x * w);
    let t_e_rad_dir = vec2<f32>(t_n.y * w + n.y * t_w, -t_n.x * w - n.x * t_w);
    let t_e = t_e_rad_dir * k_rad + e_rad_dir * t_k_rad + t_nb * k_vel + nb * t_k_vel;
    let nxb = cross_z(n, beta);
    let t_nxb = cross_z(t_n, beta) + cross_z(n, t_beta);
    let t_bz = -(t_w * k_rad + w * t_k_rad) / c - (t_nxb * k_vel + nxb * t_k_vel) / c;
    return Field(t_e, t_bz);
}

// The past of a charge now in state `s` continued back by τ (beam::tapered): constant
// acceleration while |a τ| ≤ 0.7 Δv, then fading as sech², so that the velocity changes
// by at most Δv = min(0.1 c, 0.9 (c − |v|)) (beam::taper_reach: never reaching c).
fn tapered(s: State, tau: f32, c: f32) -> State {
    let d = tapered_drift(s, tau, c);
    return State(s.x + s.v * tau + d.x, s.v + d.v, d.a);
}

// The tapered past's drift from the uniform motion of `s`: its position less s.x + s.v τ,
// its velocity less s.v, its acceleration.
fn tapered_drift(s: State, tau: f32, c: f32) -> State {
    let reach = max(min(0.1 * c, 0.9 * max(c - length(s.v), 0.0)), 1e-20);
    let t_scale = reach / max(length(s.a), 1e-20);
    let u = tau / t_scale;
    if (abs(u) <= 0.7) {
        return State(s.a * (0.5 * tau * tau), s.a * tau, s.a);
    }
    let w = 0.3;
    let z = (abs(u) - 0.7) / w;
    let ln_cosh = z + log(1.0 + exp(-2.0 * z)) - 0.6931472;
    let th = tanh(z);
    return State(
        s.a * (t_scale * t_scale * (0.245 + 0.7 * w * z + w * w * ln_cosh)),
        s.a * (t_scale * sign(u) * (0.7 + w * th)),
        s.a * (1.0 - th * th),
    );
}

// The quasi-static beam interaction's field of a charge now in state `s`: its past
// continued back with `tapered` (beam::accelerated_fields).
fn accelerated(q: f32, c: f32, p: vec2<f32>, s: State) -> Field {
    return lienard(q, c, p, accelerated_point(c, p, s).st, false);
}

// A retarded point on a continued past: its state, its time (from now) and its drift from
// the uniform motion now.
struct PastPoint {
    st: State,
    tau: f32,
    drift: State,
};

// The retarded point for p on the past of a charge now in state `s` continued back with
// `tapered`; its drift from the uniform motion of `s`.
fn accelerated_point(c: f32, p: vec2<f32>, s: State) -> PastPoint {
    // Newton on the strictly decreasing g(τ) = −c τ − |p − x(τ)| (g(0) ≤ 0), kept inside
    // the bracket of the signs seen (bisection where it would leave it).
    var tau = -length(p - s.x) / c;
    var lo = -1e30;
    var hi = 0.0;
    for (var k = 0; k < 24; k = k + 1) {
        let st = tapered(s, tau, c);
        let d = p - st.x;
        let dist = max(length(d), 1e-6);
        let g = -c * tau - dist;
        if (g > 0.0) {
            lo = max(lo, tau);
        } else {
            hi = min(hi, tau);
        }
        let slope = -c + dot(d, st.v) / dist;
        var next = tau - g / slope;
        if (!(next < hi && next > lo)) {
            if (lo > -1e29) {
                next = 0.5 * (lo + hi);
            } else {
                next = hi - 2.0 * max(hi - tau, dist / c);
            }
        }
        tau = next;
    }
    let d = tapered_drift(s, tau, c);
    return PastPoint(State(s.x + s.v * tau + d.x, s.v + d.v, d.a), tau, d);
}

// (C₀, S₁, C₁, S₂) of the motion in uniform fields at proper time s (field_motion.rs): the
// series where ω²s² is small (here below 0.5: f32 would lose the closed forms' small
// differences), the closed forms otherwise.
fn fm_functions(w2: f32, s: f32) -> vec4<f32> {
    let z = w2 * s * s;
    if (abs(z) < 0.5) {
        let s1 = s * (1.0 - z / 6.0 * (1.0 - z / 20.0 * (1.0 - z / 42.0 * (1.0 - z / 72.0))));
        let c1 = s * s * 0.5 * (1.0 - z / 12.0 * (1.0 - z / 30.0 * (1.0 - z / 56.0 * (1.0 - z / 90.0))));
        let s2 = s * s * s / 6.0 * (1.0 - z / 20.0 * (1.0 - z / 42.0 * (1.0 - z / 72.0 * (1.0 - z / 110.0))));
        return vec4<f32>(1.0 - w2 * c1, s1, c1, s2);
    }
    if (w2 > 0.0) {
        let w = sqrt(w2);
        let h = sin(0.5 * w * s);
        return vec4<f32>(cos(w * s), sin(w * s) / w, 2.0 * h * h / w2, (s - sin(w * s) / w) / w2);
    }
    let k = sqrt(-w2);
    let h = sinh(0.5 * k * s);
    return vec4<f32>(cosh(k * s), sinh(k * s) / k, 2.0 * h * h / (-w2), (sinh(k * s) / k - s) / (-w2));
}

struct FmPoint {
    st: State,
    // c t(s) relative to now, and the excursion |U(s) − U₀|/c.
    ct: f32,
    excursion: f32,
    slope_u: vec3<f32>,
    // The drift from the uniform motion now: x − x_now − v_now τ = C₁ n₁ + S₂ n₂, v − v_now
    // = c (S₁ n₁ + C₁ n₂)/U⁰, with the jerk correction's; and the acceleration. The uniform
    // parts cancel in closed form (n₁, n₂ formed in f64, radiation.rs), so the drift keeps
    // f32's relative precision of itself.
    drift: State,
};

// The jerk correction of charge k's continued past at the coordinate time tau from now
// (field_motion.rs JerkCorrection): δa = Δȧ T g(τ/T), g(u) = u (1 − u²)³ inside the taper
// and 0 beyond, with δv and δx its integrals (written in τ inside, so that f32 keeps the
// small times).
struct Corr {
    dx: vec2<f32>,
    dv: vec2<f32>,
    da: vec2<f32>,
};

fn jerk_corr(k: u32, tau: f32) -> Corr {
    let p3 = items[CHARGE_ITEMS * k + 6u];
    let jerk = p3.xy;
    let big_t = max(p3.z, 1e-30);
    let u = tau / big_t;
    if (abs(u) < 1.0) {
        let u2 = u * u;
        let w = 1.0 - u2;
        return Corr(
            jerk * (tau * tau * tau * (1.0 / 6.0 - u2 * (0.15 - u2 * (1.0 / 14.0 - u2 / 72.0)))),
            jerk * (tau * tau * (0.5 - u2 * (0.75 - u2 * (0.5 - u2 / 8.0)))),
            jerk * (tau * w * w * w),
        );
    }
    let su = sign(u);
    return Corr(
        jerk * (su * big_t * big_t * big_t * (187.0 / 2520.0) + (tau - su * big_t) * big_t * big_t / 8.0),
        jerk * (big_t * big_t / 8.0),
        vec2<f32>(0.0),
    );
}

// The continued past of charge k (now in state `now`) at proper time s, with its jerk
// correction; slope_u: (U⁰, dX/ds).
fn fm_at(k: u32, now: State, s: f32, c: f32) -> FmPoint {
    let p0 = items[CHARGE_ITEMS * k + 3u];
    let p1 = items[CHARGE_ITEMS * k + 4u];
    let p2 = items[CHARGE_ITEMS * k + 5u];
    let f = fm_functions(p0.w, s);
    let u = p0.xyz + f.y * p1.xyz + f.z * p2.xyz;
    let du = f.x * p1.xyz + f.y * p2.xyz;
    let dx = s * p0.xyz + f.z * p1.xyz + f.w * p2.xyz;
    let v = u.yz * (c / u.x);
    let a = (du.yz * u.x - u.yz * du.x) * (c * c / (u.x * u.x * u.x));
    let corr = jerk_corr(k, dx.x / c);
    let slope = vec3<f32>(u.x, u.yz + corr.dv * (u.x / c));
    let nn = items[CHARGE_ITEMS * k + 8u];
    let drift = State(
        f.z * nn.xy + f.w * nn.zw + corr.dx,
        (f.y * nn.xy + f.z * nn.zw) * (c / u.x) + corr.dv,
        a + corr.da,
    );
    return FmPoint(
        State(now.x + dx.yz + corr.dx, v + corr.dv, a + corr.da),
        dx.x,
        length(u - p0.xyz) / c,
        slope,
        drift,
    );
}

// The retarded point for p on charge k's past continued along its motion in the fields
// it feels now (`continued`), and the weight of that motion's field: 1 up to an excursion
// of 0.5, a quintic smoothstep to 0 at 1 (beam::Continuation::fields), 0 where no motion
// was given or its retarded point is not found.
struct ContinuedPoint {
    at: PastPoint,
    w: f32,
};

fn continued_point(c: f32, p: vec2<f32>, now: State, k: u32) -> ContinuedPoint {
    if (items[CHARGE_ITEMS * k + 4u].w < 0.5) {
        return ContinuedPoint(PastPoint(now, 0.0, now), 0.0);
    }
    // Newton on G(s) = −c t(s) − |p − x(s)| from the uniform-motion guess.
    let u0 = items[CHARGE_ITEMS * k + 3u].xyz;
    let gamma0 = u0.x / c;
    let v0 = u0.yz / gamma0;
    let r = p - now.x;
    let rv = dot(r, v0);
    let v2 = dot(v0, v0);
    var s = -(rv + sqrt(rv * rv + (c * c - v2) * dot(r, r))) / (c * c - v2) / gamma0;
    var pt = fm_at(k, now, s, c);
    var converged = false;
    for (var i = 0; i < 12; i = i + 1) {
        let d = p - pt.st.x;
        let dist = max(length(d), 1e-6);
        let g = -pt.ct - dist;
        let slope = -pt.slope_u.x + dot(d, pt.slope_u.yz) / dist;
        let next = s - g / slope;
        // Converged once the step is small, or G is within f32's rounding of its terms (16
        // ulps): the step test alone failed on that noise at scattered pixels (|s| ~ 0.5
        // puts 1e-6 |s| at the noise; the display audit, 2026-11-30), and the pixel fell
        // back to the tapered acceleration. Beyond a horizon (no root) G stays at its
        // limit, which this meets only when the terms are ~1e6 times it: an excursion far
        // past the swing (w = 0 either way).
        if (abs(next - s) <= 1e-6 * (abs(s) + 1e-3) || abs(g) <= 16.0 * 1.2e-7 * (abs(pt.ct) + dist)) {
            converged = true;
        }
        s = next;
        pt = fm_at(k, now, s, c);
        if (converged) {
            break;
        }
    }
    var w = 0.0;
    if (converged) {
        let u = clamp((pt.excursion - 0.5) / 0.5, 0.0, 1.0);
        w = 1.0 - u * u * u * (10.0 - 15.0 * u + 6.0 * u * u);
    }
    return ContinuedPoint(PastPoint(pt.st, pt.ct / c, pt.drift), w);
}

// The quasi-static interaction's field at p of charge k, now in state `now`: its past
// continued along its motion in the fields it feels now with the jerk of their change,
// blending into `accelerated` where that swings far, or `accelerated` alone where no
// motion was given or its retarded point is not found (`continued_point`).
fn continued(q: f32, c: f32, p: vec2<f32>, now: State, k: u32) -> Field {
    let cp = continued_point(c, p, now, k);
    let w = cp.w;
    var f = Field(vec2<f32>(0.0), 0.0);
    if (w > 0.0) {
        let l = lienard(q, c, p, cp.at.st, false);
        f = Field(l.e * w, l.bz * w);
    }
    if (w < 1.0) {
        let a = accelerated(q, c, p, now);
        f = Field(f.e + a.e * (1.0 - w), f.bz + a.bz * (1.0 - w));
    }
    return f;
}

// What the quasi-static interaction leaves out of charge q's field at p: its retarded
// field (its world line `l`, retarded state `s`) minus the quasi-static one (`continued`,
// from its state now). Near the charge the two agree to many digits and their f32
// difference is rounding (the display audit, 2026-11-30: a few colour steps by
// just-launched particles, where the part left out is ~1e-5 of the colour's saturation
// and either field ~20 times it). Where the past is one world line (the motion in the
// fields, or the tapered acceleration alone) and the two retarded states are close, the
// difference is formed without cancelling the two fields: the world lines' difference at
// the continued past's retarded time τ from their drifts (each small, the uniform motion
// now taken out exactly), the retarded time moved to first order, δτ = n·δx/(cκ), which
// moves the true state along its world line by its rates times δτ (the acceleration's
// share is first order too: in the radiation zone, ωR/c ~ 1, it is as large as the
// position's; left out, the far field of Jackson's ring of four was a step off), and the
// field's change from the midpoint (`lienard_change`; linear in the acceleration, the
// rest of third order in the difference, below 1e-6 of it within the bounds). Both
// retarded times' f32 noise drops out, which the field's change from one state to the
// other kept (~1e-7 of either field). Elsewhere the plain difference, which is not small.
fn left_out(q: f32, c: f32, p: vec2<f32>, l: Line, s: State, now: State, k: u32) -> Field {
    let cp = continued_point(c, p, now, k);
    var at: PastPoint;
    // The continued past's drift from the uniform motion now (x_now, v_now: `Line`).
    var drift: State;
    let d0 = drift_at(l, 0.0);
    if (cp.w >= 1.0) {
        at = cp.at;
        drift = State(d0.x + at.drift.x, at.drift.v, at.drift.a);
    } else if (cp.w <= 0.0) {
        // From the state now (`present`: its drift d0 at τ = 0).
        at = accelerated_point(c, p, now);
        drift = State(d0.x + d0.v * at.tau + at.drift.x, d0.v + at.drift.v, at.drift.a);
    } else {
        let t = lienard(q, c, p, s, false);
        let a = continued(q, c, p, now, k);
        return Field(t.e - a.e, t.bz - a.bz);
    }
    let m = at.st;
    let dr = drift_and_rate(l, at.tau);
    let dt = dr.d;
    let dx = dt.x - drift.x;
    let dv = dt.v - drift.v;
    let da = dt.a - drift.a;
    let r = p - m.x;
    let dist = max(length(r), 1e-6);
    let kappa = 1.0 - dot(r, m.v) / (dist * c);
    let dtau = dot(r, dx) / (dist * c * kappa);
    let big_dx = dx + (l.v_now + dr.rate.x) * dtau;
    let big_dv = dv + dr.rate.v * dtau;
    let big_da = da + dr.rate.a * dtau;
    if (length(big_dx) <= 3e-3 * dist && length(big_dv) <= 3e-3 * c * kappa) {
        let mid = State(m.x + 0.5 * big_dx, m.v + 0.5 * big_dv, m.a + 0.5 * big_da);
        return lienard_change(q, c, p, mid, big_dx, big_dv, big_da);
    }
    let t = lienard(q, c, p, s, false);
    let b = lienard(q, c, p, m, false);
    return Field(t.e - b.e, t.bz - b.bz);
}

// The quasi-static interaction's field of a charge fading in a screening cup, now in the
// uniform state `s` (beam::Fade::quasi_static_fields): the field of its uniform motion
// (Heaviside, Jackson §11.10; B = v × E / c²) with the charge at the retarded time of
// that motion, faded since it entered the cup at τ_end.
fn fading_quasi_static(q: f32, rate: f32, tau_end: f32, c: f32, p: vec2<f32>, s: State) -> Field {
    let d = p - s.x;
    let dv = dot(d, s.v);
    let v2 = dot(s.v, s.v);
    let tau = (dv + sqrt(dv * dv + (c * c - v2) * dot(d, d))) / (c * c - v2);
    var qe = q;
    if (-tau > tau_end) {
        qe = q * exp(-rate * (-tau - tau_end));
    }
    let dist = max(length(d), 1e-6);
    let beta = s.v / c;
    let b2 = dot(beta, beta);
    let bn = dot(beta, d / dist);
    let e = d * (qe * (1.0 - b2) / (dist * dist * dist * pow(1.0 - b2 + bn * bn, 1.5)));
    return Field(e, cross_z(s.v, e) / (c * c));
}

// Field of the moving charges at `p`; `ok` false right at one.
struct Charges {
    f: Field,
    ok: bool,
};

fn charges(p: vec2<f32>) -> Charges {
    let c = params.scales.x;
    let radiation_only = (params.counts.z & 1u) != 0u;
    let neglected_only = (params.counts.z & 2u) != 0u;
    var f = Field(vec2<f32>(0.0), 0.0);
    for (var k = 0u; k < params.grid.w; k = k + 1u) {
        let head = items[CHARGE_ITEMS * k];
        let end = items[CHARGE_ITEMS * k + 1u];
        let moment = items[CHARGE_ITEMS * k + 2u].x;
        let fade = items[CHARGE_ITEMS * k + 2u].y;
        // p relative to the world line's origin (`Line`).
        let pr = p - items[CHARGE_ITEMS * k + 2u].zw;
        let line = line_of(k);
        let q = head.z;
        let has_end = head.w > 0.5;
        if (line.n == 0u) {
            continue;
        }
        let stays = end.w > 0.5;
        // Flying on into a screening cup, its charge fading (radiation.rs `charges`).
        let fades = has_end && !stays && fade > 0.0;
        // A magnetic moment's dipole field, B_z = -m/r^3 in the plane (radiation.rs
        // `charges`): from the position now for c = inf, the retarded one otherwise.
        if (moment != 0.0 && !radiation_only) {
            // From the charge to p.
            var d = vec2<f32>(0.0);
            var there = true;
            if (c == 0.0) {
                if (has_end && end.x <= 0.0) {
                    there = stays;
                    d = p - end.yz;
                } else {
                    d = pr - present(line).x;
                }
            } else {
                if (has_end && c * (-end.x) >= length(p - end.yz)) {
                    there = stays;
                    d = p - end.yz;
                } else {
                    d = pr - retarded(line, pr, c).x;
                }
            }
            if (there) {
                let r = length(d);
                if (r <= 0.15) {
                    return Charges(f, false);
                }
                f.bz = f.bz - moment / (r * r * r);
            }
        }
        if (q == 0.0) {
            continue;
        }
        if (c == 0.0) {
            // c = ∞: the Coulomb field of the present position; once absorbed, of where
            // it stopped (its charge stays), of its fading charge flying on into a
            // screening cup (factor e^{−rate (t − t_end)}, τ_end = end.x ≤ 0), or none
            // (drained).
            if (has_end && end.x <= 0.0) {
                if (stays) {
                    let d = p - end.yz;
                    let r = length(d);
                    if (r <= 0.15) {
                        return Charges(f, false);
                    }
                    f.e = f.e + d * (q / (r * r * r));
                } else if (fades) {
                    // Screened inside the cup: not masked like a free charge.
                    let d = pr - present(line).x;
                    let r = max(length(d), 1e-6);
                    f.e = f.e + d * (q * exp(fade * end.x) / (r * r * r));
                }
                continue;
            }
            let s = present(line);
            let d = pr - s.x;
            let r = length(d);
            if (r <= 0.15) {
                return Charges(f, false);
            }
            f.e = f.e + d * (q / (r * r * r));
            continue;
        }
        // Once the light cone of its absorption has passed: at rest where it stopped
        // (its charge stays), or gone (drained). Flying on into a screening cup it keeps
        // its world line, its charge fading at the retarded time.
        let absorbed = has_end && !fades && c * (-end.x) >= length(p - end.yz);
        if (absorbed) {
            if (stays && !radiation_only) {
                let d = p - end.yz;
                let r = length(d);
                if (r <= 0.15) {
                    return Charges(f, false);
                }
                f.e = f.e + d * (q / (r * r * r));
            }
        } else {
            let s = retarded(line, pr, c);
            var qk = q;
            // Seen inside the cup (screened): not masked like a free charge.
            var in_cup = false;
            if (fades) {
                // The retarded time, relative to now: |p − x(τ)| = −c τ.
                let tau_r = -length(pr - s.x) / c;
                if (tau_r > end.x) {
                    qk = q * exp(-fade * (tau_r - end.x));
                    in_cup = true;
                }
            }
            if (length(pr - s.x) <= 0.15 && !in_cup) {
                return Charges(f, false);
            }
            if (neglected_only && !(has_end && end.x <= 0.0)) {
                // Flying: the retarded field minus the quasi-static interaction's, which
                // continues its past from its state now (`left_out`).
                let now = present(line);
                if (length(pr - now.x) <= 0.15) {
                    return Charges(f, false);
                }
                let diff = left_out(q, c, pr, line, s, now, k);
                f.e = f.e + diff.e;
                f.bz = f.bz + diff.bz;
                continue;
            }
            let l = lienard(qk, c, pr, s, radiation_only);
            f.e = f.e + l.e;
            f.bz = f.bz + l.bz;
        }
        if (neglected_only && has_end && end.x <= 0.0) {
            // The dynamics has the absorbed charge at rest at once, fading in its cup as it
            // moves on uniformly, or drained.
            if (stays) {
                let d = p - end.yz;
                let r = max(length(d), 1e-6);
                f.e = f.e - d * (q / (r * r * r));
            } else if (fades) {
                let a = fading_quasi_static(q, fade, end.x, c, pr, present(line));
                f.e = f.e - a.e;
                f.bz = f.bz - a.bz;
            }
        }
    }
    return Charges(f, true);
}

// Antennas: oscillating dipoles p(t) = p0 cos(ωt + φ), exact retarded fields
// (antenna.rs); quasi-static for c = ∞. `ok` false inside an antenna body.
fn antennas(p: vec2<f32>) -> Charges {
    return antennas_at(p, 0.0, -1);
}

// The antennas of frequency group `group` (all for −1), their phases advanced by `dph`
// (π/2: a quarter period later, for the average over a period).
fn antennas_at(p: vec2<f32>, dph: f32, group: i32) -> Charges {
    let base = CHARGE_ITEMS * params.grid.w;
    var f = Field(vec2<f32>(0.0), 0.0);
    for (var k = 0u; k < params.counts.x; k = k + 1u) {
        let a0 = items[base + 2u * k];
        let a1 = items[base + 2u * k + 1u];
        let d = p - a0.xy;
        let r = length(d);
        if (r < a1.z) {
            return Charges(f, false);
        }
        if (group >= 0 && i32(a1.w + 0.5) != group) {
            continue;
        }
        let a = antenna_field(a0, a1, d, r, dph);
        f.e = f.e + a.e;
        f.bz = f.bz + a.bz;
    }
    return Charges(f, true);
}

// The field of one antenna (its items a0, a1) at the offset d from it, r = |d| beyond its
// radius, its phase advanced by `dph`.
fn antenna_field(a0: vec4<f32>, a1: vec4<f32>, d: vec2<f32>, r: f32, dph: f32) -> Field {
    let c = params.scales.x;
    let n = d / r;
    let w = a1.x;
    var ph = a1.y + dph;
    if (c > 0.0) {
        ph = ph - w * r / c;
    }
    let p0 = a0.zw;
    let pm = p0 * cos(ph);
    let pd = p0 * (-w * sin(ph));
    let pdd = p0 * (-w * w * cos(ph));
    var e = (n * (3.0 * dot(n, pm)) - pm) / (r * r * r);
    var bz = 0.0;
    if (c > 0.0) {
        e = e + (n * (3.0 * dot(n, pd)) - pd) / (c * r * r);
        // n × (n × p̈) = n (n·p̈) − p̈
        e = e + (n * dot(n, pdd) - pdd) / (c * c * r);
        bz = (cross_z(pd, n) / (r * r) + cross_z(pdd, n) / (c * r)) / (c * c);
    }
    return Field(e, bz);
}

// Plane waves E = E0 ê cos(ω (t − k̂·x/c) + φ), B = k̂ × E / c.
fn waves(p: vec2<f32>) -> Field {
    return waves_at(p, 0.0, -1);
}

// The waves of frequency group `group` (all for −1), their phases advanced by `dph`.
fn waves_at(p: vec2<f32>, dph: f32, group: i32) -> Field {
    let base = CHARGE_ITEMS * params.grid.w + 2u * params.counts.x;
    var f = Field(vec2<f32>(0.0), 0.0);
    for (var k = 0u; k < params.counts.y; k = k + 1u) {
        let w0 = items[base + 2u * k];
        let w1 = items[base + 2u * k + 1u];
        if (group >= 0 && i32(w1.w + 0.5) != group) {
            continue;
        }
        let wf = wave_field(w0, w1, p, dph);
        f.e = f.e + wf.e;
        f.bz = f.bz + wf.bz;
    }
    return f;
}

// The field of one plane wave (its items w0, w1) at p, its phase advanced by `dph`.
fn wave_field(w0: vec4<f32>, w1: vec4<f32>, p: vec2<f32>, dph: f32) -> Field {
    let c = params.scales.x;
    var ph = w1.z + dph;
    if (c > 0.0) {
        ph = ph - w1.y * dot(w0.xy, p) / c;
    }
    let e = w0.zw * (w1.x * cos(ph));
    var bz = 0.0;
    if (c > 0.0) {
        bz = cross_z(w0.xy, e) / c;
    }
    return Field(e, bz);
}

// The signed distance of body k (radiation.rs `body_items`, physics' `Shape`) at p, in the
// plane.
fn body_distance(k: u32, p: vec2<f32>) -> f32 {
    let base = CHARGE_ITEMS * params.grid.w + 2u * params.counts.x + 2u * params.counts.y + 3u * k;
    let h = items[base];
    let a = items[base + 1u];
    let b = items[base + 2u];
    let x = vec3<f32>(p, 0.0);
    let d = x - h.yzw;
    let kind = u32(h.x + 0.5);
    if (kind == 0u) {
        return length(d) - a.x;
    }
    if (kind == 1u) {
        let axial = dot(d, a.xyz);
        let radial = length(d - a.xyz * axial);
        return length(vec2<f32>(radial - a.w, axial)) - b.x;
    }
    if (kind == 2u) {
        let ab = a.xyz - h.yzw;
        let l2 = dot(ab, ab);
        var t = 0.0;
        if (l2 > 0.0) {
            t = clamp(dot(d, ab) / l2, 0.0, 1.0);
        }
        return length(d - ab * t) - a.w;
    }
    let axis = vec3<f32>(a.x, a.y, 0.0);
    let v = vec3<f32>(-a.y, a.x, 0.0);
    let q = abs(vec3<f32>(dot(d, axis), dot(d, v), d.z)) - b.xyz;
    return length(max(q, vec3<f32>(0.0))) + min(max(q.x, max(q.y, q.z)), 0.0) - a.z;
}

// Whether p lies inside a body (nothing is drawn there).
fn inside_body(p: vec2<f32>) -> bool {
    for (var k = 0u; k < params.bodies.x; k = k + 1u) {
        if (body_distance(k, p) < 0.0) {
            return true;
        }
    }
    return false;
}

// Complete elliptic integrals K(m), E(m) by the arithmetic-geometric mean (as potential.wgsl).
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

// B_z of the total view's coils at p, exact (as potential.wgsl `magnetic_field`): circular
// loops in the plane, B_z = 2κ/(α²β) [(a² − ρ²) E + α² K]; straight segments.
fn coils_bz(p: vec2<f32>) -> f32 {
    let base = CHARGE_ITEMS * params.grid.w + 2u * params.counts.x + 2u * params.counts.y
        + 3u * params.bodies.x;
    var b = 0.0;
    for (var i = 0u; i < params.bodies.y; i = i + 1u) {
        let l = items[base + i];
        let a = l.z;
        let rho = distance(p, l.xy);
        let alpha2 = max((a - rho) * (a - rho), 1e-8);
        let beta2 = (a + rho) * (a + rho);
        let ke = elliptic_ke(4.0 * a * rho / beta2, alpha2 / beta2);
        b = b + 2.0 * l.w / (alpha2 * sqrt(beta2)) * ((a * a - rho * rho) * ke.y + alpha2 * ke.x);
    }
    let first = base + params.bodies.y;
    for (var i = 0u; i < params.bodies.z; i = i + 1u) {
        let s = items[first + 2u * i];
        let kappa = items[first + 2u * i + 1u].x;
        let ra = s.xy - p;
        let rb = s.zw - p;
        let la = length(ra);
        let lb = length(rb);
        let cz = ra.x * rb.y - ra.y * rb.x;
        let denom = max(la * lb * (la * lb + dot(ra, rb)), 1e-12);
        b = b + kappa * cz * (la + lb) / denom;
    }
    return b;
}

// E of the total view's charges (Coulomb's; a cloud's uniform sphere inside it) and B_z of
// its magnets (−m_z/r³ in the plane) at p, exact.
fn points_field(p: vec2<f32>) -> Field {
    let base = CHARGE_ITEMS * params.grid.w + 2u * params.counts.x + 2u * params.counts.y
        + 3u * params.bodies.x + params.bodies.y + 2u * params.bodies.z;
    var f = Field(vec2<f32>(0.0), 0.0);
    for (var i = 0u; i < params.points.x; i = i + 1u) {
        let c = items[base + i];
        let d = p - c.xy;
        let r = max(length(d), 1e-6);
        let rr = max(r, c.w);
        f.e = f.e + d * (c.z / (rr * rr * rr));
    }
    for (var i = 0u; i < params.points.y; i = i + 1u) {
        let m = items[base + params.points.x + i];
        let r = max(distance(p, m.xy), 1e-6);
        f.bz = f.bz - m.z / (r * r * r);
    }
    return f;
}

// atan and atan2 to f32's relative accuracy, as potential.wgsl's `atan_acc` and `atan2_acc`
// (WGSL allows atan 4096 ULP; the panels' β terms cancel between the edges, where it
// speckled the tube maps: DEC-58's history).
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

// The gradient of the potential of a uniformly charged triangle (unit density) at r
// (Wilton et al. 1984, as physics::panel's `integrals`): −Σ m f − n sign(h) β over the
// edges, with f written without cancellation for f32 as potential.wgsl's `panel_potential`
// (from (R+ + l+)(R+ − l+) = R0² = (R− + l−)(R− − l−)) and each edge's β, atan(a+) − atan(a−),
// as the one angle atan2_acc(a+ − a−, 1 + a+ a−); no term from an edge's line, where f
// diverges (on the panel's own edge: inside a body, not drawn).
fn panel_gradient(r: vec3<f32>, a: vec3<f32>, b: vec3<f32>, c: vec3<f32>) -> vec3<f32> {
    let n = normalize(cross(b - a, c - a));
    let h = dot(n, r - a);
    let abs_h = abs(h);
    let rho = r - n * h;
    var g = vec3<f32>(0.0);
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
            g = g - m * f;
            let ap = p0 * l_plus / (r0_sq + abs_h * r_plus);
            let am = p0 * l_minus / (r0_sq + abs_h * r_minus);
            beta_sum = beta_sum + atan2_acc(ap - am, 1.0 + ap * am);
        }
    }
    return g - n * (sign(h) * beta_sum);
}

// E of the total view's electrode panels and their mirror images at p (z = 0), where the
// image doubles the panel's in-plane field, −2σ ∇I: exactly within two panel sizes, by the
// three-point rule to `params.panels.x`, as a point charge at the centroid beyond (the
// rules of potential.wgsl's map; the CPU's field, `Electrodes::picture_sample`, takes the
// three-point rule beyond too). On the grid a plate's ends and corners, where the field
// has its edge singularity, were up to 2.1 colour steps off (Beam pipe's energy flow; the
// display audit, 2026-11-30).
fn panels_field(p: vec2<f32>) -> vec2<f32> {
    let base = CHARGE_ITEMS * params.grid.w + 2u * params.counts.x + 2u * params.counts.y
        + 3u * params.bodies.x + params.bodies.y + 2u * params.bodies.z + params.points.x
        + params.points.y;
    let r3 = vec3<f32>(p, 0.0);
    var e = vec2<f32>(0.0);
    for (var i = 0u; i < params.points.z; i = i + 1u) {
        let k = base + 4u * i;
        let cq = items[k];
        let d = r3 - cq.xyz;
        let dc = length(d);
        if (dc > params.panels.x) {
            e = e + d.xy * (2.0 * cq.w / (dc * dc * dc));
            continue;
        }
        let ta = items[k + 1u];
        let tb = items[k + 2u];
        let tc = items[k + 3u];
        if (dc < 2.0 * tb.w) {
            e = e - 2.0 * ta.w * panel_gradient(r3, ta.xyz, tb.xyz, tc.xyz).xy;
        } else {
            let d1 = r3 - (4.0 * ta.xyz + tb.xyz + tc.xyz) / 6.0;
            let d2 = r3 - (ta.xyz + 4.0 * tb.xyz + tc.xyz) / 6.0;
            let d3 = r3 - (ta.xyz + tb.xyz + 4.0 * tc.xyz) / 6.0;
            let l1 = length(d1);
            let l2 = length(d2);
            let l3 = length(d3);
            let s = d1.xy / (l1 * l1 * l1) + d2.xy / (l2 * l2 * l2) + d3.xy / (l3 * l3 * l3);
            e = e + s * (2.0 * ta.w * tc.w / 3.0);
        }
    }
    return e;
}

// B_z of the total view's ferrites at p (z = 0): each panel with magnetic surface charge σ
// and its mirror with −σ give B = −σ ∇(I − I_mirror), in the plane (0, 0, −2σ ∂I/∂z)
// (physics::bem::Ferrites::field); exactly within two panel sizes, by the three-point rule
// to `params.panels.x`, as a point source at the centroid beyond (potential.wgsl's
// `ferrite_field`). On the grid B_z along a ferrite's faces was up to 80 colour steps off:
// where the charge of the panels above the plane meets its mirror's, opposite, the field
// has a logarithmic singularity (Ferrite shield; the display audit, 2026-11-30).
fn ferrites_bz(p: vec2<f32>) -> f32 {
    let base = CHARGE_ITEMS * params.grid.w + 2u * params.counts.x + 2u * params.counts.y
        + 3u * params.bodies.x + params.bodies.y + 2u * params.bodies.z + params.points.x
        + params.points.y + 4u * params.points.z;
    let r3 = vec3<f32>(p, 0.0);
    var bz = 0.0;
    for (var i = 0u; i < params.points.w; i = i + 1u) {
        let k = base + 4u * i;
        let cq = items[k];
        let d = r3 - cq.xyz;
        let dc = length(d);
        // ∂/∂z (1/R) at z = 0: y_z / R³.
        if (dc > params.panels.x) {
            bz = bz - 2.0 * cq.w * cq.z / (dc * dc * dc);
            continue;
        }
        let ta = items[k + 1u];
        let tb = items[k + 2u];
        let tc = items[k + 3u];
        if (dc < 2.0 * tb.w) {
            bz = bz - 2.0 * ta.w * panel_gradient(r3, ta.xyz, tb.xyz, tc.xyz).z;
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

// E of the charges induced on the total view's conducting spheres at p (z = 0): point
// charges inside the spheres, some off the plane (physics::conductor::Conductors). On the
// grid the sphere's smooth field was a step off beside a null of |E| (Image charge; the
// display audit, 2026-11-30).
fn induced_field(p: vec2<f32>) -> vec2<f32> {
    let base = CHARGE_ITEMS * params.grid.w + 2u * params.counts.x + 2u * params.counts.y
        + 3u * params.bodies.x + params.bodies.y + 2u * params.bodies.z + params.points.x
        + params.points.y + 4u * params.points.z + 4u * params.points.w;
    var e = vec2<f32>(0.0);
    for (var i = 0u; i < params.induced.x; i = i + 1u) {
        let c = items[base + i];
        let d = vec3<f32>(p - c.xy, -c.w);
        let r = length(d);
        e = e + d.xy * (c.z / (r * r * r));
    }
    return e;
}

// Catmull-Rom weights of the four texels about a point at fraction t between the middle two.
fn catmull_rom(t: f32) -> vec4<f32> {
    let t2 = t * t;
    let t3 = t2 * t;
    return 0.5 * vec4<f32>(
        -t3 + 2.0 * t2 - t,
        3.0 * t3 - 5.0 * t2 + 2.0,
        -3.0 * t3 + 4.0 * t2 + t,
        t3 - t2,
    );
}

// Static field, bicubic (Catmull-Rom) between grid points (bilinear left 3 colour steps
// in Real einzel lens's gap, the display audit 2026-11-30), with the coils, the charges,
// the magnets, the electrodes, the ferrites and the spheres' induced charges exact.
fn static_field(p: vec2<f32>) -> Charges {
    let w = i32(params.grid.x);
    let h = i32(params.grid.y);
    let u = (p.x - params.area.x) / params.area.z * f32(w) - 0.5;
    let v = (p.y - params.area.y) / params.area.w * f32(h) - 0.5;
    let fi = clamp(floor(u), 0.0, f32(w - 1));
    let fj = clamp(floor(v), 0.0, f32(h - 1));
    let wu = catmull_rom(clamp(u - fi, 0.0, 1.0));
    let wv = catmull_rom(clamp(v - fj, 0.0, 1.0));
    let i0 = i32(fi);
    let j0 = i32(fj);
    var s = vec4<f32>(0.0);
    for (var b = 0; b < 4; b = b + 1) {
        let j = clamp(j0 + b - 1, 0, h - 1);
        var row = vec4<f32>(0.0);
        for (var a = 0; a < 4; a = a + 1) {
            let i = clamp(i0 + a - 1, 0, w - 1);
            row = row + statics[u32(j * w + i)] * wu[a];
        }
        s = s + row * wv[b];
    }
    let pf = points_field(p);
    let bz = s.z + coils_bz(p) + pf.bz + ferrites_bz(p);
    return Charges(Field(s.xy + pf.e + panels_field(p) + induced_field(p), bz), true);
}

// The length of v without leaving f32's range in its squares: one view holds a particle's
// fields (~1e-8 in the game's units) and an antenna's (~1e3), and the products and squares
// of both span more than f32's normal range (1.2e-38 to 3.4e38); the GPU flushes what falls
// below it to 0 (the display audit, 2026-11-30: the particle view's flow ended at the
// launch's light front) and overflows above (an antenna's own flow, saturated everywhere).
fn safe_length(v: vec2<f32>) -> f32 {
    let m = max(abs(v.x), abs(v.y));
    if (m == 0.0) {
        return 0.0;
    }
    return m * length(v / m);
}

// E × (b ẑ) in the plane: the energy flow without its constant c²/4π, its factors in the
// units `params.flow.yz` (the view's E and B scales), so that a particle's own products
// stay far from f32's underflow over the 14 decades the colour's range reaches.
fn flow_of(e: vec2<f32>, b: f32) -> vec2<f32> {
    let eu = e / params.flow.y;
    let bu = b / params.flow.z;
    return vec2<f32>(eu.y * bu, -eu.x * bu);
}

// The energy flow of the antennas and waves averaged over a period (without c²/4π): per
// frequency group ½ (S + S⊥), S⊥ a quarter period later (exact for one frequency; the cross
// terms of different frequencies average out); static antennas (group 255) as they are.
// An antenna's own part in closed form: in its near field its E (∝ p) and B (∝ ṗ) are in
// quadrature, and ½ (S + S⊥) of them cancelled to the radiated remainder, ~(kr)³ of each
// term (at kr ≈ 0.02 a 1 % noise in f32, growing towards the dipole's axis, where the
// average vanishes as sin²θ: Jackson's resonance's energy flow a pixel ~2 colour steps
// bright on the axis, the display audit of 2026-11-30). Its average is exactly the
// radiated ½ ω⁴ [n (n·p₀) − p₀] (p₀ × n)_z / (c⁵ r²) (the near and induction terms average
// out analytically). The products of different sources are summed pair by pair through
// running sums, E_s × B_before + E_before × B_s, never through a total's own products.
fn averaged_oscillators(p: vec2<f32>) -> vec2<f32> {
    let n_groups = (params.counts.w >> 8u) & 255u;
    let c = params.scales.x;
    let base_a = CHARGE_ITEMS * params.grid.w;
    let base_w = base_a + 2u * params.counts.x;
    var s = vec2<f32>(0.0);
    for (var g = 0u; g < n_groups; g = g + 1u) {
        for (var h = 0; h < 2; h = h + 1) {
            let dph = f32(h) * 1.5707963;
            var e_before = vec2<f32>(0.0);
            var b_before = 0.0;
            for (var k = 0u; k < params.counts.x; k = k + 1u) {
                let a0 = items[base_a + 2u * k];
                let a1 = items[base_a + 2u * k + 1u];
                if (i32(a1.w + 0.5) != i32(g)) {
                    continue;
                }
                let d = p - a0.xy;
                let r = length(d);
                let f = antenna_field(a0, a1, d, r, dph);
                s = s + 0.5 * (flow_of(f.e, b_before) + flow_of(e_before, f.bz));
                e_before = e_before + f.e;
                b_before = b_before + f.bz;
                if (h == 0 && c > 0.0) {
                    // Its own average: ½ E_rad × B_rad at their amplitudes, in phase.
                    let n = d / r;
                    let p0 = a0.zw;
                    let k2 = a1.x * a1.x / (c * c * r);
                    let e_rad = (n * dot(n, p0) - p0) * k2;
                    let b_rad = cross_z(p0, n) * (k2 / c);
                    s = s + 0.5 * flow_of(e_rad, b_rad);
                }
            }
            for (var k = 0u; k < params.counts.y; k = k + 1u) {
                let w0 = items[base_w + 2u * k];
                let w1 = items[base_w + 2u * k + 1u];
                if (i32(w1.w + 0.5) != i32(g)) {
                    continue;
                }
                let f = wave_field(w0, w1, p, dph);
                s = s + 0.5
                    * (flow_of(f.e, b_before) + flow_of(e_before, f.bz) + flow_of(f.e, f.bz));
                e_before = e_before + f.e;
                b_before = b_before + f.bz;
            }
        }
    }
    return s;
}

fn srgb_to_linear(c: vec3<f32>) -> vec3<f32> {
    return pow(c, vec3<f32>(2.2));
}

// Signed compression into [−1, 1] on an asinh scale (radiation.rs `compress`).
fn compress(v: f32, sat: f32, range: f32) -> f32 {
    if (sat <= 0.0) {
        // The quantity vanishes everywhere: nothing to colour.
        return 0.0;
    }
    if ((params.counts.z & 8u) != 0u) {
        // Linear, with a gain.
        return clamp(v * range / sat, -1.0, 1.0);
    }
    let r = sat / range;
    return clamp(asinh(v / r) / asinh(sat / r), -1.0, 1.0);
}

@fragment
fn fragment(in: VertexOutput) -> @location(0) vec4<f32> {
    // The display audit's passes (audit.rs): the quad opaque in a probe colour (the
    // pixels nothing covers), or nothing drawn (what lies under the view).
    if ((params.counts.z & 64u) != 0u) {
        return vec4<f32>(1.0, 0.0, 1.0, 1.0);
    }
    if ((params.counts.z & 128u) != 0u) {
        return vec4<f32>(0.0);
    }
    let p = in.world_position.xy;
    // Nothing is drawn inside a body.
    if (inside_body(p)) {
        return vec4<f32>(0.0);
    }
    var f = Field(vec2<f32>(0.0), 0.0);
    var ok = true;
    var st = Field(vec2<f32>(0.0), 0.0);
    if (params.grid.z == 1u) {
        let s = static_field(p);
        st = s.f;
        f = s.f;
    }
    let a = antennas(p);
    f.e = f.e + a.f.e;
    f.bz = f.bz + a.f.bz;
    ok = ok && a.ok;
    let wv = waves(p);
    f.e = f.e + wv.e;
    f.bz = f.bz + wv.bz;
    // What the view shows besides the moving charges.
    let rest = f;
    let ch = charges(p);
    f.e = f.e + ch.f.e;
    f.bz = f.bz + ch.f.bz;
    ok = ok && ch.ok;
    if (!ok) {
        return vec4<f32>(0.0);
    }
    if ((params.counts.z & 32u) != 0u) {
        // The particle-field view: the charges' field alone (the rest enters only the
        // energy flow's exchange and external parts below).
        f = ch.f;
    }
    let range = params.scales.w;
    var col: vec3<f32>;
    var s: f32;
    if ((params.counts.z & 16u) != 0u) {
        // The energy flow of the part chosen (radiation.rs `flows_at`), without c²/4π:
        // the charges' own terms, the exchange terms, the rest's own terms, or all.
        let part = params.counts.w & 3u;
        var s_rest = flow_of(rest.e, rest.bz);
        var s_x = flow_of(rest.e, ch.f.bz) + flow_of(ch.f.e, rest.bz);
        if ((params.counts.w & 4u) != 0u) {
            // Averaged over a period, the charges held still: the rest's static part plus
            // each frequency's average; the charges exchange with the static part only.
            var still = st;
            for (var k = 0u; k < params.counts.x; k = k + 1u) {
                if (items[CHARGE_ITEMS * params.grid.w + 2u * k + 1u].w > 254.5) {
                    let sa = antennas_at(p, 0.0, 255).f;
                    still.e = still.e + sa.e;
                    still.bz = still.bz + sa.bz;
                    break;
                }
            }
            s_rest = flow_of(still.e, still.bz) + averaged_oscillators(p);
            s_x = flow_of(still.e, ch.f.bz) + flow_of(ch.f.e, still.bz);
        }
        let s_own = flow_of(ch.f.e, ch.f.bz);
        var flow = s_own + s_x + s_rest;
        if (part == 1u) {
            flow = s_own;
        } else if (part == 2u) {
            flow = s_x;
        } else if (part == 3u) {
            flow = s_rest;
        }
        s = compress(safe_length(flow), params.flow.x, range);
        col = vec3<f32>(0.55, 1.0, 0.62);
    } else if ((params.counts.z & 4u) != 0u) {
        // In the units of E (`flow_of`): the range reaches 14 decades below a scale that
        // can be ~1e-7, where the square of |E| would leave f32's normal range.
        s = compress(safe_length(f.e / params.flow.y), params.scales.z / params.flow.y, range);
        col = vec3<f32>(1.0, 0.92, 0.55);
    } else {
        s = compress(f.bz, params.scales.y, range);
        if (s >= 0.0) {
            col = vec3<f32>(1.0, 0.59, 0.16);
        } else {
            col = vec3<f32>(0.16, 0.75, 1.0);
        }
    }
    let alpha = pow(abs(s), 0.8) * 0.9;
    return vec4<f32>(srgb_to_linear(col), alpha);
}
