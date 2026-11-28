//! What a level's numbers mean (the owner, 2026-10-20): for each measurable quantity the
//! real-world order of magnitude where its phenomena occur, and the dimensionless ratios that
//! decide its physics, computed for the setup shown: the particle levels (with the radiation
//! reaction's strength where it is modelled, a beam's own charge), the vacuum tubes and the
//! metals (with the real material each resembles).

use level::{Element, ElementKind, Level};

/// One line of a level's scales: the quantity, its value here, the real world's, and the
/// explanation shown on hover.
pub struct Scale {
    pub quantity: &'static str,
    pub here: String,
    pub real: &'static str,
    pub detail: &'static str,
}

/// A level's scales: the few numbers worth a glance (the section's header) and the lines.
pub struct Scales {
    pub headline: String,
    pub lines: Vec<Scale>,
}

/// The scales of the level shown with the player's `placement` (and a tube run's mean
/// electrode potentials so far, where there is one: the fields across its metals); None for
/// the families not covered yet.
pub fn of(level: &Level, placement: &[Element], potentials: Option<&[f64]>) -> Option<Scales> {
    match &level.tube {
        Some(spec) if !spec.metals.is_empty() => metals(level, spec, placement, potentials),
        Some(spec) => tubes(level, spec, placement),
        None => particles(level, placement),
    }
}

/// The electron's mass (kg), the vacuum's permittivity (F/m), kT at 300 K (J), ħ (J s): for the
/// materials' ratios (`resemblance`).
const ME_KG: f64 = 9.109e-31;
const EPS0: f64 = 8.854e-12;
const KT_300: f64 = 4.14e-21;
const HBAR: f64 = 1.0546e-34;

/// A real conductor at 300 K (Drude): its carriers' density (per m³), effective mass (of the
/// electron's), mobility (m²/Vs), the background's permittivity and whether its carriers are
/// degenerate (a metal's Fermi gas) or not (a doped semiconductor's).
struct Material {
    name: &'static str,
    short: &'static str,
    /// 1 everyday, 2 common, 3 specialised.
    tier: u8,
    n: f64,
    mass: f64,
    mobility: f64,
    eps: f64,
    degenerate: bool,
}

/// The conductors a metal is compared with (`resemblance`): textbook values, a few digits.
const MATERIALS: [Material; 14] = [
    Material {
        name: "copper",
        short: "copper",
        tier: 1,
        n: 8.47e28,
        mass: 1.0,
        mobility: 4.3e-3,
        eps: 1.0,
        degenerate: true,
    },
    Material {
        name: "aluminium",
        short: "aluminium",
        tier: 1,
        n: 1.81e29,
        mass: 1.0,
        mobility: 1.2e-3,
        eps: 1.0,
        degenerate: true,
    },
    Material {
        name: "iron",
        short: "iron",
        tier: 1,
        n: 1.7e29,
        mass: 1.0,
        mobility: 3.7e-4,
        eps: 1.0,
        degenerate: true,
    },
    Material {
        name: "stainless steel",
        short: "steel",
        tier: 1,
        n: 1.7e29,
        mass: 1.0,
        mobility: 5.1e-5,
        eps: 1.0,
        degenerate: true,
    },
    Material {
        name: "n-type silicon, 10¹⁶ per cm³",
        short: "silicon",
        tier: 1,
        n: 1e22,
        mass: 0.26,
        mobility: 0.135,
        eps: 11.7,
        degenerate: false,
    },
    Material {
        name: "n-type silicon, 10¹⁷ per cm³",
        short: "silicon",
        tier: 1,
        n: 1e23,
        mass: 0.26,
        mobility: 0.08,
        eps: 11.7,
        degenerate: false,
    },
    Material {
        name: "n-type silicon, 10¹⁸ per cm³",
        short: "silicon",
        tier: 1,
        n: 1e24,
        mass: 0.26,
        mobility: 0.03,
        eps: 11.7,
        degenerate: false,
    },
    Material {
        name: "silver",
        short: "silver",
        tier: 2,
        n: 5.86e28,
        mass: 1.0,
        mobility: 6.7e-3,
        eps: 1.0,
        degenerate: true,
    },
    Material {
        name: "gold",
        short: "gold",
        tier: 2,
        n: 5.9e28,
        mass: 1.0,
        mobility: 4.8e-3,
        eps: 1.0,
        degenerate: true,
    },
    Material {
        name: "nichrome",
        short: "nichrome",
        tier: 2,
        n: 1e29,
        mass: 1.0,
        mobility: 5.7e-5,
        eps: 1.0,
        degenerate: true,
    },
    Material {
        name: "n-type germanium, 10¹⁶ per cm³",
        short: "germanium",
        tier: 2,
        n: 1e22,
        mass: 0.12,
        mobility: 0.39,
        eps: 16.0,
        degenerate: false,
    },
    Material {
        name: "n-type GaAs, 10¹⁷ per cm³",
        short: "GaAs",
        tier: 2,
        n: 1e23,
        mass: 0.067,
        mobility: 0.6,
        eps: 12.9,
        degenerate: false,
    },
    Material {
        name: "n-type InAs, 10¹⁷ per cm³",
        short: "InAs",
        tier: 3,
        n: 1e23,
        mass: 0.023,
        mobility: 3.0,
        eps: 15.0,
        degenerate: false,
    },
    Material {
        name: "InSb (intrinsic)",
        short: "InSb",
        tier: 3,
        n: 2e22,
        mass: 0.014,
        mobility: 7.7,
        eps: 16.8,
        degenerate: false,
    },
];

/// A material's ω_p τ, screening length per mean free path, collision time (s) and mean free
/// path (m) (Material::ratios).
type Ratios = (f64, f64, f64, f64);

impl Material {
    /// Its plasma oscillations per collision, its screening length (Debye's, or a Fermi gas's
    /// Thomas-Fermi length) per mean free path, its collision time (s) and mean free path (m).
    fn ratios(&self) -> Ratios {
        let m = self.mass * ME_KG;
        let tau = self.mobility * m / E_SI;
        let wp = (self.n * E_SI * E_SI / (EPS0 * self.eps * m)).sqrt();
        let (screen, speed) = if self.degenerate {
            let fermi = HBAR
                * HBAR
                * libm::pow(
                    3.0 * std::f64::consts::PI * std::f64::consts::PI * self.n,
                    2.0 / 3.0,
                )
                / (2.0 * m);
            (
                (2.0 * EPS0 * self.eps * fermi / (3.0 * self.n * E_SI * E_SI)).sqrt(),
                (2.0 * fermi / m).sqrt(),
            )
        } else {
            (
                (EPS0 * self.eps * KT_300 / (self.n * E_SI * E_SI)).sqrt(),
                (KT_300 / m).sqrt() * 1.253_314_137_315_500_3,
            )
        };
        (wp * tau, screen / (speed * tau), tau, speed * tau)
    }
}

/// The real material a level's metal resembles (`resemblance`): its name, its ratios, how far
/// the metal's are from them (a factor), and its collision time (s), mean free path (m) and
/// mobility (m²/Vs).
pub struct Resemblance {
    pub name: &'static str,
    pub short: &'static str,
    pub wp_tau: f64,
    pub screen: f64,
    pub factor: f64,
    pub tau: f64,
    pub ell: f64,
    pub mobility: f64,
}

/// The real material a level's metal resembles (the owner, 2026-10-20): its own ratios, ω_p τ
/// and the screening length per mean free path (the same in any units), within ×3 (close) or
/// ×10 (roughly) of the material's (the geometric mean of the two factors), with the level's
/// strongest field reachable in the material (ω_c τ = μB at most 30 T). The most common
/// material first (`Material::tier`), close before rough, then the closest.
pub fn resemblance(level: &Level, m: &level::tube::MetalSpec) -> Option<Resemblance> {
    let qm = m.charge_per_mass.abs();
    let tau = m.mean_free_path / (m.thermal_speed * 1.253_314_137_315_500_3);
    let wp_tau = (4.0 * std::f64::consts::PI * m.density * qm).sqrt() * tau;
    let debye = (m.thermal_speed * m.thermal_speed / qm / (4.0 * std::f64::consts::PI * m.density))
        .sqrt()
        / m.mean_free_path;
    let field = level.tube.as_ref().map_or(0.0, |t| t.b_z.abs());
    // A frequency-only solenoid swings at its sine's own amplitude.
    let own = level
        .tube
        .as_ref()
        .filter(|_| level.frequency_only(level::SupplyTarget::Solenoid))
        .and_then(|t| match t.solenoid_drive {
            Some(level::Source::Sine { amplitude, .. }) => Some(amplitude.abs()),
            _ => None,
        })
        .unwrap_or(0.0);
    let strongest = level
        .limits
        .solenoid_fields
        .iter()
        .fold(field.max(own), |a, v| a.max(v.abs()));
    let wct = qm * strongest * tau;
    let candidates: Vec<(&Material, f64, Ratios)> = MATERIALS
        .iter()
        .filter_map(|mat| {
            let r = mat.ratios();
            let factor =
                libm::exp(0.5 * (libm::log(wp_tau / r.0).abs() + libm::log(debye / r.1).abs()));
            (wct / mat.mobility <= 30.0).then_some((mat, factor, r))
        })
        .collect();
    for tier in 1..=3 {
        for limit in [3.0, 10.0] {
            if let Some((mat, factor, r)) = candidates
                .iter()
                .filter(|(mat, f, _)| mat.tier == tier && *f <= limit)
                .min_by(|a, b| a.1.total_cmp(&b.1))
            {
                return Some(Resemblance {
                    name: mat.name,
                    short: mat.short,
                    wp_tau: r.0,
                    screen: r.1,
                    factor: *factor,
                    tau: r.2,
                    ell: r.3,
                    mobility: mat.mobility,
                });
            }
        }
    }
    None
}

/// Elementary charge (C), electron rest energy (J), Coulomb constant (N m²/C²), light's speed
/// (m/s): for the real-world readings only (a few digits).
const E_SI: f64 = 1.602e-19;
const ME_C2_J: f64 = 8.187e-14;
const K_SI: f64 = 8.988e9;
const C_SI: f64 = 2.998e8;

/// The particle levels (PHYSICS.md §1: internal units, k = 1): the projectile read as an
/// electron and a cell as 1 mm. What decides a flight is dimensionless: its speed against
/// light's, the strongest charge's Coulomb energy at one cell against its kinetic energy, the
/// cell against its gyroradius in the strongest magnet's field there.
#[allow(clippy::similar_names)]
fn particles(level: &Level, placement: &[Element]) -> Option<Scales> {
    let shot = level.shots.first()?;
    let (q, mass, ke) = (
        shot.particle.charge.abs(),
        shot.particle.mass,
        shot.launch.kinetic_energy,
    );
    if !(q > 0.0 && mass > 0.0 && ke > 0.0) {
        return None;
    }
    let c = level.c();
    let gamma = if c.is_finite() {
        1.0 + ke / (mass * c * c)
    } else {
        1.0
    };
    let speed = if c.is_finite() {
        c * (1.0 - 1.0 / (gamma * gamma)).sqrt()
    } else {
        (2.0 * ke / mass).sqrt()
    };
    let momentum = gamma * mass * speed;
    let strongest = |kind: ElementKind, listed: &[f64]| {
        level
            .elements
            .iter()
            .chain(placement)
            .filter(|e| e.kind == kind)
            .map(|e| e.value.abs())
            .chain(listed.iter().map(|v| v.abs()))
            .fold(0.0, f64::max)
    };
    let charge = strongest(ElementKind::Charge, &level.limits.magnitudes);
    let magnet = strongest(ElementKind::Magnet, &level.limits.magnet_strengths);
    let coulomb = q * charge / ke;
    let bending = q * magnet / momentum;
    // The real reading: an electron at the level's v/c (Newtonian levels: at 10 keV), a cell
    // 1 mm.
    let kev = if c.is_finite() {
        (gamma - 1.0) * 511.0
    } else {
        10.0
    };
    let e_j = kev * 1.602e-16;
    let p_si = (e_j * e_j + 2.0 * e_j * ME_C2_J).sqrt() / C_SI;
    let v_si = p_si * C_SI * C_SI / (e_j + ME_C2_J);
    let num = crate::ui::fmt_num;
    let headline = format!(
        "{}{} · a cell ≈ 1 mm",
        if c.is_finite() {
            format!("v/c = {}", num(speed / c))
        } else {
            "Newtonian".into()
        },
        if charge > 0.0 {
            format!(" · Coulomb {}", num(coulomb))
        } else {
            String::new()
        }
    );
    let mut lines = vec![Scale {
        quantity: "the speed against light's, v/c",
        here: if c.is_finite() {
            format!(
                "{} (c = {} here); as an electron ≈ {} keV",
                num(speed / c),
                num(c),
                num(kev)
            )
        } else {
            "Newtonian (c = ∞): read as an electron at 10 keV".into()
        },
        real: "a TV tube's electrons 25 keV (v/c 0.3); an electron microscope's 100-300 keV \
                   (0.55-0.78); thermal electrons 0.03 eV",
        detail: "How fast the projectile goes against light. Below about 0.1 Newton's \
                     mechanics holds; near 1 its mass grows (γ), magnetic forces become as \
                     strong as electric ones and fields spread at a finite speed (retarded). \
                     The game's c is a level's choice: what matters is v/c.",
    }];
    if charge > 0.0 {
        lines.push(Scale {
            quantity: "the Coulomb push: k|qQ|/(L E_kin) at one cell",
            here: format!(
                "{} (the strongest charge, |Q| = {})",
                num(coulomb),
                num(charge)
            ),
            real: "about 1: a charge of a few nC 1 mm from a 10 keV electron (a charged bead, a \
                   deflector plate's charge)",
            detail: "The strongest charge's potential energy one cell away against the \
                     projectile's kinetic energy. Well below 1 the path barely bends; about 1 it \
                     turns hard; well above, the projectile cannot climb near a like charge (it \
                     turns back) and swings round an opposite one. Only this ratio matters: all \
                     charges and the energy scaled together give the same flight.",
        });
    }
    if magnet > 0.0 {
        let tesla = bending * p_si / (E_SI * 1e-3);
        lines.push(Scale {
            quantity: "the magnetic bending: a cell against the gyroradius",
            here: format!(
                "{} (the strongest magnet one cell away); ≈ {} T",
                num(bending),
                num(tesla)
            ),
            real: "a fridge magnet 5 mT; an MRI 1.5-3 T; a TV tube's deflection coils ~10 mT",
            detail: "How tightly the strongest magnet's field one cell away would curl the \
                     projectile: the cell over its gyroradius p/(qB). Well below 1 the path \
                     barely curves there; above 1 it circles. Read for that electron at 1 mm.",
        });
    }
    // A beam's own charge (PHYSICS.md §3.3): the energy the bunch's charge gives a particle at
    // its edge as it blows apart, k q² N/R (R the bunch's half-size), against the kinetic,
    // as the angle it turns the particle's path by (its square root).
    if let Some(b) = shot.beam.filter(|_| level.physics.beam_interaction) {
        let half = 0.5 * b.width.max(b.length).max(1e-9);
        let angle = (q * q * f64::from(b.count) / (half * ke)).sqrt();
        lines.push(Scale {
            quantity: "the beam's own charge: the angle it spreads the bunch by",
            here: format!(
                "{} rad, {}° ({} particles in a bunch about {} across)",
                num(angle),
                num(angle.to_degrees()),
                b.count,
                num(2.0 * half)
            ),
            real: "well below a milliradian in a TV tube's or a microscope's beam; tens of \
                   milliradians in a high-current gun or a dense ion bunch, which focusing \
                   must hold",
            detail: "How hard the beam's own charge pushes its particles apart: √(k q²N/(R \
                     E_kin)), the energy a particle at the bunch's edge gains as the bunch blows \
                     up against its kinetic energy, as the angle its path turns by. Over a long \
                     flight even a few degrees move the landing points by cells (measured on \
                     the beam levels: switching the interaction off moves them by 0.3-1.1 cells \
                     on average).",
        });
    }
    // The radiation reaction (PHYSICS.md §3.1): τ₀ = 2q²/3mc³ against the time to cross a
    // cell, here and for a real electron at the same speed (τ₀ = 6.26e-24 s, a cell 1 mm).
    if level.physics.radiation_reaction && c.is_finite() {
        let tau0 = 2.0 * q * q / (3.0 * mass * c * c * c);
        let ratio = tau0 * speed;
        let real = 6.26e-24 * v_si / 1e-3;
        lines.push(Scale {
            quantity: "the radiation reaction: τ₀ = 2q²/3mc³ against a cell's crossing",
            here: format!(
                "{} (a real electron at this speed: {}; the game's charges radiate {} times \
                 harder)",
                num(ratio),
                num(real),
                num(ratio / real)
            ),
            real: "an electron's τ₀ = 6.3e-24 s, the time light takes to cross two thirds of its \
                   classical radius: against a nanosecond's flight, a few parts in 10¹²",
            detail: "How strongly the projectile's own radiation brakes it: τ₀ against the time it \
                     takes to cross a cell. Real charges radiate very weakly on such scales (the \
                     reaction shows over many turns, as in a synchrotron, or over an atom's \
                     size); the game raises the charge against the mass so that it shows within \
                     one flight, and keeps the ratio small enough for the Landau–Lifshitz form \
                     of the reaction to hold (PHYSICS.md §3.1).",
        });
    }
    lines.push(Scale {
        quantity: "units: this level as a real one",
        here: format!(
            "a cell 1 mm; the electron crosses it in {} ns; a charge of 1 here ≈ {} nC",
            num(1e-3 / v_si * 1e9),
            num(1e-3 * e_j / ke / (K_SI * E_SI) * q * 1e9)
        ),
        real: "an electron beam steered by charged beads and magnets a few mm apart: a cathode-ray \
               tube, an electron lens",
        detail: "One consistent reading of the game's units: the projectile an electron at the \
                 level's v/c, a cell 1 mm. Every other unit follows (k = 1 inside the game); the \
                 flight itself depends only on the ratios above.",
    });
    Some(Scales { headline, lines })
}

/// The vacuum tubes (tube levels without metals, PHYSICS.md §2.11): electrons (q/m = −1) read
/// with a cell of 1 mm and a potential unit of 10 V, so a speed unit of `√((e/m) 10 V)` =
/// 1.33e6 m/s, a time unit of 0.75 ns and a field unit of 7.5 mT.
fn tubes(level: &Level, spec: &level::tube::TubeSpec, placement: &[Element]) -> Option<Scales> {
    const SPEED_SI: f64 = 1.326e6;
    const TIME_NS: f64 = 0.754;
    const FIELD_MT: f64 = 7.54;
    let qm = spec.charge_per_mass.abs();
    // The largest potential: the player's supplies and the level's held electrodes.
    let potential = placement
        .iter()
        .filter(|e| e.kind == ElementKind::Supply && !is_terminal(spec, e.node))
        .map(|e| e.value.abs())
        .chain(level.electrodes.iter().map(|e| match e.bias {
            level::ConductorBias::Potential(v) => v.abs(),
            _ => 0.0,
        }))
        .fold(0.0, f64::max);
    let b = spec
        .solenoid
        .and_then(|n| {
            placement
                .iter()
                .find(|e| e.kind == ElementKind::Supply && e.node == n)
        })
        .map_or(spec.b_z, |e| e.value)
        .abs();
    let speed = (2.0 * qm * potential).sqrt();
    let omega = spec
        .circuits
        .iter()
        .map(|c| c.source)
        .chain(spec.solenoid_drive)
        .filter_map(|src| match src {
            level::Source::Sine { omega, .. } => Some(omega),
            _ => None,
        })
        .fold(0.0, f64::max);
    let num = crate::ui::fmt_num;
    let mut headline = format!("{} V ≈ {} V real", num(potential), num(10.0 * potential));
    let mut lines = vec![Scale {
        quantity: "the electrons' speed from the largest potential",
        here: format!(
            "v = √(2|q/m|V) = {} ≈ {} m/s",
            num(speed),
            num(speed * SPEED_SI)
        ),
        real: "a radio tube's 100-300 V: 6-10e6 m/s; a TV tube's 25 kV: 9e7 m/s (0.3 c)",
        detail: "How fast an electron gets falling through the largest potential in the tube. \
                 The game's tubes are Newtonian: fine below about a tenth of light's speed \
                 (a few kV).",
    }];
    if b > 0.0 && speed > 0.0 {
        let radius = speed / (qm * b);
        headline = format!("{headline} · gyration {} cells", num(radius));
        lines.push(Scale {
            quantity: "the gyration in the field: r = v/(|q/m| B)",
            here: format!(
                "{} cells (B = {} ≈ {} mT)",
                num(radius),
                num(b),
                num(b * FIELD_MT)
            ),
            real: "a magnetron 0.1-0.3 T; a cyclotron 1-2 T; the Earth 0.05 mT",
            detail: "How tightly the field curls an electron moving at that speed. Much larger \
                     than the tube: the beam bends gently; about the gap: electrons turn back \
                     before the anode (a magnetron's cutoff); much smaller: they circle near \
                     the cathode.",
        });
    }
    if omega > 0.0 {
        let ghz = omega / (std::f64::consts::TAU * TIME_NS);
        headline = format!("{headline} · {} GHz", num(ghz));
        lines.push(Scale {
            quantity: "the radio frequency",
            here: format!("ω = {} ≈ {} GHz", num(omega), num(ghz)),
            real: "a microwave oven's magnetron 2.45 GHz; a radar klystron 1-10 GHz; FM radio \
                   0.1 GHz",
            detail: "The fastest source's frequency, read with the time unit 0.75 ns. Against \
                     the electrons' transit time across the tube it decides whether they see a \
                     steady field or a changing one (bunching, a klystron's and a magnetron's \
                     principle).",
        });
    }
    lines.push(Scale {
        quantity: "units: this tube as a real one",
        here: format!(
            "a cell 1 mm; a potential unit 10 V; time {TIME_NS} ns; B {FIELD_MT} mT; speed \
             1.33e6 m/s"
        ),
        real: "a vacuum tube or a magnetron on a millimetre scale",
        detail: "One consistent reading of the game's units: the electrons' charge-to-mass ratio \
                 as a real electron's, a cell 1 mm and a potential unit 10 V; the other units \
                 follow. Only the ratios above decide what happens.",
    });
    Some(Scales { headline, lines })
}

/// The carriers' own field's scales (a level with a speed of light `c`, its drive at `omega`):
/// the first ring's `ωL/R`, its own induction against its resistance (`L = μ₀A`, a one-turn
/// solenoid along z, A inside the wall's middle line; `R = P/(σw)` along that line, σ the DC
/// Drude conductivity, PHYSICS.md §2.11); the skin depth against the thinnest wall; the board
/// against `c/ω` (the Darwin limit's condition).
fn self_field_lines(level: &Level, spec: &level::tube::TubeSpec, c: f64, omega: f64) -> Vec<Scale> {
    let num = crate::ui::fmt_num;
    let mu0 = 4.0 * std::f64::consts::PI / (c * c);
    // The DC conductivity, ρ |q/m| (3/8) √(π/2) ℓ/s.
    let sigma = |m: &level::tube::MetalSpec| {
        m.density * m.charge_per_mass.abs() * 0.375 * 1.253_314_137_315_500_3 * m.mean_free_path
            / m.thermal_speed
    };
    let mut lines = Vec::new();
    let ring = spec
        .metals
        .iter()
        .find_map(|m| level.metal_hole(m).map(|h| (m, h)));
    if let Some((m, (a, b))) = ring {
        let (lo, hi) = level.metal_rect(m);
        let (sx, sy) = (
            0.5 * ((hi.x - lo.x) + (b.x - a.x)),
            0.5 * ((hi.y - lo.y) + (b.y - a.y)),
        );
        let wall = level.metal_width(m);
        let l = mu0 * sx * sy;
        let r = 2.0 * (sx + sy) / (sigma(m) * wall);
        let tau = l / r;
        lines.push(Scale {
            quantity: "ωL/R, the ring's own induction against its resistance",
            here: format!(
                "{} (L/R = {}: the bend at ω ≈ {}; ω = {})",
                num(omega * tau),
                num(tau),
                num(1.0 / tau),
                num(omega)
            ),
            real: "a copper ring 2 cm across of 1 mm wire: L/R ≈ 30 µs, the bend near 6 kHz; a \
                   superconducting ring: L/R without end",
            detail: "How strongly the ring's own current opposes the change of the field \
                     through it (Lenz's law): its self-inductance L = μ₀A (a one-turn solenoid \
                     along z, A inside the wall's middle line) against its resistance \
                     R = P/(σw) (P that line's length, w the wall, σ the DC conductivity). \
                     Below 1 the induced field drives the current through R alone and the heat \
                     grows as ω²; above 1 the current is held by L, its own field cancels the \
                     drive's in the hole, and the heat levels off.",
        });
    }
    if let Some(m) = spec.metals.first() {
        let wall = level.metal_width(m);
        let delta = if omega > 0.0 {
            (2.0 / (omega * mu0 * sigma(m))).sqrt()
        } else {
            f64::INFINITY
        };
        lines.push(Scale {
            quantity: "the skin depth against the metal's width",
            here: format!(
                "δ = {} against {}",
                if delta.is_finite() {
                    num(delta)
                } else {
                    "∞".into()
                },
                num(wall)
            ),
            real: "copper: 9 mm at 50 Hz, 65 µm at 1 MHz",
            detail: "How deep a swinging field reaches into the metal, δ = √(2/(ωμ₀σ)), σ the \
                     DC conductivity. Wider than the metal, the current fills it; narrower, \
                     the current crowds to the surface facing the field and the heat grows \
                     only as √ω.",
        });
    }
    let board = f64::from(level.grid.nx.max(level.grid.ny).saturating_sub(1));
    lines.push(Scale {
        quantity: "the board against c/ω",
        here: format!(
            "{} (c = {}, c/ω = {}, the board {})",
            num(board * omega / c),
            num(c),
            if omega > 0.0 {
                num(c / omega)
            } else {
                "∞".into()
            },
            num(board)
        ),
        real: "a ring 2 cm across at 6 kHz: 4e-7 (c/ω = 8 km)",
        detail: "The carriers' own field is instantaneous here (the Darwin limit): valid while \
                 the board is small against c/ω, the distance light travels in 1/ω. Near 1 a \
                 real ring would radiate and its field lag; the model leaves both out (the \
                 model's notes). The game's c is slow, so that its rings bend at playable \
                 frequencies.",
    });
    lines
}

/// One metal's numbers for its scales (`metals`).
struct MetalScales {
    /// ω_c τ, qEℓ/kT, its width and Debye length in mean free paths, ω_p τ.
    wct: f64,
    heating: f64,
    width: f64,
    debye: f64,
    wp_tau: f64,
    /// The gyration radius, the mean free path, the mean free time and |q/m|.
    gyration: f64,
    ell: f64,
    tau: f64,
    qm: f64,
    like: Option<Resemblance>,
}

/// Whether `node` is a terminal (the solenoid's, the uniform field's): its supply sets a
/// field, not a potential.
fn is_terminal(spec: &level::tube::TubeSpec, node: level::Node) -> bool {
    Some(node) == spec.solenoid || Some(node) == spec.uniform_field.and_then(|u| u.terminal)
}

/// The solenoid's swing frequency: the player's supply's if it sets one (DEC-30), else the
/// level's sine's; 0 for no sine.
fn swing_omega(spec: &level::tube::TubeSpec, placement: &[Element]) -> f64 {
    spec.solenoid
        .and_then(|n| {
            placement
                .iter()
                .find(|e| e.kind == ElementKind::Supply && e.node == n)
        })
        .and_then(|e| e.omega)
        .unwrap_or(match spec.solenoid_drive {
            Some(level::Source::Sine { omega, .. }) => omega,
            _ => 0.0,
        })
}

/// Metal `m`'s scales in the field `b` (its magnitude), with the strongest supply `supply`.
/// The field driving metal `m`'s carriers: a swinging solenoid's induced field at its edge
/// (swinging at `omega`, `swing_omega`);
/// else, with a run's mean potentials (`potentials`, every electrode's), the largest voltage
/// between two of its contacts over the distance between their faces (Wheatstone bridge's
/// short strip is driven across 4, not along its 10, and a transistor's channel by its
/// drain, not its gate); before a run, the player's largest supply over its longer side.
fn drive_field(
    level: &Level,
    spec: &level::tube::TubeSpec,
    m: &level::tube::MetalSpec,
    b: f64,
    omega: f64,
    supply: f64,
    potentials: Option<&[f64]>,
) -> f64 {
    let (lo, hi) = level.metal_rect(m);
    let length = (hi.x - lo.x).max(hi.y - lo.y);
    if spec.solenoid_drive.is_some() {
        return 0.5 * b * omega * 0.5 * length;
    }
    // Each contact's faces (one along a side; four for one filling a ring's hole), two
    // contacts apart by their nearest faces' middles.
    let faces: Vec<Vec<[[f64; 2]; 2]>> = m
        .contacts
        .iter()
        .map(|&e| level.contact_segments(m, e))
        .collect();
    let across = potentials.and_then(|v| {
        let mid = |f: &[[f64; 2]; 2]| [0.5 * (f[0][0] + f[1][0]), 0.5 * (f[0][1] + f[1][1])];
        let apart = |a: &[[[f64; 2]; 2]], c: &[[[f64; 2]; 2]]| {
            a.iter()
                .flat_map(|fa| c.iter().map(move |fc| (mid(fa), mid(fc))))
                .map(|(pa, pc)| ((pa[0] - pc[0]).powi(2) + (pa[1] - pc[1]).powi(2)).sqrt())
                .fold(f64::INFINITY, f64::min)
        };
        let mut best: Option<f64> = None;
        for (i, &a) in m.contacts.iter().enumerate() {
            for (j, &c) in m.contacts.iter().enumerate().skip(i + 1) {
                let (Some(fa), Some(fc), Some(va), Some(vc)) =
                    (faces.get(i), faces.get(j), v.get(a), v.get(c))
                else {
                    continue;
                };
                let d = apart(fa, fc);
                if d > 0.0 && d.is_finite() {
                    let e = (va - vc).abs() / d;
                    best = Some(best.map_or(e, |x| x.max(e)));
                }
            }
        }
        best
    });
    across.unwrap_or(supply / length)
}

fn metal_scales(level: &Level, m: &level::tube::MetalSpec, b: f64, field: f64) -> MetalScales {
    let qm = m.charge_per_mass.abs();
    let sigma = m.thermal_speed;
    let ell = m.mean_free_path;
    // The mean speed of a two-dimensional Maxwellian, σ √(π/2), and the mean free time.
    let mean_speed = sigma * 1.253_314_137_315_500_3;
    let tau = ell / mean_speed;
    let kt_over_q = sigma * sigma / qm;
    MetalScales {
        wct: qm * b * tau,
        heating: field * ell / kt_over_q,
        // A ring's: its thinnest wall.
        width: level.metal_width(m) / ell,
        debye: (kt_over_q / (4.0 * std::f64::consts::PI * m.density)).sqrt() / ell,
        wp_tau: (4.0 * std::f64::consts::PI * m.density * qm).sqrt() * tau,
        gyration: if b > 0.0 {
            sigma / (qm * b)
        } else {
            f64::INFINITY
        },
        ell,
        tau,
        qm,
        like: resemblance(level, m),
    }
}

/// The metals (tube levels with Drude metals, PHYSICS.md §2.11): each different material once
/// (its own parameters: the carriers' sign changes no ratio), its numbers after its metal's
/// number where there are several (Few carriers or many's two strips).
fn metals(
    level: &Level,
    spec: &level::tube::TubeSpec,
    placement: &[Element],
    potentials: Option<&[f64]>,
) -> Option<Scales> {
    spec.metals.first()?;
    // The field: the player's solenoid, else the level's own; a swinging one's amplitude (a
    // frequency-only supply's, its sine's own: DEC-30).
    let only_frequency = level.frequency_only(level::SupplyTarget::Solenoid);
    let own = match spec.solenoid_drive {
        Some(level::Source::Sine { amplitude, .. }) => amplitude,
        _ => 0.0,
    };
    let b = spec
        .solenoid
        .and_then(|n| {
            placement
                .iter()
                .find(|e| e.kind == ElementKind::Supply && e.node == n)
        })
        .map_or(spec.b_z, |e| if only_frequency { own } else { e.value })
        .abs();
    let omega = swing_omega(spec, placement);
    let supply = placement
        .iter()
        .filter(|e| e.kind == ElementKind::Supply && !is_terminal(spec, e.node))
        .map(|e| e.value.abs())
        .fold(0.0, f64::max);
    // A uniform field's amplitude (DEC-52), as the player's supply on its terminal sets it.
    let uniform = spec.uniform_field.map_or(0.0, |u| {
        let on = u.terminal.and_then(|n| {
            placement
                .iter()
                .find(|e| e.kind == ElementKind::Supply && e.node == n)
        });
        u.wave(1.0, 1.0, on).peak()
    });
    let key = |m: &level::tube::MetalSpec| {
        [
            m.density.to_bits(),
            m.charge_per_mass.abs().to_bits(),
            m.thermal_speed.to_bits(),
            m.mean_free_path.to_bits(),
        ]
    };
    let mut kinds: Vec<(usize, MetalScales)> = Vec::new();
    let mut seen: Vec<[u64; 4]> = Vec::new();
    for (k, m) in spec.metals.iter().enumerate() {
        if !seen.contains(&key(m)) {
            seen.push(key(m));
            // The strongest field on any metal of this material.
            let field = spec
                .metals
                .iter()
                .filter(|o| key(o) == key(m))
                .map(|o| drive_field(level, spec, o, b, omega, supply, potentials))
                .fold(uniform, f64::max);
            kinds.push((k, metal_scales(level, m, b, field)));
        }
    }
    let num = crate::ui::fmt_num;
    // One metal's text, or each one's after its number.
    let each = |f: &dyn Fn(&MetalScales) -> String| -> String {
        if let [(_, only)] = kinds.as_slice() {
            f(only)
        } else {
            kinds
                .iter()
                .map(|(k, s)| format!("metal {}: {}", k + 1, f(s)))
                .collect::<Vec<_>>()
                .join("; ")
        }
    };
    let circles = |s: &MetalScales| {
        if s.gyration.is_finite() {
            num(2.0 * s.gyration)
        } else {
            "∞".into()
        }
    };
    // A gate (the transistors' levels): a tunable electrode that is no metal's contact, on
    // the player's supply: its potential in thermal voltages, and the channel's width in
    // screening lengths (the first metal's).
    let gate = level.electrodes.iter().enumerate().find_map(|(k, e)| {
        (e.tunable && spec.metal_of(k).is_none())
            .then(|| {
                placement
                    .iter()
                    .find(|s| s.kind == ElementKind::Supply && s.node == e.center)
            })
            .flatten()
            .map(|s| s.value)
    });
    // The gate's potential in the first metal's thermal voltages (the headline's, without a
    // magnetic field).
    let gate_kt = gate.and_then(|v| {
        spec.metals
            .first()
            .map(|m| v / (m.thermal_speed * m.thermal_speed / m.charge_per_mass.abs()))
    });
    let headline = if let [(_, s)] = kinds.as_slice() {
        let like = s
            .like
            .as_ref()
            .map_or(String::new(), |r| format!(" · like {}", r.short));
        match gate_kt.filter(|_| b == 0.0) {
            Some(g) => format!("gate {} kT/q · qEℓ/kT = {}{like}", num(g), num(s.heating)),
            None => format!("ω_c τ = {} · qEℓ/kT = {}{like}", num(s.wct), num(s.heating)),
        }
    } else {
        let join = |f: &dyn Fn(&MetalScales) -> String| {
            kinds
                .iter()
                .map(|(_, s)| f(s))
                .collect::<Vec<_>>()
                .join(" / ")
        };
        format!(
            "ω_c τ = {} · like {}",
            join(&|s| num(s.wct)),
            join(&|s| s
                .like
                .as_ref()
                .map_or("none".into(), |r| r.short.to_owned()))
        )
    };
    let turn = if let [(_, s)] = kinds.as_slice() {
        format!(
            "{} (B = {}: circles {} across, the mean free path {})",
            num(s.wct),
            num(b),
            circles(s),
            num(s.ell)
        )
    } else {
        format!(
            "B = {}: {}",
            num(b),
            each(&|s| format!(
                "{} (circles {} across, the mean free path {})",
                num(s.wct),
                circles(s),
                num(s.ell)
            ))
        )
    };
    let mut lines = vec![
        Scale {
            quantity: "ω_c τ, the field's turn between collisions",
            here: turn,
            real: "copper at room temperature 0.004 per tesla; GaAs 0.85 per T; InSb 7.7 per T; \
                   a clean 2D electron gas at 4 K ~1000 per T",
            detail: "How far a carrier's path turns in the magnetic field between two collisions \
                     (ω_c τ = μB, μ the mobility). Below 0.1 the paths are straight and the Hall \
                     voltage grows in proportion to B; near 1 the current turns aside (the Hall \
                     angle, 45° at 1); above a few the carriers circle on the spot between \
                     collisions. Real metals stay far below 1 even at the strongest laboratory \
                     fields; semiconductors reach it at a fraction of a tesla.",
        },
        Scale {
            quantity: "qEℓ/kT, the field's push against the thermal motion",
            here: each(&|s| num(s.heating)),
            real: "copper at 1 V/m ~1e-6 (always linear); semiconductors heat up near 1 at \
                   ~1 kV/cm",
            detail: "The energy a carrier gains from the electric field over one mean free path, \
                     against its thermal energy. Well below 1, Ohm's law holds (the current in \
                     proportion to the field); near 1 the carriers warm and the conductance \
                     falls (hot carriers). E here is the mean field between a metal's contacts \
                     over the run so far (the largest voltage between two of them over their \
                     distance), before the run the supply over the metal's length; a swinging \
                     solenoid's induced field at the edge; a uniform field's amplitude (an \
                     isolated metal screens it inside, but at resonance its carriers feel \
                     several times more). Locally it can be larger (a \
                     transistor's pinched channel by its drain). The game's strips sit at \
                     0.05-0.7.",
        },
        Scale {
            quantity: "the strip's width in mean free paths",
            here: each(&|s| num(s.width)),
            real: "a copper wire 1 mm thick: 25 000; a thin film or nanowire: ~1",
            detail: "How many mean free paths fit across the metal. Many: its bulk conducts as \
                     Ohm's law says; a few: its walls matter (size effects, the heat of eddy \
                     currents a few per cent below Ohm's law).",
        },
        Scale {
            quantity: "the screening (Debye) length in mean free paths",
            here: each(&|s| num(s.debye)),
            real: "copper 0.001 (screening within an atom); doped GaAs (1e23 per m³) ~0.1",
            detail: "How deep a charge piled on a surface reaches into the metal: the thin layer \
                     that holds a conductor's surface charge, the Hall voltage's charge, a \
                     contact's boundary layer.",
        },
        Scale {
            quantity: "ω_p τ, plasma oscillations per collision",
            here: each(&|s| num(s.wp_tau)),
            real: "copper ~250; doped semiconductors ~1-10",
            detail: "How many times the carriers' charge could oscillate (the plasma frequency) \
                     before a collision damps it: a charge imbalance relaxes in a fraction of a \
                     mean free time, so the metal stays neutral inside.",
        },
    ];
    if let (Some(v), Some(m)) = (gate, spec.metals.first()) {
        let kt_over_q = m.thermal_speed * m.thermal_speed / m.charge_per_mass.abs();
        let debye = (kt_over_q / (4.0 * std::f64::consts::PI * m.density)).sqrt();
        lines.push(Scale {
            quantity: "the gate's potential in thermal voltages kT/q",
            here: format!("{} / {} = {}", num(v), num(kt_over_q), num(v / kt_over_q)),
            real: "kT/q = 26 mV at room temperature; a transistor's gate swings about 1 V, \
                   some 40 kT/q",
            detail: "How hard the gate pushes the channel's carriers against their thermal \
                     motion: where the potential changes by V their density changes by \
                     e^(qV/kT). Below threshold the current falls about e-fold per kT/q or \
                     two of gate swing (a real transistor's best: a tenfold fall per 60 mV at \
                     room temperature).",
        });
        lines.push(Scale {
            quantity: "the channel's width in screening (Debye) lengths",
            here: num(level.metal_width(m) / debye),
            real: "a transistor's channel: a few nm, a few screening lengths; a metal screens \
                   within an atom, so no gate reaches inside it",
            detail: "How far a gate's field reaches into the channel before the carriers screen \
                     it: a channel a few screening lengths thin is emptied or filled through \
                     its whole width.",
        });
    }
    // A uniform field swinging over the metals (DEC-52): its frequency against the carriers'
    // plasma frequency, by which an isolated plate resonates.
    if let (Some(u), Some(m)) = (spec.uniform_field, spec.metals.first()) {
        let own = match u.source {
            level::Source::Sine { omega, .. } => Some(omega),
            _ => None,
        };
        let w = u
            .terminal
            .and_then(|n| {
                placement
                    .iter()
                    .find(|e| e.kind == ElementKind::Supply && e.node == n)
            })
            .and_then(|e| e.omega)
            .or(own);
        if let Some(w) = w {
            let wp = (4.0 * std::f64::consts::PI * m.density * m.charge_per_mass.abs()).sqrt();
            lines.push(Scale {
                quantity: "ω/ω_p, the field's swing against the plasma frequency",
                here: format!("ω = {}, ω_p = {}: {}", num(w), num(wp), num(w / wp)),
                real: "gold's ω_p ≈ 1.4e16 /s (9 eV); a gold nanoparticle resonates at 2.4 eV \
                       (520 nm: it absorbs green, and gold colloids look red), silver's at \
                       3.5 eV (400 nm)",
                detail: "The plasma frequency ω_p = √(4πρ|q/m|) is how fast the carriers' \
                         charge would oscillate in a metal with no walls. An isolated piece \
                         sloshes slower, by its shape: a round rod at ω_p/√2, a square near \
                         0.6 ω_p, its corners spreading the resonance over a band; electrodes \
                         nearby, which hold its charge's images, pull it lower still. Driven \
                         there, each swing adds to the carriers' motion and the metal absorbs \
                         the most.",
            });
        }
    }
    // Thermal noise (DEC-42, DEC-44): a floating contact's kT/C, and its pace RC against the
    // carriers' collision time.
    if spec
        .potential_goals
        .iter()
        .any(|g| g.measure == level::tube::Measure::SpreadRatio)
    {
        let yours = placement
            .iter()
            .find(|e| e.kind == ElementKind::Capacitor)
            .map(|e| e.value);
        lines.push(Scale {
            quantity: "√(kT/C), a floating contact's thermal noise",
            here: yours.map_or_else(
                || "no capacitor of yours: the contacts' own capacitances alone".into(),
                |c| format!("your capacitor C = {} beside the contact's own", num(c)),
            ),
            real: "1 pF at room temperature: 64 µV; a camera pixel's few fF: about 1 mV, some \
                   30 electrons' worth (its reset noise)",
            detail: "Equipartition gives a capacitor's voltage a mean square kT/C, whatever \
                     charges it: the resistor's noise, filtered by the capacitor, always adds \
                     up to this. Here kT is a macroparticle's (the noise of lines of charge), so \
                     each spread halves with the verification's finer macroparticles and the \
                     goal compares two contacts: √(C_A/C_B) at any resolution.",
        });
        if let [(_, s), ..] = kinds.as_slice() {
            lines.push(Scale {
                quantity: "RC, the noise's pace, against the collision time",
                here: format!(
                    "the carriers' collision time ℓ/v = {}: the pace beside the goal in it",
                    num(s.tau)
                ),
                real: "1 kΩ × 1 pF = 1 ns, some 10⁵ collision times of copper's electrons \
                       (~10⁻¹⁴ s)",
                detail: "A contact behaves as a capacitor charged through a resistor when its \
                         relaxation takes many collision times: then the drift follows the \
                         field (Ohm's law) and a kick decays as e^(−t/RC). Near one collision \
                         time the carriers' inertia shows (a kinetic inductance) and the decay \
                         rings.",
            });
        }
    }
    if let Some(c) = spec.speed_of_light {
        lines.extend(self_field_lines(level, spec, c, omega));
    }
    // The model's τ and ℓ read as the material's; B from ω_c τ = μB.
    let reading = |s: &MetalScales| match &s.like {
        Some(r) => {
            let (t_unit, l_unit) = (r.tau / s.tau, r.ell / s.ell);
            format!(
                "{} ({} of its own ratios: ω_p τ {}, the screening length {} mean free paths): a \
                 cell {} µm; time {} ps; B {} T{}",
                r.name,
                if r.factor <= 3.0 {
                    "within ×3"
                } else {
                    "within ×10"
                },
                num(r.wp_tau),
                num(r.screen),
                num(l_unit * 1e6),
                num(t_unit * 1e12),
                num(b * s.qm * s.tau / r.mobility),
                if omega > 0.0 {
                    format!(
                        "; the swing {} GHz",
                        num(omega / t_unit / (2.0 * std::f64::consts::PI) * 1e-9)
                    )
                } else {
                    String::new()
                }
            )
        }
        None => {
            "none of the materials compared within ×10 of its ratios at a laboratory's field".into()
        }
    };
    lines.push(if kinds.iter().any(|(_, s)| s.like.is_some()) {
        Scale {
            quantity: "the real material it resembles",
            here: each(&reading),
            real: "compared: copper, aluminium, iron, stainless steel, silicon (1e16-1e18 per \
                   cm³), silver, gold, nichrome, germanium, GaAs, InAs, InSb at 300 K. Real \
                   metals have ω_p τ 50-500, beyond the model at playable cost (about 1: its \
                   step must follow the plasma oscillation)",
            detail: "The metal's own ratios, ω_p τ (plasma oscillations per collision) and its \
                     screening length in mean free paths, against real conductors' at room \
                     temperature (Drude, from their density, effective mass and mobility); \
                     a material counts only if the level's strongest field, read through its \
                     mobility (ω_c τ = μB), is a laboratory's (at most 30 T). Named: the most \
                     common such material within ×3 of both ratios, else within ×10. The rest \
                     of the line reads the game's units as that material's: its collision \
                     time and mean free path for the model's.",
        }
    } else {
        Scale {
            quantity: "the real material it resembles",
            here: each(&reading),
            real: "compared: copper, aluminium, iron, stainless steel, silicon (1e16-1e18 per cm³), \
                   silver, gold, nichrome, germanium, GaAs, InAs, InSb at 300 K",
            detail: "No real conductor among those compared has this metal's own ratios (ω_p τ and \
                     the screening length in mean free paths, within ×10) and reaches the level's \
                     strongest field at most 30 T.",
        }
    });
    Some(Scales { headline, lines })
}
