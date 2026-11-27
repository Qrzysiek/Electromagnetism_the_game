//! The player's capacitor on a tube contact (`ElementKind::Capacitor`,
//! `TubeCircuit::tunable_capacitance`, `Limits::capacitances`; DEC-44): a capacitor placed is,
//! bit for bit, the same capacitance added to the circuit's own in the level's file, none
//! placed leaves the level as it was, and the rules of its placement and setup. Run with
//! `cargo test --release -p level --test capacitor`.

use level::tube::TubeRun;
use level::{Element, Level, PlacementError};

/// Two runs the same, bit for bit: every frame's time, particles, charges and potentials.
fn assert_same_run(a: &TubeRun, b: &TubeRun, what: &str) {
    assert_eq!(a.frames.len(), b.frames.len(), "{what}: frames");
    let bits = |v: &[f32]| v.iter().map(|x| x.to_bits()).collect::<Vec<_>>();
    let xs = |v: &[[f32; 2]]| {
        v.iter()
            .flat_map(|x| [x[0].to_bits(), x[1].to_bits()])
            .collect::<Vec<_>>()
    };
    for (f, g) in a.frames.iter().zip(&b.frames) {
        assert_eq!(f.t.to_bits(), g.t.to_bits(), "{what}: frame time");
        assert_eq!(xs(&f.x), xs(&g.x), "{what}: particles at t = {}", f.t);
        assert_eq!(bits(&f.q), bits(&g.q), "{what}: charges at t = {}", f.t);
        assert_eq!(
            bits(&f.potentials),
            bits(&g.potentials),
            "{what}: potentials at t = {}",
            f.t
        );
    }
}

/// The level's model and setup issues with nothing placed.
fn issues(l: &Level) -> Vec<String> {
    let mut out = l.model_issues();
    out.extend(l.setup_issues(&[]));
    out
}

/// Hall probe with its first circuit (a floating contact, its own C = 1) taking the player's
/// capacitor on a slider over `[0.5, 4]`.
fn with_socket() -> (Level, usize) {
    let mut l = level::shipped("hall_probe");
    let t = l.tube.as_mut().expect("a tube level");
    let c = &mut t.circuits[0];
    assert!(c.resistance.is_none(), "Hall probe's first circuit floats");
    c.tunable_capacitance = true;
    let electrode = c.electrode;
    l.limits.capacitances = vec![0.5, 4.0];
    (l, electrode)
}

/// A capacitor is its circuit's capacitance: with `C` placed on the contact, the run is, bit
/// for bit, the level's with `C` added to the circuit's own in its file (1 + 2 = 3 exactly);
/// with none placed, the level's own run.
#[test]
fn a_capacitor_adds_to_its_circuits_capacitance() {
    let original = level::shipped("hall_probe");
    let (socket, electrode) = with_socket();
    assert!(issues(&socket).is_empty(), "{:?}", issues(&socket));
    let centre = socket.electrodes[electrode].center;
    let mut placement = socket.reference_solution.clone();
    placement.push(Element::capacitor(centre, 2.0));
    socket
        .check_placement(&placement)
        .unwrap_or_else(|e| panic!("{e:?}"));
    let mut written = original.clone();
    written.tube.as_mut().expect("tube").circuits[0].capacitance = 3.0;
    let end = 4.0;
    let a = socket.tube_run(&placement, 1, end);
    let b = written.tube_run(&written.reference_solution, 1, end);
    assert!(a.frames.len() > 5, "{} frames", a.frames.len());
    assert_same_run(&a, &b, "capacitor 2 on C = 1");
    // It changes the run: the contact's capacitance is 3 instead of 1.
    let plain = original.tube_run(&original.reference_solution, 1, end);
    let last = |r: &TubeRun| r.frames.last().map(|f| f.potentials[electrode].to_bits());
    assert_ne!(last(&a), last(&plain), "the capacitor changes nothing");
    // None placed: the level's own run.
    let none = socket.tube_run(&socket.reference_solution, 1, end);
    assert_same_run(&none, &plain, "no capacitor");
}

/// Its rules: on the centre of a contact that takes one (once), its capacitance on the
/// slider, ends included (placement); a taker needs capacitances and they a taker, positive,
/// and a capacitor on an ideal source is refused (setup issues).
#[test]
fn capacitors_follow_their_rules() {
    let (socket, electrode) = with_socket();
    let centre = socket.electrodes[electrode].center;
    for c in [0.5, 1.7, 4.0] {
        assert!(
            socket
                .check_placement(&[Element::capacitor(centre, c)])
                .is_ok(),
            "C = {c}"
        );
    }
    for c in [0.4, 4.5, 0.0, -1.0, f64::NAN, f64::INFINITY] {
        assert!(
            matches!(
                socket.check_placement(&[Element::capacitor(centre, c)]),
                Err(PlacementError::MagnitudeNotAllowed(_))
            ),
            "C = {c}"
        );
    }
    assert!(matches!(
        socket.check_placement(&[
            Element::capacitor(centre, 1.0),
            Element::capacitor(centre, 2.0)
        ]),
        Err(PlacementError::Occupied(_))
    ));
    // Not on another contact (the second floating one takes none), nor off any electrode.
    let other = socket.tube.as_ref().expect("tube").circuits[1].electrode;
    for node in [socket.electrodes[other].center, [0, 0, 0]] {
        assert!(matches!(
            socket.check_placement(&[Element::capacitor(node, 1.0)]),
            Err(PlacementError::NoCapacitorContact(_))
        ));
    }
    // The shipped level takes none.
    assert!(matches!(
        level::shipped("hall_probe").check_placement(&[Element::capacitor(centre, 1.0)]),
        Err(PlacementError::NoCapacitorContact(_))
    ));
    let issue = |l: &Level, part: &str| issues(l).iter().any(|i| i.contains(part));
    let mut no_list = socket.clone();
    no_list.limits.capacitances.clear();
    assert!(issue(&no_list, "needs capacitances"));
    let mut no_taker = level::shipped("hall_probe");
    no_taker.limits.capacitances = vec![0.5, 4.0];
    assert!(issue(&no_taker, "need a circuit that takes"));
    let mut negative = socket.clone();
    negative.limits.capacitances = vec![-0.5, 4.0];
    assert!(issue(&negative, "must be positive"));
    let mut ideal = socket.clone();
    ideal.tube.as_mut().expect("tube").circuits[0].resistance = Some(0.0);
    assert!(issue(&ideal, "ideal source"));
    let mut particles = level::shipped("first_bend");
    particles.limits.capacitances = vec![0.5, 4.0];
    assert!(issue(&particles, "tube level's circuit"));
}
