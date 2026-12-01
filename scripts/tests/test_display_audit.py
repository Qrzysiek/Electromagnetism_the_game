"""The display audit's plan: which field views each level gets (`display_audit.views`)."""
import display_audit


def level(c=None, charge=1.0, rf=0.0, beam=False, tube=False, metals=0):
    return {"physics": {"c": c, "rf_omega": rf},
            "shots": [{"particle": {"charge": charge}, **({"beam": {"n": 4}} if beam else {})}],
            **({"tube": {"metals": [{}] * metals}} if tube else {})}


def names(lv):
    return [n for n, _ in display_audit.views(lv)]


def test_levels_without_shots_have_no_field_views():
    assert names({"physics": {}, "shots": []}) == []


def test_tube_levels_have_their_maps_in_one_capture_at_three_times_to_the_verification_end():
    assert display_audit.views(level(tube=True)) == [
        ("tube-maps", {"EM_MAPS": "potential,electric,magnetic,energy",
                       "EM_TIMES": "0.333,0.667,1", "EM_TIME": "verify"}),
        ("tube-meter", {"EM_MAPS": "potential,electric", "EM_TAU": "2.0",
                        "EM_TIMES": "0.333,0.667,1", "EM_TIME": "verify"})]
    assert display_audit.views(level(tube=True, metals=1))[0][1]["EM_MAPS"].endswith(
        ",energy,current,heat")


def test_a_view_keeps_its_own_time_over_the_sweeps():
    tube = display_audit.views(level(tube=True))[0][1]
    particle = display_audit.views(level())[0][1]
    env = display_audit.environment(tube, 2.0, 0, "l.json", "r.json", "c.png")
    assert env["EM_TIME"] == "verify" and env["EM_MAPS"].startswith("potential,")
    assert display_audit.environment(particle, 2.0, 0, "l.json", "r.json", "c.png")["EM_TIME"] == "2.0"
    assert env["EM_LEVEL_FILE"] == "l.json" and env["EM_AUDIT"] == "r.json"


def test_infinite_c_has_no_energy_flow_waves_or_radiation():
    assert names(level()) == ["potential-map", "magnetic-map", "total-B", "total-E",
                              "particle-B", "particle-E"]


def test_finite_c_adds_the_flow_the_waves_and_the_parts():
    n = names(level(c=5.0, rf=0.6, beam=True))[2:]
    assert n[:9] == ["total-B", "total-E", "total-S", "particle-B", "particle-E", "particle-S",
                     "waves-B", "waves-E", "waves-S"]
    assert set(n[9:]) == {"particle-B-radiation", "particle-B-neglected", "total-E-neglected"}


def test_a_neutral_particle_without_moment_has_no_particle_view():
    assert "particle-B" not in names(level(c=5.0, charge=0.0))


def test_each_view_sets_its_map_and_quantity():
    for name, env in display_audit.views(level(c=5.0)):
        if name.endswith("-map"):
            assert name == f"{env['EM_MAP']}-map" and "EM_QUANTITY" not in env
        else:
            assert name.startswith(f"{env['EM_MAP']}-{env['EM_QUANTITY']}")


def test_every_particle_level_has_its_potential_and_magnetic_maps():
    assert names(level())[:2] == ["potential-map", "magnetic-map"]


def test_reports_are_told_apart_by_their_levels_world():
    assert display_audit.is_tube("105_rectifier.potential-map")
    assert display_audit.is_tube("105_rectifier.potential@0.333-meter")
    assert not display_audit.is_tube("01_first_bend.potential-map")
    assert not display_audit.is_tube("no_such_level.potential-map")


def test_a_tube_capture_writes_a_report_per_map_and_time():
    env = display_audit.environment(display_audit.views(level(tube=True, metals=1))[0][1], 2.0, 0,
                                    "l.json", "out/7_x.{map}@{time}-map.json", "c.png")
    assert display_audit.reports(env) == [f"7_x.{m}@{t}-map" for t in ("0.333", "0.667", "1")
                                          for m in ("potential", "electric", "magnetic",
                                                    "energy", "current", "heat")]
    assert display_audit.reports({"EM_AUDIT": "out/7_x.{map}-map.json",
                                  "EM_MAPS": "potential,electric"}) == [
        "7_x.potential-map", "7_x.electric-map"]
    assert display_audit.reports({"EM_AUDIT": "out/7_x.total-B.json"}) == ["7_x.total-B"]
