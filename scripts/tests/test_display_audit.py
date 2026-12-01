"""The display audit's plan: which field views each level gets (`display_audit.views`)."""
import display_audit


def level(c=None, charge=1.0, rf=0.0, beam=False, tube=False):
    return {"physics": {"c": c, "rf_omega": rf},
            "shots": [{"particle": {"charge": charge}, **({"beam": {"n": 4}} if beam else {})}],
            **({"tube": {"metals": []}} if tube else {})}


def names(lv):
    return [n for n, _ in display_audit.views(lv)]


def test_tube_levels_and_levels_without_shots_have_no_field_views():
    assert names(level(tube=True)) == []
    assert names({"physics": {}, "shots": []}) == []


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
