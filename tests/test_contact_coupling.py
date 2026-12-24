"""Mechanism and accounting fixtures, not a biological development panel."""
from dataclasses import replace
import gc
import json
import math
from pathlib import Path
import tracemalloc

import numpy as np
import pytest

from embryo.contact_coupling import (ContactCoupler, ContactCouplingError, MaterialLaw,
                                     canonical_observation_endpoint)
from embryo.power_partition import PowerPartition, PowerPartitionMechanics, UnresolvedContactError
from embryo.spatial_ligand import SpatialLigandCircuit


def fixture(law=MaterialLaw(), *, polarity=True, fixed=False, method='Radau', genes=(.4, .928), energy_fraction=.01, samples=None):
    sites = np.array([[-.6, 0., 0.], [.6, 0., 0.], [0., 0., 0.]])
    tensions = np.array([[0., .6, 1.], [.6, 0., 1.], [1., 1., 0.]])
    anchors = sites.copy(); anchors[-1] += [.08, .03, 0.]
    base = PowerPartitionMechanics(PowerPartition(3), sites, tensions, np.full(3, .2), anchors,
        np.array([1., 1., 3.]), force_epsilon=2e-5)
    coefficients = json.loads((Path(__file__).parents[1]/'docs/endogenous_pair_config.json').read_text())
    capacities = base.target_volumes/np.mean(base.target_volumes[:2])
    initial = np.r_[np.tile([*genes, 2.8, .25], 2), capacities*.066]
    chemistry = SpatialLigandCircuit(coefficients['parameters'], coefficients['ligand_parameters'],
        capacities, 2, initial_ligand_amounts=initial[8:])
    coupler = ContactCoupler(base, chemistry, law, polarity_enabled=polarity,
        fixed_chemical_contacts=fixed, chemical_method=method, energy_fraction=energy_fraction,
        chemical_sample_times=samples)
    return coupler, coupler.initial_state(initial), base


def test_materials_are_positive_and_depend_on_attributes_without_fate_flags():
    coupler, state, _ = fixture()
    low, high = state.chemicals.copy(), state.chemicals.copy()
    low[[1, 5]] = 0.; high[[1, 5]] = 1e4
    for chemical in (low, high, state.chemicals):
        material = coupler.material_coefficients(chemical)
        assert np.all(abs(material['activity']) <= 1)
        positive = material['isotropic_tensions'][~np.eye(3, dtype=bool)]
        assert np.min(positive) >= .24-1e-15
        assert np.array_equal(material['isotropic_tensions'], material['isotropic_tensions'].T)
    assert not np.array_equal(coupler.material_coefficients(low)['isotropic_tensions'],
                              coupler.material_coefficients(high)['isotropic_tensions'])
    assert coupler.material_coefficients(low)['activity'][0] == -1


def test_repeated_material_coefficients_do_not_retain_per_evaluation_arrays():
    coupler, state, _ = fixture()
    coupler.material_coefficients(state.chemicals)
    gc.collect()
    tracemalloc.start()
    try:
        before = tracemalloc.get_traced_memory()[0]
        for _ in range(1000):
            coupler.material_coefficients(state.chemicals)
        gc.collect()
        retained = tracemalloc.get_traced_memory()[0]-before
    finally:
        tracemalloc.stop()
    assert retained < 256_000


@pytest.mark.parametrize('law', [dict(cg=.8, ca=.3), dict(chi=1.), dict(Nref=0.), dict(tau_p=-1.)])
def test_invalid_material_laws_rejected(law):
    with pytest.raises(ValueError): MaterialLaw(**law)


def test_polarity_target_and_exact_map_stay_in_unit_ball():
    coupler, state, _ = fixture()
    observed = coupler.observe(state)
    target = coupler.polarity_target(observed['geometry'])
    np.testing.assert_allclose(target, [[1., 0., 0.], [-1., 0., 0.]], atol=1e-14)
    # Exact convex-combination map is invariant at any positive interval.
    p = np.array([[0., 1., 0.], [0., 0., -1.]])
    for h in (1e-6, .1, 10., 1e4):
        decay = np.exp(-h/coupler.law.tau_p)
        assert np.max(np.linalg.norm(decay*p+(1-decay)*target, axis=1)) <= 1+1e-15
    with pytest.raises(ValueError): coupler.initial_state(state.chemicals, polarity=p*1.01)


def test_polarity_force_includes_changing_face_normal_when_base_dot_is_zero():
    coupler, state, _ = fixture()
    # Remove tether force in y; p is tangent to the initial medium face.
    coupler.mechanics.anchors = state.sites.copy()
    p = np.array([[0., .3, 0.], [0., 0., 0.]])
    state = replace(state, polarity=p)
    actual = coupler.mechanical_gradient(state)
    isotropic, other_state, _ = fixture(replace(coupler.law, chi=0.))
    isotropic.mechanics.anchors = state.sites.copy()
    base_force = isotropic.mechanical_gradient(replace(other_state, polarity=p))
    # d[-gamma*chi*A*p.n]/d(site_0,y)=gamma*chi*A*p_y/.6.
    expected = 1.*.35*4.*.3/.6
    assert actual[0, 1]-base_force[0, 1] == pytest.approx(expected, rel=2e-8, abs=2e-8)
    # Independent directional difference at a distinct epsilon.
    eps = 3e-6; direction = np.zeros_like(state.sites); direction[0, 1] = eps
    energy = []
    for sites in (state.sites+direction, state.sites-direction):
        geometry, _ = coupler.mechanics.partition.constrain_volumes(sites, coupler.mechanics.target_volumes, state.weights)
        energy.append(coupler.energy(geometry, state.chemicals, p))
    assert actual[0, 1] == pytest.approx((energy[0]-energy[1])/(2*eps), abs=1e-7)


def test_zero_couplings_recover_original_mechanical_step_and_no_material_work():
    coupler, state, base = fixture(MaterialLaw(cg=0., ca=0., chi=0.), polarity=False)
    new, record = coupler.step(state, 2e-4)
    point, geometry, source = base.step(state.sites, record['accepted_mechanical_dt'], state.weights)
    np.testing.assert_allclose(new.sites, point, atol=1e-13, rtol=0)
    np.testing.assert_allclose(record['geometry_after']['areas'], geometry['areas'], atol=1e-12)
    assert record['work_chemistry'] == record['work_polarity'] == record['work_total'] == 0.
    assert record['mechanical']['energy_before'] == source['energy_before']


@pytest.mark.parametrize('method', ['Radau', 'BDF'])
def test_full_chemistry_budget_and_material_work_allow_total_energy_increase(method):
    coupler, state, _ = fixture(MaterialLaw(chi=0.), polarity=False, method=method, genes=(0., 0.))
    new, r = coupler.step(state, 2e-4)
    assert r['work_chemistry'] > 0
    assert r['energy_after_polarity'] > r['energy_before']
    assert r['energy_after_mechanics'] <= r['energy_before']
    assert r['energy_accounting_defect'] == pytest.approx(r['mechanical_energy_accounting_defect'], abs=3e-15)
    assert abs(r['energy_accounting_defect']) <= r['mechanical']['attempts'][-1]['energy_accounting_tolerance']+3e-15
    assert r['chemical_budget_residual'] < 1e-9
    assert r['chemical_internal_states'].shape[1] == 13  # 2 circuits+3 amounts+2 budgets.
    assert np.all(np.diff(r['chemical_internal_times']) > 0)
    assert new.tau == r['accepted_mechanical_dt']/.002
    assert new.mechanical_time == r['accepted_mechanical_dt']
    np.testing.assert_array_equal(state.sites, np.array([[-.6, 0., 0.], [.6, 0., 0.], [0., 0., 0.]]))


def synthetic_mechanics(coupler, state, monkeypatch, loss_fraction):
    before = coupler.observe(state)['geometry']
    def evaluate(sites, weights=None):
        h = state.sites[0, 0]-sites[0, 0]
        loss = loss_fraction(h)*h
        geom = dict(before, sites=sites.copy())
        return 10.-loss, geom, dict(maximum_volume_relative_error=0.)
    gradient = np.zeros_like(state.sites); gradient[0, 0] = 1.
    monkeypatch.setattr(coupler.mechanics, 'evaluate', evaluate)
    monkeypatch.setattr(coupler.mechanics, 'gradient', lambda *_: gradient.copy())
    return evaluate


def test_local_guard_halves_actual_clock_before_chemistry(monkeypatch):
    coupler, state, _ = fixture()
    synthetic_mechanics(coupler, state, monkeypatch, lambda h: .5 if h > .0200001 else 1.)
    before, after, record = coupler._mechanical_step(state, .08)
    assert record['accepted_dt'] == pytest.approx(.02)
    assert record['budget_halvings'] == 2
    assert [a['reason'] for a in record['attempts']] == ['energy_accounting', 'energy_accounting', 'accepted']
    assert all(a['physical_step_accepted'] for a in record['attempts'])
    assert not record['attempts'][0]['accepted']
    # Verify the public coupling step uses h=.02, not requested .08, for chemistry.
    durations = []
    def chemistry(old, duration, *_):
        durations.append(duration)
        return old.chemicals.copy(), old.budgets.copy(), {}
    monkeypatch.setattr(coupler, '_chemical_step', chemistry)
    new, public = coupler.step(state, .08)
    assert durations == [pytest.approx(10.)]
    assert new.tau == pytest.approx(10.)
    assert public['accepted_chemical_dt'] == pytest.approx(10.)


def test_physical_failure_is_bounded_and_keeps_prior_budget_rejections(monkeypatch):
    coupler, state, _ = fixture()
    evaluate = synthetic_mechanics(coupler, state, monkeypatch, lambda _: .5)
    def fails(sites, weights=None):
        h = state.sites[0, 0]-sites[0, 0]
        if h != 0 and h <= .0400001: raise FloatingPointError('manufactured volume failure')
        return evaluate(sites, weights)
    monkeypatch.setattr(coupler.mechanics, 'evaluate', fails)
    with pytest.raises(ContactCouplingError, match='Armijo/geometry') as caught:
        coupler._mechanical_step(state, .08)
    attempts = caught.value.partial['attempts']
    assert len(attempts) == 18
    assert attempts[0]['reason'] == 'energy_accounting'
    assert all(a['reason'] == 'manufactured volume failure' for a in attempts[1:])
    assert all(not a['accepted'] for a in attempts)


def test_budget_exhaustion_preserves_every_trial(monkeypatch):
    coupler, state, _ = fixture()
    synthetic_mechanics(coupler, state, monkeypatch, lambda _: .5)
    with pytest.raises(ContactCouplingError, match='energy-accounting') as caught:
        coupler._mechanical_step(state, .08)
    assert len(caught.value.partial['attempts']) == 13
    assert all(a['reason'] == 'energy_accounting' and not a['accepted'] for a in caught.value.partial['attempts'])


def test_roundoff_allowance_has_same_scale_as_budgeted_mechanics(monkeypatch):
    coupler, state, _ = fixture()
    synthetic_mechanics(coupler, state, monkeypatch, lambda _: 0.)
    gradient = np.zeros_like(state.sites); gradient[0, 0] = 1e-6
    monkeypatch.setattr(coupler.mechanics, 'gradient', lambda *_: gradient.copy())
    _, _, record = coupler._mechanical_step(state, .001)
    attempt = record['attempts'][-1]
    assert attempt['energy_accounting_roundoff'] == pytest.approx(128*np.finfo(float).eps*10.)
    assert attempt['accepted']


@pytest.mark.parametrize('fraction', [0., -.01, .02, np.inf])
def test_local_fraction_cannot_relax_one_percent_guard(fraction):
    with pytest.raises(ValueError, match='energy_fraction'):
        fixture(energy_fraction=fraction)


def test_stricter_local_fraction_produces_a_distinct_actual_clock(monkeypatch):
    coarse, state, _ = fixture(energy_fraction=.01)
    fine, fine_state, _ = fixture(energy_fraction=.005)
    for coupler, current in ((coarse, state), (fine, fine_state)):
        synthetic_mechanics(coupler, current, monkeypatch, lambda h: 1-.75*h)
    _, _, first = coarse._mechanical_step(state, .01)
    _, _, second = fine._mechanical_step(fine_state, .01)
    assert first['accepted_dt'] == pytest.approx(.01)
    assert second['accepted_dt'] == pytest.approx(.005)
    assert first['energy_fraction'] == .01
    assert second['energy_fraction'] == .005
    assert second['attempts'][0]['reason'] == 'energy_accounting'


def test_fixed_chemical_contacts_do_not_freeze_mechanical_geometry():
    coupler, state, _ = fixture(fixed=True)
    new, r = coupler.step(state, 2e-4)
    assert np.linalg.norm(new.sites-state.sites) > 0
    np.testing.assert_array_equal(coupler.observe(new)['chemical_conductances'],
                                  .2*r['geometry_before']['areas'])
    assert r['chemical_internal_states'].shape[1] == 13


def test_chemical_failure_retains_mechanical_attempts_and_internal_trace(monkeypatch):
    import embryo.contact_coupling as module
    coupler, state, _ = fixture()
    class Broken(module.Radau):
        def step(self):
            if self.t > state.tau: raise FloatingPointError('manufactured chemical failure')
            return super().step()
    monkeypatch.setattr(module, 'Radau', Broken)
    with pytest.raises(ContactCouplingError, match='manufactured chemical failure') as caught:
        coupler.step(state, 2e-4)
    partial = caught.value.partial
    assert partial['stage'] == 'chemistry'
    assert len(partial['chemical_internal_times']) == 2
    assert partial['chemical_internal_states'].shape == (2, 13)
    assert partial['mechanical']['attempts'][-1]['accepted']
    assert state.tau == state.mechanical_time == 0.


def test_dense_chemical_observations_do_not_change_accepted_clocks_or_solutions():
    plain, state, _ = fixture()
    observed, observed_state, _ = fixture(samples=[0., .025, .05, .075, .1])
    first, a = plain.step(state, 2e-4)
    second, b = observed.step(observed_state, 2e-4)
    np.testing.assert_array_equal(a['chemical_internal_times'], b['chemical_internal_times'])
    np.testing.assert_array_equal(a['chemical_internal_states'], b['chemical_internal_states'])
    np.testing.assert_array_equal(first.chemicals, second.chemicals)
    np.testing.assert_array_equal(b['chemical_sample_times'], [0., .025, .05, .075, .1])
    assert b['chemical_sample_states'].shape == (5, 13)
    np.testing.assert_allclose(b['chemical_sample_states'][-1], b['chemical_internal_states'][-1], atol=1e-14)


def test_dense_observation_times_are_not_repeated_at_next_macro_start():
    coupler, state, _ = fixture(samples=[0., .1, .15, .2])
    second, a = coupler.step(state, 2e-4)
    _, b = coupler.step(second, 2e-4)
    np.testing.assert_array_equal(a['chemical_sample_times'], [0., .1])
    np.testing.assert_array_equal(b['chemical_sample_times'], [.15, .2])


def test_authoritative_mechanical_clock_integrates_rounded_terminal_residual():
    coupler, initial, _ = fixture(samples=[100.])
    mechanical_before = np.nextafter(.2, 0.)
    tau_before = np.nextafter(np.nextafter(100., 0.), 0.)
    remainder = .2-mechanical_before
    # A realistically accumulated chemical-clock rounding discrepancy could
    # previously omit the final observation despite a completed mechanical run.
    assert tau_before+remainder/coupler.clock_factor < 100.
    state = replace(initial, tau=tau_before, mechanical_time=mechanical_before)
    new, record = coupler.step(state, remainder)
    assert new.mechanical_time == .2
    assert new.tau == 100.
    assert record['chemical_internal_times'][0] == tau_before
    assert record['chemical_internal_times'][-1] == 100.
    assert np.all(np.diff(record['chemical_internal_times']) > 0)
    np.testing.assert_array_equal(record['chemical_sample_times'], [100.])
    np.testing.assert_allclose(record['chemical_sample_states'][-1],
                               record['chemical_internal_states'][-1], atol=1e-14)
    assert record['accepted_chemical_dt'] == 100.-tau_before
    assert record['chemical_clock_roundoff_residual'] != 0.
    assert abs(record['chemical_clock_roundoff_residual']*coupler.clock_factor) < 1e-12
    assert abs(record['mechanical_chemical_clock_residual']) < 1e-12


def clock_fixture_mechanics(coupler, monkeypatch, accepted_dt):
    """Isolate clock orchestration; other fixtures exercise the real guards."""
    def mechanics(state, requested):
        geometry = coupler.observe(state)['geometry']
        energy = coupler.energy(geometry, state.chemicals, state.polarity)
        return geometry, geometry, dict(accepted_dt=accepted_dt,
            requested_dt=requested, energy_before=energy, energy_after=energy,
            dissipation_rate=0.)
    monkeypatch.setattr(coupler, '_mechanical_step', mechanics)


def test_observation_endpoint_window_counts_representable_neighbors():
    # At this power of two the floating-point spacing differs on each side.
    target = .125
    below, above = target, target
    for count in range(1, 6):
        below = math.nextafter(below, -math.inf)
        above = math.nextafter(above, math.inf)
        for native in (below, above):
            endpoint, correction = canonical_observation_endpoint(native, target)
            if count <= 4:
                assert endpoint == target and correction == target-native
            else:
                assert endpoint == native and correction == 0.
    assert canonical_observation_endpoint(.1, target) == (.1, 0.)


@pytest.mark.parametrize('method', ['Radau', 'BDF'])
def test_saved_boundary_failure_is_prevented_without_expanding_cap(monkeypatch, method):
    coupler, initial, _ = fixture(method=method, samples=[62.5])
    state = replace(initial, mechanical_time=.12187499999999996,
                    tau=60.93749999999998)
    cap = .003125
    assert .125-state.mechanical_time > cap
    assert state.mechanical_time+cap == .12499999999999996
    clock_fixture_mechanics(coupler, monkeypatch, cap)
    new, record = coupler.step(state, cap, mechanical_endpoint=.125)
    assert record['mechanical']['requested_dt'] == cap
    assert record['accepted_mechanical_dt'] == cap
    assert record['mechanical_native_endpoint'] == .12499999999999996
    assert record['mechanical_observation_endpoint'] == .125
    assert record['mechanical_endpoint_roundoff_residual'] == .125-.12499999999999996
    assert new.mechanical_time == .125 and new.tau == 62.5
    assert record['chemical_internal_times'][0] == state.tau
    assert record['chemical_internal_times'][-1] == 62.5
    assert np.all(np.diff(record['chemical_internal_times']) > 0)
    np.testing.assert_array_equal(record['chemical_sample_times'], [62.5])
    np.testing.assert_allclose(record['chemical_sample_states'][-1],
                               record['chemical_internal_states'][-1], atol=1e-14, rtol=0)
    assert record['accepted_chemical_dt'] == 62.5-state.tau
    assert not np.array_equal(new.chemicals, state.chemicals)
    assert record['chemical_budget_residual'] < 1e-9
    assert record['chemical_physical_box_violation'] <= 1e-12
    assert abs(record['mechanical_interval_clock_residual']) < 1e-12
    clock_fixture_mechanics(coupler, monkeypatch, .0002)
    _, following = coupler.step(new, .0002, mechanical_endpoint=.15)
    assert following['chemical_sample_times'].size == 0


def test_observation_hint_does_not_complete_a_backtracked_interval(monkeypatch):
    coupler, initial, _ = fixture()
    before = .12499999999999996
    state = replace(initial, mechanical_time=before, tau=before/coupler.clock_factor)
    requested = 4*math.ulp(before)
    accepted = requested/2
    clock_fixture_mechanics(coupler, monkeypatch, accepted)
    monkeypatch.setattr(coupler, '_chemical_step',
        lambda old, *_: (old.chemicals.copy(), old.budgets.copy(), {}))
    new, record = coupler.step(state, requested, mechanical_endpoint=.125)
    assert new.mechanical_time == before+accepted < .125
    assert record['mechanical_endpoint_roundoff_residual'] == 0.


@pytest.mark.parametrize('native_chemical_stall', [False, True])
def test_endpoint_hint_cannot_rescue_nonadvancing_native_clocks(monkeypatch, native_chemical_stall):
    coupler, initial, _ = fixture()
    if native_chemical_stall:
        before = .125
        accepted = math.ulp(before)
        native = before+accepted
        state = replace(initial, mechanical_time=before, tau=native/coupler.clock_factor)
        endpoint = math.nextafter(native, math.inf)
        assert native > before and native/coupler.clock_factor == state.tau
    else:
        before = .12499999999999996
        accepted = 5.204170427930421e-18
        state = replace(initial, mechanical_time=before, tau=62.49999999999998)
        endpoint = .125
        assert before+accepted == before
    clock_fixture_mechanics(coupler, monkeypatch, accepted)
    def must_not_integrate(*_):
        pytest.fail('A nonadvancing native interval reached chemistry')
    monkeypatch.setattr(coupler, '_chemical_step', must_not_integrate)
    with pytest.raises(ContactCouplingError, match='cannot advance both clocks') as caught:
        coupler.step(state, accepted, mechanical_endpoint=endpoint)
    assert caught.value.partial['stage'] == 'clock'


def test_absent_far_and_exact_observation_hints_preserve_physical_step():
    results = []
    for endpoint in (None, .1, .0002):
        coupler, initial, _ = fixture()
        new, record = coupler.step(initial, .0002, mechanical_endpoint=endpoint)
        results.append((new, record))
        assert record['mechanical_endpoint_roundoff_residual'] == 0.
    for new, record in results[1:]:
        np.testing.assert_array_equal(new.sites, results[0][0].sites)
        np.testing.assert_array_equal(new.chemicals, results[0][0].chemicals)
        np.testing.assert_array_equal(new.budgets, results[0][0].budgets)
        np.testing.assert_array_equal(new.polarity, results[0][0].polarity)
        np.testing.assert_array_equal(record['chemical_internal_times'], results[0][1]['chemical_internal_times'])
        np.testing.assert_array_equal(record['chemical_internal_states'], results[0][1]['chemical_internal_states'])


@pytest.mark.parametrize('endpoint', [float('nan'), float('inf'), -.1, 0., .0001])
def test_invalid_or_grossly_overshot_observation_hint_fails_before_mechanics(monkeypatch, endpoint):
    coupler, state, _ = fixture()
    monkeypatch.setattr(coupler, '_mechanical_step',
        lambda *_: pytest.fail('Invalid observation request reached mechanics'))
    with pytest.raises(ValueError, match='endpoint'):
        coupler.step(state, .0002, mechanical_endpoint=endpoint)


@pytest.mark.parametrize('corruption', ['physical', 'budget', 'nonfinite'])
def test_dense_only_failures_are_guarded_while_valid_accepted_states_are_retained(monkeypatch, corruption):
    import embryo.contact_coupling as module
    coupler, state, _ = fixture(samples=[0., .05, .1])
    class DenseOvershoot(module.Radau):
        def dense_output(self):
            original = super().dense_output()
            def output(tau):
                value = original(tau).copy()
                if corruption == 'physical':
                    value[0] = 2*coupler.chemistry.upper_bounds[0]
                elif corruption == 'budget':
                    value[coupler.chemistry.n_variables] += 1.
                else:
                    value[0] = np.nan
                return value
            return output
    monkeypatch.setattr(module, 'Radau', DenseOvershoot)
    with pytest.raises(ContactCouplingError) as caught:
        coupler.step(state, 2e-4)
    partial = caught.value.partial
    assert partial['stage'] == 'chemical_guard'
    internal = partial['chemical_internal_states']
    dense = partial['chemical_sample_states']
    bounds = coupler.chemistry.upper_bounds
    assert np.all(np.isfinite(internal))
    assert np.max(internal[:, :len(bounds)]/bounds) <= 1+1e-12
    assert np.min(internal[:, :len(bounds)]/bounds) >= -1e-12
    assert max(coupler.chemistry.budget_residual(y[:len(bounds)], y[len(bounds):],
               state.chemicals) for y in internal) < 1e-9
    assert len(partial['chemical_sample_times']) == 3
    assert partial['mechanical']['attempts'][-1]['accepted']
    if corruption == 'physical':
        assert partial['chemical_physical_box_violation'] == pytest.approx(1.)
        assert np.max(dense[:, 0]/bounds[0]) == 2.
    elif corruption == 'budget':
        assert partial['chemical_budget_residual'] > 1e-3
        assert partial['chemical_physical_box_violation'] <= 1e-12
    else:
        assert not np.all(np.isfinite(dense))


@pytest.mark.parametrize('samples', [[.1, .1], [.1, 0.], [-.1, 0.], [0., np.nan]])
def test_invalid_observation_clocks_rejected(samples):
    with pytest.raises(ValueError, match='observation clocks'): fixture(samples=samples)


def test_initial_physical_state_rejected_without_clipping():
    coupler, state, _ = fixture()
    bad = state.chemicals.copy(); bad[0] = -1.
    with pytest.raises(ValueError, match='physical box'): coupler.initial_state(bad)
    with pytest.raises(ValueError, match='real'): coupler.initial_state(state.chemicals.astype(complex))


def test_unresolved_contact_geometry_is_never_consumed(monkeypatch):
    coupler, state, _ = fixture()
    geometry = dict(coupler.observe(state)['geometry'],
                    contact_resolution=dict(resolved=False, unresolved_pairs=[dict(pair=[0, 1])]))
    with pytest.raises(UnresolvedContactError): coupler.polarity_target(geometry)
    with pytest.raises(UnresolvedContactError): coupler.energy(geometry, state.chemicals, state.polarity)
    with pytest.raises(ValueError): coupler.step(replace(state, tau=1.), 1e-4)
