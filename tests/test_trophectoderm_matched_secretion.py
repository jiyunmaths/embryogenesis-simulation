import numpy as np
import pytest

from benchmarks import trophectoderm_matched_secretion as matched
from benchmarks.trophectoderm_normal_source_replay import NormalSourceCavity
from embryo.pocket_body import RoutedNetwork


def test_sustained_transition_requires_history_and_new_class():
    steps = []
    for t in np.arange(8., 14.125, .125):
        short = t < 10.125
        steps.append(dict(t=t,
                          addresses=['switch', 'already', 'unresolved', 'flicker'] + (['divides'] if short else []),
                          inner=('1' if t >= 10. else '0') * 3 + ('1' if t == 10. else '0')
                          + (('1' if t >= 10. else '0') if short else ''),
                          cls=('I' if t >= 11. else 'T') + 'I' + ('I' if t >= 11. else 'U') + 'TT'[:1 + short]))
    events = matched.exposure_events(steps)
    assert {e['address']: (e['outcome'], e['match']) for e in events} == {
        'switch': ('switched', 1.), 'already': ('already_matched', None), 'unresolved': ('resolved', 1.)}


@pytest.mark.parametrize('mode', ['replay', 'distributed'])
def test_source_matches_integrated_amount_even_when_recipient_nanog_differs(mode):
    def network():
        return RoutedNetwork([1., 1.], [1., 1.], [[0., 1.], [1., 0.]], [0, 1],
                             [3., .5], [1., 1.], .1, .1).with_route(np.eye(2))

    def cavity(mode, source=None):
        model = matched.MatchedCavity.__new__(matched.MatchedCavity)
        model.mode, model.source, model.budget, model.grn_addresses = mode, source, [], ['0', '1']
        return model

    y = np.array([2., 1., 1., 1., 1., 1., 0., 0., 0.])
    clock = ('BDF', 1e-9, 1e-11)
    donor = cavity('native')
    _, native = donor.integrate(network(), y, 0., .125, None, clock)
    model = cavity(mode, donor.budget)
    recipient = y.copy()
    recipient[:2] = [.5, 4.]
    _, replay = model.integrate(network(), recipient, 0., .125, None, clock)
    assert np.isclose(replay[-3, -1], native[-3, -1], rtol=1e-7, atol=1e-8)
    assert np.allclose(replay[4:6, -1].sum() - recipient[4:6].sum(),
                       replay[-3, -1] - replay[-2, -1] - replay[-1, -1], atol=1e-8)


def test_normal_dose_reweighting_preserves_total_at_each_evaluation():
    model = NormalSourceCavity.__new__(NormalSourceCavity)
    model.mode = 'icm_biased'
    weights = {'role_weights': [1., .2, .06]}
    for emission in (np.array([1., 2., 4.]), np.array([4., 2., 1.]), np.zeros(3)):
        biased = model.replay_emission(emission, weights)
        assert biased.sum() == pytest.approx(emission.sum(), abs=1e-14)
        if emission.sum():
            np.testing.assert_allclose(biased / biased.sum(), (emission * weights['role_weights'])
                                       / np.dot(emission, weights['role_weights']))
    emission = np.array([1., 2., 4.])
    np.testing.assert_array_equal(model.replay_emission(emission, {'role_weights': [1., 1., 1.]}), emission)
