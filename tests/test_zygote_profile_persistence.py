import numpy as np
import pytest
import torch

from benchmarks.stage_response.zygote_profile_persistence import ARMS, categories
from benchmarks.stage_response.zygote_persistence_moving import PulseState
from benchmarks.stage_response.zygote_persistence_graph_division import daughter_graph
from benchmarks.stage_response.zygote_persistence_scores import trace, compare
from embryo.regulatory_torch import TorchAmountNetwork


CHEM = dict(eta=.1, theta=.5, alpha=10., K=.9, tau_g=.1, tau_f=.1, length_squared=.45)


def test_facing_daughters_receive_the_parent_contact_and_the_split_is_conservative():
    g = np.array([[0., 2.], [2., 0.]])
    centers = np.array([[0., 0., 0.], [1., 0., 0.]])
    for directional in (False, True):
        graph = daughter_graph(g, centers, np.array([1., 0., 0.]), directional)
        np.testing.assert_array_equal(graph, graph.T)
        expected = [[0.,2.],[0.,0.]] if directional else [[.5,.5],[.5,.5]]
        np.testing.assert_allclose(graph[:2,2:], expected)
        assert graph[0,1] == graph[2,3] == 2.


def test_reception_changes_only_target_intracellular_reactions_and_stops_at_withdrawal():
    v = torch.tensor([.7, 1.1], dtype=torch.float64)
    g = torch.tensor([[0., .15], [.15, 0.]], dtype=torch.float64)
    concentrations = torch.tensor([[[2., 9.], [4., .4], [4., 3.]]], dtype=torch.float64)
    concentrations = concentrations.repeat(2, 1, 1)
    state = PulseState.__new__(PulseState)
    state.levels = torch.tensor([[0., 0.], [.25, 8.]], dtype=torch.float64)
    state.__init__(24., [7, 8], v, g, concentrations, CHEM)
    base = TorchAmountNetwork(v, g, state.q, state.u, CHEM)
    a = state.amounts[2]
    native, ledger = base.rhs_and_budget(a)
    actual, actual_ledger = state.model(v, g).rhs_and_budget(a)
    torch.testing.assert_close(actual[0], native[0], rtol=0., atol=0.)
    torch.testing.assert_close(actual[:, 2], native[:, 2], rtol=0., atol=0.)
    torch.testing.assert_close(ledger, actual_ledger, rtol=0., atol=0.)
    assert torch.all(actual[1, :2] != native[1, :2])
    with pytest.raises(ValueError, match='withdrawal boundary'):
        state.advance_to(27.01, v, g)
    state.time = 27.
    torch.testing.assert_close(state.model(v, g).rhs_and_budget(a)[0], native, rtol=0., atol=0.)


def test_both_daughters_require_a_real_pulse_switch_and_three_delayed_labels():
    mothers = [format(i, '05b') for i in range(32)]
    children = [a+s for a in mothers for s in '01']
    original = np.array([9., .01, 2.])
    opposite = np.array([.1, 8., 2.])
    records = []
    maternal_labels = None
    for time in np.linspace(24., 36., 161):
        after = time >= 30
        cells = children if after else mothers
        states = np.broadcast_to(original[None, :, None], (len(ARMS), 3, len(cells))).copy()
        if 26.9 < time < 28.:
            states[3, :, :3] = opposite[:, None]
        if after:
            states[3, :, 3:6] = opposite[:, None]  # Family 1: one return. Family 2: neither.
        row = dict(time=time, addresses=cells, y2=states, y1=states)
        records.append(row)
        if not after:
            maternal_labels = categories(states, CHEM)
    births = {m:dict(time=30., labels1=maternal_labels[:, j], labels2=maternal_labels[:, j])
              for j, m in enumerate(mothers)}
    score = trace('example', records, births, CHEM)
    result = score['counts']['plus_both_challenged']['N']
    assert [result[k] for k in ('switched_at_withdrawal','maternal_recovery_before_division',
                                'both_daughters','one_daughter','neither_daughter')] == [3,3,1,1,1]
    assert score['counts']['plus_sham']['N']['both_daughters'] == 0
    assert score['counts']['plus_sham']['N']['sham_both_retain'] == 32
    assert not any(compare(score, score)['disagreements'].values())
