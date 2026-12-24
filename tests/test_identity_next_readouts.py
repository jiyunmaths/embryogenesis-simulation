"""Manufactured guard cases for new causal and inheritance observations."""
import copy
import json
from pathlib import Path

import numpy as np

from benchmarks.stage_response import identity_next_readouts as r
from embryo.progenitor_formation import production_bounds


def config():
    return json.loads((Path(__file__).parents[1]/'docs/identity_next_protocol.json').read_text())


def case(cfg, codes, production=30.):
    """One selected descendant, with a large inherited cumulative counter."""
    B = production_bounds(cfg['parameters']); result = {'target_parent': np.array(0)}
    profiles = {'G': np.array([.9*B[0], .05*B[1], .4*B[2], .2]),
                'N': np.array([.05*B[0], .9*B[1], .4*B[2], .2]),
                'C': np.array([.4*B[0], .4*B[1], .4*B[2], .2])}
    for wi, code in enumerate(codes):
        p = f'w{wi}_'; x = profiles[code][None, :]; state = np.zeros(16)
        state[:4] = x.ravel(); state[7:10] = 1e6+production
        result.update({p+'capacities': np.ones(1), p+'GN': x[:, :2].copy(),
                       p+'GNRE': x.copy(), p+'state': state, p+'target': np.ones(1, bool),
                       p+'parent_index': np.zeros(1, int)})
        for t in (100, 125, 150, 200, 225):
            result[p+f'marker_amount{t}'] = np.ones((1, 3))
            result[p+f'production_origin{t}'] = np.full((1, 3), 1e6)
    return result


def task(**extra):
    return dict(context='local', source_clock=0, pi=0, solver='Radau', **extra)


def test_inherited_production_is_not_regeneration():
    cfg = config(); c = case(cfg, ['G', 'G'], production=0.)
    obs = r.target_observation(cfg, c, code=1, marker=0, windows=(0, 1), origins=(150,))
    assert obs['strict'] and not obs['regenerated']
    assert not obs['retained_regenerated']


def test_reverse_original_stock_guard_does_not_change_postbirth_denominator():
    cfg = config(); c = case(cfg, ['G'])
    c['w0_marker_amount100'][:] = 4.
    c['w0_marker_amount125'][:] = 2.
    values = r.regeneration(c, 0, 0, (150, 125), maximum_stock_origins=(100,))
    assert values['150'][0] == 7.5
    assert values['125'][0] == 15.


def test_replay_memory_requires_both_distinct_regenerated_choices():
    cfg = config(); g, n = case(cfg, ['G', 'G']), case(cfg, ['N', 'N'])
    assert r.replay_observation(cfg, task(donor_origin='sham'), g, n)['conditional_memory']
    assert not r.replay_observation(cfg, task(donor_origin='sham'), g, case(cfg, ['G', 'G']))['conditional_memory']
    assert not r.replay_observation(cfg, task(donor_origin='sham'), g, case(cfg, ['N', 'N'], production=0.))['conditional_memory']


def test_prebirth_failure_cannot_be_removed_by_late_recovery():
    cfg = config(); c = case(cfg, ['C', 'N', 'N']); sham = case(cfg, ['N', 'N', 'N'])
    obs = r.inheritance_observation(cfg, task(origin='pulse', arm='native_no_birth'), c, sham)
    assert obs['late']['retained_regenerated']
    assert not obs['prebirth_established'] and not obs['established_inheritance']


def test_reverse_switch_requires_actual_opposite_band_and_stable_sham():
    cfg = config(); sham = case(cfg, ['N', 'N', 'N'])
    pulse = case(cfg, ['G', 'G', 'G'])
    obs = r.reverse_observation(cfg, task(), sham, pulse)
    assert obs['effective_instruction'] and obs['persistent_G'] and not obs['recovered_N']
    assert obs['category'] == 'persistent_regenerated_G'
    assert not r.reverse_observation(cfg, task(), sham, case(cfg, ['C', 'G', 'G']))['effective_instruction']
    assert not r.reverse_observation(cfg, task(), case(cfg, ['C', 'N', 'N']), pulse)['effective_instruction']


def test_reverse_recovery_requires_prior_instruction_and_profile_return():
    cfg = config(); sham = case(cfg, ['N', 'N', 'N']); pulse = case(cfg, ['G', 'N', 'N'])
    obs = r.reverse_observation(cfg, task(), sham, pulse)
    assert obs['effective_instruction'] and obs['recovered_N'] and not obs['persistent_G']
    assert not r.reverse_observation(cfg, task(), sham, case(cfg, ['N', 'N', 'N']))['recovered_N']
    changed = copy.deepcopy(pulse); changed['w2_GNRE'][0, 2] += .2
    assert not r.reverse_observation(cfg, task(), sham, changed)['recovered_N']
