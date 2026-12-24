import numpy as np
import pytest

from benchmarks.stage_response.progenitor_erk_reversal_depth import comparison, matched_comparison, randomize_embryo


def test_matched_contrast_allows_reuse_but_bounds_initial_signal_distance():
    case = lambda name, z, gap: dict(gata6=name, nanog='n', dz=z, start_gap=gap)
    yes = [case('a',1,.125),case('b',2,.125),case('c',20,1)]
    no = [case('x',4,.125),case('y',6,.125)]
    result = matched_comparison(yes,no)
    assert result['matched'] == 2 and result['contrast'] == -3.5
    assert len(result['matches'][0]['controls']) == 2
    assert matched_comparison(yes,[])['contrast'] is None


def test_cell_shuffle_respects_shared_members_and_stack_origin():
    tracks = {}
    for name,z in [('g1',7.),('g2',3.),('n1',1.),('n2',9.)]:
        tracks['e',name] = np.array([[0,0,z,1.]])
    rows = [dict(embryo='e',gata6=g,nanog=n,initially_reversed=True,persistent=g=='g1',
                 dz=tracks['e',g][0,2]-tracks['e',n][0,2])
            for g in ('g1','g2') for n in ('n1','n2')]
    effect, null, variance = randomize_embryo(rows,tracks,np.random.default_rng(9))
    assert effect == 4 and variance == pytest.approx(16)
    assert set(null)=={-4.,4.}
    for track in tracks.values():
        track[0,2] += 20
    shifted = randomize_embryo(rows,tracks,np.random.default_rng(9))
    np.testing.assert_array_equal(shifted[1],null)
    assert shifted[0] == effect


def test_missing_and_zero_depth():
    r = comparison([{'dz':None},{'dz':0.}], [{'dz':3.}], 'dz')
    assert r['contrast']==-3. and r['persistent']==1
    assert comparison([], [{'dz':0.}], 'dz')['contrast'] is None
