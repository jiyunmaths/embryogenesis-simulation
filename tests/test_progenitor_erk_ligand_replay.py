import numpy as np
from scipy.optimize._numdiff import approx_derivative

from benchmarks.stage_response import progenitor_erk_ligand_replay as run
from benchmarks.stage_response.progenitor_erk_ligand_replay_score import tagged_response


def test_shadows_cannot_change_donor_dynamics_and_read_the_same_signal():
    model = run.prev.parent.model
    gains = np.array([.9,1.,1.1,.75])
    cells = [model.make_cell(g) for g in gains]
    replay = run.ReplayPool(cells,gains,model.params(),model.ligand(),2)
    donor = model.X.Pool(cells[:2],model.ligand())
    values = np.array([[1.,.2,.87,.35],[.35,.41,1.12,.4],[.22,.3,1.1,.1],[.43,.6,1.52,.72]])
    y = np.r_[values.ravel(),.095,.1,.2]
    original = replay.rhs(0.,y)
    np.testing.assert_allclose(np.r_[original[:8],original[-3:]],donor.rhs(0.,np.r_[y[:8],y[-3:]]))
    for i in (2,3):
        np.testing.assert_allclose(original[4*i:4*i+4],cells[i].rhs(values[i],y[-3]))
    changed=y.copy()
    changed[8:16]*=.75
    result=replay.rhs(0.,changed)
    np.testing.assert_array_equal(np.r_[result[:8],result[-3:]],np.r_[original[:8],original[-3:]])
    np.testing.assert_allclose(replay.jac(0.,y),approx_derivative(lambda v:replay.rhs(0.,v),y),
                               rtol=2e-7,atol=2e-8)


def test_an_identical_sham_waveform_gives_no_replenishment():
    tagged=np.array(list('CGNNG'))
    for op in 'GN':
        result=tagged_response(tagged,tagged.copy(),op)
        assert result['net_tagged_target']==0 and not result['direction']
    result=tagged_response(np.array(list('CC')),np.array(list('GN')),'G')
    assert result['net_tagged_target']==1 and result['new_opposite']==1 and not result['direction']


def test_replay_reuses_only_the_same_cell_with_its_source_gain():
    from benchmarks.stage_response.progenitor_erk_ligand_replay_repair import pairs_to_donor
    keep=np.array([0,2,4,5])
    perm=np.array([4,1,5,3,0,2])
    pairs=np.array([[2,5],[2,0],[4,0],[5,0]])
    np.testing.assert_array_equal(pairs_to_donor(pairs,keep,perm),[1,-1,2,-1])
