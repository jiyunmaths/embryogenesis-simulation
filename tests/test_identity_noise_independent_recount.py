"""Manufactured behavior checks for independent paired-outcome recount."""
import numpy as np
from benchmarks.identity_robustness.audit_independent_noise import band, metrics, population_eligible


def test_band_boundaries_and_eligibility():
    assert [band(x, [2, 2]) for x in ([0,1.6],[1.6,0],[.5,.5],[0,0])] == [0,1,2,3]
    assert population_eligible([0,0,2,2]+[3]*12, 'removal')
    assert not population_eligible([0,0,2]+[3]*13, 'removal')
    assert population_eligible([0,0,2]+[3]*13, 'addition')


def test_addition_compares_host_new_g_in_paired_conditions():
    # One initial N, all remaining coactive; +N induces two host Gs,
    # +coactive induces one. Two copied donors must not be counted as hosts.
    baseline = np.array([[0,2]+[2]*14])
    initial = baseline[None,:,:]
    states = np.empty((1,1,3,1,20,2))
    states[...] = [.5,.5]
    states[:, :, :, :, 0] = [0,1.6]
    states[0,0,1,0,1:3] = [1.6,0]
    states[0,0,2,0,1] = [1.6,0]
    states[0,0,1,0,16:20] = [1.6,0]
    d={'prep_codes':initial,'window_GN':states,'alive':np.ones((1,3,1,20),bool)}
    m = metrics(d,'addition',[0],0,[2,2])
    assert m['differences']==[1]
    assert m['original_N_reverted']==0
    assert len(m['band_fractions'])==3


def test_removal_only_compares_identical_survivors():
    codes=np.array([[[0]+[2]*15]])
    states=np.empty((1,1,4,1,16,2)); states[...]=[.5,.5]
    states[0,0,0,0,1]=[0,1.6]
    states[0,0,1,0,1:3]=[0,1.6]
    alive=np.ones((1,4,1,16),bool); alive[0,1,0,0]=False
    d={'prep_codes':codes,'window_GN':states,'alive':alive}
    assert metrics(d,'removal',[0],0,[2,2])['differences']==[1]
