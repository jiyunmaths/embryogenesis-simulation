import importlib.util
from pathlib import Path
import numpy as np
from scipy.stats import spearmanr

PATH=Path(__file__).parents[1]/'benchmarks/stage_response/joint_marker.py'
spec=importlib.util.spec_from_file_location('joint_marker',PATH)
j=importlib.util.module_from_spec(spec);spec.loader.exec_module(j)


def test_midrank_correlation_and_strict_monotone_invariance():
    x=np.array([1.,2,2,4,5,6]);y=np.array([3.,1,4,2,2,6])
    assert abs(j.rho(x,y)-spearmanr(x,y).statistic)<1e-14
    assert abs(j.rho(x,y)-j.rho(np.exp(x),np.log(y)))<1e-14


def test_undefined_constant_and_near_tie_ranks_are_not_jittered():
    assert j.rho(np.ones(8),np.arange(8)) is None
    x=np.arange(8)*1e-9
    assert j.rho(x,-x)<-.999
    assert j.rho(x,-x,1e-6) is None


def test_block_ties_do_not_chain_beyond_tolerance():
    x=np.array([0.,.75,1.5,3.,4.5,6.]);y=2*np.arange(6.)
    expected=spearmanr([1.5,1.5,3,4,5,6],y).statistic
    assert abs(j.rho(x,y,1.)-expected)<1e-14


def test_no_silent_dropping_of_unqualified_profiles():
    rows=[dict(experiment='A',arm='Control',qualified=True,rho=-1),
          dict(experiment='A',arm='Control',qualified=False,rho=-.5)]
    assert j.group_mean(rows,'A','Control') is None
    rows[1]['qualified']=True
    assert j.group_mean(rows,'A','Control')==-.75


def test_subsampling_is_reproducible_and_does_not_invent_noise():
    x=np.arange(10.)
    first=j.sample_size(x,-x,3);assert first==j.sample_size(x,-x,3)
    assert first['available'] and abs(first['mean_rho']+1)<1e-14
    constant=j.sample_size(np.ones(10),x,3)
    assert not constant['available'] and constant['undefined_draws']==256
