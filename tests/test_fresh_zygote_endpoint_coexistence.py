import copy
import numpy as np
import pytest
from embryo import fresh_zygote_endpoint_coexistence as s
from embryo.attribute_persistence import perturb


def result():
    return dict(numerical_pass=True, all_trials_settled=True,
                maintenance_supported=True, uniform_stable=True, initiation_supported=False,
                phase='coexistence', trials=[dict(endpoint_kind=k) for k in
                    ['patterned']*3+['uniform']*2])


def test_coexistence_requires_observed_uniform_returns():
    r=result();assert s.strict_outcome(r)['local_coexistence_supported']
    r['trials'][4]['endpoint_kind']='patterned'
    observed=s.strict_outcome(r)
    assert not observed['local_coexistence_supported']
    assert observed['phase']=='mixed_sampled_basins'


@pytest.mark.parametrize('key',['numerical_pass','all_trials_settled','maintenance_supported','uniform_stable'])
def test_each_acceptance_condition_is_required(key):
    r=result();r[key]=False
    assert not s.strict_outcome(r)['local_coexistence_supported']


def test_unsettled_is_retained_separately_from_solver_failure():
    r=result();r['all_trials_settled']=False;r['trials'][3]['endpoint_kind']='unresolved'
    observed=s.strict_outcome(r)
    assert observed['numerical_pass'] and not observed['all_trials_settled']
    assert observed['phase']=='unresolved'


def test_perturbations_preserve_species_amounts_without_labels():
    state=np.array([[.2,1.,3.],[.5,2.,8.]])
    volumes=np.array([.3,1.,2.])
    changed=perturb(state,volumes,.01,np.random.default_rng(0))
    np.testing.assert_allclose(changed@volumes,state@volumes,rtol=1e-14)
    assert np.all(changed>0) and not np.array_equal(changed,state)


def test_prepare_refuses_existing_output(tmp_path):
    with pytest.raises(FileExistsError):s.prepare(tmp_path)


def test_solver_failure_stops_before_next_pair(tmp_path,monkeypatch):
    class Pool:
        calls=0
        def __init__(self,**kwargs):pass
        def __enter__(self):return self
        def __exit__(self,*args):pass
        def map(self,fun,args):
            Pool.calls+=1
            r=result();r['numerical_pass']=False
            return [copy.deepcopy(r),copy.deepcopy(r)]
    p=dict(workers=2,jobs=[dict(job_key=k) for k in ['a','b','c','d']],
           time_pairs=[dict(seed=1,branch='off',cases=['a','b']),dict(seed=2,branch='off',cases=['c','d'])])
    s.write_json(tmp_path/'protocol.json',p)
    s.write_json(tmp_path/'status.json',dict(state='prepared',protocol_sha256=s.digest(tmp_path/'protocol.json')))
    monkeypatch.setattr(s,'verify',lambda p:None);monkeypatch.setattr(s,'ProcessPoolExecutor',Pool)
    with pytest.raises(RuntimeError):s.run(tmp_path)
    assert Pool.calls==1
    assert not (tmp_path/'summary.json').exists()
