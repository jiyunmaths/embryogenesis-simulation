from types import SimpleNamespace

import numpy as np
import pytest
import torch

from embryo import moving_delayed_crossed_age_response as m


def history(origin, duration):
    return [dict(elapsed=float(t),time=float(origin+t),ids=list(range(16)),parents=[0]*16,
                 chemistry=np.ones((2,16)).tolist(),volumes=[2.]*16,
                 delta=np.zeros((16,16)).tolist(),polarity=np.zeros((16,3)).tolist(),
                 centers=np.zeros((16,3)).tolist()) for t in np.arange(round(duration/.15)+1)*.15]


def test_full_wait_stitches_physical_times_and_rejects_discontinuity():
    prefix,tail=history(18.,6.),history(24.,18.)
    whole=m.stitch(prefix,tail,18.)
    assert len(whole)==161 and whole[-1]['time']==42. and whole[-1]['elapsed']==24.
    assert tail[-1]['elapsed']==18.  # No mutation of retained evidence.
    with pytest.raises(ValueError):m.stitch(prefix[:-1],tail,18.)
    tail[0]['chemistry'][0][2]=1.01
    with pytest.raises(AssertionError):m.stitch(prefix,tail,18.)


def test_dose_includes_depleted_endpoint_and_remains_common():
    assert m.calibrated_dose(.01,[1.,2.,.001,.1])==pytest.approx(.00009)
    assert m.calibrated_dose(.00001,[1.,2.,.001,.1])==.00001
    for amounts in [[0.,1.],[-1.,1.],[np.nan,1.],[np.inf,1.]]:
        with pytest.raises(ValueError):m.calibrated_dose(.01,amounts)


@pytest.mark.parametrize('sign',[-1,0,1])
def test_pulses_preserve_full_endpoint_and_account_corrections(sign):
    u=np.ones((2,16));u[:,3]=[.01,.2];e=np.full_like(u,1e-18);v=np.linspace(1.,2.,16)
    dose=.0008
    out,cor,actual=m.pulse(u,e,3,v,dose,sign)
    np.testing.assert_array_equal(np.delete(out,3,axis=1),np.delete(u,3,axis=1))
    np.testing.assert_array_equal(out[1],u[1])
    np.testing.assert_array_equal(np.delete(cor,3,axis=1),np.delete(e,3,axis=1))
    expected=np.zeros_like(u);expected[0,3]=sign*dose
    np.testing.assert_allclose(actual,expected,atol=1e-14)
    if sign==0:
        np.testing.assert_array_equal(out,u);np.testing.assert_array_equal(cor,e)
    with pytest.raises(ValueError):m.pulse(u,e,3,v,.01,sign)


@pytest.mark.parametrize('stage,horizon,origin',[('wait',18.,24.),('delayed',6.,42.),('immediate',6.,18.)])
def test_adapter_preserves_clock_and_full_state(monkeypatch,tmp_path,stage,horizon,origin):
    source=tmp_path/'checkpoint';source.write_text('source')
    u=np.ones((2,16));e=u*1e-18
    sim=SimpleNamespace(time=origin,config=SimpleNamespace(dt=.001875,validate=lambda:None),
        ids=list(range(16)),host=SimpleNamespace(divisions=[]),withdrawal=dict(final_scale=1.),
        activator=torch.tensor(u[0]),inhibitor=torch.tensor(u[1]),chemical_correction=torch.tensor(e),device='cpu')
    monkeypatch.setattr(m.SinglePassOptimizedGpu,'restore',lambda p:sim)
    monkeypatch.setattr(m.prior.timing,'start',lambda j:sim)
    j=dict(source=str(source),source_sha256=m.digest(source),origin=origin,dt=.001875,
           stage=stage,horizon=horizon,initial=u.tolist(),initial_correction=e.tolist())
    assert m.start(j) is sim
    assert sim.config.steps*.001875==origin+horizon
    assert f'len(history)!={round(horizon/.15)+1}' in m.adapted_source(horizon)
    np.testing.assert_array_equal(sim.chemical_correction.numpy(),e)
    with pytest.raises(ValueError):m.start(dict(j,source_sha256='bad'))


def test_completed_path_requires_evidence_and_registered_horizon(tmp_path):
    j=dict(key='wait',origin=24.,horizon=18.)
    m.write(tmp_path/'protocol.json',{})
    folder=tmp_path/'wait';folder.mkdir()
    assert not m.completed_path(tmp_path,j)
    m.write(folder/'history.json',history(24.,18.))
    m.write(folder/'result.json',dict(passed=True,job=j,final_time=42.,
        protocol_sha256=m.digest(tmp_path/'protocol.json'),
        evidence_sha256={str(folder/'history.json'):m.digest(folder/'history.json')}))
    assert m.completed_path(tmp_path,j)
    with pytest.raises(ValueError):m.completed_path(tmp_path,dict(j,horizon=6.))
    m.write(folder/'failure.json',{})
    with pytest.raises(ValueError,match='numerical failure'):m.completed_path(tmp_path,j)


def test_registered_records_cannot_be_changed(tmp_path):
    path=tmp_path/'dose.json'
    m.save_once(path,dict(dose=.001));m.save_once(path,dict(dose=.001))
    with pytest.raises(ValueError,match='drift'):m.save_once(path,dict(dose=.002))


def test_dynamic_challenges_use_each_clocks_own_wait_endpoint(tmp_path,monkeypatch):
    waits=[]
    for env,age in [(18,78),(78,18)]:
        for state in ['low','high']:
            for level,dt in m.old.LEVELS:
                key=f'{env}_{age}_{state}_{level}';folder=tmp_path/key;folder.mkdir()
                prefix=tmp_path/(key+'_prefix');prefix.mkdir()
                h=history(env+6.,18.);u=np.ones((2,16));u[0,3]=.01 if level=='fine' else .012
                h[-1]['chemistry']=u.tolist();m.write(folder/'history.json',h)
                e=u*1e-18;np.savez(folder/'final.npz',activator=u[0],inhibitor=u[1],chemical_correction=e)
                m.write(folder/'result.json',dict(passed=True))
                m.write(prefix/'history.json',history(env,6.))
                source=tmp_path/'native.npz';source.write_bytes(b'native')
                initial=np.ones((2,16));template=dict(source=str(source),initial=initial.tolist(),
                    initial_correction=np.zeros_like(initial).tolist(),cell=3,cell_id=3,origin=env,
                    level=level,dt=dt,state=state,environment_age=env,state_age=age,seed=1101)
                waits.append(dict(template,key=key,immediate_template=template,prefix_folder=str(prefix)))
    monkeypatch.setattr(m,'completed_path',lambda *args:True)
    p=dict(jobs=waits,frozen_dose_plan=[dict(history=1101,dose=.01)])
    jobs=m.challenge_jobs(tmp_path,p,1101)
    assert len(jobs)==40
    assert len({j['dose'] for j in jobs})==1
    assert jobs[0]['dose']==pytest.approx(.0018)
    controls=[j for j in jobs if j['sign']==0]
    assert len(controls)==8
    for j in controls:
        assert j['origin']==j['environment_age']+24.
        assert j['initial'][0][3]==(.01 if j['level']=='fine' else .012)
    assert len([j for j in jobs if j['stage']=='immediate'])==16
    assert m.challenge_jobs(tmp_path,p,1101)==jobs


def test_failed_run_cannot_be_resumed(tmp_path):
    m.write(tmp_path/'protocol.json',{})
    m.write(tmp_path/'status.json',dict(state='failed',protocol_sha256=m.digest(tmp_path/'protocol.json')))
    with pytest.raises(ValueError,match='numerical failures'):m.run(tmp_path,resume=True)
