import importlib.util
import json
from pathlib import Path
import shutil

import numpy as np
import pytest
from scipy.integrate import solve_ivp

from embryo.regulatory_impulse import redistribute_first_daughters

HERE=Path(__file__).resolve().parents[1]/'archive/study-runs/2026-10-30-fresh-regulatory-tiny-input'
def load(name):
    spec=importlib.util.spec_from_file_location('impulse_test_'+name,HERE/(name+'.py'))
    module=importlib.util.module_from_spec(spec);spec.loader.exec_module(module)
    return module


def test_unequal_volumes_conserve_amount_not_concentration_and_respect_lineage():
    volumes=np.array([3.,1.]);y=np.array([[4.,4.],[.2,.2],[4.,4.]])
    state=np.r_[(y*np.stack((volumes,volumes,.1*volumes))).ravel(),3.,2.,1.]
    original=state.copy()
    after,record=redistribute_first_daughters(state,[17,12],[12,17],1e-6)
    np.testing.assert_array_equal(state,original)
    np.testing.assert_array_equal(after[2:],state[2:])
    assert after[:2].sum()==state[:2].sum()
    deltaN=(after[:2]-state[:2])/volumes
    assert deltaN[0]<0<deltaN[1]
    assert deltaN[1]==pytest.approx(-3*deltaN[0],abs=1e-15)
    assert record['plus_id']==12 and record['minus_id']==17
    zero,_=redistribute_first_daughters(state,[17,12],[12,17],0.)
    np.testing.assert_array_equal(zero,state)


@pytest.mark.parametrize('epsilon',[-1.,np.nan,1.,2.])
def test_invalid_or_depleting_input_is_rejected(epsilon):
    with pytest.raises(ValueError):
        redistribute_first_daughters(np.ones(9),[1,2],[1,2],epsilon)


def test_positive_epsilon_cannot_exhaust_a_small_donor():
    with pytest.raises(ValueError,match='exhaust'):
        redistribute_first_daughters(np.array([100.,1e-9,1.,1.,1.,1.,0.,0.,0.]),[1,2],[1,2],1e-6)


@pytest.mark.parametrize('method',['Radau','BDF'])
def test_impulse_and_evolving_amounts_against_separate_concentration_equations(method):
    run=load('run');R=run.R
    t=np.array([0.,.01,.03]);v=np.array([[1.,2.],[1.1,1.9],[.9,2.1]])
    g=np.array([[[0.,.05],[.05,0.]],[[0.,.02],[.02,0.]],[[0.,.08],[.08,0.]]])
    geo=R.REF.Geometry(dict(times_0=t,ids_0=np.array([1,2]),volumes_0=v,graphs_0=g),0)
    c=dict(alpha=10.,K=.9,eta=.1,theta=.5,tau_g=.1,tau_f=.1,length_squared=.4531189267839659)
    q=.1*v[0];u=.5*q;y=np.array([[4.,4.],[.2,.2],[4.,4.]])
    state=np.r_[(y*np.stack((v[0],v[0],.1*v[0]))).ravel(),0.,0.,0.]
    shifted,_=redistribute_first_daughters(state,[1,2],[1,2],1e-6)
    delta=1e-6*float((y[0]*v[0]).sum())/2
    independent=np.r_[y.ravel(),0.,0.,0.]
    independent[0]+=delta/v[0,0];independent[1]-=delta/v[0,1]
    actual,_,_=R.integrate(geo,shifted,q,u,c,method,1e-13,1e-15,.0046875)
    for i in range(2):
        lo,hi=t[i:i+2];dv=(v[i+1]-v[i])/(hi-lo)
        def rhs(time,z):
            w=(time-lo)/(hi-lo);volume=(1-w)*v[i]+w*v[i+1];graph=(1-w)*g[i]+w*g[i+1]
            N,G,F=z[:6].reshape(3,2);E=.1*volume;P=q*N/.1;B=.5*E*F/.1;U=u*F/.1
            return np.r_[10/(1+(F*G/.9**2)**2)-N-dv/volume*N,
                (F/(1+N*N)-G)/.1-dv/volume*G,
                (P-B-U-c['length_squared']*(np.diag(graph.sum(1))-graph)@F/.1)/E-dv/volume*F,
                P.sum(),B.sum(),U.sum()]
        sol=solve_ivp(rhs,(lo,hi),independent,method='DOP853',rtol=1e-13,atol=1e-15,max_step=.0005)
        assert sol.success;independent=sol.y[:,-1]
        np.testing.assert_allclose(actual[i+1,:6]/R.REF.scales(v[i+1],.1),independent[:6],rtol=1e-10,atol=1e-11)
    np.testing.assert_allclose(actual[-1,-3:],independent[-3:],rtol=1e-10,atol=1e-11)


def test_small_or_clock_dependent_effect_is_not_promoted():
    audit=load('review')
    tiny=np.full((4,3),.001)
    assert not audit.continuous_resolution([tiny,tiny])['resolved']
    large=np.full((4,3),.1)
    assert audit.continuous_resolution([large,large])['resolved']
    assert not audit.continuous_resolution([large,large*.5])['resolved']
    spread=large.copy();spread[2]=0.
    assert not audit.continuous_resolution([spread,spread])['resolved']


def synthetic_source(run,tmp_path):
    from embryo.regulation import RegulatoryNetwork
    c=dict(alpha=10.,K=.9,eta=.1,theta=.5,tau_g=.1,tau_f=.1,length_squared=.4531189267839659)
    equilibrium=RegulatoryNetwork(np.ones((1,1))).uniform()
    source=tmp_path/'source';folder=source/'h1201_control_fine';folder.mkdir(parents=True)
    root=tmp_path/'output';root.mkdir()
    event_times=np.arange(1,32)*.001;observation_times=np.linspace(0.,.032,161)
    ids=[0];vol=np.array([1.]);addresses={0:''};epochs=[];events=[];mechanics=[]
    for epoch in range(32):
        lo=0. if epoch==0 else event_times[epoch-1]
        hi=.032 if epoch==31 else event_times[epoch]
        mask=np.searchsorted(event_times,observation_times,side='right')==epoch
        times=np.unique(np.r_[lo,observation_times[mask],hi])
        epochs.append((times,ids.copy(),vol.copy(),addresses.copy()))
        if epoch==31:break
        parent=ids[0];children=[2*parent+1,2*parent+2];new_ids=ids[1:]+children
        T=np.zeros((len(ids)+1,len(ids)));T[:len(ids)-1,1:]=np.eye(len(ids)-1);T[-2:,0]=.5
        new_v=T@vol;before=equilibrium[:,None]*np.stack((vol,vol,.1*vol));after=before@T.T
        e=dict(time=hi,parent=parent,ids_before=ids.copy(),ids_after=new_ids,transfer=T.tolist(),
            volumes_before=vol.tolist(),volumes_after=new_v.tolist(),q_before=(.1*vol).tolist(),q_after=(.1*new_v).tolist(),
            u_before=(.05*vol).tolist(),u_after=(.05*new_v).tolist(),paths={'2':dict(before=[before.tolist()],after=[after.tolist()])})
        events.append(e)
        mechanics.append(dict(**{k:e[k] for k in ('time','parent','ids_before','ids_after','volumes_after')},
            children=children,parent_address=addresses[parent],child_addresses=[addresses[parent]+'0',addresses[parent]+'1']))
        address=addresses.pop(parent)
        addresses.update({children[0]:address+'0',children[1]:address+'1'})
        ids,vol=new_ids,new_v
    history=[];native={}
    for i,(times,ids,vol,addresses) in enumerate(epochs):
        n=len(ids);g=np.zeros((n,n))
        for j in range(n-1):g[j,j+1]=g[j+1,j]=.01
        native.update({f'times_{i}':times,f'ids_{i}':np.array(ids),f'volumes_{i}':np.tile(vol,(len(times),1)),f'graphs_{i}':np.tile(g,(len(times),1,1))})
    for t in observation_times:
        _,ids,vol,addresses=epochs[int(np.searchsorted(event_times,t,side='right'))]
        y=np.tile(equilibrium[:,None],(1,len(ids)));amount=y*np.stack((vol,vol,.1*vol))
        history.append(dict(time=t,ids=ids,addresses=[addresses[i] for i in ids],q=(.1*vol).tolist(),u=(.05*vol).tolist(),
            profiles={name:[0]*len(ids) for name in ('0.15/0.85','0.2/0.8','0.25/0.75')},
            paths={'2':dict(amounts=[amount.tolist()],concentrations=[y.tolist()])}))
    for name,data in [('history',history),('events',events),('mechanical-events',mechanics)]:
        (folder/(name+'.json')).write_text(json.dumps(data))
    np.savez(folder/'native-geometry.npz',**native)
    limits=dict(continuous_budget=1e-8,event_budget=1e-10,birth_log=1e-7,event_volume_adjustment=1e-7,online_reference_log=.001)
    (root/'protocol.json').write_text(json.dumps(dict(chemistry=c,limits=limits)))
    return source,root,events,mechanics


def test_worker_applies_one_impulse_and_retains_all_later_birth_maps(tmp_path,monkeypatch):
    run=load('run');source,root,events,mechanics=synthetic_source(run,tmp_path)
    monkeypatch.setattr(run.R,'SOURCE',source);monkeypatch.setattr(run,'ROOT',root)
    baseline=next(j for j in run.design() if j['key']=='fine_zero_Radau_tighter')
    perturbed=next(j for j in run.design() if j['key']=='fine_tiny_Radau_tighter')
    a=run.solve(baseline);b=run.solve(perturbed)
    assert a['passed'] and b['passed'] and b['matched_records']==223
    with np.load(root/baseline['key']/'native.npz') as zero,np.load(root/perturbed['key']/'native.npz') as tiny:
        np.testing.assert_array_equal(zero['amount_states_0'],tiny['amount_states_0'])
        for epoch in range(1,32):
            before=tiny[f'amount_states_{epoch-1}'][-1];n=epoch
            expected=np.r_[(before[:-3].reshape(3,n)@np.array(events[epoch-1]['transfer']).T).ravel(),before[-3:]]
            if epoch==1:
                delta=1e-6*expected[:2].sum()/2;expected[0]+=delta;expected[1]-=delta
            np.testing.assert_allclose(tiny[f'amount_states_{epoch}'][0],expected,rtol=0,atol=1e-15)
    # Exercise the separate saved-array auditor on a tiny synthetic full cohort.
    # Duplicate numerical records are fixtures, not additional solver validation.
    audit=load('review')
    monkeypatch.setattr(audit,'ROOT',root)
    fake_repo=tmp_path/'review-repo';(fake_repo/'docs').mkdir(parents=True)
    monkeypatch.setattr(audit,'REPO',fake_repo)
    fake_script=fake_repo/'review.py';shutil.copy2(HERE/'review.py',fake_script)
    monkeypatch.setattr(audit,'__file__',str(fake_script))
    shutil.copytree(source/'h1201_control_fine',source/'h1201_control_refined')
    records=[]
    for job in run.design():
        folder=tmp_path/'records'/job['key']
        source_result=a if job['arm']=='zero' else b
        shutil.copytree(root/source_result['job']['key'],folder)
        result=dict(source_result,job=job)
        (folder/'result.json').write_text(json.dumps(result))
        reused=job['arm']=='zero' and (job['level']=='reference' or job['clock']=='refined')
        records.append(dict(job=job,folder=str(folder),reused=reused))
    protocol=json.loads((root/'protocol.json').read_text())
    protocol.update(source=str(source),all_jobs=run.design(),pinned_sha256={},
        continuous_effect_floor=.01,uncertainty_multiplier=5.,onset_shift_floor=.30)
    protocol['limits'].update(solver_log=1e-5,chemical_distribution_log=.01,contrast_absolute=.005,relative_whole_amount=.005)
    (root/'protocol.json').write_text(json.dumps(protocol))
    (root/'collected.json').write_text(json.dumps(dict(records=records,protocol_sha256=run.R.sha(root/'protocol.json'))))
    audit.review()
    report=json.loads((root/'review.json').read_text())
    assert report['numerical_passed'] and len(report['comparisons'])==24
    # An incorrect but still conservative impulse must fail independent mapping,
    # even if its file digest is updated to match the corrupted saved output.
    wrong=next(r for r in records if r['job']['key']=='fine_tiny_BDF_reference')
    folder=Path(wrong['folder'])
    with np.load(folder/'native.npz') as z:arrays=dict(z)
    arrays['amount_states_1'][0,0]+=1e-5
    arrays['amount_states_1'][0,1]-=1e-5
    np.savez_compressed(folder/'native.npz',**arrays)
    result=json.loads((folder/'result.json').read_text())
    result['files']['native.npz']=run.R.sha(folder/'native.npz')
    (folder/'result.json').write_text(json.dumps(result))
    with pytest.raises(AssertionError):audit.review()
