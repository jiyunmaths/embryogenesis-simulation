import copy
import json
from pathlib import Path

import numpy as np
import pytest
from numpy.testing import assert_allclose,assert_array_equal

from benchmarks.stage_response import identity_feedback_recovery_audit as audit


def config(stage='recovery'):
    p=json.loads(Path('docs/identity_feedback_recovery_protocol.json').read_text())
    return dict(p[stage],**{k:p[k] for k in ['parameters','ligand_parameters','initial_cell','common_signal']},limits=p[stage+'_limits'])


def test_pair_uncertainty_uses_twelve_clusters_and_rejects_overlapping_mapping():
    a=np.tile([1,0],12);b=np.zeros(24);r=audit.cluster_effect(a,b,np.arange(24)//2)
    assert r['paired_mean']==.5 and r['pair_cluster_SE']==0 and r['resolved']
    assert len(r['pair_mean_differences'])==12 and len(r['receiver_differences'])==24
    with pytest.raises(ValueError):audit.cluster_effect(a,b,np.arange(24))
    r=audit.cluster_effect(np.r_[np.ones(6),np.zeros(18)],b,np.arange(24)//2)
    assert not r['resolved']  #25 percentage points alone does not meet uncertainty rule.


def test_distinct_receptor_signal_does_not_replace_physical_ligand_law():
    cfg=config('history_replay');x=np.broadcast_to(cfg['initial_cell'],(2,4,4)).copy();F=np.full((2,4),cfg['common_signal'])
    a,Fa=audit.replay_step(cfg,x,F,F,.001,np.zeros((2,4,3)),False)
    b,Fb=audit.replay_step(cfg,x,F,np.full_like(F,.25),.001,np.zeros((2,4,3)),False)
    assert_array_equal(Fa,Fb);assert not np.array_equal(a,b)
    assert_array_equal(x,np.broadcast_to(cfg['initial_cell'],x.shape))


def manufactured_prefix():
    cfg=config();B=audit.bounds(cfg['parameters']);n=4;V=np.ones(n)*.5
    x=np.array([[.95,.05],[.95,.05],[.05,.95],[.05,.95]])*B[:2]
    y=np.zeros(16*n);y[:4*n]=np.c_[x,np.ones(n),np.full(n,.2)].ravel();y[4*n:5*n]=.06
    meta=dict(capacities=V,ancestor=np.repeat(np.arange(2),2),path=np.tile(['0','1'],2),parent_index=np.repeat(np.arange(2),2),
        generation=np.ones(n,int),GNR_origin=V[:,None]*y[:4*n].reshape(n,4)[:,:3],F_origin=.06*V)
    a=y.copy();b=y.copy();a[5*n:7*n]=65*x.ravel();b[5*n:7*n]=75*x.ravel()
    source=dict(phase1_capacities=V,phase1_times=np.array([65.,75.]),phase1_state=np.stack([a,b]),
        phase2_state=np.stack([y,y]),w1_GN=x.copy(),w1_ancestor=meta['ancestor'])
    source.update({'phase2_'+k:v for k,v in meta.items()})
    return cfg,source


def test_checkpoint_tracks_actual_amount_and_birth_preserves_all_amounts():
    cfg,data=manufactured_prefix();y,meta=audit.checkpoint(data);n=len(meta['capacities'])
    assert_array_equal(meta['recovery_GNR_origin'],meta['capacities'][:,None]*y[:4*n].reshape(n,4)[:,:3])
    z,child=audit.birth_map(cfg,y,meta);nn=2*n
    assert_allclose((child['capacities'][:,None]*z[:4*nn].reshape(nn,4)[:,:3]).reshape(n,2,3).sum(1),meta['recovery_GNR_origin'])
    assert_allclose(child['recovery_GNR_origin'].reshape(n,2,3).sum(1),meta['recovery_GNR_origin'])
    assert_array_equal(child['recovery_parent_index'],np.repeat(np.arange(n),2))
    assert_array_equal(z[4*nn:5*nn],np.repeat(y[4*n:5*n],2))


def test_eligibility_requires_prefix_loss_but_not_future_recovery():
    cfg,native=manufactured_prefix();challenge=copy.deepcopy(native);B=audit.bounds(cfg['parameters'])
    challenge['w1_GN'][:2]=[[.5*B[0],.5*B[1]],[.82*B[0],.05*B[1]]]
    out=audit.prefix_observations(cfg,np.array([1,0]),challenge,native)
    assert out['eligible'][0] and not out['eligible_all_loss'][0]
    assert not out['eligible'][1]
    wrong=copy.deepcopy(native);wrong['w1_GN'][1]=B[:2]*.5
    assert not audit.prefix_observations(cfg,np.array([1,0]),challenge,wrong)['eligible'][0]


def test_recovery_conditional_units_and_empty_risk_are_explicit():
    f=np.zeros((2,2,6,24),bool);r=np.zeros((2,2,24),bool);r[:,:,:7]=True;f[:,:,0,:3]=True
    out=audit.recovery_effects(f,r,['BDF','Radau'],24)
    first=out['paired_effects'][0];all24=next(x for x in out['paired_effects'] if x['analysis']=='all24_secondary')
    assert first['effect_units']==7 and first['paired_mean']==3/7 and first['resolved']
    assert all24['paired_mean']==3/24 and not all24['resolved']
    empty=audit.recovery_effects(f,np.zeros_like(r),['BDF','Radau'],24)['paired_effects'][0]
    assert empty['paired_mean'] is empty['paired_SE'] is None and not empty['estimable']


def test_reordered_contact_graph_stays_conservative_after_birth():
    cfg,prefix=manufactured_prefix();cfg['permutation']=[1,0];y,m=audit.checkpoint(prefix)
    _,m=audit.birth_map(cfg,y,m);g=audit.reordered_geometry(cfg,m,True)
    assert_allclose(g['K'].sum(0),0,atol=1e-15)
    assert_allclose(g['K'],g['K'].T,atol=0)
    assert_allclose(m['capacities']@g['laplacian'],0,atol=1e-15)


def test_saved_rate_budget_derivatives_are_conservative():
    cfg,prefix=manufactured_prefix();cfg['permutation']=[1,0];y,m=audit.checkpoint(prefix);n=len(m['capacities']);V=m['capacities']
    g=audit.reordered_geometry(cfg,m,False);f=audit.recovery_rates(cfg,y,V,g['K'])
    dx=f[:4*n].reshape(n,4);P=f[7*n:10*n].reshape(n,3);D=f[10*n:13*n].reshape(n,3)
    assert_allclose(V[:,None]*dx[:,:3],P-D)
    assert_allclose(V*f[4*n:5*n],f[13*n:14*n]-f[14*n:15*n]+f[15*n:16*n])
    assert abs(f[15*n:16*n].sum())<1e-15


def test_strict_return_is_recovery_not_retention_and_uses_actual_new_production():
    cfg,prefix=manufactured_prefix();y,m=audit.checkpoint(prefix);n=len(m['capacities']);B=audit.bounds(cfg['parameters'])
    x=y[:4*n].reshape(n,4);base=dict(GN=x[:,:2],GNRE=x,**m)
    lost=copy.deepcopy(base);lost['GN']=np.full((n,2),.5)*B[:2]
    final=y.copy();final[7*n:10*n]=(11*m['recovery_GNR_origin']).ravel()
    case=dict(windows=[lost,copy.deepcopy(base),copy.deepcopy(base)],final_state=final,phase4_initial=y,phase4_meta=m)
    sham=dict(windows=[base,copy.deepcopy(base),copy.deepcopy(base)])
    flags,d,r100,r125=audit.family_return(cfg,1,0,case,sham)
    assert flags['regenerated_return'] and not flags['retained_through_challenge'] and r100==11 and r125==11
    sham['windows'][2]['GNRE'][0,0]+=.2*B[0]
    assert not audit.family_return(cfg,1,0,case,sham)[0]['return_to_native']
    case['final_state'][7*n:10*n]=0
    assert not audit.family_return(cfg,1,0,case,dict(windows=[base,base,base]))[0]['regenerated_return']


def test_both_reported_scientific_count_tampers_are_rejected():
    expected={'history_replay':{'observations':{'cross_replay':{'rows':[{'retained_opposing_count':3}]}}},
              'recovery':{'robust_rows':[{'both_source_solver_count':2}]}}
    for stage,path in [('history_replay',['observations','cross_replay','rows',0,'retained_opposing_count']),
                       ('recovery',['robust_rows',0,'both_source_solver_count'])]:
        changed=copy.deepcopy(expected[stage]);target=changed
        for key in path[:-1]:target=target[key]
        target[path[-1]]+=1
        book=audit.CheckBook();audit.compare(book,stage+'/reported',changed,expected[stage])
        assert not book.receipt()['passed']
        assert any(str(path[-1]) in r['name'] for r in book.receipt()['failed_checks'])


def test_failed_stage_does_not_prevent_independent_second_stage_audit(tmp_path,monkeypatch):
    cfg={'version':'manufactured','scope':'test'}
    (tmp_path/'registration.json').write_text(json.dumps(cfg))
    (tmp_path/'result.json').write_text(json.dumps(dict(version='manufactured',complete=False,numerical_pass=False,
        stages={'history_replay':{'complete':False,'numerical_pass':False},'recovery':{'complete':True,'numerical_pass':True}},
        registration_sha256=audit.sha(tmp_path/'registration.json'),source_count=32,new_chemical_preparations=0,new_developmental_histories=0)))
    monkeypatch.setattr(audit,'provenance',lambda *a:dict(source_count=32))
    def broken(*args):raise KeyError('manufactured malformed first stage')
    seen=[]
    def good(*args):seen.append(True);return dict(complete=True,producer_pass=True)
    monkeypatch.setattr(audit,'audit_history_stage',broken);monkeypatch.setattr(audit,'audit_recovery_stage',good)
    receipt=audit.audit(tmp_path)
    assert seen and not receipt['qualified'] and receipt['stages']['recovery']['qualified']
    assert not receipt['stages']['history_replay']['qualified']


def test_manufactured_formation_stage_and_real_count_tamper(tmp_path,monkeypatch):
    from tests.test_formation_history_replay import fixture
    from tests.test_communication_formation_readouts import InlinePool
    from embryo.communication_formation import simulate as parent_simulate
    from benchmarks.stage_response.communication_formation import homogeneous_reference
    from benchmarks.stage_response import formation_history_replay as producer
    cfg,batch=fixture();cfg.update(populations=4,permutation=[1,0,3,2],pair_ids=[0,0,1,1])
    batch=dict(batch,ids=[0,1,2,3]);cfg['batches']=[batch]
    fresh=tmp_path/'fresh';comm=tmp_path/'communication';fresh.mkdir();(comm/'formation').mkdir(parents=True)
    np.savez_compressed(fresh/'formation.npz',**parent_simulate(cfg,batch,'shared'))
    np.savez_compressed(comm/'formation/common.npz',**parent_simulate(cfg,batch,'common'))
    hashes={'formation/common.npz':audit.sha(comm/'formation/common.npz')}
    for method in ['BDF','Radau']:
        name=f'formation/reference-shared-{method}.npz'
        np.savez_compressed(comm/name,**homogeneous_reference(cfg,'shared',method));hashes[name]=audit.sha(comm/name)
    refs={'fresh':dict(root=str(fresh),hashes={'formation.npz':audit.sha(fresh/'formation.npz')}),
          'communication':dict(root=str(comm),hashes=hashes)}
    p=json.loads(Path('docs/identity_feedback_recovery_protocol.json').read_text())
    cfg.update(limits=p['history_replay_limits'],references=refs,workers=1)
    monkeypatch.setattr(producer,'ProcessPoolExecutor',InlinePool)
    root=tmp_path/'new';result=producer.produce_stage(cfg,root)
    assert result['complete'] and result['numerical_pass']
    protocol=dict(p,history_replay=cfg,references=refs)
    book=audit.CheckBook();audit.audit_history_stage(protocol,root,book)
    assert book.receipt()['passed'],book.receipt()['failed_checks'][:5]
    # A real producer receipt is independently rebuilt before and after a lie.
    result['observations']['cross_replay']['rows'][0]['retained_opposing_count']+=1
    (root/'history_replay/result.json').write_text(json.dumps(audit.clean(result)))
    book=audit.CheckBook();audit.audit_history_stage(protocol,root,book)
    assert any('retained_opposing_count' in x['name'] for x in book.receipt()['failed_checks'])
