"""Manufactured timing arrays with known events; not scientific trajectories."""
import json
import os
import subprocess
import sys

import numpy as np

from benchmarks.stage_response import noise_transition_timing as tt
from benchmarks.stage_response.noise_transition_timing_audit import audit,event

CFG=json.loads((tt.REPO/'docs/noise_transition_timing_protocol.json').read_text())


def test_interval_and_confirmation_are_distinct():
    t=np.arange(100.,112.)
    e=tt.first_event(t,[False]*3+[True]*9,5)
    assert e==dict(status='observed',lower=102.,upper=103.,confirmed=107.)


def test_short_transient_does_not_count_and_initial_run_is_censored():
    t=np.arange(10.)
    assert tt.first_event(t,[False,True,True,False,True,True,True,True,True,True],5)['upper']==4.
    assert tt.first_event(t,np.ones(10,bool),5)['status']=='left_censored'
    assert tt.first_event(t,[False]*8+[True]*2,5)==dict(status='right_censored',lower=5.,upper=None,confirmed=None)


def test_plain_loop_reader_matches_vectorized_events_on_manufactured_masks():
    rng=np.random.default_rng(1);times=np.arange(30.)
    for dwell in (1,3,5,10):
        for _ in range(30):
            mask=rng.random(30)>.3
            assert tt.first_event(times,mask,dwell)==event(times,mask,dwell)


def test_joint_order_uses_union_and_retains_ambiguity():
    e=lambda lo,hi:dict(status='observed',lower=lo,upper=hi,confirmed=hi+4)
    assert tt.ordering([e(1,2),e(2,3)],[e(3,4),e(4,5)])['order']=='A_before_B'
    assert tt.ordering([e(1,2),e(4,5)],[e(3,4),e(3,4)])['order']=='overlap'
    right=dict(status='right_censored',lower=20.,upper=None,confirmed=None)
    assert tt.ordering([e(1,2),right],[e(3,4),e(3,4)])['order']=='step_status_disagreement'
    assert tt.ordering([right,right],[e(3,4),e(3,4)])['order']=='censored'


def manufactured_parent(tmp_path):
    parent=tmp_path/'parent';parent.mkdir()
    pcfg=dict(parameters=dict(vsg1=1.202,vsg2=1.,kdg=1.,vsn1=.856,vsn2=1.,kdn=1.),
              ligand_parameters=dict(vsf=.6,Kaf=5.,z=4.,basal=0.,kdf=.0825),
              edge_conductance=.0825,insertion_time=100.,omega_levels=[300,100],topologies=['enclosed','one_side'])
    P,n=3,8;times=np.arange(101.,125.)
    initial=dict(ids=np.arange(P),sites=np.tile([2,5,0],(2,P,1)))
    initial['ref_x']=np.zeros((2,2,2,P,n,4));initial['ref_x'][...]=[.01,1.8,.2,.2]
    initial['ref_F']=np.full((2,2,2,P,n),.08)
    initial['ref_left']=np.broadcast_to(np.roll(np.arange(n),1),initial['ref_F'].shape).copy()
    initial['ref_right']=np.broadcast_to(np.roll(np.arange(n),-1),initial['ref_F'].shape).copy()
    initial['ref_alive']=np.ones(initial['ref_F'].shape,bool)
    initial['probe_x']=np.full((2,2,2,2,P,4),0.);initial['probe_x'][...]=[.01,1.8,.2,.2]
    for resolution in ('h2','h4'):
        ref=dict(times=times,initial_state=initial['ref_x'],state=np.broadcast_to(initial['ref_x'],(len(times),)+initial['ref_x'].shape).copy(),
                 ligand=np.broadcast_to(initial['ref_F'],(len(times),)+initial['ref_F'].shape).copy())
        probe=dict(times=times,initial_state=initial['probe_x'],state=np.broadcast_to(initial['probe_x'],(len(times),)+initial['probe_x'].shape).copy())
        for li in range(2):
            for q in range(P):
                h=initial['sites'][li,q,0]
                if q!=1:ref['state'][times>=112,0,li,0,q,h,:2]=[.8,1.]
                ref['ligand'][times>=108,0,li,0,q,h]=.09
                ref['ligand'][times>=118,0,li,0,q,h]=.06
                onset=117 if resolution=='h2' else 116
                if q!=2:probe['state'][times>=onset,0,1,li,0,q,:2]=[2.1,.05]
        probe['input']=np.empty((len(times),2,2,2,P))
        for li in range(2):
            for q in range(P):probe['input'][:,:,li,:,q]=ref['ligand'][:,:,li,:,q,initial['sites'][li,q,0]]
        np.savez_compressed(parent/(resolution+'-reference.npz'),**ref)
        np.savez_compressed(parent/(resolution+'-probe.npz'),**probe)
    np.savez_compressed(parent/'initial.npz',**initial)
    tt.write_json(parent/'registration.json',pcfg);tt.write_json(parent/'result.json',dict(manufactured_fixture=True))
    tt.write_json(parent/'independent_audit.json',dict(manufactured_fixture=True))
    tt.write_json(parent/'verification.json',dict(complete=True,numerical_pass=True,independent_audit_passed=True,manufactured_fixture=True))
    cfg=dict(CFG,parent=dict(root=str(parent),hashes={p.name:tt.sha(p) for p in parent.iterdir()}))
    protocol=tmp_path/'protocol.json';tt.write_json(protocol,cfg)
    return protocol,parent,initial


def test_manufactured_extraction_rates_and_phase_windows(tmp_path):
    protocol,parent,initial=manufactured_parent(tmp_path);pcfg=json.loads((parent/'registration.json').read_text())
    data=tt.prepare(pcfg,initial,dict(np.load(parent/'h4-reference.npz')),dict(np.load(parent/'h4-probe.npz')))
    assert data['hosts'].shape==(25,2,2,2,3,4)
    assert data['times'][0]==100.
    rows=tt.records(CFG,pcfg,initial,data,'h4')
    row=next(r for r in rows if r['setting']=='primary' and r['omega']==300 and r['topology']=='enclosed' and r['population_id']==0)
    assert row['events']['input_history_divergence']['upper']==108.
    assert row['events']['donor_noisy_exit']['upper']==112.
    assert row['events']['probe_noisy_input_noise_off_exit']['upper']==116.
    assert row['events']['input_drop']['upper']==118.
    assert row['phase']['available'] and row['phase']['before_times']==list(np.arange(102.,112.))
    assert np.allclose(data['quantities']['total_rate'],data['quantities']['secretion']+data['quantities']['loss_rate']+data['quantities']['exchange_rate'])


def test_complete_reader_and_exports_reconstruct_manufactured_data(tmp_path):
    protocol,parent,initial=manufactured_parent(tmp_path);root=tmp_path/'analysis'
    result=tt.run(protocol,root);a=audit(root)
    assert a['passed'],a['failures']
    summary=next(r for r in result['summary'] if r['setting']=='primary' and r['omega']==300 and r['topology']=='enclosed' and r['comparison']=='donor_vs_probe')
    assert summary['counts']['A_before_B']==1 and summary['counts']['censored']==2
    assert summary['median_lag']==4.5


def test_reader_rejects_fabricated_event(tmp_path):
    protocol,parent,initial=manufactured_parent(tmp_path);root=tmp_path/'analysis';r=tt.run(protocol,root)
    r['rows'][0]['events']['donor_noisy_exit']['upper']=105.
    tt.write_json(root/'result.json',r)
    a=audit(root);assert not a['passed']


def test_reader_rejects_changed_csv(tmp_path):
    protocol,parent,initial=manufactured_parent(tmp_path);root=tmp_path/'analysis';tt.run(protocol,root)
    with (root/'events.csv').open('a') as f:f.write('unexpected\n')
    a=audit(root);assert not a['passed'] and 'CSV/events.csv' in a['failures']


def test_parent_change_is_rejected_before_calculation(tmp_path):
    import pytest
    protocol,parent,initial=manufactured_parent(tmp_path)
    (parent/'result.json').write_text('{}')
    with pytest.raises(ValueError,match='Changed parent'):tt.run(protocol,tmp_path/'analysis')


def test_full_manufactured_driver_finishes_without_integrations(tmp_path):
    protocol,parent,initial=manufactured_parent(tmp_path);root=tmp_path/'analysis'
    env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1')
    proc=subprocess.run([sys.executable,'-m','benchmarks.stage_response.noise_transition_timing_execute','--protocol',str(protocol),'--output',str(root)],
                        cwd=tt.REPO,env=env,capture_output=True,text=True,timeout=90)
    assert proc.returncode==0,proc.stdout+proc.stderr
    v=json.loads((root/'verification.json').read_text());assert v['complete'] and v['new_integrations']==0 and v['independent_audit_passed']
    assert (root/'noise-transition-timing-trace.png').exists()
