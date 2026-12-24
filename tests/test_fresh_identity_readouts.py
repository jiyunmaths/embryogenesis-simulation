import copy
import json
from pathlib import Path

import numpy as np

from benchmarks.stage_response.fresh_identity_readouts import (
    extract_initial, family_observations, formation_readouts, garden_readouts)


REPO=Path(__file__).resolve().parents[1]


def config():
    cfg=json.loads((REPO/'docs/fresh_identity_protocol.json').read_text())
    cfg['formation']['cells']=4;cfg['formation']['populations']=2
    cfg['garden']['cells']=4;cfg['garden']['populations']=2
    return cfg


def certificate():
    return json.loads((REPO/'docs/fresh_identity_precheck.json').read_text())


def formation_fixture(cfg):
    cert=certificate();x=np.array([cert['root_certificates']['common/'+p]['state'] for p in ['G','G','N','N']])
    raw=np.broadcast_to(x,(2,201,2,2,4,4)).copy()
    raw[:,:,1]=cfg['initial_cell']
    windows=np.broadcast_to(raw[:,200,None,:,:,:,:2],(2,3,2,2,4,2)).copy()
    F=np.full(raw.shape[:-1],cfg['common_signal'])
    return dict(state=raw,ligand=F,window_GN=windows,dt=np.array([.000625,.00125]),
        production=np.zeros((2,201,2,2)),degradation=np.zeros((2,201,2,2)))


def fake_case(cfg,source_codes,context,count,naive=False):
    cert=certificate();codes=np.asarray(source_codes)
    out={};B=np.array([2.202,1.856,5.6,1.]);m=len(codes)
    for wi,time in enumerate(cfg['garden']['readout_times']):
        gen=(0 if wi==0 else 1 if wi==1 else 2) if count=='divided' else 0
        r=2**gen;ancestor=np.repeat(np.arange(m),r)
        V=np.tile(np.array([.45,.55]),m) if gen==1 else np.ones(m) if gen==0 else np.tile(np.array([.45**2,.45*.55,.55*.45,.55**2]),m)
        origin=np.zeros((len(V),3));x=[]
        for a in ancestor:
            profile='G' if codes[a]==1 else 'N'
            use_context=context if wi in [0,1] else 'common'
            if naive:
                profile='N' if context=='low' else 'G' if context=='high' else 'C'
                use_context='common' if profile=='C' or wi>=2 else context
            state=np.asarray(cert['root_certificates'][use_context+'/'+profile]['state'])
            x.append(state)
        x=np.array(x);origin[:]=np.maximum(np.asarray([cert['root_certificates']['common/'+('G' if q==1 else 'N')]['state'][:3] for q in codes])[ancestor]/r,1e-10)
        n=len(x);state=np.zeros(15*n);state[:4*n]=x.ravel();state[7*n:10*n]=(origin*20).ravel()
        out.update({f'w{wi}_GN':x[:,:2].copy(),f'w{wi}_GNRE':x,
            f'w{wi}_ancestor':ancestor,f'w{wi}_capacities':V,f'w{wi}_GNR_origin':origin,
            f'w{wi}_state':state})
    return out


def test_every_source_cell_and_clock_is_preserved_without_selection():
    cfg=config();f=formation_fixture(cfg);f['state'][1,200,0,1,3,0]+=.003
    initial=extract_initial(cfg,f)
    assert initial['x'].shape==(2,2,4,4)
    assert np.array_equal(initial['x'],f['state'][:,-1,0])
    assert np.array_equal(initial['F'],f['ligand'][:,-1,0])
    assert initial['stable_codes'].tolist()==[[[1,1,0,0],[1,1,0,0]]]*2
    obs=formation_readouts(cfg,f)
    assert obs['rows'][0]['retained_opposing_count']==2
    assert obs['rows'][1]['retained_opposing_count']==0


def test_late_formation_and_source_alternatives_are_not_stable_origin_winners():
    cfg=config();f=formation_fixture(cfg)
    f['window_GN'][0,0,0,0,0]=cfg['initial_cell'][:2]
    f['window_GN'][1,1,0,1,0]=cfg['initial_cell'][:2]
    obs=formation_readouts(cfg,f)
    assert obs['stable_codes'][0,0,0]==-1
    assert obs['stable_codes'][1,1,0]==-1
    assert len(obs['individual_source_band_mismatches'])==2
    assert obs['late_opposing_formation'][0,0]
    assert not obs['retained_opposing'][0,0,0]


def test_one_failed_descendant_cannot_hide_behind_family_mean():
    cfg=config();codes=np.array([1,1,0,0]);p=certificate()
    case=fake_case(cfg,codes,'low','divided')
    ud=fake_case(cfg,codes,'low','undivided');common=fake_case(cfg,codes,'common','divided')
    obs=family_observations(cfg,codes,case,ud,common,p)
    assert obs['inheritance'].all() and obs['return_to_common'].all()
    assert obs['effective_displacement'][:2].all()
    case['w2_GN'][0]=p['root_certificates']['common/N']['state'][:2]
    obs=family_observations(cfg,codes,case,ud,common,p)
    assert not obs['band_retention'][0]
    assert not obs['inheritance'][0]
    assert obs['band_retention'][1:].all()


def save_fake_cases(root,cfg,initial):
    (root/'cases').mkdir()
    for solver in cfg['garden']['solvers']:
        for context in cfg['garden']['contexts']:
            for count in cfg['garden']['counts']:
                np.savez(root/'cases'/f'naive-{context}-{count}-{solver}.npz',
                    **fake_case(cfg,np.array([1,1,0,0]),context,count,naive=True))
                for ci in range(2):
                    for pi in range(2):
                        np.savez(root/'cases'/f'c{ci}-{pi:02d}-{context}-{count}-{solver}.npz',
                            **fake_case(cfg,initial['stable_codes'][ci,pi],context,count))


def test_full_cohort_denominator_and_naive_instruction_gate(tmp_path):
    cfg=config();initial=extract_initial(cfg,formation_fixture(cfg));save_fake_cases(tmp_path,cfg,initial)
    result=garden_readouts(cfg,initial,tmp_path,certificate())
    assert result['strong_flags'].all()
    assert result['solver_decision_disagreements']==0
    assert result['robust_rows'][0]['strongest_both_source_count']==2
    assert result['robust_rows'][0]['all_preparations']==2
    assert not result['robust_rows'][0]['evidence_floor_met']
    # A formation failure stays in the unconditional denominator.
    initial['formation_opposing'][:,1]=False
    result=garden_readouts(cfg,initial,tmp_path,certificate())
    assert result['robust_rows'][0]['strongest_both_source_count']==1
    assert result['robust_rows'][0]['all_preparations']==2
    # Undivided naive low controls must actually choose N, not just receive low input.
    for solver in cfg['garden']['solvers']:
        bad=fake_case(cfg,np.array([1,1,0,0]),'common','undivided',naive=True)
        np.savez(tmp_path/'cases'/f'naive-low-undivided-{solver}.npz',**bad)
    result=garden_readouts(cfg,initial,tmp_path,certificate())
    assert not result['strong_flags'].any()
    assert not any(result['naive_instruction'].values())


def test_source_and_solver_decision_mismatches_remain_visible(tmp_path):
    cfg=config();initial=extract_initial(cfg,formation_fixture(cfg));save_fake_cases(tmp_path,cfg,initial)
    file=tmp_path/'cases/c0-00-low-divided-BDF.npz'
    with np.load(file) as data:case=dict(data)
    case['w3_GNRE'][0]=certificate()['root_certificates']['common/N']['state']
    np.savez(file,**case)
    result=garden_readouts(cfg,initial,tmp_path,certificate())
    assert result['solver_decision_disagreements']>0
    assert result['source_strong_mismatches']
    assert result['source_family_mismatches']
