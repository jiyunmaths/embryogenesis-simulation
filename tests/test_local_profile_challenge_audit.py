"""Manufactured independent checks; no scientific cohort outcomes are used."""
import copy
import json
from pathlib import Path

import numpy as np

from benchmarks.stage_response.local_profile_challenge_audit import (
    augmented_rates,bounds,cell_rates,digest_arrays,receptor_input,
    source,source_targets,outcomes,compare_output,
    collect_cases,numerical_reconstruction,response_rows,
)
from embryo.local_profile_challenge import Equations,readouts,response_rows as producer_rows,solve_case


def configuration(n=6,P=2):
    cfg=json.loads((Path(__file__).resolve().parents[1]/'docs/local_profile_challenge_protocol.json').read_text())
    cfg['cells']=n;cfg['populations']=P;cfg['capacities']=np.tile([.45,.55],n//2).tolist()
    return cfg


def test_independent_local_full_rhs_matches_producer_at_nonuniform_state():
    cfg=configuration();n=cfg['cells'];rng=np.random.default_rng(1903)
    y=np.zeros(7*n+2);y[:4*n]=(rng.uniform(.03,.9,(n,4))*bounds(cfg['parameters'])).ravel()
    y[4*n:5*n]=rng.uniform(.01,.15,n);gain=np.ones(n);gain[3]=.25;offset=np.zeros(n)
    expected=Equations(cfg,cfg['capacities']).rhs(y,gain,offset)
    actual=augmented_rates(cfg,y,gain*y[4*n:5*n]+offset)
    np.testing.assert_allclose(actual,expected,atol=4e-15,rtol=4e-15)


def test_only_selected_receptor_rate_changes_directly():
    cfg=configuration();n=cfg['cells'];x=np.tile([.5,1.,2.,.3],(n,1));F=np.linspace(.03,.09,n)
    y=np.r_[x.ravel(),F,np.zeros(2*n+2)]
    natural=augmented_rates(cfg,y,F)
    signal=receptor_input(cfg,'high_hold',np.array([0.]),F[None],2)[0]
    cue=augmented_rates(cfg,y,signal);changed=np.flatnonzero(cue!=natural)
    np.testing.assert_array_equal(changed,[4*2+3])
    # The changing receptor input does not directly add endogenous ligand mass.
    assert cue[-2]==natural[-2] and cue[-1]==natural[-1]


def test_local_ligand_is_conservative_with_capacity_weighted_budget():
    cfg=configuration();n=cfg['cells'];rng=np.random.default_rng(91)
    x=rng.uniform(.1,.8,(n,4))*bounds(cfg['parameters']);F=rng.uniform(.01,.15,n)
    y=np.r_[x.ravel(),F,np.zeros(2*n+2)];rate=augmented_rates(cfg,y,F)
    V=np.asarray(cfg['capacities'])
    np.testing.assert_allclose(V@rate[4*n:5*n],rate[-2]-rate[-1],atol=1e-16)
    np.testing.assert_allclose(rate[-2],V@source(cfg['ligand_parameters'],x[:,1]),atol=1e-16)
    np.testing.assert_array_equal(rate[5*n:7*n],x[:,:2].ravel())


def test_reception_is_right_continuous_and_target_local():
    cfg=configuration();F=np.full((3,6),.06);times=np.array([49.,50.,51.])
    low=receptor_input(cfg,'low_withdraw',times,F,3)
    np.testing.assert_allclose(low[:,3],[.015,.06,.06])
    np.testing.assert_array_equal(low[:,[0,1,2,4,5]],F[:,[0,1,2,4,5]])
    np.testing.assert_allclose(receptor_input(cfg,'high_hold',times,F,3)[:,3],.18)
    np.testing.assert_array_equal(receptor_input(cfg,'high_withdraw',times,F,-1),F)


def test_common_lowest_target_selection_does_not_average_source_states():
    cfg=configuration();B=bounds(cfg['parameters'])
    GN=np.tile(np.array([.4,.6]),(2,2,6,1))*B[:2]
    GN[:,0,2]=[.9*B[0],.05*B[1]];GN[:,0,4]=GN[:,0,2]
    GN[:,0,1]=[.05*B[0],.9*B[1]]
    GN[0,1,0]=[.9*B[0],.05*B[1]];GN[1,1,0]=[.05*B[0],.9*B[1]]
    codes,targets=source_targets(cfg,GN)
    np.testing.assert_array_equal(targets,[[2,-1],[1,-1]])
    assert codes[0,1,0]!=codes[1,1,0]


def test_prefix_digest_detects_values_times_shapes_and_dtype():
    a=np.arange(8,dtype=float).reshape(2,4)
    assert digest_arrays(a)==digest_arrays(a.copy())
    assert digest_arrays(a)!=digest_arrays(a.reshape(4,2))
    assert digest_arrays(a)!=digest_arrays(a.astype(np.float32))
    b=a.copy();b[0,0]=1e-20
    assert digest_arrays(a)!=digest_arrays(b)


def test_sparse_jacobian_matches_independent_complex_step_with_local_gain():
    cfg=configuration();n=cfg['cells'];rng=np.random.default_rng(813)
    y=np.r_[(rng.uniform(.1,.8,(n,4))*bounds(cfg['parameters'])).ravel(),
        rng.uniform(.02,.12,n),np.zeros(2*n+2)]
    for arm,target in [('low_hold',2),('high_hold',4),('sham',-1)]:
        gain=np.ones(n);offset=np.zeros(n)
        if arm.startswith('low'):gain[target]=cfg['low_gain']
        if arm.startswith('high'):offset[target]=cfg['high_offset']
        J=np.empty((len(y),len(y)))
        for k in range(len(y)):
            z=y.astype(complex);z[k]+=1e-28j
            J[:,k]=augmented_rates(cfg,z,gain*z[4*n:5*n]+offset).imag/1e-28
        actual=Equations(cfg,cfg['capacities']).jacobian(y,gain,offset).toarray()
        np.testing.assert_allclose(actual,J,atol=1e-13,rtol=2e-13)


def manufactured_readouts():
    cfg=configuration();B=bounds(cfg['parameters']);n=cfg['cells'];P=cfg['populations']
    donor=np.tile([.4,.6],(2,P,n,1))*B[:2]
    donor[:,0,0]=[.9*B[0],.05*B[1]];donor[:,0,1]=[.05*B[0],.9*B[1]]
    # The second preparation lacks a common source G target.
    donor[:,1,1]=[.05*B[0],.9*B[1]]
    codes,targets=source_targets(cfg,donor)
    initial=dict(donor_GN=donor,source_codes=codes,targets=targets,
        source_dt=np.array([.000625,.00125]),capacities=np.asarray(cfg['capacities']))
    windows=np.broadcast_to(donor[:,None,None,None],(2,2,3,5,P,n,2)).copy()
    # Low challenge switches then recovers; high remains opposite.
    windows[:,:,0,1,0,0]=[.05*B[0],.9*B[1]]
    windows[:,:,:,3,0,0]=[.05*B[0],.9*B[1]]
    windows[:,:,:,2,:,1]=[.9*B[0],.05*B[1]]
    windows[:,:,:,4,:,1]=[.9*B[0],.05*B[1]]
    # The coarse-source sham drifts: apparent return may not count recovery.
    windows[1,:,2,0,0,0]=[.4*B[0],.6*B[1]]
    raw=np.ones(windows.shape[:-1]+(4,));raw[...,:2]=windows
    signals=np.linspace(.02,.13,windows[...,0].size).reshape(windows.shape[:-1])
    return cfg,initial,windows,raw,signals


def test_full_readout_schema_matches_independent_equations_and_source_policy():
    cfg,initial,windows,raw,signals=manufactured_readouts();n=cfg['cells'];cache={}
    marks=[round(t/cfg['sample_interval']) for t in cfg['readout_times']]
    for ci in range(2):
        for mi,solver in enumerate(cfg['solvers']):
            for ai,arm in enumerate(cfg['arms']):
                for pi in range(cfg['populations']):
                    values=np.zeros((marks[-1]+1,7*n+2));values[marks,:4*n]=raw[ci,mi,:,ai,pi].reshape(3,4*n)
                    sig=np.zeros((marks[-1]+1,n));sig[marks]=signals[ci,mi,:,ai,pi]
                    cache[ci,pi,arm,solver]=dict(window_GN=windows[ci,mi,:,ai,pi],state=values,signal=sig)
    expected=outcomes(cfg,initial,windows,raw,signals);actual=readouts(cfg,initial,cache);checks=[]
    compare_output(lambda name,value,limit=0:checks.append((name,value<=limit)), 'readouts',actual,expected)
    assert all(v for k,v in checks),[k for k,v in checks if not v]
    recovered=np.asarray(expected['recovered']);assert recovered[0,:,0,0].all() and not recovered[1,:,0,0].any()
    assert not np.asarray(expected['robust']['recovered_both']).any()
    assert np.asarray(expected['source_sensitive'])[:,0,0].all()
    assert np.asarray(expected['ineligible'])[:,:,0,1].all()
    assert expected['target_GN'][0][0][0][0][0][1]==[None,None]
    compare_output(lambda name,value,limit=0:checks.append((name,value<=limit)),
        'rows',producer_rows(cfg,actual),list(response_rows(cfg,expected)))
    assert all(v for k,v in checks),[k for k,v in checks if not v]


def test_reported_null_and_false_count_cannot_pass_independent_comparison():
    checks=[];check=lambda name,value,limit=0:checks.append(value<=limit)
    compare_output(check,'null',0.,None);assert checks==[False]
    checks.clear();compare_output(check,'count',4,3);assert checks==[False]


def test_entire_manufactured_case_schema_and_numerical_mirror(tmp_path):
    from benchmarks.stage_response.local_profile_challenge import summarize
    cfg=configuration();cfg.update(duration=.3,pulse_end=.1,readout_times=[.1,.2,.3],readout_window=.05,sample_interval=.05)
    n=cfg['cells'];P=cfg['populations'];rng=np.random.default_rng(342)
    x=rng.uniform(.15,.7,(2,P,n,4))*bounds(cfg['parameters'])
    donor=x[...,:2].copy();B=bounds(cfg['parameters'])
    donor[:,0,0]=[.9*B[0],.05*B[1]];donor[:,0,1]=[.05*B[0],.9*B[1]]
    codes,targets=source_targets(cfg,donor);F=rng.uniform(.03,.09,(2,P,n));V=np.asarray(cfg['capacities'])
    initial=dict(x=x,F=F,production=np.zeros((2,P)),degradation=np.zeros((2,P)),initial_total=F[0]@V,
        capacities=V,donor_GN=donor,source_codes=codes,targets=targets,source_dt=np.array([.000625,.00125]))
    # Both clocks need the same original budget origin, but remain distinct states.
    initial['production'][1]=F[1]@V-initial['initial_total'];initial['degradation'][:]=.1
    initial['production']+=.1
    (tmp_path/'cases').mkdir();cache={}
    for ci in range(2):
        for pi in range(P):
            for arm in cfg['arms']:
                for solver in cfg['solvers']:
                    data,_=solve_case(cfg,initial,ci,pi,arm,solver);cache[ci,pi,arm,solver]=data
                    np.savez_compressed(tmp_path/'cases'/f'c{ci}-{pi:02d}-{arm}-{solver}.npz',**data)
    checks=[];check=lambda name,value,limit=0:checks.append((name,value<=limit))
    collected=collect_cases(cfg,initial,tmp_path,check)
    assert all(v for k,v in checks),[k for k,v in checks if not v]
    own=outcomes(cfg,initial,collected['windows'],collected['raw'],collected['signal'])
    produced=summarize(cfg,initial,cache)
    compare_output(check,'readouts',produced['readouts'],own)
    rows,robust=response_rows(cfg,own)
    compare_output(check,'rows',produced['rows'],rows);compare_output(check,'robust_rows',produced['robust_rows'],robust)
    mirrored={v['name']:v for v in numerical_reconstruction(cfg,collected,own)}
    actual={v['name']:v for v in produced['numerical_checks']}
    compare_output(check,'numeric',actual,mirrored)
    assert all(v for k,v in checks),[k for k,v in checks if not v]
    # Altering a claimed efficacy count is detected independently of path gates.
    corrupt=copy.deepcopy(rows);corrupt[0]['effective_count']+=1;checks.clear()
    compare_output(check,'rows',corrupt,rows);assert any(not v for k,v in checks)
