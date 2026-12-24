"""Manufactured controls and audit fixtures, not mechanism-study outcomes."""
import json
import os
import subprocess
import sys

import numpy as np

from benchmarks.stage_response import noise_enclosure_mechanism as mm
from benchmarks.stage_response.noise_enclosure_mechanism_audit import audit
from benchmarks.stage_response.noise_enclosure_numerics import initial_state
from embryo.noise_ring_removal import step as legacy_step

CFG=json.loads((mm.REPO/'docs/noise_enclosure_mechanism_protocol.json').read_text())


def fixture():
    cfg=dict(CFG,cells=6,populations=3,subset_size=3,insertion_time=0.,duration=2.,
             readout_times=[1.,2.],readout_window=.5)
    pre=np.empty((2,3,6,4));pre[...] = [.8,1.2,1.,.3]
    pre[:,:,2]=[.01,1.8,.2,.2]
    parent0=dict(sites=np.tile([2,4,0],(2,3,1)),prep_state=pre,prep_ligand=np.full((2,3,6),.066))
    parent=initial_state(cfg,parent0,np.arange(3))
    return cfg,parent,mm.make_initial(cfg,parent)


def test_exact_common_starts_and_branch_mapping():
    cfg,parent,init=fixture()
    assert np.array_equal(init['x'][0],init['x'][1])
    assert np.array_equal(init['F'][0],init['F'][1])
    for c in range(2):
        for b,source in enumerate(cfg['branch_parent']):
            for key in ('x','F','alive','left','right'):
                assert np.array_equal(init[key][c,:,b],parent[key][:,source])


def test_receptor_input_changes_only_target_and_uses_same_noise_condition():
    cfg,parent,init=fixture()
    F=np.arange(init['F'].size,dtype=float).reshape(init['F'].shape)/1000
    S,signal=mm.receptor_input(F,init['sites'],cfg['input_donor'])
    assert not np.array_equal(S,F)
    for c in range(2):
        for li in range(2):
            for b,donor in enumerate(cfg['input_donor']):
                for q in range(3):
                    h=init['sites'][li,q,0]
                    expected=F[c,li,b,q].copy()
                    expected[h]=F[c,li,b if donor<0 else donor,q,h]
                    assert np.array_equal(S[c,li,b,q],expected)
                    assert signal[c,li,b,q]==expected[h]
    assert np.array_equal(F,np.arange(init['F'].size).reshape(F.shape)/1000)


def test_natural_noise_on_step_matches_historical_kernel():
    cfg,parent,init=fixture();rng=np.random.default_rng(2)
    ev=mm.MechanismEvolution(cfg,init,2);xi=rng.standard_normal((3,8,3))
    x,F=legacy_step(cfg,parent['x'],parent['F'],(parent['left'],parent['right']),
                    (1/np.array(cfg['omega_levels']))[:,None,None,None],ev.dt,xi)
    ev.step(xi)
    assert np.array_equal(ev.x[0,:,:4],x)
    assert np.array_equal(ev.F[0,:,:4],F)


def test_noise_off_is_independent_of_future_draws_and_shams_are_exact():
    cfg,parent,init=fixture()
    a=mm.MechanismEvolution(cfg,init,2);b=mm.MechanismEvolution(cfg,init,2)
    rng=np.random.default_rng(3)
    for _ in range(12):
        a.step(rng.standard_normal((3,8,3)))
        b.step(rng.standard_normal((3,8,3)))
    assert np.array_equal(a.x[1],b.x[1]) and np.array_equal(a.F[1],b.F[1])
    assert not np.array_equal(a.x[0],b.x[0])
    assert a.max_sham==b.max_sham==0.


def test_replay_override_changes_host_ERK_not_actual_ligand_on_first_step():
    cfg,parent,init=fixture()
    init['F'][:,:,1]=.4;init['F'][:,:,2]=.02
    for b,source in ((4,1),(5,2),(6,1),(7,2)):init['F'][:,:,b]=init['F'][:,:,source]
    ev=mm.MechanismEvolution(cfg,init,2)
    ev.step(np.zeros((3,8,3)))
    for li in range(2):
        for q in range(3):
            h=init['sites'][li,q,0]
            assert ev.x[1,li,6,q,h,3]!=ev.x[1,li,1,q,h,3]
            assert ev.x[1,li,7,q,h,3]!=ev.x[1,li,2,q,h,3]
    assert np.array_equal(ev.F[:,:,6],ev.F[:,:,1])
    assert np.array_equal(ev.F[:,:,7],ev.F[:,:,2])
    assert np.array_equal(ev.x[:,:,6,...,:3],ev.x[:,:,1,...,:3])
    assert ev.max_sham==0.


def test_short_manufactured_paths_conserve_ligand_and_save_input():
    cfg,parent,init=fixture();cfg=dict(cfg,duration=1.,readout_times=[1.])
    ev=mm.MechanismEvolution(cfg,init,2);rng=np.random.default_rng(4)
    for _ in range(round(1/ev.dt)):ev.step(rng.standard_normal((3,8,3)))
    d=ev.finish()
    assert d['max_budget']<1e-12 and d['max_transport']<1e-12 and d['max_sham']==0.
    _,signal=mm.receptor_input(d['ligand'][0],init['sites'],cfg['input_donor'])
    assert np.array_equal(signal,d['host_signal'][0])


def test_manufactured_mechanism_contrasts_keep_nulls_and_signs():
    cfg,parent,init=fixture()
    ev=mm.MechanismEvolution(cfg,init,4);d=ev.finish()
    d['steps']=np.array(round(2/ev.dt))
    # Entire fixture is constructed: exact natural and self-replay profiles.
    d['window_GN'][:]=init['x'][...,:2]
    B=np.array([2.202,1.856])
    for li in range(2):
        for q in range(3):
            h=init['sites'][li,q,0]
            for b in (1,4,7):d['window_GN'][-1,0,li,b,q,h]=[.5,.7]*B
    rows=mm.metrics(cfg,init,d)
    for row in rows:
        c=row['times']['2.0']['contrasts']
        assert c['noise_assistance']['mean']==1 and c['noise_assistance']['criterion_met']
        assert c['rescue_on']['criterion_met'] and c['sufficiency_on']['criterion_met']
        assert not c['deterministic_response']['criterion_met']
        assert not c['rescue_off']['criterion_met']


def manufactured_archive(tmp_path):
    cfg,parent,init=fixture()
    root=tmp_path/'study';root.mkdir();(root/'source').mkdir()
    pr=tmp_path/'parent';pr.mkdir()
    outputs={}
    for name,spec in cfg['variants'].items():
        ev=mm.MechanismEvolution(cfg,init,**spec);d=ev.finish()
        d['state'][:]=init['x'];d['ligand'][:]=init['F']
        d['production'].fill(0);d['loss'].fill(0);d['window_GN'][:]=init['x'][...,:2]
        d['steps']=np.array(round(2/ev.dt))
        for i in range(len(d['times'])):_,d['host_signal'][i]=mm.receptor_input(d['ligand'][i],init['sites'],cfg['input_donor'])
        outputs[name]=d
    np.savez_compressed(pr/'initial.npz',**parent)
    (pr/'registration.json').write_text('{}');(pr/'result.json').write_text('{}')
    parent_outputs={}
    for name,d in outputs.items():
        parent_outputs[name]={k:d[k][:,0,:,:4] for k in ('state','ligand','window_GN')}
        np.savez_compressed(pr/('clip_'+name+'.npz'),**parent_outputs[name])
    cfg['parent']={'root':str(pr),'hashes':{p.name:mm.sha(p) for p in pr.iterdir()}}
    mm.write_json(root/'registration.json',cfg);mm.write_json(root/'sources.json',{})
    np.savez_compressed(root/'initial.npz',**init)
    for name,d in outputs.items():np.savez_compressed(root/(name+'.npz'),**d)
    result=mm.summarize(cfg,init,outputs,parent_outputs)
    result.update(protocol_sha256=mm.sha(root/'registration.json'),artifact_hashes={p.name:mm.sha(p) for p in root.glob('*.npz')})
    mm.write_json(root/'result.json',result)
    return root,result


def test_full_independent_audit_accepts_null_mechanism_fixture(tmp_path):
    root,result=manufactured_archive(tmp_path)
    assert result['numerical_pass']
    assert not result['rows']['h4'][0]['times']['2.0']['contrasts']['rescue_on']['criterion_met']
    a=audit(root);assert a['passed'],a['failures']


def test_independent_audit_rejects_favorable_false_mechanism(tmp_path):
    root,result=manufactured_archive(tmp_path)
    result['rows']['h4'][0]['times']['2.0']['contrasts']['rescue_on']['criterion_met']=True
    mm.write_json(root/'result.json',result)
    a=audit(root)
    assert not a['passed'] and any('rescue_on' in x for x in a['failures'])


def test_independent_audit_rejects_changed_artifact(tmp_path):
    root,result=manufactured_archive(tmp_path)
    with (root/'h4.npz').open('ab') as f:f.write(b'tampered')
    a=audit(root)
    assert not a['passed'] and 'artifact/h4.npz' in a['failures']


def test_two_worker_driver_retains_manufactured_parent_replay_failure(tmp_path):
    archive,result=manufactured_archive(tmp_path)
    output=tmp_path/'smoke'
    env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1')
    run=subprocess.run([sys.executable,'-m','benchmarks.stage_response.noise_enclosure_mechanism_execute',
                        '--protocol',str(archive/'registration.json'),'--output',str(output)],
                       cwd=mm.REPO,env=env,capture_output=True,text=True,timeout=90)
    assert run.returncode==0,run.stdout+run.stderr
    # The manufactured parent is constant, not a solution; preserve that failure.
    verification=json.loads((output/'verification.json').read_text())
    assert verification['complete'] and verification['independent_audit_passed']
    assert not verification['numerical_pass']
    assert not (output/'failure.json').exists()
    assert (output/'noise-enclosure-mechanism.png').exists()
