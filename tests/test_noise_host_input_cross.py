"""Manufactured inputs and audit fixtures, never scientific crossover outcomes."""
import json
import os
import subprocess
import sys

import numpy as np

from benchmarks.stage_response import noise_host_input_cross as cc
from benchmarks.stage_response.noise_host_input_cross_audit import audit
from benchmarks.stage_response.noise_enclosure_numerics import initial_state

CFG=json.loads((cc.REPO/'docs/noise_host_input_cross_protocol.json').read_text())


def fixture():
    cfg=dict(CFG,cells=6,populations=3,subset_size=3,insertion_time=0.,duration=2.,readout_times=[1.,2.],readout_window=.5)
    x=np.empty((2,3,6,4));x[...]=[.8,1.2,1.,.3];x[:,:,2]=[.01,1.8,.2,.2]
    original=initial_state(cfg,dict(sites=np.tile([2,4,0],(2,3,1)),prep_state=x,prep_ligand=np.full((2,3,6),.066)),np.arange(3))
    mapping=[0,1,2,3,1,2,1,2]
    parent={k:np.repeat(original[k][:,mapping][None],2,axis=0) for k in ('x','F','alive','left','right')}
    parent.update(sites=original['sites'],ids=original['ids'])
    return cfg,parent,cc.make_initial(cfg,parent)


def test_reference_and_probe_mapping_are_exact():
    cfg,parent,initial=fixture()
    assert initial['probe_x'].shape==(2,2,2,2,3,4)
    for s in range(2):
        for li in range(2):
            for b,source in enumerate(cfg['parent_reference_branches']):
                for q in range(3):
                    h=initial['sites'][li,q,0]
                    for hn in range(2):assert np.array_equal(initial['probe_x'][s,hn,li,b,q],parent['x'][s,li,source,q,h])
    assert np.array_equal(initial['probe_x'][0],initial['probe_x'][1])


def test_reference_host_gather_preserves_every_index():
    cfg,parent,initial=fixture()
    a=np.arange(initial['ref_x'].size).reshape(initial['ref_x'].shape)
    f=a[...,0];hx=cc.reference_host(a,initial['sites'],True);hf=cc.reference_host(f,initial['sites'])
    for c in range(2):
        for li in range(2):
            for b in range(2):
                for q in range(3):
                    h=initial['sites'][li,q,0]
                    assert np.array_equal(hx[c,li,b,q],a[c,li,b,q,h])
                    assert hf[c,li,b,q]==f[c,li,b,q,h]


def test_live_substep_diagonals_are_exact_and_probes_do_not_feed_back():
    cfg,parent,initial=fixture();ref=cc.new_reference(cfg,initial,2);other=cc.new_reference(cfg,initial,2)
    probe=cc.HostProbe(cfg,initial,2);rng=np.random.default_rng(9)
    for _ in range(20):
        xi=rng.standard_normal((3,8,3));S=cc.reference_host(ref.F,initial['sites'])
        hx=xi[np.arange(3)[None,:],initial['sites'][...,0]]
        probe.step(S,hx);ref.step(xi);probe.observe(ref,initial['sites']);other.step(xi)
    assert probe.max_diagonal==0.
    assert np.array_equal(ref.x,other.x) and np.array_equal(ref.F,other.F)


def test_host_noise_off_is_draw_independent_for_fixed_input():
    cfg,parent,initial=fixture();a=cc.HostProbe(cfg,initial,2);b=cc.HostProbe(cfg,initial,2)
    S=np.full((2,2,2,3),.08);rng=np.random.default_rng(2)
    for _ in range(10):a.step(S,rng.standard_normal((2,3,3)));b.step(S,rng.standard_normal((2,3,3)))
    assert np.array_equal(a.x[:,1],b.x[:,1])
    assert not np.array_equal(a.x[:,0],b.x[:,0])


def test_same_signal_history_is_shared_between_host_noise_flags():
    cfg,parent,initial=fixture();a=cc.HostProbe(cfg,initial,2)
    a.inv.fill(0.)
    S=np.full((2,2,2,3),.08);S[1]=.04
    a.step(S,np.zeros((2,3,3)))
    assert np.array_equal(a.x[:,0],a.x[:,1])
    assert not np.array_equal(a.x[0],a.x[1])


def test_signed_contrasts_do_not_require_favorable_outcomes():
    cfg,parent,initial=fixture()
    loss=np.zeros((2,2,2,3),int);loss[0,0,0]=1
    c=cc.contrasts(cfg,loss)
    assert c['enclosed/host_noise_noisy_input']['mean']==1
    assert c['enclosed/interaction']['criterion_met']
    assert not c['one_side/interaction']['criterion_met']
    reversed_c=cc.contrasts(cfg,1-loss)
    assert reversed_c['enclosed/host_noise_noisy_input']['mean']==-1
    assert reversed_c['enclosed/host_noise_noisy_input']['criterion_met']


def test_short_manufactured_evolution_saves_live_input_and_balance():
    cfg,parent,initial=fixture();cfg=dict(cfg,duration=1.,readout_times=[1.])
    ref=cc.new_reference(cfg,initial,2);probe=cc.HostProbe(cfg,initial,2);rng=np.random.default_rng(4)
    for _ in range(round(1/ref.dt)):
        xi=rng.standard_normal((3,8,3));probe.step(cc.reference_host(ref.F,initial['sites']),xi[np.arange(3)[None,:],initial['sites'][...,0]])
        ref.step(xi);probe.observe(ref,initial['sites'])
    d=probe.finish()
    assert probe.max_diagonal==0. and ref.max_budget<1e-12
    assert np.array_equal(d['input'][0],cc.reference_host(ref.F,initial['sites']))
    assert np.isfinite(d['window_GN']).all()


def manufactured_archive(tmp_path):
    cfg,parent,initial=fixture();root=tmp_path/'study';root.mkdir();(root/'source').mkdir()
    pr=tmp_path/'parent';pr.mkdir()
    np.savez_compressed(pr/'initial.npz',**parent);(pr/'registration.json').write_text('{}');(pr/'result.json').write_text('{}')
    outputs={};parents={}
    for name,spec in cfg['variants'].items():
        ref=cc.new_reference(cfg,initial,**spec);rd=ref.finish()
        rd['state'][:]=initial['ref_x'];rd['ligand'][:]=initial['ref_F'];rd['window_GN'][:]=initial['ref_x'][...,:2]
        rd['production'].fill(0);rd['loss'].fill(0);rd['steps']=np.array(round(2/ref.dt))
        probe=cc.HostProbe(cfg,initial,**spec);pd=probe.finish()
        pd['state'][:]=initial['probe_x'];pd['window_GN'][:]=initial['probe_x'][...,:2];pd['steps']=np.array(round(2/ref.dt))
        pd['input'][:]=cc.reference_host(initial['ref_F'],initial['sites'])
        outputs[name]=dict(reference=rd,probe=pd)
        previous={}
        for key in ('state','ligand','window_GN'):
            shape=list(rd[key].shape);shape[3]=8;previous[key]=np.zeros(shape)
            for b,source in enumerate(cfg['parent_reference_branches']):previous[key][:,:,:,source]=rd[key][:,:,:,b]
        parents[name]=previous;np.savez_compressed(pr/(name+'.npz'),**previous)
        np.savez_compressed(root/(name+'-reference.npz'),**rd);np.savez_compressed(root/(name+'-probe.npz'),**pd)
    cfg['parent']={'root':str(pr),'hashes':{p.name:cc.sha(p) for p in pr.iterdir()}}
    cc.write_json(root/'registration.json',cfg);cc.write_json(root/'sources.json',{})
    np.savez_compressed(root/'initial.npz',**initial)
    result=cc.summarize(cfg,initial,outputs,parents)
    result.update(protocol_sha256=cc.sha(root/'registration.json'),artifact_hashes={p.name:cc.sha(p) for p in root.glob('*.npz')})
    cc.write_json(root/'result.json',result)
    return root,result


def test_independent_audit_accepts_manufactured_null_crossover(tmp_path):
    root,result=manufactured_archive(tmp_path)
    assert result['numerical_pass']
    assert not result['rows']['h4'][0]['times']['2.0']['contrasts']['enclosed/interaction']['criterion_met']
    a=audit(root);assert a['passed'],a['failures']


def test_independent_audit_rejects_favorable_false_contrast(tmp_path):
    root,result=manufactured_archive(tmp_path)
    result['rows']['h4'][0]['times']['2.0']['contrasts']['enclosed/interaction']['criterion_met']=True
    cc.write_json(root/'result.json',result);a=audit(root)
    assert not a['passed'] and any('enclosed/interaction' in x for x in a['failures'])


def test_independent_audit_rejects_changed_artifact(tmp_path):
    root,result=manufactured_archive(tmp_path)
    with (root/'h4-probe.npz').open('ab') as f:f.write(b'tamper')
    a=audit(root);assert not a['passed'] and 'artifact/h4-probe.npz' in a['failures']


def test_two_worker_driver_preserves_manufactured_parent_failure(tmp_path):
    archive,result=manufactured_archive(tmp_path);root=tmp_path/'smoke'
    env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1')
    proc=subprocess.run([sys.executable,'-m','benchmarks.stage_response.noise_host_input_cross_execute',
                         '--protocol',str(archive/'registration.json'),'--output',str(root)],
                        cwd=cc.REPO,env=env,capture_output=True,text=True,timeout=90)
    assert proc.returncode==0,proc.stdout+proc.stderr
    verification=json.loads((root/'verification.json').read_text())
    assert verification['complete'] and verification['independent_audit_passed']
    assert not verification['numerical_pass']
    assert not (root/'failure.json').exists()
    assert (root/'noise-host-input-cross.png').exists()
