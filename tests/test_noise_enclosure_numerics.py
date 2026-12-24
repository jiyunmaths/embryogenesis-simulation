"""Manufactured numerical tests; none are scientific enclosure trajectories."""
import json
from pathlib import Path

import numpy as np
import pytest

from benchmarks.stage_response import noise_enclosure_numerics as nn
from benchmarks.stage_response.noise_enclosure_numerics_audit import audit
from embryo.noise_ring_removal import step as legacy_step

CFG = json.loads((nn.REPO/'docs/noise_enclosure_numerics_protocol.json').read_text())


def fixture():
    cfg = dict(CFG, cells=6, populations=3, subset_size=3, insertion_time=0.,
               duration=2., readout_times=[1., 2.], readout_window=.5)
    pre = np.empty((2,3,6,4)); pre[...] = [.8, 1.2, 1., .3]
    pre[:,:,2] = [.01, 1.8, .2, .2]
    parent = dict(sites=np.tile([2,4,0],(2,3,1)), prep_state=pre,
                  prep_ligand=np.full((2,3,6),.066))
    init = nn.initial_state(cfg,parent,np.arange(3))
    return cfg,parent,init


def test_subset_is_preintervention_joint_rule():
    s=np.tile([1,3,0],(2,6,1));s[0,1,0]=-1;s[1,3,1]=-1
    assert nn.select_ids(s,3).tolist()==[0,2,4]
    with pytest.raises(ValueError):nn.select_ids(s,5)


def test_chunked_prefix_preserves_stream():
    a=np.random.default_rng(41);b=np.random.default_rng(41)
    nn.skip_normals(a,69,3,2)
    for _ in range(69):b.standard_normal((3,2,3))
    assert np.array_equal(a.standard_normal(100),b.standard_normal(100))


def test_bridge_reconstructs_original_and_independent_leaf_moments():
    rng=np.random.default_rng(5)
    x=rng.standard_normal(100000)
    halves,leaves=nn.bridge(x,rng.standard_normal((3,len(x))))
    assert np.allclose(sum(halves)/np.sqrt(2),x,rtol=0,atol=2e-15)
    assert np.allclose(sum(leaves)/2,x,rtol=0,atol=2e-15)
    c=np.cov(leaves)
    assert np.max(np.abs(c-np.eye(4)))<.02


def test_common_starts_and_symmetric_topologies():
    cfg,parent,init=fixture()
    n=cfg['cells']
    for li in range(2):
        for pi in range(3):
            for bi in range(4):
                assert np.array_equal(init['x'][li,bi,pi,:n],parent['prep_state'][li,pi])
                live=init['alive'][li,bi,pi]
                left,right=init['left'][li,bi,pi],init['right'][li,bi,pi]
                for c in np.flatnonzero(live):assert left[right[c]]==c and right[left[c]]==c
    assert init['alive'][:,0].sum(-1).tolist()==[[6]*3]*2
    assert init['alive'][:,1:].sum(-1).min()==8


def test_instrumented_clip_step_matches_historical_kernel():
    cfg,parent,init=fixture();rng=np.random.default_rng(9)
    ev=nn.Evolution(cfg,init,1,'clip')
    xi=rng.standard_normal((3,8,3))
    x,F=legacy_step(cfg,init['x'],init['F'],(init['left'],init['right']),ev.inv,ev.dt,xi)
    ev.step(xi)
    assert np.array_equal(ev.x,x) and np.array_equal(ev.F,F)
    assert ev.max_budget<1e-14 and ev.max_transport<1e-14


def test_boundary_instrumentation_and_reflection_have_known_sign():
    cfg,parent,init=fixture();init['x'][...,0]=0.
    clip=nn.Evolution(cfg,init,4,'clip');reflect=nn.Evolution(cfg,init,4,'reflect')
    xi=np.full((3,8,3),-1000.)
    clip.step(xi);reflect.step(xi)
    assert clip.hits[...,0].sum()>0
    assert np.array_equal(clip.hits,reflect.hits)
    assert np.all(clip.x[...,0]==0) and np.all(reflect.x[...,0]>0)
    assert np.allclose(reflect.correction[...,:3],2*clip.correction[...,:3])
    assert clip.hits[:,0,:,-2:].sum()==0  # inactive slots excluded


def test_short_manufactured_evolution_saves_windows_and_budgets():
    cfg,parent,init=fixture();cfg=dict(cfg,duration=1.,readout_times=[1.])
    ev=nn.Evolution(cfg,init,1,'clip');rng=np.random.default_rng(14)
    for _ in range(round(1/ev.dt)):ev.step(rng.standard_normal((3,8,3)))
    d=ev.finish()
    assert np.isfinite(d['window_GN']).all() and d['state'].shape[0]==1
    assert d['max_budget']<1e-12 and d['max_transport']<1e-12


def manufactured_archive(tmp_path):
    cfg,parent,init=fixture()
    root=tmp_path/'study';root.mkdir();(root/'source').mkdir()
    pr=tmp_path/'parent';pr.mkdir()
    outputs={}
    for name,spec in cfg['variants'].items():
        ev=nn.Evolution(cfg,init,**spec);d=ev.finish()
        d['state'][:]=init['x'];d['ligand'][:]=init['F']
        d['production'].fill(0);d['loss'].fill(0)
        d['window_GN'][:]=init['x'][...,:2]
        d['steps']=np.array(round(2/ev.dt))
        outputs[name]=d
    parent['state']=outputs['clip_h']['state'].copy()
    parent['ligand']=outputs['clip_h']['ligand'].copy()
    parent['window_GN']=outputs['clip_h']['window_GN'].copy()
    np.savez_compressed(pr/'fine.npz',**parent)
    (pr/'registration.json').write_text('{}')
    (pr/'result.json').write_text('{}')
    cfg['parent']={'root':str(pr),'hashes':{f:nn.sha(pr/f) for f in ['fine.npz','result.json','registration.json']}}
    nn.write_json(root/'registration.json',cfg);nn.write_json(root/'sources.json',{})
    np.savez_compressed(root/'initial.npz',**init)
    for name,d in outputs.items():np.savez_compressed(root/(name+'.npz'),**d)
    result=nn.summarize(cfg,init,outputs,parent)
    result['protocol_sha256']=nn.sha(root/'registration.json')
    result['artifact_hashes']={p.name:nn.sha(p) for p in root.glob('*.npz')}
    nn.write_json(root/'result.json',result)
    return root,result


def test_complete_independent_audit_accepts_honestly_failed_effect_fixture(tmp_path):
    root,result=manufactured_archive(tmp_path)
    assert result['numerical_pass'] and not result['effect_direction_pass']
    a=audit(root)
    assert a['passed'],a['failures']


def test_independent_audit_rejects_changed_result_decision(tmp_path):
    root,result=manufactured_archive(tmp_path)
    result['numerical_pass']=False
    nn.write_json(root/'result.json',result)
    a=audit(root)
    assert not a['passed'] and 'summary/numerical_pass' in a['failures']


def test_independent_audit_rejects_changed_artifact(tmp_path):
    root,result=manufactured_archive(tmp_path)
    with (root/'clip_h4.npz').open('ab') as f:f.write(b'tampered')
    a=audit(root)
    assert not a['passed'] and 'artifact/clip_h4.npz' in a['failures']
