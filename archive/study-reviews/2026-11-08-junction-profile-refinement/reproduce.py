"""Read-only registered report reproduction plus explicitly post-hoc matched diagnostics."""
import importlib.util
import json
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent;REPO=HERE.parents[2]
spec=importlib.util.spec_from_file_location('profile_panel',REPO/'archive/study-runs/2026-11-08-junction-profile-refinement/run.py')
w=importlib.util.module_from_spec(spec);spec.loader.exec_module(w)
c=w.read(w.CONFIG);root=Path(c['root']);p=w.read(root/'protocol.json');w.verify(p['pins'])
for name,digest in w.read(root/'artifacts.json').items():
    if w.sha(root/name)!=digest:raise ValueError('Changed artifact: '+name)
actual=w.analyze(c);original=w.read(root/'report.json')
w.write(HERE/'recomputed_report.json',actual)
assert actual==original
# The profile evaluation was also saved independently of the scalar report.
data,anchors=w.sources(c)
for name in c['profiles']:
    for dx in c['spacings']:
        u,grad,_,_=w.evaluate(name,dx,c,data)
        with np.load(root/'fields'/f'{name}_dx{dx:g}.npz',allow_pickle=False) as f:
            assert np.array_equal(f['u'],u) and np.array_equal(f['grad'],grad)
verification=dict(exact_reproduction=True,pins=len(p['pins']),frozen_cases=len(actual['cases']),
                  continuous_references=len(actual['continuous_references']),saved_fields_exact=True,
                  original_report_sha256=w.sha(root/'report.json'),status=w.read(root/'status.json'))
w.write(HERE/'verification.json',verification)
# Matched on-grid cross: same original physical nodes, only field smoothing or support changes.
parent=w.read(Path(c['parent'])/'protocol.json');cross=[]
for name in c['sources']:
    u,_,index,dx=w.prior.source(parent['config'],name)
    half=12;a=np.arange(-half,half+1)*dx;x,y=np.meshgrid(a,a,indexing='ij')
    source,origin,_=data[name]
    smoothed,grad=w.model.profile(a,c['delta'],source,origin,dx)
    raw=u[:,index[0]-half:index[0]+half+1,index[1]-half:index[1]+half+1]
    if raw.shape!=smoothed.shape:raise ValueError('Incomplete matched crop')
    for profile,field in [('original',raw),('reconstructed',smoothed)]:
        for support in ['single_voxel',.03,.06]:
            if support=='single_voxel':
                psi=np.zeros_like(x);psi[half,half]=1
            else:psi,_=w.model.bump(x,y,support)
            result=w.model.discrete(field,psi,w.moving.tensions(),c['delta'],dx)
            cross.append(dict(source=name,profile=profile,support=support,**result))
            if profile=='original' and support=='single_voxel':
                assert abs(result['mean_slope']-anchors[name]['original']['total_slope_density'])<1e-10
w.write(HERE/'matched_diagnostic.json',dict(post_hoc=True,registered_report_changed=False,spacing=.01,
    description='Same original nodes and same cropped physical region; change profile reconstruction and support independently. No moving response or new acceptance gate.',cases=cross))
print(json.dumps(verification,indent=2))
for r in cross:print(r['source'],r['profile'],r['support'],r['mean_slope'],r['mean_growth'])
