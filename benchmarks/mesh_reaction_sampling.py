"""Reproducible sample-only diagnostic; no mesh event is certified."""
import argparse
import hashlib
import json
import subprocess
import sys
from pathlib import Path
import numpy as np
from benchmarks.deformable_gap_midpoint import make_model
from embryo.mesh_reaction_sample_screen import screen_samples

ROOT = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/fixed-iteration-midpoint-panel-v1')
AUDIT = Path('archive/study-reviews/2026-11-16-fixed-iteration-midpoint')
PRIOR = AUDIT.parent/'2026-11-16-deformable-gap-midpoint/independent_audit.py'
REPLAY = AUDIT.parent/'2026-11-16-fixed-iteration-retraction/independent_audit.py'
DENS = (8192,16384,32768)
PROFILES = {'interior': [-1., .3], 'boundary': [-1., 1.],
            'hidden': [1., -.5, .0525], 'grazing': [1., -.5, .0625]}

def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()

def main(out):
    out=Path(out);out.mkdir(parents=True,exist_ok=False)
    audit=json.loads((AUDIT/'independent-audit.json').read_text())
    producer=json.loads((ROOT/'result.json').read_text())
    if not audit['passed'] or audit['errors'] or not producer['passed']:
        raise ValueError('prior audit or producer failed')
    if audit['source_sha256'] != sha(ROOT/'result.json'):
        raise ValueError('prior audit/source mismatch')
    pins={str(p):sha(p) for p in [Path(__file__),Path('embryo/mesh_reaction_sample_screen.py'),
        Path('embryo/contact_event_certification.py'),Path('tests/test_mesh_reaction_sample_screen.py'),
        Path('tests/test_contact_event_certification.py'),Path('benchmarks/deformable_gap_midpoint.py'),
        Path('benchmarks/deformable_loaded_contact.py'),Path('embryo/deformable_loaded_contact.py'),
        Path('embryo/deformable_gap_contact.py'),Path('embryo/rim_consistent_metric.py'),
        Path('embryo/vertex_doublet.py'),
        Path('docs/mesh_reaction_sampling_protocol.md'),AUDIT/'independent-audit.json',
        AUDIT/'independent_audit.py',PRIOR,REPLAY,ROOT/'result.json']}
    test_run=subprocess.run([sys.executable,'-m','pytest','-q','tests/test_mesh_reaction_sample_screen.py',
                             'tests/test_contact_event_certification.py'],capture_output=True,text=True,timeout=120)
    test_record={'command':[sys.executable,'-m','pytest','-q','tests/test_mesh_reaction_sample_screen.py',
                            'tests/test_contact_event_certification.py'],'returncode':test_run.returncode,
                 'stdout':test_run.stdout,'stderr':test_run.stderr}
    if test_run.returncode:raise ValueError('pre-execution controls failed')
    groups={};cases={}; errors=[]
    for n in (16,32):
      for load in (0,1):
       paths=[]
       for den in DENS:
        name=f'load{load}_n{n}_dt{den}';path=ROOT/(name+'.npz')
        old=json.loads((AUDIT/('case-'+name+'.json')).read_text());sig=old['audit_signature']
        expected={'audit':sha(AUDIT/'independent_audit.py'),'prior':sha(PRIOR),'replay':sha(REPLAY),'array':sha(path)}
        if not old['passed'] or old['errors'] or sig!=expected or producer['cases'][name]['sha256']!=sig['array']:
            raise ValueError(f'{name} source signature mismatch')
        pins[str(path)]=sha(path);pins[str(AUDIT/('case-'+name+'.json'))]=sha(AUDIT/('case-'+name+'.json'))
        with np.load(path,allow_pickle=False) as z:
            t=z['time'].copy();r=z['reaction'].copy();m=z['mid_reaction'].copy();mt=z['mid_time'].copy()
            if not np.array_equal(t,np.arange(den//128+1)/den) or not np.array_equal(mt,(np.arange(den//128)+.5)/den):raise ValueError('clock mismatch '+name)
            flags=[screen_samples(t[i],t[i+1],r[i],m[i],r[i+1]) for i in range(len(m))]
            if any(f['status']!='unresolved' or f['reason']!='no validated interval enclosure' for f in flags):errors.append(name+' not fail closed')
            cases[name]={'source_sha256':sha(path),'times':t.tolist(),'endpoint_reaction':r.tolist(),
                         'midpoint_reaction':m.tolist(),'flags':flags,
                         'minimum_sampled_reaction':float(min(r.min(),m.min()))}
            paths.append((t,r))
       if not np.array_equal(paths[0][0],paths[1][0][::2]) or not np.array_equal(paths[1][0],paths[2][0][::2]):raise ValueError('non-nested clocks')
       e1=float(np.max(np.abs(paths[0][1]-paths[1][1][::2])))
       e2=float(np.max(np.abs(paths[1][1]-paths[2][1][::2])))
       groups[f'{n}_{load}']={'coarse_fine_max_abs':e1,'fine_finer_max_abs':e2}
       if e2>1e-5:errors.append(f'{n}_{load} matched-clock reaction tolerance')
    frozen={}
    for n in (16,32):
      model,x,cells,patch,target=make_model(n)
      with np.load(ROOT/f'load0_n{n}_dt8192.npz') as z:
        if not (np.array_equal(x,z['x'][0]) and np.array_equal(cells[0],z['cell_faces_0']) and np.array_equal(cells[1],z['cell_faces_1']) and np.array_equal(patch,z['interface_faces'])):raise ValueError('frozen geometry mismatch')
      np.savez_compressed(out/f'frozen_n{n}.npz',x=x,cell_faces_0=cells[0],cell_faces_1=cells[1],interface_faces=patch,load_gradient=model.b,target_volumes=target)
      a=model.solve(x,0.,0.,True)['reaction'];slope=model.solve(x,0.,1.,True)['reaction']-a
      if not np.isfinite([a,slope]).all() or abs(slope)<=1e-8:raise ValueError('singular frozen force sensitivity')
      probes={str(f):float(model.solve(x,0.,f,True)['reaction']) for f in (-1.,2.,10.)}
      if any(abs(v-(a+slope*float(k)))>1e-9 for k,v in probes.items()):errors.append(f'{n} non-affine KKT')
      profiles={}
      for name,coeff in PROFILES.items():
        ts=np.array([0.,.25,.5,.75,1.]);target_r=np.polyval(coeff,ts);forces=(target_r-a)/slope
        actual=np.array([model.solve(x,0.,float(force),True)['reaction'] for force in forces])
        if np.max(abs(actual-target_r))>1e-9:errors.append(f'{n} {name} reaction mismatch')
        f=screen_samples(0.,1.,actual[0],actual[2],actual[4])
        if f['status']!='unresolved' or f['reason']!='no validated interval enclosure':errors.append(f'{n} {name} false certificate')
        if name=='interior' and not f['sign_change']:errors.append(f'{n} interior not detected')
        if name=='boundary' and not f['near_zero']:errors.append(f'{n} boundary not flagged')
        if name=='hidden' and not (target_r[1]<0 and np.all(target_r[[0,2,4]]>0) and f['sampled_positive']):errors.append(f'{n} hidden control invalid')
        if name=='grazing' and not (target_r[1]==0 and np.all(target_r[[0,2,4]]>0) and f['sampled_positive']):errors.append(f'{n} grazing control invalid')
        profiles[name]={'reaction_polynomial_descending':coeff,'time':ts.tolist(),'forces':forces.tolist(),'target_reactions':target_r.tolist(),'actual_reactions':actual.tolist(),'three_sample_flags':f}
      frozen[str(n)]={'mesh_file':f'frozen_n{n}.npz','mesh_sha256':sha(out/f'frozen_n{n}.npz'),'intercept':a,'slope':slope,'probes':probes,'profiles':profiles}
    if any(sha(p)!=v for p,v in pins.items()):errors.append('source hash changed')
    result={'scope':'sample observations only; every interval unresolved; frozen profiles not moving mechanics',
            'parameters':{'near_zero':1e-6,'nonmonotone':1e-8,'fine_clock_tolerance':1e-5,'slope_floor':1e-8},
            'pins':pins,'analytic_tests':test_record,'cases':cases,'groups':groups,'frozen_controls':frozen,'errors':errors,'passed':not errors}
    (out/'result.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps({'passed':not errors,'errors':errors,'groups':groups,'intervals':sum(len(c['flags']) for c in cases.values())}),flush=True)
    if errors:raise SystemExit(1)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--output',required=True);a=p.parse_args();main(a.output)
