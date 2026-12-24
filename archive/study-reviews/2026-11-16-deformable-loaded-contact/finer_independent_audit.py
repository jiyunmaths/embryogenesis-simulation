"""Independently audit the finer panel and recheck pinned reused records."""
import hashlib
import importlib.util
import json
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import numpy as np

ROOT=Path(__file__).resolve().parent
OLD=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/deformable-loaded-contact-v1')
NEW=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/deformable-loaded-contact-finer-v1')
spec=importlib.util.spec_from_file_location('independent_loaded',ROOT/'independent_audit.py')
a=importlib.util.module_from_spec(spec);spec.loader.exec_module(a)


def audit_new_case(n,e,result):
    a.checks=0;a.errors=[];a.metrics={}
    a.SOURCE=NEW
    row=a.case(n,32768,e,result)
    return row,a.checks,a.errors,a.metrics


def opposite_interface(path):
    with np.load(path,allow_pickle=False) as z:
        c0,c1=z['cell_faces_0'],z['cell_faces_1'];patch=z['interface_faces']
    d0={tuple(sorted(map(int,f))):tuple(map(int,f)) for f in c0}
    d1={tuple(sorted(map(int,f))):tuple(map(int,f)) for f in c1}
    shared=set(d0)&set(d1); expected={tuple(sorted(map(int,f))) for f in patch}
    if shared!=expected or len(shared)!=len(patch):return False
    for key in shared:
        f=d0[key]; reverse=(f[0],f[2],f[1]); g=d1[key]
        if g not in (reverse,reverse[1:]+reverse[:1],reverse[2:]+reverse[:2]):return False
    return True


def main():
    result=json.loads((NEW/'result.json').read_text())
    previous=json.loads((ROOT/'independent-audit.json').read_text())
    a.check('source pins unchanged',result['pins_before']==result['pins_after'] and all(a.sha(p)==h for p,h in result['pins_before'].items()))
    a.check('source audit matched',previous['producer_sha256']==a.sha(OLD/'result.json') and previous['auditor_sha256']==a.sha(ROOT/'independent_audit.py'))
    rows={}
    # Reused data were already fully reconstructed and are protected by hashes.
    # Two independent audit workers analyze only the four new paths.
    with ProcessPoolExecutor(max_workers=2) as pool:
        futures={(n,e):pool.submit(audit_new_case,n,e,result) for n in (16,32) for e in (0,1)}
        for n in (16,32):
            for d in (16384,32768):
                for e in (0,1):
                    label=f'load{e}_n{n}_dt{d}'
                    source=OLD if d==16384 else NEW
                    a.check(label+' opposing shared orientation',opposite_interface(source/(label+'.npz')))
                    if d==16384:
                        src=previous['cases'][label]
                        a.check(label+' reused audit',src['audit_passed'] and src['reconstructed'] and src['producer_gates_reproduced'] and src['array_sha256']==a.sha(OLD/(label+'.npz')))
                        with np.load(OLD/(label+'.npz'),allow_pickle=False) as z:
                            x0=z['states'][0].copy();x=z['states'][-1].copy();patch=z['interface_faces']
                            cells=[z['cell_faces_0'],z['cell_faces_1']]
                            area0=a.geom(x0,cells,patch)[1][-len(patch):].sum()
                            area=a.geom(x,cells,patch)[1][-len(patch):].sum()
                            rows[n,d,e]={'x0':x0,'x':x,'area0':area0,'area':area,'rim':z['rim'].copy()}
                        a.metrics[label]=src
                    else:
                        row,checks,errors,metrics=futures[n,e].result()
                        rows[n,d,e]=row;a.checks+=checks;a.errors.extend(errors);a.metrics.update(metrics)
                    print(f'audited n={n} dt=1/{d} loaded={e}',flush=True)
    responses={}
    for n in (16,32):
        for d in (16384,32768):
            un,loaded=rows[n,d,0],rows[n,d,1]
            a.check(f'{n} {d} matched initial',np.array_equal(un['x0'],loaded['x0']))
            r=(loaded['area']-un['area'])/un['area0'];rim=un['rim']
            distance=float(np.sqrt(np.mean(np.sum((loaded['x'][rim]-un['x'][rim])**2,axis=1))))
            p=result['pairs'][f'{n}_{d}']
            a.check(f'{n} {d} response',abs(r-p['response'])<1e-13 and abs(distance-p['rim_rms'])<1e-13 and abs(r)>=1e-7 and distance>=1e-6)
            responses[n,d]=r
    for n in (16,32):a.check(f'time {n}',abs(responses[n,16384]-responses[n,32768])<=1e-5)
    for d in (16384,32768):
        r,s=responses[16,d],responses[32,d]
        a.check(f'space {d}',r*s>0 and abs(r-s)/min(abs(r),abs(s))<=.5)
    a.check('producer verdict',result['passed'])
    summary={'independently_passed':not a.errors,'checks':a.checks,'errors':a.errors,'cases':a.metrics,
             'producer_sha256':a.sha(NEW/'result.json'),'auditor_sha256':a.sha(__file__),
             'reference_auditor_sha256':a.sha(ROOT/'independent_audit.py'), 'responses':{str(k):v for k,v in responses.items()}}
    (ROOT/'finer-independent-audit.json').write_text(json.dumps(summary,indent=2)+'\n')
    print(json.dumps(summary,indent=2))


if __name__=='__main__': main()
