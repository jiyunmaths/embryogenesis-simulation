"""Independent reconstruction of the fixed-iteration moving panel.

Uses the earlier independent geometry/force/work audit, but replaces its
threshold-stop Newton reconstruction with the separately assembled two-update
replay method.  No transition event is evaluated.
"""
import importlib.util
import json
from pathlib import Path
import sys
import numpy as np

HERE=Path(__file__).resolve().parent
OLD_AUDIT=HERE.parent/'2026-11-16-deformable-gap-midpoint/independent_audit.py'
REPLAY_AUDIT=HERE.parent/'2026-11-16-fixed-iteration-retraction/independent_audit.py'
def load(name,path):
    spec=importlib.util.spec_from_file_location(name,path);m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m);return m
old=load('prior_independent',OLD_AUDIT);replay=load('replay_independent',REPLAY_AUDIT)

def fixed_retract(trial,cells,patch,target):
    x=replay.reconstruct(trial,cells,patch,target)
    rel=float(np.max(abs(np.array([replay.s.volume(x,c) for c in cells])-target)/target))
    if not np.isfinite(rel) or rel>2e-13:raise ValueError('independent final retraction volume limit')
    return x,2,0
old.independent_retract=fixed_retract

def main():
    root=Path(sys.argv[1]);data=json.loads((root/'result.json').read_text())
    prior=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/deformable-gap-midpoint-v1')
    errors=[];rows={};checks=0
    def ck(label,passed):
        nonlocal checks
        checks+=1
        if not bool(passed):errors.append(label)
    ck('producer',data['passed'] and not data['errors'] and len(data['cases'])==12)
    ck('hash pins',data['pins_before']==data['pins_after'] and all(old.sha(p)==h for p,h in data['pins_before'].items()))
    for name,row in sorted(data['cases'].items()):
        try:
            cache=HERE/('case-'+name+'.json')
            if cache.exists():
                a=json.loads(cache.read_text())
                signature=a.pop('audit_signature')
                expected={'audit':old.sha(__file__),'prior':old.sha(OLD_AUDIT),'replay':old.sha(REPLAY_AUDIT),'array':old.sha(root/(name+'.npz'))}
                if signature!=expected:raise ValueError('incremental audit signature mismatch')
                with np.load(root/(name+'.npz')) as z:
                    a['initial']=z['x'][0].copy();a['end']=z['x'][-1].copy();a['rim']=z['rim'].copy();a['b']=z['load_gradient'].copy()
            else:a=old.run_case(name,row,root)
            checks+=a['checks'];errors.extend(name+' '+v for v in a['errors'])
            with np.load(root/(name+'.npz')) as z, np.load(prior/(name+'.npz')) as p:
                delta=float(np.max(abs(z['x'][-1]-p['x'][-1])))
                zb=z['energy']-z['energy'][0]-z['work']+z['dissipation']
                pb=p['energy']-p['energy'][0]-p['work']+p['dissipation']
                budget=float(np.max(abs(zb-pb)))
                b=data['comparisons'][name]
                ck(name+' comparison',delta<=1e-10 and budget<=1e-8 and abs(delta-b['endpoint_inf'])<=1e-14 and abs(budget-b['budget_difference'])<=1e-14)
            rows[name]=a;print('audited',name,flush=True)
        except Exception as ex:errors.append(name+' exception '+repr(ex))
    for n in (16,32):
        for enabled in (0,1):
            labels=[f'load{enabled}_n{n}_dt{den}' for den in old.DENS]
            if not all(label in rows for label in labels):ck('refinement missing',False);continue
            a,b,c=[rows[label] for label in labels];e1=float(np.max(abs(a['end']-b['end'])));e2=float(np.max(abs(b['end']-c['end'])))
            ratio=e1/e2 if e2>1e-10 else None; stored=data['refinements'][f'{n}_{enabled}']
            ck(f'{n}_{enabled} refinement',e2<=1e-5 and (ratio>=2 if ratio is not None else e1<=2e-10) and abs(stored['e1']-e1)<1e-12 and abs(stored['e2']-e2)<1e-12)
        for den in old.DENS:
            a=rows.get(f'load0_n{n}_dt{den}');b=rows.get(f'load1_n{n}_dt{den}')
            if a is None or b is None:ck('control missing',False);continue
            rms=float(np.sqrt(np.mean(np.sum((a['end'][a['rim']]-b['end'][a['rim']])**2,axis=1))))
            ck(f'{n}_{den} control',np.array_equal(a['initial'],b['initial']) and rms>1e-7 and abs(rms-data['controls'][f'{n}_{den}']['rms'])<1e-12)
    # The independently adaptive ODE references use the original physical RHS;
    # that RHS has no retraction and thus also applies to the new candidate.
    refs={}
    for n in (16,32):
        try:refs[str(n)]=old.reference(n,root);ck(f'{n} DOP853',refs[str(n)]['passed'])
        except Exception as ex:errors.append(f'{n} reference '+repr(ex))
    cleanrows={k:{a:b for a,b in v.items() if a not in ('initial','end','rim','b')} for k,v in rows.items()}
    out={'passed':not errors,'checks':checks,'errors':errors,'cases':cleanrows,'references':refs,
         'source_sha256':old.sha(root/'result.json'),'auditor_sha256':old.sha(__file__),
         'prior_auditor_sha256':old.sha(OLD_AUDIT),'replay_auditor_sha256':old.sha(REPLAY_AUDIT),
         'scope':'fixed-bond moving paths; no event or contact transition'}
    (HERE/'independent-audit.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps({'passed':out['passed'],'checks':checks,'errors':errors}),flush=True)
    if errors:raise SystemExit(1)
if __name__=='__main__':main()
