"""Independent audit: physical balances, gradient, mesh and saved midpoint updates.

Frozen bonded topology only. Observed reactions are samples, not event certificates.
"""
import hashlib, importlib.util, json, sys
from pathlib import Path
import numpy as np
from benchmarks.rim_graded_subdivision import audit as geometry_audit, quality
HERE=Path(__file__).resolve().parent
OLD=HERE.parent/'2026-11-16-deformable-shared-gap'
REPLAY=HERE.parent/'2026-11-16-fixed-iteration-retraction'/'independent_audit.py'
def module(name,path):
    spec=importlib.util.spec_from_file_location(name,path); m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m);return m
s=module('static_independent',OLD/'static_audit.py')
m=module('moving_independent',OLD/'moving_audit.py')
r=module('replay_independent',REPLAY)
def sha(path): return hashlib.sha256(Path(path).read_bytes()).hexdigest()
def force(t,enabled): return 32*min(max(t*128,0),1) if enabled else 0.

def audit_case(label,rec,root):
    p=root/(label+'.npz'); den=int(label.split('_dt')[1]); enabled=label.startswith('load1'); errs=[]; nchecks=0
    def ck(k,v):
        nonlocal nchecks
        nchecks+=1
        if not bool(v):errs.append(k)
    ck('hash',sha(p)==rec.get('sha256'))
    with np.load(p,allow_pickle=False) as z:
        x=z['x'];mx=z['mid_x'];t=z['time'];mt=z['mid_time'];cells=[z['cell_faces_0'],z['cell_faces_1']];patch=z['interface_faces'];V0=z['target_volumes'];b=z['load_gradient'];h=np.diff(t)
        ck('complete',len(x)==3*den//16+1 and len(mx)==len(x)-1 and rec['issue'] is None)
        ck('clock',np.array_equal(t,(np.arange(len(t))+den//16)/den) and np.array_equal(mt,(np.arange(len(mx))+den//16+.5)/den))
        ck('finite',all(np.isfinite(z[k]).all() for k in ('x','mid_x','velocity','mid_velocity','energy','mid_energy','multipliers','mid_multipliers')))
        from benchmarks.deformable_loaded_contact import SOURCE
        pilot=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/modest-load-relaxation-v1')
        with np.load(pilot/(label+'.npz'),allow_pickle=False) as source:
            ck('source checkpoint',np.array_equal(x[0],source['x'][-1]) and t[0]==source['time'][-1] and z['work'][0]==source['work'][-1] and z['dissipation'][0]==source['dissipation'][-1] and z['initial_energy']==source['energy'][0] and all(np.array_equal(cells[j],source[f'cell_faces_{j}']) for j in range(2)) and np.array_equal(patch,source['interface_faces']) and np.array_equal(V0,source['target_volumes']))
        a=np.setdiff1d(np.unique(cells[0]),np.unique(cells[1]));c=np.setdiff1d(np.unique(cells[1]),np.unique(cells[0]));bb=np.zeros_like(b);bb[a,2]=1/len(a);bb[c,2]=-1/len(c)
        ck('load vector',np.array_equal(b,bb));ck('force',np.max(abs(z['force']-np.array([force(v,enabled) for v in t])))<1e-14)
        E=[]; D=[]; minreaction=float('inf'); kkt=tan=vol=enerr=areaerr=0.;geo=True
        for mid,positions,times in ((False,x,t),(True,mx,mt)):
            pre='mid_' if mid else ''; energies=[]; ds=[]
            for i,(xx,tt) in enumerate(zip(positions,times)):
                v=z[pre+'velocity'][i];lam=z[pre+'multipliers'][i]
                sampled=(i%16==0 or i==len(positions)-1 or lam[-1]<=2.)
                mv=s.shell_metric(xx,cells,patch)@v if mid or sampled else None
                if sampled:
                    C=np.c_[np.stack([s.vgrad(xx,c).ravel() for c in cells]),np.zeros(2)];C=np.vstack((C,np.r_[np.zeros(3*len(xx)),1.]))
                    grad=m.gradient(xx,cells,patch,0.)-force(tt,enabled)*np.r_[b.ravel(),1.]
                    kkt=max(kkt,float(np.max(abs(grad-C.T@lam+mv/.05))));tan=max(tan,float(np.max(abs(C@v))))
                minreaction=min(minreaction,float(lam[-1]))
                vol=max(vol,float(np.max(abs(np.array([s.volume(xx,c) for c in cells])/V0-1))))
                en=s.energy(xx,cells,patch,0.);energies.append(en);ds.append(float(v@mv/.05) if mid else 0.);enerr=max(enerr,abs(en-z[pre+'energy'][i]))
                geo=geo and float(np.min(quality(xx,np.concatenate(cells))))>=.15 and float(np.min(quality(xx,patch)))>=.5
                if not mid:
                    areaerr=max(areaerr,abs(s.areas(xx,patch).sum()-z['area'][i]))
                    if i%16==0 or i==len(x)-1:geo=geo and bool(geometry_audit(xx,cells,patch)['passed'])
            if mid:D=np.array(ds)
            else:E=np.array(energies)
        ck('quality and sampled intersections',geo);ck('volume',vol<=1e-10);ck('sampled independent KKT and stored all-step residuals',kkt<=1e-10 and tan<=1e-10 and max(z['kkt'].max(),z['tangent'].max(),z['mid_kkt'].max(),z['mid_tangent'].max())<=1e-10);ck('above empirical near-release screen',minreaction>1.);ck('energy and area',enerr<=1e-10 and areaerr<=1e-11);ck('saved reaction equality',np.max(abs(z['reaction']-z['multipliers'][:,-1]))<=1e-12 and np.max(abs(z['mid_reaction']-z['mid_multipliers'][:,-1]))<=1e-12)
        half=mx-x[:-1]-.5*h[:,None,None]*z['velocity'][:-1,:-1].reshape(x[:-1].shape);full=x[1:]-x[:-1]-h[:,None,None]*z['mid_velocity'][:,:-1].reshape(mx.shape)
        ck('recorded corrections',np.max(abs(np.linalg.norm(half,axis=(1,2))-z['mid_half_correction']))<=1e-12 and np.max(abs(np.linalg.norm(full,axis=(1,2))-z['mid_full_correction']))<=1e-12)
        reterr=0.
        for i,dt in enumerate(h):
            if i%16 and i != len(h)-1 and z['mid_reaction'][i]>2. and z['reaction'][i]>2. and z['reaction'][i+1]>2.:continue
            trialh=x[i]+.5*dt*z['velocity'][i,:-1].reshape(x[i].shape);trialf=x[i]+dt*z['mid_velocity'][i,:-1].reshape(x[i].shape)
            reterr=max(reterr,float(np.max(abs(r.reconstruct(trialh,cells,patch,V0)-mx[i]))),float(np.max(abs(r.reconstruct(trialf,cells,patch,V0)-x[i+1]))))
        ck('sampled retraction',reterr<=1e-12 and np.all(z['mid_half_newton_iterations']==2) and np.all(z['mid_full_newton_iterations']==2))
        w=np.array([force(tt,enabled) for tt in mt])*np.einsum('tij,ij->t',np.diff(x,axis=0),bb); d=h*D
        W=z['work'][0]+np.r_[0.,np.cumsum(w)]; DD=z['dissipation'][0]+np.r_[0.,np.cumsum(d)]; budget=E-z['initial_energy']-W+DD
        ck('step and cumulative work',np.max(abs(w-z['mid_step_work']))<=1e-12 and np.max(abs(W-z['work']))<=1e-10)
        ck('step and cumulative dissipation',np.max(abs(d-z['mid_step_dissipation']))<=1e-12 and np.max(abs(DD-z['dissipation']))<=1e-10)
        ck('budget',np.max(abs(budget))<=1e-6)
        speed=np.sqrt(np.mean(np.sum(z['velocity'][:,:-1].reshape(len(t),-1,3)**2,axis=2),axis=1)); plateau_speed=float(z['plateau_speed'])
        ck('reported values',abs(rec['end_speed_rms']-speed[-1])<1e-12 and abs(rec['end_reaction']-z['reaction'][-1])<1e-12 and abs(rec['end_area']-z['area'][-1])<1e-12 and abs(rec['end_speed_ratio']-speed[-1]/plateau_speed)<1e-12)
        return dict(checks=nchecks,errors=errs,frames=len(x),midpoints=len(mx),max_kkt=kkt,max_tangent=tan,max_volume=vol,min_reaction=minreaction,max_budget=float(np.max(abs(budget))),max_retraction_error=reterr,start=x[0].copy(),end=x[-1].copy(),area=float(z['area'][-1]),reaction=float(z['reaction'][-1]),speed=float(speed[-1]),plateau_speed=plateau_speed,speed_ratio=float(speed[-1]/plateau_speed),area_start_continuation=float(z['area'][0]),reaction_start_continuation=float(z['reaction'][0]))

def main(root):
    root=Path(root); data=json.loads((root/'result.json').read_text()); errs=[]; results={};checks=0
    def ck(k,v):
        nonlocal checks
        checks+=1
        if not bool(v):errs.append(k)
    ck('producer pass',data['passed'] and len(data['cases'])==4)
    ck('pins',data['pins_before']==data['pins_after'] and all(Path(p).is_file() and sha(p)==h for p,h in data['pins_before'].items()))
    for label,rec in sorted(data['cases'].items()):
        try:
            cache=HERE/('case-'+label+'.json')
            if cache.exists():
                a=json.loads(cache.read_text()); signature=a.pop('signature')
                if signature != {'auditor':sha(__file__),'array':sha(root/(label+'.npz')),'record':sha(root/(label+'.json'))}:raise ValueError('stale incremental audit')
                with np.load(root/(label+'.npz')) as z:a['start']=z['x'][0].copy();a['end']=z['x'][-1].copy()
            else:a=audit_case(label,rec,root)
            checks+=a['checks'];errs.extend(label+' '+e for e in a['errors']);results[label]=a;print('audited',label,flush=True)
        except Exception as exc:errs.append(label+' exception '+repr(exc))
    for enabled in (0,1):
        a=results.get(f'load{enabled}_dt8192');b=results.get(f'load{enabled}_dt16384')
        if not a or not b:ck('paired path missing',False);continue
        diff=float(np.max(abs(a['end']-b['end']))); ck(f'pair {enabled}',diff<=1e-5 and abs(diff-data['comparison'][str(enabled)]['endpoint_inf'])<1e-12)
    # Each continuation starts from its own separately audited condition-specific checkpoint.
    for a in results.values():a.pop('start');a.pop('end')
    out=dict(passed=not errs,checks=checks,errors=errs,cases=results,producer_result_sha256=sha(root/'result.json'),auditor_sha256=sha(__file__),scope='Fixed bonded geometry: all saved clocks, work, energy and dissipation reconstructed, and reaction-multiplier equality checked; forces and retractions sampled every 16 steps, at boundaries and all samples at reaction <=2. Embedding is sampled. No continuous event certificate, topology transition, or equilibrium inference.')
    (HERE/'independent-audit.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n');print(json.dumps(out,indent=2),flush=True)
    if errs:raise SystemExit(1)
if __name__=='__main__':main(sys.argv[1])
