"""Independent saved-midpoint reconstruction and DOP853 temporal reference."""
import argparse
import hashlib
import importlib.util
import json
from pathlib import Path
from collections import Counter
import numpy as np
from scipy.integrate import solve_ivp
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import splu
from benchmarks.rim_graded_subdivision import audit as geometry_audit, quality

HERE=Path(__file__).resolve().parent
OLD=HERE.parent/'2026-11-16-deformable-shared-gap'

def module(name, path):
    spec=importlib.util.spec_from_file_location(name,path)
    obj=importlib.util.module_from_spec(spec);spec.loader.exec_module(obj);return obj
s=module('static_independent',OLD/'static_audit.py')
m=module('moving_independent',OLD/'moving_audit.py')
H=1/128
DENS=(8192,16384,32768)

def sha(path): return hashlib.sha256(Path(path).read_bytes()).hexdigest()
def force(t,enabled):
    q=t/H
    return (128*q if q<=.25 else 64-128*q if q<=.75 else 128*(q-1)) if enabled else 0.

def independent_retract(trial,cells,patch,target):
    """Independently assemble the scalar one-interface metric and Newton map."""
    x=trial.copy();backtracks=0;free=s.topology(cells,patch);faces=np.concatenate((free[0],free[1],patch))
    counter=Counter(tuple(sorted((int(f[k]),int(f[(k+1)%3])))) for f in patch for k in range(3))
    edges=np.array([e for e,c in counter.items() if c==1],int)
    for iteration in range(11):
        vol=np.array([s.volume(x,c) for c in cells]);err=np.max(abs(vol-target)/target)
        if err<=2e-13:return x,iteration,backtracks
        rows=[];cols=[];vals=[]
        for conn,measure,den in ((faces,s.areas(x,faces),12),(edges,.2*np.linalg.norm(x[edges[:,1]]-x[edges[:,0]],axis=1),6)):
            for i in range(conn.shape[1]):
                for j in range(conn.shape[1]):
                    rows.extend(conn[:,i]);cols.extend(conn[:,j]);vals.extend(measure*(1+(i==j))/den)
        M=coo_matrix((vals,(rows,cols)),shape=(len(x),len(x))).tocsc();lu=splu(M)
        G=np.stack([s.vgrad(x,c) for c in cells]);inv=np.array([lu.solve(g) for g in G]);gram=np.einsum('kij,lij->kl',G,inv)
        correction=-np.einsum('k,kij->ij',np.linalg.solve(gram,vol-target),inv)
        for backtrack in range(13):
            candidate=x+correction/(2**backtrack)
            cv=np.array([s.volume(candidate,c) for c in cells])
            if np.min(quality(candidate,np.concatenate(cells)))>=.15 and np.max(abs(cv-target)/target)<err:
                x=candidate;backtracks+=backtrack;break
        else:raise RuntimeError('independent retraction did not converge')
    raise RuntimeError('independent retraction exceeded budget')

def run_case(label,row,root):
    errors=[]; count=0
    def ck(name, ok):
        nonlocal count
        count+=1
        if not bool(ok):errors.append(name)
    path=root/(label+'.npz'); ck('hash',sha(path)==row['sha256'])
    n=int(label.split('_n')[1].split('_')[0]);den=int(label.split('_dt')[1]);enabled=label.startswith('load1')
    with np.load(path,allow_pickle=False) as z:
        x=z['x'];mx=z['mid_x'];t=z['time'];cells=[z['cell_faces_0'],z['cell_faces_1']];patch=z['interface_faces'];V0=z['target_volumes'];b=z['load_gradient']
        ck('lengths',len(x)==den//128+1 and len(mx)==len(x)-1)
        ck('clock',np.array_equal(t,np.arange(len(t))/den) and np.array_equal(z['mid_time'],(np.arange(len(mx))+.5)/den))
        ck('finite',all(np.isfinite(z[k]).all() for k in ('x','mid_x','velocity','mid_velocity','energy','mid_energy','multipliers','mid_multipliers')))
        from benchmarks.deformable_loaded_contact import SOURCE
        with np.load(SOURCE/f'control_n{n}_dt16384.npz',allow_pickle=False) as source:
            expected_start=source['states'][0]
            ck('start and mesh source',np.array_equal(x[0],expected_start) and np.array_equal(cells[0],source['cell_faces_0']) and np.array_equal(cells[1],source['cell_faces_1']) and np.array_equal(patch,source['interface_faces']) and np.array_equal(V0,source['target_volumes']))
        first=np.setdiff1d(np.unique(cells[0]),np.unique(cells[1]));second=np.setdiff1d(np.unique(cells[1]),np.unique(cells[0]))
        expected_b=np.zeros_like(b);expected_b[first,2]=1/len(first);expected_b[second,2]=-1/len(second)
        ck('load gradient',np.array_equal(b,expected_b))
        actual_E=[]; actual_D=[]; min_reaction=float('inf'); max_kkt=0.;max_tangent=0.;max_vol=0.;max_energy_err=0.;max_area_err=0.; geometric=True
        for ismid,positions,times in ((False,x,t),(True,mx,z['mid_time'])):
            pre='mid_' if ismid else ''; energies=[];dis=[]
            for i,(xx,tt) in enumerate(zip(positions,times)):
                C=np.c_[np.stack([s.vgrad(xx,c).ravel() for c in cells]),np.zeros(2)]
                C=np.vstack((C,np.r_[np.zeros(3*len(xx)),1.]))
                v=z[pre+'velocity'][i];lam=z[pre+'multipliers'][i]
                grad=m.gradient(xx,cells,patch,0.)-force(tt,enabled)*np.r_[b.ravel(),1.]
                mat=s.shell_metric(xx,cells,patch);mv=mat@v
                max_kkt=max(max_kkt,float(np.max(abs(grad-C.T@lam+mv/.05))))
                max_tangent=max(max_tangent,float(np.max(abs(C@v))))
                min_reaction=min(min_reaction,float(lam[-1]))
                volumes=np.array([s.volume(xx,c) for c in cells]);max_vol=max(max_vol,float(np.max(abs(volumes/V0-1))))
                energy=s.energy(xx,cells,patch,0.);energies.append(energy);dis.append(float(v@mv/.05))
                max_energy_err=max(max_energy_err,abs(energy-z[pre+'energy'][i]))
                q=float(np.min(quality(xx,np.concatenate(cells))));pq=float(np.min(quality(xx,patch)))
                geometric=geometric and q>=.15 and pq>=.5
                if not ismid:
                    max_area_err=max(max_area_err,abs(s.areas(xx,patch).sum()-z['area'][i]))
                    geometric=geometric and bool(geometry_audit(xx,cells,patch)['passed'])
            if ismid:actual_D=np.array(dis)
            else:actual_E=np.array(energies)
        ck('sampled geometry',geometric);ck('independent volume',max_vol<=1e-10);ck('independent KKT',max_kkt<=1e-10 and max_tangent<=1e-10)
        ck('reaction samples',min_reaction>=-1e-10);ck('energies and areas',max_energy_err<=1e-10 and max_area_err<=1e-11)
        h=np.diff(t)
        half=mx-x[:-1]-.5*h[:,None,None]*z['velocity'][:-1,:-1].reshape(x[:-1].shape)
        full=x[1:]-x[:-1]-h[:,None,None]*z['mid_velocity'][:,:-1].reshape(mx.shape)
        half_norm=np.linalg.norm(half,axis=(1,2));full_norm=np.linalg.norm(full,axis=(1,2))
        half_vertex=np.max(np.linalg.norm(half,axis=2),axis=1);full_vertex=np.max(np.linalg.norm(full,axis=2),axis=1)
        ck('half correction',np.max(abs(half_norm-z['mid_half_correction']))<=1e-12 and np.max(abs(half_vertex-z['mid_half_vertex_correction']))<=1e-12)
        ck('full correction',np.max(abs(full_norm-z['mid_full_correction']))<=1e-12 and np.max(abs(full_vertex-z['mid_full_vertex_correction']))<=1e-12)
        max_retract_difference=0.;metadata_matches=True
        for i,step in enumerate(h):
            half_trial=x[i]+.5*step*z['velocity'][i,:-1].reshape(x[i].shape)
            full_trial=x[i]+step*z['mid_velocity'][i,:-1].reshape(x[i].shape)
            rh,ih,bh=independent_retract(half_trial,cells,patch,V0);rf,ii,bb=independent_retract(full_trial,cells,patch,V0)
            max_retract_difference=max(max_retract_difference,float(np.max(abs(rh-mx[i]))),float(np.max(abs(rf-x[i+1]))))
            metadata_matches=metadata_matches and ih==z['mid_half_newton_iterations'][i] and bh==z['mid_half_newton_backtracks'][i] and ii==z['mid_full_newton_iterations'][i] and bb==z['mid_full_newton_backtracks'][i]
        ck('independent Newton retractions',max_retract_difference<=1e-12)
        ck('independent Newton metadata',metadata_matches)
        w=np.array([force(tt,enabled) for tt in z['mid_time']])*np.einsum('tij,ij->t',np.diff(x,axis=0),b)
        diss=h*actual_D
        ck('step work',np.max(abs(w-z['mid_step_work']))<=1e-12)
        ck('step dissipation',np.max(abs(diss-z['mid_step_dissipation']))<=1e-12)
        work=np.r_[0.,np.cumsum(w)];dis=np.r_[0.,np.cumsum(diss)]
        ck('cumulative work',np.max(abs(work-z['work']))<=1e-10);ck('cumulative dissipation',np.max(abs(dis-z['dissipation']))<=1e-10)
        budget=actual_E-actual_E[0]-work+dis;ck('energy budget',np.max(abs(budget))<=1e-6)
        return {'passed':not errors,'checks':count,'errors':errors,'frames':len(x),'midpoints':len(mx),'array_sha256':sha(path),'max_kkt':max_kkt,'max_tangent':max_tangent,'max_relative_volume_error':max_vol,'minimum_reaction':min_reaction,'max_energy_residual':float(np.max(abs(budget))),'max_half_correction':float(np.max(half_norm)),'max_full_correction':float(np.max(full_norm)),'max_independent_retraction_difference':max_retract_difference,'initial':x[0].copy(),'end':x[-1].copy(),'rim':z['rim'].copy(),'end_area':float(s.areas(x[-1],patch).sum()),'b':b.copy()}

def reference(n,root):
    # Same force law and KKT RHS, independently stepped using DOP853; KKT is audited separately above.
    from benchmarks.deformable_gap_midpoint import make_model
    model,x,cells,patch,target=make_model(n)
    results=[]
    for rtol,atol in ((1e-10,1e-12),(1e-11,1e-13)):
        y=x.ravel().copy();nfev=0
        def rhs(t,y):return model.solve(y.reshape(x.shape),0.,force(t,True),True)['velocity'][:-1]
        for start,end in ((0.,H/4),(H/4,3*H/4),(3*H/4,H)):
            sol=solve_ivp(rhs,(start,end),y,method='DOP853',rtol=rtol,atol=atol)
            if not sol.success:raise RuntimeError(sol.message)
            nfev+=sol.nfev;y=sol.y[:,-1]
        xx=y.reshape(x.shape);vv=np.array([s.volume(xx,c) for c in cells])
        C=np.c_[np.stack([s.vgrad(xx,c).ravel() for c in cells]),np.zeros(2)]
        C=np.vstack((C,np.r_[np.zeros(3*len(xx)),1.]))
        driving=m.gradient(xx,cells,patch,0.)-force(H,True)*np.r_[model.b.ravel(),1.]
        lu=splu(s.shell_metric(xx,cells,patch).tocsc());invC=lu.solve(C.T)
        reaction=np.linalg.solve(C@invC,C@lu.solve(driving))[-1]
        results.append({'endpoint':xx,'nfev':nfev,'volume_error':float(np.max(abs(vv/target-1))),'reaction':float(reaction)})
    with np.load(root/f'load1_n{n}_dt32768.npz') as z:mid=z['x'][-1]
    pair=float(np.max(abs(results[0]['endpoint']-results[1]['endpoint'])));err=float(np.max(abs(mid-results[1]['endpoint'])))
    return {'passed':pair<=1e-7 and err<=1e-5 and all(a['volume_error']<=1e-10 and a['reaction']>=-1e-10 for a in results),'reference_pair_difference':pair,'midpoint_difference':err,'coarse':{k:v for k,v in results[0].items() if k!='endpoint'},'fine':{k:v for k,v in results[1].items() if k!='endpoint'}}

def main():
    p=argparse.ArgumentParser();p.add_argument('--root',type=Path,required=True);args=p.parse_args();r=json.loads((args.root/'result.json').read_text())
    errors=[];checks=0;rows={}
    def ck(name,ok):
        nonlocal checks
        checks+=1
        if not bool(ok):errors.append(name)
    ck('producer complete and passed',r['passed'] and len(r['cases'])==12 and not r['errors'])
    ck('pins intact',r['pins_before']==r['pins_after'] and all(sha(p)==v for p,v in r['pins_before'].items()))
    for name,row in r['cases'].items():
        try:
            cache=HERE/('case-'+name+'.json')
            if cache.exists():
                a=json.loads(cache.read_text())
                if a.pop('auditor_sha256')!=sha(__file__) or a['array_sha256']!=sha(args.root/(name+'.npz')):raise ValueError('stale incremental audit')
                with np.load(args.root/(name+'.npz')) as z:
                    a['initial']=z['x'][0].copy();a['end']=z['x'][-1].copy();a['rim']=z['rim'].copy();a['b']=z['load_gradient'].copy()
            else:a=run_case(name,row,args.root)
            rows[name]=a;checks+=a['checks'];errors.extend(name+' '+v for v in a['errors']);print('audited',name,flush=True)
        except Exception as exc:errors.append(name+' exception '+repr(exc))
    for n in (16,32):
        for enabled in (0,1):
            names=[f'load{enabled}_n{n}_dt{den}' for den in DENS]
            if not all(k in rows for k in names):ck(f'{n}_{enabled} refinement missing',False);continue
            a,b,c=[rows[k] for k in names]
            e1=float(np.max(abs(a['end']-b['end'])));e2=float(np.max(abs(b['end']-c['end'])))
            ratio=e1/e2 if e2>1e-10 else None
            stored=r['refinements'].get(f'{n}_{enabled}',{})
            ck(f'{n}_{enabled} refinement',e2<=1e-5 and (ratio>=2 if ratio is not None else e1<=2e-10) and abs(stored.get('e1',float('inf'))-e1)<=1e-12 and abs(stored.get('e2',float('inf'))-e2)<=1e-12)
        for den in DENS:
            aa=rows.get(f'load0_n{n}_dt{den}');bb=rows.get(f'load1_n{n}_dt{den}')
            if aa is None or bb is None:ck(f'{n}_{den} control missing',False);continue
            rim=aa['rim'];rms=float(np.sqrt(np.mean(np.sum((aa['end'][rim]-bb['end'][rim])**2,axis=1))))
            ck(f'{n}_{den} matched control',np.array_equal(aa['initial'],bb['initial']) and rms>1e-7 and abs(rms-r['controls'][f'{n}_{den}']['rim_rms'])<=1e-12)
    refs={}
    for n in (16,32):
        try:refs[str(n)]=reference(n,args.root);ck(str(n)+' reference',refs[str(n)]['passed']);print('reference',n,flush=True)
        except Exception as exc:errors.append(str(n)+' reference exception '+repr(exc))
    for a in rows.values():
        for k in ('initial','end','rim','b'):a.pop(k)
    out={'passed':not errors,'checks':checks,'errors':errors,'cases':rows,'references':refs,'producer_result_sha256':sha(args.root/'result.json'),'auditor_sha256':sha(__file__),'registration_sha256':sha(HERE/'reference-registration.md'),'static_auditor_sha256':sha(OLD/'static_audit.py'),'geometry_and_gradient_auditor_sha256':sha(OLD/'moving_audit.py')}
    (HERE/'independent-audit.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2),flush=True)
if __name__=='__main__':main()
