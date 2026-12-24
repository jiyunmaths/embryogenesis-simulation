"""Independent frame mechanics, flux, and moving-gap pilot checks."""
import hashlib
import importlib.util
import json
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
from embryo.curved_contact_mesh_audit import audit_mesh
from benchmarks.rim_graded_subdivision import audit as bonded_audit, quality

HERE=Path(__file__).resolve().parent
spec=importlib.util.spec_from_file_location('gap_static_audit',HERE/'static_audit.py')
s=importlib.util.module_from_spec(spec);spec.loader.exec_module(s)
ROOT=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/deformable-shared-gap-moving-v1')
H=1/128
checks=0;errors=[];cases={}
def check(name,value):
    global checks
    checks+=1
    if not value:errors.append(name)
def fload(t,enabled):
    t=t/H
    return (128*t if t<=.25 else 64-128*t if t<=.75 else 128*(t-1)) if enabled else 0.
def area_gradient(x,faces):
    p=x[faces];ab=p[:,1]-p[:,0];ac=p[:,2]-p[:,0];normal=np.cross(ab,ac);normal/=np.linalg.norm(normal,axis=1)[:,None]
    gb=np.cross(ac,normal)/2;gc=np.cross(normal,ab)/2;out=np.zeros_like(x)
    for j,vals in ((0,-gb-gc),(1,gb),(2,gc)):np.add.at(out,faces[:,j],vals)
    return out
def gradient(x,cells,patch,g):
    free=s.topology(cells,patch);A=s.areas(x,patch).sum()
    z=area_gradient(x,free[0])+area_gradient(x,free[1])+(1.2+.8*(1-np.exp(-g/.1)))*area_gradient(x,patch)
    return np.r_[z.ravel(),8*A*np.exp(-g/.1)]
def winding(points,tri):
    maximum=0.
    for p in points:
        a,b,c=(tri[:,j]-p for j in range(3));la=np.linalg.norm(a,axis=1);lb=np.linalg.norm(b,axis=1);lc=np.linalg.norm(c,axis=1)
        y=np.einsum('ij,ij->i',a,np.cross(b,c));x=la*lb*lc+np.sum(a*b,axis=1)*lc+np.sum(b*c,axis=1)*la+np.sum(c*a,axis=1)*lb
        maximum=max(maximum,abs(np.arctan2(y,x).sum()/(2*np.pi)))
    return maximum
def geometry(x,cells,patch,g):
    if g==0:return bool(bonded_audit(x,cells,patch)['passed'])
    points=[];faces=[]
    for k,cell in enumerate(cells):
        ids=np.unique(cell);v=x[ids].copy();v[:,2]+=(.5 if k==0 else -.5)*g
        faces.append(np.searchsorted(ids,cell)+sum(len(p) for p in points));points.append(v)
    xx=np.vstack(points)
    q=audit_mesh({'status':'resolved','vertices':xx,'cell_faces':faces,'interface_faces':{}})
    return bool(q['passed'] and max(winding(xx[np.unique(faces[0])],xx[faces[1]]),winding(xx[np.unique(faces[1])],xx[faces[0]]))<=.5)
def audit_case(label,row):
    start=len(errors);p=ROOT/(label+'.npz');check(label+' hash',s.sha(p)==row['sha256'])
    n=int(label.split('_n')[1].split('_')[0]);den=int(label.split('_dt')[1]);enabled=label.startswith('load1')
    with np.load(p,allow_pickle=False) as z:
        x=z['x'];t=z['time'];g=z['gap'];phase=z['phase'];cells=[z['cell_faces_0'],z['cell_faces_1']];patch=z['interface_faces'];target=z['target_volumes'];b=z['load_gradient'];v=z['velocity'];L=z['multipliers'];M=z['amounts'];F=z['flux'];
        actual_energy=[];actual_vol=[];actual_area=[];diss=[];kkt=[];tangent=[];mesh=[]
        for i in range(len(t)):
            metric=s.shell_metric(x[i],cells,patch);vol=np.array([s.volume(x[i],cell) for cell in cells]);C=np.c_[np.stack([s.vgrad(x[i],cell).ravel() for cell in cells]),np.zeros(2)]
            C=np.vstack((C,np.r_[np.zeros(3*len(x[i])),1.])) if phase[i]==0 else C
            force=fload(t[i],enabled);grad=gradient(x[i],cells,patch,g[i])-force*np.r_[b.ravel(),1.]
            mult=L[i,:3 if phase[i]==0 else 2];mv=metric@v[i]
            actual_energy.append(s.energy(x[i],cells,patch,g[i]));actual_area.append(s.areas(x[i],patch).sum());actual_vol.append(vol);diss.append(v[i]@mv/.05)
            kkt.append(np.max(abs(grad-C.T@mult+mv/.05)));tangent.append(np.max(abs(C@v[i])))
            mesh.append(geometry(x[i],cells,patch,g[i]) and np.min(quality(x[i],np.concatenate(cells)))>=.15 and np.min(quality(x[i],patch))>=.5)
        E=np.array(actual_energy);A=np.array(actual_area);V=np.array(actual_vol);D=np.array(diss);dt=np.diff(t)
        check(label+' geometry samples',all(mesh) and np.all(z['embedded']))
        check(label+' reference area',np.max(abs(A-z['area']))<1e-11)
        check(label+' reference energy',np.max(abs(E-z['energy']))<1e-10)
        check(label+' reference volume',np.max(abs(V-z['volumes']))<1e-10 and np.max(abs(V/target-1))<=1e-10)
        check(label+' independent KKT',max(kkt)<=1e-10 and max(tangent)<=1e-10)
        check(label+' reaction',np.all(L[phase==0,2]>=-1e-10))
        deltaq=np.einsum('tij,ij->t',np.diff(x,axis=0),b)+np.diff(g)
        w=np.r_[0,np.cumsum([fload((t[i]+t[i+1])/2,enabled)*deltaq[i] for i in range(len(dt))])]
        diss=np.r_[0,np.cumsum(dt*(D[:-1]+D[1:])/2)]
        check(label+' work reconstruction',np.max(abs(w-z['work']))<1e-10)
        check(label+' dissipation reconstruction',np.max(abs(diss-z['dissipation']))<1e-10)
        residual=E-E[0]-w+diss
        check(label+' energy budget',np.max(abs(residual))<=1e-6)
        duplicates=np.flatnonzero(dt==0);check(label+' clock',np.all(dt>=0) and np.all(dt<=1/den+1e-14) and all(phase[i]!=phase[i+1] for i in duplicates))
        check(label+' gap and positive amounts',np.all(np.isfinite(M)) and np.min(M)>0 and np.min(g)>=-1e-10 and np.max(A*g)<4)
        check(label+' zero-gap event maps',all(np.array_equal(x[i],x[i+1]) and g[i]==g[i+1]==0 and abs(E[i]-E[i+1])<=1e-10 and np.array_equal(M[i],M[i+1]) and np.array_equal(F[i],F[i+1]) for i in duplicates))
        check(label+' events',([e['kind'] for e in row['events']]==['open','close']) if enabled else not row['events'])
        check(label+' recorded phase switches',len(duplicates)==len(row['events']) and np.count_nonzero(np.diff(phase))==len(row['events']))
        for event in row['events']:
            j=int(np.flatnonzero(t==event['time'])[0]);br=event['bracket']
            if event['kind']=='open':
                check(label+' opening bracket',br['time_low']<=event['time']<=br['time_high'] and br['reaction_low']>=-1e-10 and br['reaction_high']<0 and abs(L[j,2])<=1e-8)
            else:
                check(label+' closure bracket',br['time_low']<=event['time']<=br['time_high'] and br['gap_low']>0 and br['gap_high']<=0 and abs(g[j])<=1e-12)
        check(label+' total amounts',np.max(abs(M.sum(axis=1)-M[0].sum(axis=0)))<=1e-10)
        incidence=np.array([[-1,-1,0],[1,0,-1],[0,1,1]])
        check(label+' flux reconstruction',np.max(abs(M-M[0]-np.einsum('ij,tjk->tik',incidence,F)))<=1e-10)
        check(label+' uniform control',np.max(abs(M[:,:,2]/np.r_[target,4.]-.4))<=1e-10)
        check(label+' open flux controls',all(np.max(abs(F[i+1,0]-F[i,0]))<=1e-12 and np.max(abs(F[i+1,1:,1]-F[i,1:,1]))<=1e-12 for i in range(len(dt)) if dt[i]>0 and phase[i]==1))
        # Independent adaptive chemistry with saved, linearly varying geometry.
        current=M[0].copy();out=[current.copy()]
        for i,h in enumerate(dt):
            if h==0:out.append(current.copy());continue
            def rhs(tau,y):
                fraction=tau/h;vol=np.r_[(1-fraction)*V[i]+fraction*V[i+1],4.];area=(1-fraction)*A[i]+fraction*A[i+1];m=y.reshape(3,3);dm=np.zeros_like(m)
                for k in range(3):
                    cond=np.array([.2,0.,0.]) if phase[i]==0 else np.array([0.,.15,.15])
                    if phase[i]==1 and k==1:cond[:]=0
                    cf=m[:,k]/vol
                    flux=area*cond*np.array([cf[0]-cf[1],cf[0]-cf[2],cf[1]-cf[2]])
                    dm[:,k]=incidence@flux
                return dm.ravel()
            sol=solve_ivp(rhs,(0,h),current.ravel(),method='DOP853',rtol=1e-12,atol=1e-14)
            check(label+f' adaptive solver {i}',sol.success);current=sol.y[:,-1].reshape(3,3);out.append(current.copy())
        reference=np.array(out);volumes=np.c_[V,np.full(len(V),4.)]
        chem_error=np.max(abs((reference-M)/volumes[:,:,None]));check(label+' independent chemistry',chem_error<=1e-10)
        local=errors[start:];cases[label]={'checks_passed':not local,'errors':local,'energy_residual':float(np.max(abs(residual))),
          'kkt':float(max(kkt)),'chemistry_error':float(chem_error),'frames':len(t),'array_sha256':s.sha(p),
          'minimum_closed_reaction':float(np.min(L[phase==0,2])) if np.any(phase==0) else None,
          'maximum_gap':float(np.max(g)),'phase_switches':int(np.count_nonzero(np.diff(phase)))}
        return {'x0':x[0].copy(),'end':x[-1].copy(),'rim':z['rim'].copy(),'time':t.copy(),'gap':g.copy()}
def audit_worker(label,row):
    global checks,errors,cases
    checks=0;errors=[];cases={}
    result=audit_case(label,row)
    return result,checks,errors,cases
def main():
    global checks
    r=json.loads((ROOT/'result.json').read_text())
    check('pins unchanged',r['pins_before']==r['pins_after'] and all(s.sha(p)==h for p,h in r['pins_before'].items()))
    rows={}
    with ProcessPoolExecutor(max_workers=2) as pool:
        futures={label:pool.submit(audit_worker,label,row) for label,row in r['cases'].items()}
        for label in r['cases']:
            returned,count,fail,metrics=futures[label].result()
            rows[label]=returned;checks+=count;errors.extend(fail);cases.update(metrics)
            print('audited',label,flush=True)
    # Recompute all comparisons without erasing a failed or missing case.
    for k,control in r['controls'].items():
        n,den=k.split('_');a=rows[f'load0_n{n}_dt{den}'];b=rows[f'load1_n{n}_dt{den}'];rim=a['rim']
        displacement=float(np.sqrt(np.mean(np.sum((a['end'][rim]-b['end'][rim])**2,axis=1))))
        check(k+' loaded rim response',np.array_equal(a['x0'],b['x0']) and abs(displacement-control['rim_rms'])<1e-13 and displacement>1e-7)
    check('all registered cross-clock and spatial checks exist',len(r['checks'])==4)
    check('producer overall pass',r['passed'])
    summary={'passed':not errors,'checks':checks,'errors':errors,'cases':cases,'producer_sha256':s.sha(ROOT/'result.json'), 'auditor_sha256':s.sha(__file__),'static_auditor_sha256':s.sha(HERE/'static_audit.py')}
    (HERE/'moving-independent-audit.json').write_text(json.dumps(summary,indent=2)+'\n');print(json.dumps(summary,indent=2))
if __name__=='__main__':main()
