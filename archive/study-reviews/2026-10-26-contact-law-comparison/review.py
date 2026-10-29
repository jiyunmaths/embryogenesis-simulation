"""Independent graph reconstruction and chemical integration, no embryo imports."""
from concurrent.futures import ProcessPoolExecutor
import hashlib
import json
from pathlib import Path
import time

import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import eigh

ROOT=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/contact-law-comparison')
HERE=Path(__file__).resolve().parent


def digest(path):return hashlib.sha256(Path(path).read_bytes()).hexdigest()
def read(path):return json.loads(Path(path).read_text())
def write(path,x):Path(path).write_text(json.dumps(x,indent=2,allow_nan=False)+'\n')


def rhs_jac(y,delta,cfg):
    n=len(delta);a,b=np.reshape(y,(2,n));da,db,beta=cfg['da'],cfg['db'],cfg['beta']
    f=np.r_[a*a/b-a+da*(delta@a),beta*(a*a-b)+db*(delta@b)]
    j=np.zeros((2*n,2*n));j[:n,:n]=da*delta;j[n:,n:]=db*delta
    ix=np.arange(n);j[ix,ix]+=2*a/b-1;j[ix,n+ix]=-a*a/(b*b);j[n+ix,ix]=2*beta*a;j[n+ix,n+ix]-=beta
    return f,j


def outcome(times,path,cfg):
    a=np.log(path[:,:path.shape[1]//2]);a-=a.mean(axis=1,keepdims=True)
    sd=np.sqrt(np.mean(a*a,axis=1));out=[]
    for threshold in cfg['thresholds']:
        first=None
        for i,t in enumerate(times):
            end=np.searchsorted(times,t+cfg['sustained_window']-1e-9)
            if end<len(times) and times[end]-t>=cfg['sustained_window']-1e-9 and np.min(sd[i:end+1])>threshold:
                first=float(t);break
        out.append(dict(threshold=threshold,first_sustained_onset=first,sustained=first is not None,
                        late_persistent=bool(np.min(sd[times>=times[-1]-cfg['sustained_window']-1e-9])>threshold)))
    return out,float(sd[-1])


def review_case(task):
    item,job,cfg=task;folder=Path(item['folder'])
    assert digest(folder/'result.json')==item['result_sha256'];r=read(folder/'result.json')
    assert digest(folder/'paths.npz')==r['paths_sha256']
    d=np.array(job['delta']);initial=np.array(job['initial']).ravel();errors={};outcomes={}
    with np.load(folder/'paths.npz') as z:
        times=z['times'].copy();saved={method:z[method].copy() for method in ['Radau','BDF']}
        np.testing.assert_array_equal(z['initial'],initial)
    assert len(times)==481 and times[0]==0 and times[-1]==240 and np.all(np.diff(times)==.5)
    for method,path in saved.items():
        assert np.all(path>0) and np.isfinite(path).all()
        np.testing.assert_array_equal(path[0],initial)
        outcomes[method],sd=outcome(times,path,cfg)
        assert outcomes[method]==r['outcomes'][method]['thresholds']
        assert abs(sd-r['outcomes'][method]['final_contrast'])<1e-12
        f,j=rhs_jac(path[-1],d,cfg);growth=float(np.linalg.eigvals(j).real.max());residual=float(abs(f).max())
        endpoint=r['endpoints'][method]
        assert abs(growth-endpoint['growth'])<1e-10 and abs(residual-endpoint['residual'])<1e-10
        settled=residual<1e-6 and growth<-1e-8
        label='unresolved'
        if settled:label='uniform' if abs(np.log(path[-1])).max()<1e-4 else 'pattern' if sd>.1 else 'intermediate'
        assert label==endpoint['stationary_label']
    errors['saved_solver_log']=float(abs(np.log(saved['Radau'])-np.log(saved['BDF'])).max())
    assert abs(errors['saved_solver_log']-r['solver_log_error'])<1e-12
    assert errors['saved_solver_log']<cfg['limits']['solver_log']
    if job['clock']=='fine':
        # Third method, separately written reaction/transport and tighter tolerances.
        sol=solve_ivp(lambda t,y:rhs_jac(y,d,cfg)[0],(0,240),initial,method='DOP853',t_eval=times,rtol=2e-12,atol=2e-14)
        assert sol.success and np.all(sol.y>0) and np.isfinite(sol.y).all()
        errors['independent_solver_log']=float(abs(np.log(sol.y.T)-np.log(saved['Radau'])).max())
        assert errors['independent_solver_log']<cfg['limits']['solver_log'],(job['key'],errors)
        oo,_=outcome(times,sol.y.T,cfg)
        assert oo==outcomes['Radau'],job['key']
        np.savez_compressed(ROOT/'review'/f"{job['key']}.npz",times=times,DOP853=sol.y.T)
    return dict(key=job['key'],errors=errors,independent_integration=job['clock']=='fine')


def main():
    start=time.monotonic();p=read(ROOT/'protocol.json');s=read(ROOT/'summary.json');cfg=p['config']
    assert digest(ROOT/'protocol.json')==s['protocol_sha256']
    assert s['passed'],s['gates']
    for path,sha in {**p['source_sha256'],**p['input_sha256']}.items():assert digest(path)==sha,path
    snapshots=read(ROOT/'snapshots.json');spectra=read(ROOT/'spectra.json')
    assert digest(ROOT/'snapshots.json')==p['snapshots_sha256'] and digest(ROOT/'spectra.json')==p['spectra_sha256']
    source_rows={}
    for path in p['input_sha256']:
        if path.endswith('/gpu-history.json'):
            source=Path(path).parent.name
            for row in read(path):
                # The physical t78 state is shared, but the two stage logs have
                # different elapsed-time metadata. Match the declared source.
                stage_matches=(row['time']<=78)==('/fresh-zygote-formation/' in path)
                if row['time'] in cfg['spectrum_times'] and stage_matches:
                    source_rows[(source,row['time'])]=row
    geometries={};references=[];graph_error=0.;spectrum_error=0.;growth_error=0.
    for snap in snapshots:
        key=(snap['source'],snap['age']);row=snap['row'];assert source_rows[key]==row
        v=np.array(row['volumes']);d=np.array(row['delta']);cent=np.array(row['centers']);n=len(v)
        g=np.zeros((n,n));area=np.zeros((n,n))
        for i in range(n):
            for j in range(i+1,n):
                g[i,j]=g[j,i]=.5*(v[i]*d[i,j]+v[j]*d[j,i])
                area[i,j]=area[j,i]=g[i,j]*np.sqrt(np.dot(cent[i]-cent[j],cent[i]-cent[j]))
        geometries[key]=(v,g,area)
        if snap['branch']=='off' and snap['clock']=='fine' and snap['age']==18:references.append((v,g,area))
    length=sum(np.dot(1/v,area.sum(1)) for v,g,area in references)/sum(np.dot(1/v,g.sum(1)) for v,g,area in references)
    assert abs(length/p['reference_length']-1)<1e-14
    matrices={}
    for record in spectra:
        key=(record['source'],record['age']);v,g,area=geometries[key]
        c=g if record['law']=='distance' else area/length
        k=np.diag(c.sum(1))-c;d=-k/v[:,None];matrices[(*key,record['law'])]=d
        assert np.array_equal(c>0,g>0)
        graph_error=max(graph_error,float(abs(d-record['delta']).max()))
        lam=eigh(k,np.diag(v),eigvals_only=True)
        spectrum_error=max(spectrum_error,float(abs(lam-record['eigenvalues']).max()))
        trace=1-cfg['beta']-(cfg['da']+cfg['db'])*lam
        determinant=cfg['beta']+(cfg['beta']*cfg['da']-cfg['db'])*lam+cfg['da']*cfg['db']*lam**2
        growth=(trace+np.sqrt((trace*trace-4*determinant).astype(complex))).real/2
        growth_error=max(growth_error,float(abs(growth-record['mode_growth']).max()))
        assert int(np.sum((lam>1e-10)&(growth>1e-10)))==record['growing_modes']
        assert abs(v@d).max()<1e-10 and abs(d.sum(1)).max()<1e-10
    assert max(graph_error,spectrum_error,growth_error)<1e-9
    jobs={j['key']:j for j in p['jobs']}
    for job in p['jobs']:
        row=source_rows[(job['source'],job['age'])];v=np.array(row['volumes'])
        assert np.max(abs(matrices[(job['source'],job['age'],job['law'])]-job['delta']))<1e-10
        if job['start']=='inherited':np.testing.assert_array_equal(job['initial'],row['chemistry'])
        else:
            ids=np.array(row['ids']);u=np.array([np.exp(.001*np.sin((ids+1)*np.sqrt(2)+i)) for i in [0,1]])
            for i in range(2):u[i]/=np.average(u[i],weights=v)
            np.testing.assert_allclose(job['initial'],u,atol=1e-14,rtol=0)
    out=ROOT/'review';out.mkdir(exist_ok=False)
    with ProcessPoolExecutor(4) as pool:cases=list(pool.map(review_case,[(i,jobs[i['key']],cfg) for i in s['results']]))
    clocks=[]
    for comparison in s['clock_pairs']:
        key=comparison['key'];fine=key.replace('_coarse_','_fine_')
        with np.load(ROOT/key/'paths.npz') as a,np.load(ROOT/fine/'paths.npz') as b:
            error=float(abs(np.log(a['Radau'])-np.log(b['Radau'])).max())
            aa,_=outcome(a['times'],a['Radau'],cfg);bb,_=outcome(b['times'],b['Radau'],cfg)
        assert error<cfg['limits']['clock_log'] and abs(error-comparison['log_error'])<1e-12
        for x,y in zip(aa,bb):
            assert all(x[k]==y[k] for k in ['threshold','sustained','late_persistent'])
            if x['first_sustained_onset'] is not None:assert abs(x['first_sustained_onset']-y['first_sustained_onset'])<=1
        clocks.append(error)
    result=dict(accepted=True,scope='Frozen transport sensitivity on existing distance-law developmental geometries; no moving-law acceptance.',
        independent_histories=3,graph_count=len(spectra),logical_trajectories=len(cases),independent_integrations=sum(x['independent_integration'] for x in cases),
        reference_length=length,graph_error=graph_error,spectrum_error=spectrum_error,growth_error=growth_error,
        max_solver_log_error=max(x['errors']['saved_solver_log'] for x in cases),
        max_independent_solver_log_error=max(x['errors'].get('independent_solver_log',0.) for x in cases),
        max_clock_log_error=max(clocks),cases=cases,seconds=time.monotonic()-start,
        protocol_sha256=digest(ROOT/'protocol.json'),summary_sha256=digest(ROOT/'summary.json'),review_source_sha256=digest(__file__))
    write(ROOT/'review.json',result);write(HERE/'review.json',result)
    print(json.dumps({k:v for k,v in result.items() if k!='cases'},indent=2))


if __name__=='__main__':main()
