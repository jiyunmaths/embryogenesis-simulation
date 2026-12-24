"""Run the two transverse-mesh solves one at a time and score frozen patch definitions."""
from pathlib import Path
import json,sys,shutil,time,resource,subprocess,os
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from patches import F,surface,post,match
from sections import port,integrate
from meshes import BASE,WALL,valid,sha,fractions
HERE=Path(__file__).resolve().parent
def read(p):return json.loads(p.read_text())
def write(f,y):f.write_text(json.dumps(y,indent=1,allow_nan=False)+'\n')
def geom(z):
    x,t=z['points'],z['cells'];p=x[t];vol=np.linalg.det(p[:,1:]-p[:,:1])/6;assert vol.min()>0
    fa=np.sort(t[:,F].reshape(-1,3),axis=1);ix=np.lexsort(fa.T[::-1]);eq=(fa[ix[1:]]==fa[ix[:-1]]).all(1);assert not (eq[1:]&eq[:-1]).any()
    i,j=ix[:-1][eq]//4,ix[1:][eq]//4
    cnt=connected_components(coo_matrix((np.ones(len(i),bool),(i,j)),(len(t),len(t))),directed=False,return_labels=False)
    b=ix[~(np.r_[False,eq]|np.r_[eq,False])]; v=x[fa[b]]; ar=np.linalg.norm(np.cross(v[:,1]-v[:,0],v[:,2]-v[:,0]),axis=1)*.5
    return dict(components=int(cnt),volume=float(vol.sum()),surface=float(ar.sum()),port=[float(ar[(v[:,:,0]==e).all(1)].sum()) for e in [-1,1]],min_volume=float(vol.min()))
def validate_control(S):
    p=post(S/'control','check');old=read(WALL/'n4_wall.json')
    src=read(S/'control/check_flow.json');base=read(WALL/'n4_flow.json')
    c=dict(Q_error=abs(src['results'][0]['Q']/base['results'][0]['Q']-1))
    for key in ['reaction_pN','stress_pN']:
        assert [i['name'] for i in p]==[i['name'] for i in old]
        c[key+'_relative_error']=max(abs(j[key]/i[key]-1) for i,j in zip(old,p))
    assert max(c.values())<1e-5
    write(S/'control.json',c)
def solve(S,k,N,scratch):
    name=f'r{k}'; scratch.mkdir(exist_ok=True);assert not list(scratch.iterdir())
    # Out-of-core baseline LU measured on the actual flow mesh. Reserve for extra unknowns and differing fill.
    cold=read(BASE/'storage.json');ratio=N/cold['broad_mesh_tetra']
    forecast=2.6*max(1.,ratio**1.5)*cold['actual_RSS_GiB']
    disk=2.6*max(1.,ratio**1.5)*cold['actual_factor_GiB']
    avail=int(next(l.split()[1] for l in open('/proc/meminfo') if l.startswith('MemAvailable:')))/2**20
    if N>650000 or forecast>=min(35,.65*avail) or disk>=shutil.disk_usage(scratch).free/2**30-8:return dict(skipped=True,forecast_GiB=forecast,forecast_disk_GiB=disk,available_GiB=avail)
    env=dict(os.environ,UCX_TLS='self',OMP_NUM_THREADS='2',OPENBLAS_NUM_THREADS='2',MKL_NUM_THREADS='2',
             PETSC_OPTIONS=f'-mat_mumps_icntl_22 1 -mat_mumps_ooc_tmpdir {scratch}')
    def limit(): resource.setrlimit(resource.RLIMIT_AS,(42*2**30,42*2**30))
    with open(S/(name+'.log'),'w') as log:
        proc=subprocess.Popen([sys.executable,str(HERE/'flow.py'),str(S),name],stdout=log,stderr=subprocess.STDOUT,env=env,preexec_fn=limit)
        total=0
        while proc.poll() is None:
            sizes=[]
            for f in scratch.iterdir():
                try:sizes.append(f.stat().st_size)
                except FileNotFoundError:pass
            total=max(total,sum(sizes));time.sleep(.5)
    if proc.returncode:raise RuntimeError(f'{name}: solver exit {proc.returncode}; see {name}.log')
    assert total>0
    return dict(forecast_GiB=forecast,forecast_disk_GiB=disk,peak_scratch_GiB=total/2**30)
def verify(S,i,ref):
    name=f'r{i}';p=post(S,name); ar=np.array([v['area'] for v in p])
    z=np.load(S/(name+'_mesh.npz'));uu=np.load(S/(name+'_fields.npz'))['u']; zz=z['points'][z['cells']]
    f=read(S/(name+'_flow.json'));j=f['results'][0]
    ends=np.array([port(zz,uu,e)[0] for e in (-1.,1.)]);q=float(np.mean(ends));ind=np.array([integrate(zz,uu,a)[0] for a in j['cut_x']])
    er=float(np.max(abs(np.r_[ends,ind]/q-1)));assert abs(q/j['Q']-1)<1e-5
    g=geom(z);assert g['components']==1
    for key in ['volume','surface','port']:np.testing.assert_allclose(g[key],ref[key],rtol=1e-8,atol=0)
    R=np.array([v['reaction_pN'] for v in p]);T=np.array([v['stress_pN'] for v in p]);assert (abs(R)>1e-10*ar).all() and (abs(T)>1e-10*ar).all()
    return dict(level=i,tetra=f['tetra'],dofs=f['dofs'],Q=q,cut_relative=er,power_relative=float(abs(j['viscous_work']/q-1)),
                valid=bool(q>0 and er<.01 and abs(j['viscous_work']/q-1)<.01),peak_MiB=f['peak_rss_MB'],wall_seconds=f['wall_seconds'],
                geometry=g,patches=p,disagreement=(abs(T-R)/abs(R)).tolist(),agree=(abs(T-R)<.05*abs(R)).tolist())
def main(S,scratch):
    validate_control(S);ref=geom(np.load(S/'r0_mesh.npz'));rows=[];streak=np.zeros(4,int);tracestreak=streak.copy(); status='completed'
    for i in range(4):
        name=f'r{i}';mesh=S/(name+'_mesh.npz');mark=S/(name+'_resolution.json')
        if not mesh.exists():
            assert (S/(name+'_budget.json')).exists()
            status=f'level {i} exceeded registered grid budget before solve';break
        if not (S/(name+'_flow.json')).exists():
            print('solving',name,flush=True)
            cost=solve(S,i,read(mark)['tetra'],scratch);write(S/(name+'_resources.json'),cost)
            if cost.get('skipped'):status=f'level {i} reached resource ceiling';break
        r=verify(S,i,ref);R=np.array([p['reaction_pN'] for p in r['patches']]);T=np.array([p['stress_pN'] for p in r['patches']])
        if i:
            dr=(R-old)/abs(old);dt=(T-lastT)/abs(lastT);streak=np.where((abs(dr)<.05)&r['valid'],streak+1,0);tracestreak=np.where((abs(dt)<.05)&r['valid'],tracestreak+1,0)
            r.update(reaction_change=dr.tolist(),trace_change=dt.tolist())
        r.update(two_reaction=(streak>=2).tolist(),two_trace=(tracestreak>=2).tolist())
        rows.append(r);old=R;lastT=T
        write(S/'summary.json',dict(status='running',levels=rows))
        print(name,r['Q'],r.get('reaction_change'),r['disagreement'],flush=True)
        if not r['valid']:status='numerical check failed';break
    write(S/'summary.json',dict(status=status,levels=rows))
if __name__=='__main__':main(Path(sys.argv[1]),Path(sys.argv[2]))
