from pathlib import Path
import json,sys,os,resource,subprocess
from scipy.sparse.csgraph import connected_components
from scipy.sparse import coo_matrix
import numpy as np
from patches import post,surface,F
HERE=Path(__file__).resolve().parent
def geom(z):
    x,t=z['points'],z['cells'];vv=x[t];vol=np.linalg.det(vv[:,1:]-vv[:,:1])/6
    assert vol.min()>0
    keys=np.sort(t[:,F].reshape(-1,3),axis=1);ix=np.lexsort(keys.T[::-1]);same=(keys[ix[:-1]]==keys[ix[1:]]).all(1)
    assert not (same[1:]&same[:-1]).any()
    a,b=ix[:-1][same]//4,ix[1:][same]//4
    nc=connected_components(coo_matrix((np.ones(len(a),bool),(a,b)),shape=(len(t),len(t))),directed=False,return_labels=False)
    f,_,v,n,area=surface(x,t)
    return dict(volume=float(vol.sum()),boundary_area=float(area.sum()),component_count=int(nc),min_volume=float(vol.min()),
                ports=[float(area[(v[:,:,0]==e).all(1)].sum()) for e in (-1,1)])
def run(S):
    env=dict(os.environ,UCX_TLS='self',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',OMP_NUM_THREADS='1')
    ref=geom(np.load(S/'source_mesh.npz'));rows=[];status='completed declared sequence'
    for k in [1,2,4,6,8,10]:
        name=f'n{k}'
        with np.load(S/(name+'_mesh.npz')) as z:
            g=geom(z);N=len(z['cells'])
        assert ref['component_count']==g['component_count']==1
        for key in ['volume','boundary_area','ports']:np.testing.assert_allclose(g[key],ref[key],rtol=1e-8,atol=0)
        if not (S/(name+'_flow.json')).exists():
            ratio=N/rows[-1]['tetra']
            forecast=1.2*ratio**1.30*rows[-1]['peak_MiB']/1024
            available=int(next(l.split()[1] for l in open('/proc/meminfo') if l.startswith('MemAvailable:')))/2**20
            if N>210000 or forecast>min(32,available*.65):
                status=f'before factor {k} reached resource ceiling, forecast {forecast:.2f} GiB';break
            def limit():resource.setrlimit(resource.RLIMIT_AS,(42*2**30,42*2**30))
            with open(S/(name+'.log'),'w') as log:
                subprocess.run([sys.executable,str(HERE/'flow.py'),str(S),name],stdout=log,stderr=subprocess.STDOUT,env=env,preexec_fn=limit,check=True)
        info=json.loads((S/(name+'_flow.json')).read_text());r=info['results'][0];flux=r['Q']
        cut=max(r['max_relative_error'],max(abs(np.array(r['ports'])/flux-1)))
        good=bool(cut<.01 and abs(r['viscous_work']/flux-1)<.01 and flux>0)
        force=post(S,name);assert all(q['faces']==k*k for q in force)
        row=dict(factor=k,tetra=N,peak_MiB=info['peak_rss_MB'],seconds=info['wall_seconds'],Q=flux,cut_relative=cut,power_relative=abs(r['viscous_work']/flux-1),geometry=g,flow_checks_pass=good,patches=force)
        rows.append(row);(S/'summary.json').write_text(json.dumps(dict(status='running',levels=rows),indent=1)+'\n')
        print(name,'tetra',N,'Q',flux,'max gauge error',max(q['unit_pressure_relative_error'] for q in force),flush=True)
        if not good:status='flow solve failed numerical check';break
    (S/'summary.json').write_text(json.dumps(dict(status=status,levels=rows),indent=1)+'\n')
if __name__=='__main__':run(Path(sys.argv[1]))
