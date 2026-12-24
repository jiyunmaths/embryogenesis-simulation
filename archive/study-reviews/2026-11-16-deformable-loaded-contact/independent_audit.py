"""Independent saved-frame reconstruction of fixed-bond loading panel.

No simulation stepping or calls to the producer's force/transport routines.
"""
import hashlib
import json
from collections import Counter
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
from benchmarks.rim_graded_subdivision import audit as collision_audit

SOURCE = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/deformable-loaded-contact-v1')
H = 1 / 128
errors = []
checks = 0
metrics = {}


def check(name, condition):
    global checks
    checks += 1
    if not condition:
        errors.append(name)


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def geom(x, cells, patch):
    # Derive free triangles by unordered face identity; shared triangles count once.
    ip = {tuple(sorted(f)) for f in patch}
    free = [np.array([f for f in cell if tuple(sorted(f)) not in ip], dtype=int) for cell in cells]
    faces = np.concatenate([*free, patch])
    weights = np.concatenate([np.ones(len(free[0])+len(free[1])), np.full(len(patch), 1.2)])
    p = x[faces]; e1 = p[:, 1]-p[:, 0]; e2 = p[:, 2]-p[:, 0]
    n = np.cross(e1, e2); norm = np.linalg.norm(n, axis=1); ar = norm/2
    normal = n/norm[:, None]
    gb = .5 * np.cross(e2, normal) * weights[:, None]
    gc = .5 * np.cross(normal, e1) * weights[:, None]
    grad = np.zeros_like(x)
    for ids, value in ((faces[:, 0], -gb-gc), (faces[:, 1], gb), (faces[:, 2], gc)):
        np.add.at(grad, ids, value)
    volumes = []; vg = []
    for cell in cells:
        p0,p1,p2 = (x[cell[:, i]] for i in range(3))
        volumes.append(np.sum(p0*np.cross(p1,p2))/6)
        vgi = np.zeros_like(x)
        for ids, val in ((cell[:,0],np.cross(p1,p2)/6), (cell[:,1],np.cross(p2,p0)/6), (cell[:,2],np.cross(p0,p1)/6)):
            np.add.at(vgi, ids, val)
        vg.append(vgi)
    edges = Counter(tuple(sorted((int(f[i]), int(f[(i+1)%3])))) for f in patch for i in range(3))
    rim_edges = np.array([e for e,c in edges.items() if c == 1], dtype=int)
    quality = 4*np.sqrt(3)*ar / (np.sum(e1*e1,axis=1)+np.sum(e2*e2,axis=1)+np.sum((e2-e1)**2,axis=1))
    return faces, ar, rim_edges, float(weights@ar), grad, np.array(volumes), np.array(vg), quality, ip


def metric_action(x, faces, areas, edges, velocity):
    # Apply local P1 triangle/line matrices without the producer's assembly.
    ans = np.zeros_like(velocity)
    for j in range(3):
        np.add.at(ans, faces[:,j], areas[:,None]*(velocity[faces].sum(axis=1)+velocity[faces[:,j]])/12)
    lengths=np.linalg.norm(x[edges[:,0]]-x[edges[:,1]],axis=1)
    for j in range(2):
        np.add.at(ans, edges[:,j], .2*lengths[:,None]*(velocity[edges].sum(axis=1)+velocity[edges[:,j]])/6)
    return ans


def closed(cell):
    oriented=Counter((int(f[i]),int(f[(i+1)%3])) for f in cell for i in range(3))
    undirected=Counter(tuple(sorted(edge)) for edge in oriented for _ in range(oriented[edge]))
    return all(count == 2 and oriented[e] == oriented[e[::-1]] == 1 for e,count in undirected.items())


def case(n, den, enabled, data):
    start_errors=len(errors)
    label=f'load{enabled}_n{n}_dt{den}'; z=np.load(SOURCE/(label+'.npz'),allow_pickle=False)
    check(label+' hash',sha(SOURCE/(label+'.npz'))==data['cases'][label]['sha256'])
    cells=[z['cell_faces_0'],z['cell_faces_1']]; patch=z['interface_faces']; states=z['states']; times=z['times']
    N=den//128; check(label+' clock', np.array_equal(times,np.arange(N+1)/den))
    check(label+' closed', all(closed(c) for c in cells))
    for cell in cells:
        fs=Counter(tuple(sorted(f)) for f in cell)
        check(label+' shared incidence',all(fs[tuple(sorted(f))]==1 for f in patch))
    b=np.zeros_like(states[0]); ia=np.setdiff1d(np.unique(cells[0]),np.unique(cells[1])); ib=np.setdiff1d(np.unique(cells[1]),np.unique(cells[0]))
    b[ia,2]=1/len(ia);b[ib,2]=-1/len(ib)
    check(label+' load gradient',np.array_equal(b,z['load_gradient']))
    energies=[]; areas=[]; vols=[]; diss=[]; kval=[]; tang=[]; minimum_q=[]; minimum_int=[]
    collision=[]; min_area=[];min_edge=[]
    for t,x,v,lam in zip(times,states,z['velocities'],z['multipliers']):
        faces,a,edges,E,g,V,G,q,ip=geom(x,cells,patch)
        mv=metric_action(x,faces,a,edges,v)
        f=4*min(t/H,1-t/H) if enabled else 0
        energies.append(E);areas.append(a[-len(patch):].sum());vols.append(V)
        diss.append(float(np.sum(v*mv)/.05)); kval.append(np.max(abs(g-f*b-np.einsum('i,ijk->jk',lam,G)+mv/.05)))
        tang.append(np.max(abs(np.einsum('ijk,jk->i',G,v))));minimum_q.append(q.min());minimum_int.append(q[-len(patch):].min())
        collision.append(collision_audit(x,cells,patch)['passed'])
        min_area.append(a.min())
        p=x[faces]; min_edge.append(min(np.linalg.norm(p[:,i]-p[:,(i+1)%3],axis=1).min() for i in range(3)))
    energies=np.array(energies);areas=np.array(areas);vols=np.array(vols);diss=np.array(diss)
    check(label+' energy reconstruction',np.max(abs(energies-z['energies']))<1e-10)
    check(label+' area reconstruction',np.max(abs(areas-z['areas']))<1e-12)
    check(label+' volumes reconstruction',np.max(abs(vols-z['volumes']))<1e-12)
    check(label+' volume preservation',np.max(abs(vols/z['target_volumes']-1))<=1e-10)
    reference_length=(3*np.mean(z['target_volumes'])/(4*np.pi))**(1/3)
    check(label+' all frame quality and sampled intersection',min(minimum_q)>=.15 and min(minimum_int)>=.5 and min(min_area)/reference_length**2>=1e-10 and min(min_edge)/reference_length>=1e-8 and all(collision) and np.all(z['embedded']))
    check(label+' KKT independently assembled',max(kval)<=1e-10 and max(tang)<=1e-10)
    mids=(times[:-1]+times[1:])/2
    fmid=(4*np.minimum(mids/H,1-mids/H)) if enabled else np.zeros_like(mids)
    work=np.r_[0,np.cumsum(fmid*np.einsum('ijk,jk->i',np.diff(states,axis=0),b))]
    dissip=np.r_[0,np.cumsum(np.diff(times)*(diss[:-1]+diss[1:])/2)]
    residual=energies-energies[0]-work+dissip
    check(label+' work reconstruction',np.max(abs(work-z['work']))<1e-12)
    check(label+' dissipation reconstruction',np.max(abs(dissip-z['dissipation']))<1e-12)
    check(label+' work budget',np.max(abs(residual))<=1e-6 and dissip[-1]>0 and (not enabled or abs(work[-1])>1e-10))
    # Independent adaptive amount integration with linearly interpolated saved A and V.
    m=z['amounts'][0,:2].copy(); ref=[m.copy()]
    for i,dt in enumerate(np.diff(times)):
        def ode(t,y):
            alpha=t/dt; va=(1-alpha)*vols[i]+alpha*vols[i+1]; aa=(1-alpha)*areas[i]+alpha*areas[i+1]
            flux=.2*aa*(y[0]/va[0]-y[1]/va[1]);return [-flux,flux]
        sol=solve_ivp(ode,(0,dt),m,method='DOP853',rtol=1e-12,atol=1e-14)
        check(label+f' adaptive chemistry step {i}',sol.success)
        m=sol.y[:,-1];ref.append(m.copy())
    ref=np.array(ref); observed=z['amounts'][:,:2]
    concentration_error=np.max(abs(ref/vols-observed/vols))
    check(label+' varying-volume tracer comparison',concentration_error<=1e-10)
    rate_bound=.2*np.max(areas)*H*.8*np.max(abs((1/vols[:,0]+1/vols[:,1])-(1/z['target_volumes'][0]+1/z['target_volumes'][1])))
    check(label+' rate coefficient bound',rate_bound<=1e-10)
    check(label+' total amounts',np.max(abs(z['amounts'].sum(axis=1)-z['amounts'][0].sum()))<=1e-10)
    check(label+' flux',np.max(abs(observed[:,0]-(observed[0,0]-z['flux'])))<=1e-10 and np.max(abs(observed[:,1]-(observed[0,1]+z['flux'])))<=1e-10)
    check(label+' no medium exchange',np.all(z['amounts'][:,2]==z['amounts'][0,2]))
    uniform=z['uniform_amounts']; target=np.r_[z['target_volumes'],4.]
    check(label+' uniform tracer',np.max(abs(uniform/target-.4))<=1e-10)
    check(label+' nonnegative finite',np.isfinite(states).all() and np.isfinite(z['amounts']).all() and np.min(z['amounts'])>=-1e-12)
    local_errors=errors[start_errors:]
    expected_errors=[] if data['cases'][label]['gates']['energy'] else [label+' work budget']
    producer_gates_reproduced=local_errors==expected_errors and all(v for k,v in data['cases'][label]['gates'].items() if k!='energy')
    metrics[label]={'reconstructed':producer_gates_reproduced, 'producer_gates_reproduced':producer_gates_reproduced,
        'array_sha256':sha(SOURCE/(label+'.npz')), 'audit_passed':len(local_errors)==0,
        'energy_residual':float(np.max(abs(residual))), 'kkt':float(max(kval)), 'tracer_concentration_error':float(concentration_error), 'steps':len(times)-1}
    return {'x':states[-1].copy(), 'x0':states[0].copy(), 'area0':areas[0], 'area':areas[-1], 'rim':z['rim'].copy()}


def main():
    result=json.loads((SOURCE/'result.json').read_text()); check('producer verdict',result['passed'])
    check('provenance unchanged',result['pins_before']==result['pins_after'] and all(sha(p)==s for p,s in result['pins_before'].items()))
    rows={}
    for n in (16,32):
        for d in (8192,16384):
            for e in (0,1):
                rows[n,d,e]=case(n,d,e,result)
                print(f'audited n={n} dt=1/{d} loaded={e}',flush=True)
    responses={}
    for n in (16,32):
        for d in (8192,16384):
            a=rows[n,d,0]; b=rows[n,d,1]
            check(f'{n} {d} matched initial',np.array_equal(a['x0'],b['x0']))
            r=(b['area']-a['area'])/a['area0']; rim=a['rim']
            delta=np.sqrt(np.mean(np.sum((b['x'][rim]-a['x'][rim])**2,axis=1)))
            p=result['pairs'][f'{n}_{d}'];check(f'{n} {d} response',abs(r-p['response'])<1e-13 and abs(delta-p['rim_rms'])<1e-13 and abs(r)>=1e-7 and delta>=1e-6)
            responses[n,d]=r
    for n in (16,32):check(f'time {n}',abs(responses[n,8192]-responses[n,16384])<=1e-5)
    for d in (8192,16384):
        a,b=responses[16,d],responses[32,d]
        check(f'space {d}',a*b>0 and abs(a-b)/min(abs(a),abs(b))<=.5)
    summary={'independently_passed':not errors, 'checks':checks,'errors':errors,'cases':metrics,'responses':{str(k):v for k,v in responses.items()},'producer_sha256':sha(SOURCE/'result.json'), 'auditor_sha256':sha(__file__)}
    Path(__file__).with_name('independent-audit.json').write_text(json.dumps(summary,indent=2)+'\n')
    print(json.dumps(summary,indent=2))


if __name__=='__main__':main()
