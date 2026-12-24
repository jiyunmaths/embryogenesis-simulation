"""Reconstruct a rigid-cohesion panel from saved arrays, independently of its RHS.

The gap oracle integrates the linear equation for q=exp(g/d), not the
producer's gap equation. Chemical amounts are computed with matrix
exponentials on independently found event intervals.
"""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp

BASE = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks')


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def load_factor(t):
    if t <= 1.: return 2*t
    if t <= 3.: return 4-2*t
    return -2.


def oracle(area):
    eta = 8*area
    def equation(t, y):
        q = y[0]
        v = load_factor(t)-1/q
        return [10*(load_factor(t)*q-1), eta*load_factor(t)*v, eta*v*v]
    def close(t, y): return y[0]-1
    close.direction = -1
    close.terminal = True
    options = dict(method='DOP853', rtol=3e-13, atol=1e-13, max_step=.01, dense_output=True)
    a = solve_ivp(equation, (.5,1.), [1.,0.,0.], **options)
    b = solve_ivp(equation, (1.,3.), a.y[:,-1], events=close, **options)
    segments = [a,b]
    if not len(b.t_events[0]):
        c = solve_ivp(equation, (3.,4.), b.y[:,-1], events=close, **options)
        segments.append(c)
        if not len(c.t_events[0]): raise RuntimeError('oracle did not close')
        tc = float(c.t_events[0][0])
    else:
        tc = float(b.t_events[0][0])
    if not all(s.success for s in segments): raise RuntimeError('oracle integration failed')
    end = segments[-1].sol(tc)
    def at(t):
        if t <= .5: return np.array([0.,0.,0.])
        if t >= tc: return np.array([0.,end[1],end[2]])
        for s in segments:
            if s.t[0] <= t <= s.t[-1]:
                z = s.sol(t)
                return np.array([.1*np.log(z[0]),z[1],z[2]])
        raise ValueError(t)
    return tc, at


def chemical_reference(times, volumes, area, branch, close):
    initial = np.array([.4,.4,.4] if branch == 'uniform' else [1.,.2,.3])*volumes
    def matrix(edges):
        m = np.zeros((3,3))
        for i,j,k in edges:
            m[i,i] -= k/volumes[i]; m[i,j] += k/volumes[j]
            m[j,i] += k/volumes[i]; m[j,j] -= k/volumes[j]
        return m
    closed = matrix([(0,1,.2*area)])
    opened = matrix([] if branch == 'impermeable' else [(0,2,.15*area),(1,2,.15*area)])
    def flow(matrix, amounts, durations):
        # A mass generator is similar to a symmetric matrix, so orthogonal
        # diagonalization supplies a stable independent matrix exponential.
        root=np.sqrt(volumes)
        symmetric=matrix*root[None,:]/root[:,None]
        eig,vec=np.linalg.eigh(symmetric)
        coeff=vec.T@(amounts/root)
        return ((np.exp(np.outer(durations,eig))*coeff)@vec.T)*root
    moving = branch in ('event','impermeable','uniform')
    mo=flow(closed,initial,np.array([.5]))[0]
    mc=flow(opened,mo,np.array([close-.5]))[0]
    result=np.empty((len(times),3))
    first=(times<=.5) if moving else np.ones(len(times),dtype=bool)
    second=(times>.5)&(times<=close) if moving else np.zeros(len(times),dtype=bool)
    third=~(first|second)
    result[first]=flow(closed,initial,times[first])
    result[second]=flow(opened,mo,times[second]-.5)
    result[third]=flow(closed,mc,times[third]-close)
    return result


def main(output, report):
    output=Path(output); result=json.loads((output/'result.json').read_text())
    checks = []; maxima = {}
    def check(name, value): checks.append((name, bool(value)))
    def maximum(name, value): maxima[name]=max(maxima.get(name,0.),float(value))
    for path, value in result['pins_before'].items():
        check('provenance '+path, digest(path)==value==result['pins_after'][path])
    per = {}
    denominators=sorted(int(k.rsplit('dt',1)[1]) for k in result['cases'] if k.startswith('event_n16_'))
    for n in (16,32,64):
        with np.load(output/f'geometry_n{n}.npz',allow_pickle=False) as z:
            data={k:z[k] for k in z.files}
        original=BASE/'rim-consistent-metric-matched-clock-v1'/f'control_n{n}_dt16384.npz'
        with np.load(original,allow_pickle=False) as z:
            check(f'source vertices {n}',np.array_equal(data['vertices'],z['states'][0]))
            for field in ('cell_faces_0','cell_faces_1','interface_faces'):
                check(f'source {field} {n}',np.array_equal(data[field],z[field]))
        check(f'geometry {n} checksum',digest(output/f'geometry_n{n}.npz')==result['meshes'][str(n)]['geometry_sha256'])
        x=data['vertices']; patch=data['interface_faces']
        p=x[patch]; area=np.linalg.norm(np.cross(p[:,1]-p[:,0],p[:,2]-p[:,0]),axis=1).sum()/2
        volumes=[]; shell_area=0.
        for i in (0,1):
            faces=data[f'cell_faces_{i}']; v=x[faces]
            shell_area+=np.linalg.norm(np.cross(v[:,1]-v[:,0],v[:,2]-v[:,0]),axis=1).sum()/2
            volumes.append(np.einsum('ij,ij->i',v[:,0],np.cross(v[:,1],v[:,2])).sum()/6)
            edges=np.sort(np.concatenate([faces[:,[0,1]],faces[:,[1,2]],faces[:,[2,0]]]),axis=1)
            _,counts=np.unique(edges,axis=0,return_counts=True)
            check(f'closed shell {n} {i}',np.all(counts==2))
            ids=data[f'ids_{i}']; local=data[f'open_faces_{i}']
            check(f'connectivity {n} {i}',np.array_equal(ids[local],faces))
            check(f'halfspace {n} {i}',np.all(x[ids,2]>=-1e-12) if i==0 else np.all(x[ids,2]<=1e-12))
        volumes=np.array([*volumes,4.]); check(f'area {n}',abs(area-result['meshes'][str(n)]['area'])<1e-12)
        check(f'volumes {n}',np.max(abs(volumes-data['volumes']))<1e-12)
        check(f'bonded energy {n}',abs(shell_area-2*area+1.2*area-result['meshes'][str(n)]['bonded_energy'])<1e-12)
        tc,at=oracle(area)
        for branch in ('event','impermeable','fixed','uniform','subthreshold'):
            errors=[]; max_clocks=[]
            for den in denominators:
                name=f'{branch}_n{n}_dt{den}'; row=result['cases'][name]; file=output/(name+'.npz')
                check(name+' checksum',digest(file)==row['sha256'])
                with np.load(file,allow_pickle=False) as z: a={k:z[k] for k in z.files}
                t=a['times']; y=a['states']; phase=a['phases']; moving=branch in ('event','impermeable','uniform')
                check(name+' finite and nonnegative',np.isfinite(y).all() and np.min(y[:,3:6])>=-1e-12)
                check(name+' contact phase',np.all(y[phase==0,0]==0) and np.all(phase[np.where(y[:,0]>0)]==1))
                check(name+' complete',t[0]==0 and t[-1]==4 and np.all(np.diff(t)>=0) and max(np.diff(t))<=1/den+1e-14)
                max_clocks.append(float(max(np.diff(t))))
                check(name+' events',len(a['event_times'])==(2 if moving else 0))
                if moving:
                    check(name+' open',abs(a['event_times'][0]-.5)<1e-13)
                    eventerr=abs(a['event_times'][1]-tc)
                else:
                    eventerr=0.
                if moving:
                    for et in a['event_times']:
                        inds=np.flatnonzero(t==et)
                        check(name+' event continuity',len(inds)==2 and np.max(abs(y[inds[0]]-y[inds[1]]))<1e-12)
                    for i in (0,1):
                        check(name+f' event vertices {i}',np.array_equal(a[f'event_vertices_{i}'],np.stack([x[data[f'ids_{i}']]]*2)))
                check(name+' gap and capacity',np.min(y[:,0])>=-1e-12 and area*np.max(y[:,0])<4)
                ref=np.array([at(q) for q in t]) if moving else np.zeros((len(t),3))
                gaperr=np.max(abs(y[:,0]-ref[:,0])); maximum('gap_reference_error',gaperr)
                check(name+' gap error reconstructed',abs(gaperr-row['gap_reference_error'])<1e-9)
                maximum('work_reference_error',np.max(abs(y[:,1]-ref[:,1])))
                maximum('dissipation_reference_error',np.max(abs(y[:,2]-ref[:,2])))
                cref=chemical_reference(t,volumes,area,branch,tc)
                err=np.max(abs((y[:,3:6]-cref)/volumes)); maximum('concentration_reference_error',err)
                check(name+' chemistry error reconstructed',abs(err-row['concentration_reference_error'])<1e-9)
                check(name+' reference gate agreement',(max(gaperr,err,eventerr)<=1e-7)==row['gates']['reference'])
                check(name+' conservation',np.max(abs(np.sum(y[:,3:6],axis=1)-sum(y[0,3:6])))<=1e-10)
                expected=np.c_[-y[:,6]-y[:,7],y[:,6]-y[:,8],y[:,7]+y[:,8]]
                check(name+' flux',np.max(abs(y[:,3:6]-y[0,3:6]-expected))<=1e-10)
                load=np.array([load_factor(q) for q in t])*(.25 if branch=='subthreshold' else 1.)
                traction=8*area*np.exp(-y[:,0]/.1)
                velo=np.where(phase==1,load-np.exp(-y[:,0]/.1),0.)
                reaction=np.where(phase==0,traction-8*area*load,0.)
                check(name+' load/velocity/reaction',max(np.max(abs(a['force']-8*area*load)),np.max(abs(a['velocity']-velo)),np.max(abs(a['reaction']-reaction)))<1e-10)
                check(name+' force balance',np.max(abs(a['force']-traction+a['reaction']-8*area*a['velocity']))<1e-10)
                if branch!='fixed': check(name+' nonnegative contact reaction',np.min(reaction)>=-1e-10)
                if moving:
                    indices=np.flatnonzero(phase==1)
                    check(name+' no direct exchange in gap',np.ptp(y[indices,6])==0)
                    if branch=='impermeable': check(name+' impermeable',np.ptp(y[indices,7])==0 and np.ptp(y[indices,8])==0)
                energy=result['meshes'][str(n)]['bonded_energy']+.8*area*(-np.expm1(-y[:,0]/.1))
                residual=np.max(abs(energy-energy[0]-y[:,1]+y[:,2])); maximum('energy_residual',residual)
                check(name+' energy gate agreement',(residual<=1e-8)==row['gates']['energy'])
                if branch=='uniform': check(name+' uniform',np.max(abs(y[:,3:6]/volumes-.4))<1e-10)
                errors.append((gaperr,err,residual))
            check(f'{branch}_n{n} distinct maximum clocks',all(a>b for a,b in zip(max_clocks,max_clocks[1:])))
            per[f'{branch}_n{n}']=errors
    failures=[name for name,passed in checks if not passed]
    out={'audit_passed':not failures,'check_count':len(checks),'failed_checks':failures,'maxima':maxima,'independent_oracle':'q=exp(g/0.1) linear ODE; matrix-exponential passive amounts', 'audit_script_sha256':digest(__file__), 'producer_report_sha256':digest(output/'result.json'),'producer_passed':result['passed'],'errors_by_case':per}
    Path(report).parent.mkdir(parents=True,exist_ok=True); Path(report).write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps(out,indent=2))


if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('output');parser.add_argument('report');a=parser.parse_args();main(a.output,a.report)
