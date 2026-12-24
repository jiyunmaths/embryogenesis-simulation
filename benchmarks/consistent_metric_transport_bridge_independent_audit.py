"""Independent saved-array review of the fixed-bond passive transport bridge.

Uses separately reconstructed geometry and integrating-factor Gauss quadrature;
never calls the producer's geometry or integration functions.
"""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np

NODES, WEIGHTS = np.polynomial.legendre.leggauss(16)


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def area_volume(points, interface, cells):
    areas=[]; volumes=[]
    for x in points:
        a=x[interface[:,1]]-x[interface[:,0]]
        b=x[interface[:,2]]-x[interface[:,0]]
        areas.append(float(np.linalg.norm(np.cross(a,b),axis=1).sum()/2))
        v=[]
        for faces in cells:
            # Shift origin to reduce cancellation; closed oriented shells are invariant.
            base=x.mean(axis=0)
            y=x-base
            v.append(float(np.einsum("ij,ij->",y[faces[:,0]],np.cross(y[faces[:,1]],y[faces[:,2]]))/6))
        volumes.append(v)
    return np.asarray(areas),np.asarray(volumes)


def gauss(fun, a, b):
    if a == b:
        return 0.0
    x=(NODES+1)*(b-a)/2+a
    return float(np.dot(WEIGHTS,[fun(z) for z in x])*(b-a)/2)


def quadrature_step(m0, total, v0, v1, a0, a1, permeability, dt):
    def vals(u):
        v=(1-u)*v0+u*v1
        a=(1-u)*a0+u*a1
        return permeability*a*(1/v[0]+1/v[1])*dt, permeability*a*total/v[1]*dt
    def lam(u):
        return vals(u)[0]
    integral=gauss(lam,0,1)
    return m0*np.exp(-integral)+gauss(lambda u: vals(u)[1]*np.exp(-gauss(lam,u,1)),0,1)


def midpoint_step(m, total, v0, v1, a0, a1, p, dt, splits):
    for k in range(splits):
        q=(k+.5)/splits
        v=(1-q)*v0+q*v1
        a=(1-q)*a0+q*a1
        equilibrium=total*v[0]/sum(v)
        m=equilibrium+(m-equilibrium)*np.exp(-p*a*sum(1/v)*dt/splits)
    return m


def close(a,b,tol):
    return bool(np.max(np.abs(np.asarray(a)-np.asarray(b))) <= tol)


def audit(producer_dir):
    result=json.loads((producer_dir/'result.json').read_text())
    source=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/rim-consistent-metric-matched-clock-v1')
    original=json.loads((source/'result.json').read_text())
    expected=[f'{s}_n{n}_dt{d}' for n in (16,32,64) for s in ('control','shape') for d in (8192,16384)]
    assertions=[]; rows={}
    def check(name,test):
        assertions.append((name,bool(test)))
    check('producer_result_pass',result.get('passed') is True)
    check('case_set',sorted(result.get('cases',{}))==sorted(expected))
    check('pins_unchanged',result.get('pins_before')==result.get('pins_after'))
    for path,digest in result.get('pins_before',{}).items():
        check('pin '+path,Path(path).is_file() and sha(path)==digest)
    # Analytic unequal-volume, constant-geometry reference, independent of the source frames.
    v=np.array([2.0,3.0]); m=1.7; total=2.5; a=.8; p=.2; dt=.7
    equilibrium=total*v[0]/sum(v)
    exact=equilibrium+(m-equilibrium)*np.exp(-p*a*sum(1/v)*dt)
    check('constant_geometry_closed_form',abs(quadrature_step(m,total,v,v,a,a,p,dt)-exact)<=1e-14)
    for name in expected:
        source_file=Path(original['case_sources'][name])/(name+'.npz')
        out_file=producer_dir/(name+'.npz')
        check(name+' output hash',sha(out_file)==result['cases'][name]['arrays_sha'])
        check(name+' source hash',sha(source_file)==original['cases'][name]['states_sha'])
        with np.load(source_file,allow_pickle=False) as x, np.load(out_file,allow_pickle=False) as z:
            area,vol=area_volume(x['states'],x['interface_faces'],[x['cell_faces_0'],x['cell_faces_1']])
            times=x['times']; target=x['target_volumes']
            err_area=float(np.max(np.abs(area-z['areas'])/area))
            err_volume=float(np.max(np.abs(vol-z['volumes'])/vol))
            check(name+' source clock',np.array_equal(times,z['times']))
            check(name+' area',err_area<=1e-12)
            check(name+' volume',err_volume<=1e-12)
            check(name+' target volume',np.max(np.abs(vol/target-1))<=1e-10)
            check(name+' positive area volume',np.min(area)>0 and np.min(vol)>0)
            source_responses={}; errors={}
            for branch in ('dynamic','fixed','zero','equal'):
                aa=np.full_like(area,area[0]) if branch=='fixed' else area
                p=0.0 if branch=='zero' else .2
                initial=np.array([.5,.5]) if branch=='equal' else np.array([1.,.2])
                initial=initial*vol[0];total=float(sum(initial)); m=initial[0]
                quadrature=[m]; clock1=[m];clock2=[m]
                one=two=m
                for i,dt in enumerate(np.diff(times)):
                    m=quadrature_step(m,total,vol[i],vol[i+1],aa[i],aa[i+1],p,dt)
                    one=midpoint_step(one,total,vol[i],vol[i+1],aa[i],aa[i+1],p,dt,1)
                    two=midpoint_step(two,total,vol[i],vol[i+1],aa[i],aa[i+1],p,dt,2)
                    quadrature.append(m);clock1.append(one);clock2.append(two)
                for key,reconstruction in (('reference',quadrature),('one',clock1),('two',clock2)):
                    recon=np.column_stack([reconstruction,total-np.asarray(reconstruction)])
                    error=float(np.max(np.abs(recon-z[branch+'_'+key])/vol))
                    errors[branch+'_'+key]=error
                    check(name+' '+branch+' '+key,error<=1e-10)
                    check(name+' '+branch+' '+key+' mass',np.max(np.abs(z[branch+'_'+key].sum(axis=1)-total))/total<=1e-12)
                    check(name+' '+branch+' '+key+' nonnegative finite',np.isfinite(z[branch+'_'+key]).all() and np.min(z[branch+'_'+key])>=-1e-13)
                for key in ('one','two'):
                    check(name+' '+branch+' '+key+' vs reference',np.max(np.abs((z[branch+'_'+key]-z[branch+'_reference'])/vol))<=1e-10)
                    a=z[branch+'_'+key]; f=z[branch+'_transfer_'+key]
                    check(name+' '+branch+' '+key+' transfer',max(np.max(abs(np.diff(a[:,0])+f)),np.max(abs(np.diff(a[:,1])-f)))<=1e-12)
                if branch=='zero':
                    check(name+' zero amount',close(z['zero_two'],initial,1e-13))
                    check(name+' zero transfer',close(z['zero_transfer_two'],0,1e-13))
                source_responses[branch]=float(z[branch+'_two'][-1,0]/vol[-1,0])
            response=source_responses['dynamic']-source_responses['fixed']
            check(name+' reported response',abs(response-result['cases'][name]['responses']['two'])<=1e-12)
            response_one=(z['dynamic_one'][-1,0]-z['fixed_one'][-1,0])/vol[-1,0]
            check(name+' response refinement',abs(response-response_one)<=1e-10)
            check(name+' floor flag',(abs(response)>1e-9)==result['cases'][name]['resolved'])
            rows[name]={'area_relative_error':err_area,'volume_relative_error':err_volume,
                        'max_concentration_reconstruction_error':max(errors.values()),'response':response}
    failed=[name for name,passed in assertions if not passed]
    return {'producer_sha256':sha(producer_dir/'result.json'),'cases':rows,'checks':len(assertions),
            'failed':failed,'passed':not failed,'audit_script_sha256':sha(__file__)}


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('producer_dir',type=Path)
    parser.add_argument('--output',type=Path,required=True)
    args=parser.parse_args()
    report=audit(args.producer_dir)
    with args.output.open('x') as f:
        json.dump(report,f,indent=2,sort_keys=True,allow_nan=False)
        f.write('\n')
    print(json.dumps({'passed':report['passed'],'checks':report['checks'],'failures':report['failed']},indent=2))
