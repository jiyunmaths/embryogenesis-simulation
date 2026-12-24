"""Prescribed fixed-bond consistent-metric mesh to passive amount exchange."""
from __future__ import annotations
import argparse
import hashlib
import json
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp

ROOT = Path(__file__).resolve().parents[1]
SOURCE = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/rim-consistent-metric-matched-clock-v1')
AUDITS = ROOT/'archive/study-reviews/2026-11-15-rim-consistent-matched-clock'
RECON = AUDITS/'panel-independent-reconciliation.json'
PROTOCOL = ROOT/'docs/consistent_metric_transport_bridge_protocol.md'
NAMES = [f'{shape}_n{n}_dt{d}' for n in (16,32,64) for shape in ('control','shape') for d in (8192,16384)]
P = .2


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def geometry(states, cell_faces, interface):
    tri=states[:,interface,:]
    area=.5*np.linalg.norm(np.cross(tri[:,:,1]-tri[:,:,0],tri[:,:,2]-tri[:,:,0]),axis=2).sum(axis=1)
    volumes=[]
    for faces in cell_faces:
        t=states[:,faces,:]
        volumes.append(np.einsum('tfj,tfj->tf',t[:,:,0],np.cross(t[:,:,1],t[:,:,2])).sum(axis=1)/6.)
    return area,np.column_stack(volumes)


def preflight():
    report=json.loads((SOURCE/'result.json').read_text())
    audit=json.loads(RECON.read_text())
    if not report['passed'] or not audit['pass_all_audits'] or audit['producer_sha256']!=digest(SOURCE/'result.json'):
        raise ValueError('source panel or independent reconciliation failed')
    if set(report['cases']) != set(NAMES) or set(report['case_sources']) != set(NAMES):
        raise ValueError('source case set incomplete')
    files=[Path(__file__).resolve(),PROTOCOL,SOURCE/'result.json',RECON]
    for name in NAMES:
        case=report['cases'][name]
        root=Path(report['case_sources'][name]); arr=root/(name+'.npz')
        path=AUDITS/(name+'-independent-audit.json')
        a=json.loads(path.read_text())
        if (not all(case['gates'].values()) or not a['reconstructed'] or not a['completed']
            or not all(a['recorded_gates'].values()) or digest(path)!=audit['audit_sha256'][name]
            or digest(arr)!=case['states_sha'] or digest(arr)!=a['case_sha256']):
            raise ValueError('source case not independently qualified: '+name)
        files.extend((arr,path))
    return report, {str(p):digest(p) for p in files}


def candidate(times, areas, volumes, init, permeability, split):
    amounts=[np.asarray(init,float).copy()]; transfer=[]
    for i,(lo,hi) in enumerate(zip(times[:-1],times[1:])):
        m=amounts[-1].copy(); sent=0.
        for sub in range(split):
            alpha=(sub+.5)/split
            vol=volumes[i]*(1-alpha)+volumes[i+1]*alpha
            area=areas[i]*(1-alpha)+areas[i+1]*alpha
            factor=-np.expm1(-permeability*area*(1/vol[0]+1/vol[1])*(hi-lo)/split)
            flux=(m[0]/vol[0]-m[1]/vol[1])*vol[0]*vol[1]/(vol[0]+vol[1])*factor
            m[0]-=flux; m[1]+=flux;sent+=flux
        amounts.append(m);transfer.append(sent)
    return np.asarray(amounts),np.asarray(transfer)


def reference(times, areas, volumes, init, permeability):
    states=[np.asarray(init,float).copy()]
    for i,(lo,hi) in enumerate(zip(times[:-1],times[1:])):
        def rhs(t,m):
            f=(t-lo)/(hi-lo)
            vol=volumes[i]*(1-f)+volumes[i+1]*f
            area=areas[i]*(1-f)+areas[i+1]*f
            flux=permeability*area*(m[0]/vol[0]-m[1]/vol[1])
            return [-flux,flux]
        result=solve_ivp(rhs,(lo,hi),states[-1],method='Radau',rtol=1e-12,atol=1e-14,max_step=hi-lo)
        if not result.success or not np.isfinite(result.y).all():
            raise RuntimeError('Radau failed: '+result.message)
        states.append(result.y[:,-1].copy())
    return np.asarray(states)


def run_case(name,source,out):
    root=Path(source['case_sources'][name]);den=int(name.split('dt')[1])
    with np.load(root/(name+'.npz'),allow_pickle=False) as z:
        states=z['states'];times=z['times']; interface=z['interface_faces']; cells=[z['cell_faces_0'],z['cell_faces_1']];target=z['target_volumes']
        area,vol=geometry(states,cells,interface)
    if not (np.array_equal(times,np.arange(den//128+1)/den) and len(states)==len(times)):
        raise ValueError('unexpected accepted clocks: '+name)
    if not (np.isfinite(area).all() and np.isfinite(vol).all() and np.min(area)>0 and np.min(vol)>0):
        raise ValueError('nonpositive mesh geometry: '+name)
    volume_error=float(np.max(np.abs(vol/target-1)))
    branch_specs={'dynamic':(area,P,np.array([1.,.2])*vol[0]),
      'fixed':(np.full_like(area,area[0]),P,np.array([1.,.2])*vol[0]),
      'zero':(area,0.,np.array([1.,.2])*vol[0]),
      'equal':(area,P,np.array([.5,.5])*vol[0])}
    data=dict(times=times,areas=area,volumes=vol,target_volumes=target)
    rows={}
    for branch,(a,p,init) in branch_specs.items():
        ref=reference(times,a,vol,init,p)
        u,fu=candidate(times,a,vol,init,p,1);v,fv=candidate(times,a,vol,init,p,2)
        concentration_error=max(float(np.max(np.abs((u-ref)/vol))),float(np.max(np.abs((v-ref)/vol))))
        mass_error=max(float(np.max(np.abs(w.sum(axis=1)-sum(init)))/sum(init)) for w in (u,v,ref))
        residual=max(float(np.max(np.abs(np.diff(u,axis=0)[:,0]+fu))),float(np.max(np.abs(np.diff(u,axis=0)[:,1]-fu))),float(np.max(np.abs(np.diff(v,axis=0)[:,0]+fv))),float(np.max(np.abs(np.diff(v,axis=0)[:,1]-fv))))
        gates=dict(nonnegative=bool(min(np.min(u),np.min(v),np.min(ref))>=-1e-13),finite=bool(np.isfinite(u).all() and np.isfinite(v).all() and np.isfinite(ref).all()),
          amount=mass_error<=1e-12,reference=concentration_error<=1e-10,transfers=residual<=1e-12,
          zero=bool(branch!='zero' or max(np.max(np.abs(fu)),np.max(np.abs(fv)),np.max(np.abs(u-init)),np.max(np.abs(v-init)))<=1e-13))
        rows[branch]=dict(gates=gates,maximum_concentration_error=concentration_error,maximum_relative_amount_error=mass_error,maximum_transfer_residual=residual)
        for key,val in (('one',u),('two',v),('reference',ref),('transfer_one',fu),('transfer_two',fv)):
            data[branch+'_'+key]=val
    responses={k:float((data['dynamic_'+k][-1,0]-data['fixed_'+k][-1,0])/vol[-1,0]) for k in ('one','two','reference')}
    gates=dict(volume=volume_error<=1e-10,response_substeps=abs(responses['one']-responses['two'])<=1e-10,
      branches=all(all(v['gates'].values()) for v in rows.values()))
    path=out/(name+'.npz')
    with path.open('xb') as f:np.savez_compressed(f,**data)
    return dict(gates=gates,branches=rows,volume_error=volume_error,responses=responses,
      resolved=abs(responses['two'])>1e-9,initial_area=float(area[0]),final_area=float(area[-1]),arrays_sha=digest(path))


def main():
    p=argparse.ArgumentParser();p.add_argument('--output',type=Path,required=True);args=p.parse_args()
    out=args.output;out.mkdir(parents=True,exist_ok=False)
    try:
        report,pins=preflight()
    except Exception as exc:
        failure=dict(passed=False,preflight_error=type(exc).__name__+': '+str(exc),cases={},errors={})
        (out/'result.json').write_text(json.dumps(failure,indent=2,sort_keys=True)+'\n')
        print('preflight failed:',failure['preflight_error'],flush=True)
        return 1
    rows={};errors={}
    for name in NAMES:
        try:
            rows[name]=run_case(name,report,out)
            print(name,rows[name]['gates'],flush=True)
        except Exception as exc:
            errors[name]=type(exc).__name__+': '+str(exc)
            print(name,'failed:',errors[name],flush=True)
    pairs={}
    for n in (16,32,64):
      for shape in ('control','shape'):
        coarse=f'{shape}_n{n}_dt8192';fine=f'{shape}_n{n}_dt16384'
        if coarse in rows and fine in rows:
            a=rows[coarse]['responses']['two'];b=rows[fine]['responses']['two']
            pairs[f'{shape}_{n}']=dict(coarse=a,fine=b,absolute_difference=abs(a-b))
    after={p:digest(p) for p in pins}
    result=dict(scope='prescribed fixed-bond tracer, no topology or biology',pins_before=pins,pins_after=after,
        cases=rows,errors=errors,clock_pairs=pairs,passed=pins==after and len(rows)==12 and not errors and all(all(r['gates'].values()) for r in rows.values()))
    (out/'result.json').write_text(json.dumps(result,indent=2,sort_keys=True,allow_nan=False)+'\n')
    print('panel passed:',result['passed'],flush=True)
    return 0 if result['passed'] else 1

if __name__=='__main__':raise SystemExit(main())
