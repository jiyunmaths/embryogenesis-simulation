"""Registered prescribed event test on audited fixed-bond doublet starts."""
import argparse, hashlib, json
from pathlib import Path
import numpy as np
from collections import Counter
from scipy.integrate import solve_ivp
from embryo.consistent_metric_contact_event import triangle_area, signed_volume, open_mesh, simulate, edge_rates, EDGES

ROOT=Path(__file__).resolve().parents[1]
SOURCE=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/rim-consistent-metric-matched-clock-v1')
AUDIT=ROOT/'archive/study-reviews/2026-11-15-rim-consistent-matched-clock/panel-independent-reconciliation.json'
PROTOCOL=ROOT/'docs/consistent_metric_contact_event_protocol.md'
CODE=ROOT/'embryo/consistent_metric_contact_event.py'
AMEND=ROOT/'docs/consistent_metric_contact_event_serialization_rerun.md'
ABORTED=ROOT/'archive/study-launches/2026-11-16-consistent-metric-contact-event/producer-v1-aborted.py'
def sha(p): return hashlib.sha256(Path(p).read_bytes()).hexdigest()

def json_scalar(value):
    if isinstance(value, np.generic): return value.item()
    raise TypeError(f'Unsupported JSON value: {type(value).__name__}')


def shell_closed(faces):
    directed=Counter((int(f[i]),int(f[(i+1)%3])) for f in faces for i in range(3))
    return all(count==1 and directed.get((v,u))==1 for (u,v),count in directed.items())

def opposite_patch(faces, patch):
    def parity(f):
        x=list(map(int,f)); return 1 if x.index(min(x)) in (0,1,2) and (x[(x.index(min(x))+1)%3]<x[(x.index(min(x))+2)%3]) else -1
    face_maps=[{tuple(sorted(map(int,f))):parity(f) for f in fs} for fs in faces]
    return all(tuple(sorted(map(int,f))) in face_maps[0] and tuple(sorted(map(int,f))) in face_maps[1] and face_maps[0][tuple(sorted(map(int,f)))]==-face_maps[1][tuple(sorted(map(int,f)))] for f in patch)

def quality(x, faces):
    p=x[faces]; a=p[:,1]-p[:,0]; b=p[:,2]-p[:,0]; c=p[:,2]-p[:,1]
    return float(np.min(2*np.sqrt(3)*np.linalg.norm(np.cross(a,b),axis=1)/(np.einsum('ij,ij->i',a,a)+np.einsum('ij,ij->i',b,b)+np.einsum('ij,ij->i',c,c))))

def reference(data, area, impermeable):
    # Separate high-accuracy adaptive ODE, split on every saved clock and event.
    times=data['times']; vols=data['volumes']; m=data['amounts'][0].copy(); out=[m.copy()]
    incidence=np.zeros((4,4))
    for e,(i,j) in enumerate(EDGES):incidence[i,e]=-1;incidence[j,e]=1
    for k in range(1,len(times)):
        if times[k]==times[k-1]:
            if data['phases'][k]==2:
                film=vols[k,3]; m[3]=m[2]*film/vols[k-1,2];m[2]-=m[3]
            elif data['phases'][k]==3:m[2]+=m[3];m[3]=0
            else:raise ValueError('unexpected event row')
        else:
            phase='gap' if data['phases'][k]==1 else 'bonded'
            mat=incidence @ edge_rates(vols[k-1],area,phase,impermeable)
            sol=solve_ivp(lambda t,y: mat@y,(times[k-1],times[k]),m,method='DOP853',rtol=1e-13,atol=1e-15)
            if not sol.success:raise ValueError('reference integration failure')
            m=sol.y[:,-1]
        out.append(m.copy())
    return np.array(out)

def run(out):
    out=Path(out); out.mkdir(parents=True,exist_ok=False)
    source=json.loads((SOURCE/'result.json').read_text()); audit=json.loads(AUDIT.read_text())
    if not source['passed'] or not audit['independently_passed'] or audit.get('producer_sha256')!=sha(SOURCE/'result.json'): raise ValueError('source independent qualification or hash mismatch')
    inputs=[PROTOCOL,AMEND,ABORTED,CODE,Path(__file__), SOURCE/'result.json', AUDIT]+[SOURCE/f'control_n{n}_dt16384.npz' for n in (16,32,64)]
    pins={str(p):sha(p) for p in inputs}; result={'pins_before':pins,'cases':{},'meshes':{},'scope':'prescribed finite-area surgery, no mechanics or biology'}
    for n in (16,32,64):
        p=SOURCE/f'control_n{n}_dt16384.npz'; label=f'control_n{n}_dt16384'
        if sha(p)!=source['cases'][label]['states_sha']:raise ValueError('input state hash mismatch')
        with np.load(p,allow_pickle=False) as z:
            x=z['states'][0].copy(); faces=[z['cell_faces_0'].copy(),z['cell_faces_1'].copy()]; patch=z['interface_faces'].copy(); target=z['target_volumes'].copy()
        ids, xs, fs=open_mesh(x, faces,.1); A=triangle_area(x,patch)
        v=np.array([signed_volume(x,f) for f in faces]); opened=np.array([signed_volume(xs[k],fs[k]) for k in range(2)])
        if np.max(abs(v-target)/target)>1e-10 or np.max(abs(v-opened)/v)>1e-12 or not np.all(x[patch,2]==0) or not 0<.1*A<2:raise ValueError('bad input geometry or film capacity')
        np.savez_compressed(out/f'geometry_n{n}.npz',vertices=x,cell_faces_0=faces[0],cell_faces_1=faces[1],interface_faces=patch,ids_0=ids[0],ids_1=ids[1],open_vertices_0=xs[0],open_vertices_1=xs[1],open_faces_0=fs[0],open_faces_1=fs[1],target_volumes=target)
        geometry_gates=dict(shells=all(shell_closed(f) for f in faces) and all(shell_closed(f) for f in fs),opposite_patch=opposite_patch(faces,patch),halfspaces=bool(np.all(x[ids[0],2]>=0) and np.all(x[ids[1],2]<=0) and np.all(x[patch,2]==0)),gap=bool(abs(float(xs[0][:,2].min()-xs[1][:,2].max())-.1)<1e-12),volume=bool(np.max(abs(opened-v)/v)<=1e-12),quality=bool(all(abs(quality(x,faces[k])-quality(xs[k],fs[k]))<=1e-12 for k in range(2))),area=bool(all(abs(triangle_area(x,faces[k])-triangle_area(xs[k],fs[k]))<=1e-12 for k in range(2))),rejoin=bool(all(np.max(abs((xs[k]-[0,0,(.05 if k==0 else -.05)])-x[ids[k]]))<=1e-12 for k in range(2))))
        free=sum(triangle_area(x,f) for f in faces)-2*A
        eb=free+1.2*A; eg=free+2*A
        result['meshes'][str(n)]={'area':A,'volumes':v.tolist(),'film_volume':.1*A,'bulk_gap_volume':2-.1*A,'energy_bonded':eb,'energy_open':eg,'opening_work':eg-eb,'closing_work':eb-eg,'expected_jump':.8*A,'geometry_sha':sha(out/f'geometry_n{n}.npz'),'gates':geometry_gates}
        for branch in ('event','impermeable','fixed','uniform'):
          for den in (16,32,64):
            data=simulate(v,A,branch,den); events=data.pop('events'); path=out/f'{branch}_n{n}_dt{den}.npz';np.savez_compressed(path,**data)
            m=data['amounts']; vs=data['volumes']; fl=data['fluxes']; dm=data['map_changes']; inc=np.zeros((4,4))
            for e,(i,j) in enumerate(EDGES):inc[i,e]=-1;inc[j,e]=1
            residual=m-m[0]-fl@inc.T-dm
            active=vs>0
            conc=np.divide(m,vs,out=np.zeros_like(m),where=active)
            row={'states_sha':sha(path),'events':events,'max_relative_total_drift':float(np.max(abs(m.sum(axis=1)-m[0].sum()))/m[0].sum()),'min_amount':float(m.min()),'max_flux_residual':float(abs(residual).max()),'final_concentrations':conc[-1,:3].tolist(),'gap_direct_flux':None,'steps':int(len(m)-1)}
            if events:
                pre=np.flatnonzero((data['times']==.43)&(data['phases']==0))[0]; post=np.flatnonzero((data['times']==.57)&(data['phases']==1))[0]
                row['gap_direct_flux']=float(fl[post,0]-fl[pre,0]);row['gap_medium_fluxes']=(fl[post,1:]-fl[pre,1:]).tolist()
            if branch=='uniform':row['max_uniform_error']=float(np.max(abs(conc[active]-.4)))
            ref=reference(data,A,branch=='impermeable'); refconc=np.divide(ref,vs,out=np.zeros_like(ref),where=active)
            row['max_reference_error']=float(np.max(abs(conc-refconc)))
            map_ok=True
            if events:
                for event in events:
                    before=np.array(event['before']); after=np.array(event['after']); vb=np.array(event['volume_before']); va=np.array(event['volume_after'])
                    donor=before[2]*va[3]/vb[2] if event['kind']=='open' else before[3]
                    map_ok &= bool(np.max(abs(after[:2]-before[:2]))<=1e-12 and abs(after.sum()-before.sum())<=1e-12 and abs((after[3] if event['kind']=='open' else after[2]-before[2])-donor)<=1e-12)
            clock_ok=(len(events)==0 or ([e['time'] for e in events]==[.43,.57])) and bool(np.all(np.diff(data['times'])>=0)) and np.max(np.diff(data['times'])) <= 1/den+1e-15
            row['gates']={'donor_map':map_ok,'clock':clock_ok,'conservation':row['max_relative_total_drift']<=1e-12,'positive':row['min_amount']>=-1e-13,'flux':row['max_flux_residual']<=1e-12,'reference':row['max_reference_error']<=1e-10,'events':len(events)==(0 if branch=='fixed' else 2),'direct_gap':not events or row['gap_direct_flux']==0.,'impermeable':branch!='impermeable' or all(v==0 for v in row['gap_medium_fluxes']),'uniform':branch!='uniform' or row['max_uniform_error']<=1e-12,'complete':data['times'][-1]==1.}
            result['cases'][f'{branch}_n{n}_dt{den}']=row
    result['clock_agreement']={}
    for n in (16,32,64):
      for branch in ('event','impermeable','fixed','uniform'):
        vectors=[result['cases'][f'{branch}_n{n}_dt{d}']['final_concentrations'] for d in (16,32,64)]
        err=float(np.max(np.abs(np.array(vectors)-vectors[-1])))
        result['clock_agreement'][f'{branch}_n{n}']={'error':err,'passed':err<=1e-10}
    result['pins_after']={p:sha(p) for p in pins};result['pins_unchanged']=result['pins_after']==pins
    result['passed']=bool(result['pins_unchanged'] and len(result['cases'])==36 and all(all(r['gates'].values()) for r in result['cases'].values()) and all(r['passed'] for r in result['clock_agreement'].values()) and all(all(r['gates'].values()) and abs(r['opening_work']-r['expected_jump'])<=1e-11 for r in result['meshes'].values()))
    (out/'result.json').write_text(json.dumps(result,indent=2,allow_nan=False,default=json_scalar)+'\n')
if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('--output',required=True);args=parser.parse_args();run(args.output)
